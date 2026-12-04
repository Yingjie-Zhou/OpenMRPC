// Exact exponential response to a piecewise-linear cumulative charge.
// Each modal difference is monotone within an interval of constant rate.
#include <algorithm>
#include <cmath>
#include <cstddef>

namespace {
constexpr std::size_t mcount=14, gaps=6;

double phi1(double x) {
    return x==0. ? 1. : std::expm1(x)/x;
}

void observe(const double* exact, const double* error, const double* v,
             double* metrics) {
    for (std::size_t g=0; g<gaps; ++g) {
        double a=0., b=0.;
        for (std::size_t m=0; m<mcount; ++m) {
            a+=exact[m]*v[g*mcount+m];
            b+=error[m]*v[g*mcount+m];
        }
        metrics[0]=std::max(metrics[0],std::abs(a));
        metrics[1]=std::max(metrics[1],std::abs(b));
        metrics[2]+=a*a;
        metrics[3]+=b*b;
    }
}

void enclose(const double* old, const double* next, const double* v, double& bound) {
    for (std::size_t g=0; g<gaps; ++g) {
        double lo=0., hi=0.;
        for (std::size_t m=0; m<mcount; ++m) {
            const double a=old[m]*v[g*mcount+m], b=next[m]*v[g*mcount+m];
            lo+=std::min(a,b);
            hi+=std::max(a,b);
        }
        bound=std::max(bound,std::max(std::abs(lo),std::abs(hi)));
    }
}
}

extern "C" int p2c_source_response(std::size_t nt, std::size_t nk, std::size_t nr,
                                    const double* t, const double* full, const double* compressed,
                                    const double* rate, const double* project, const double* receive,
                                    double* out) {
    if (!nt || !nk || !nr || !t || !full || !compressed || !rate || !project ||
        !receive || !out) return 1;
    for (std::size_t n=1; n<nt; ++n) if (!(t[n]>t[n-1])) return 2;
    for (std::size_t k=0; k<nk; ++k) for (std::size_t r=0; r<nr; ++r) {
        const auto sys=k*nr+r;
        const double* lam=rate+sys*mcount;
        const double* in=project+sys*mcount*2;
        const double* v=receive+sys*gaps*mcount;
        double* metrics=out+sys*5;
        std::fill(metrics,metrics+5,0.);
        double exact[mcount], error[mcount], last[mcount], half_a[mcount], half_b[mcount];
        const auto start=2*k;
        for (std::size_t m=0; m<mcount; ++m) {
            if (!std::isfinite(lam[m]) || lam[m]<0.) return 3;
            exact[m]=in[2*m]*full[start]+in[2*m+1]*full[start+1];
            error[m]=in[2*m]*(full[start]-compressed[start])+
                      in[2*m+1]*(full[start+1]-compressed[start+1]);
        }
        observe(exact,error,v,metrics);
        double prev_l=full[start]-compressed[start], prev_r=full[start+1]-compressed[start+1];
        for (std::size_t n=1; n<nt; ++n) {
            const auto at=2*(n*nk+k), prev=at-2*nk;
            const double step=t[n]-t[n-1];
            const double dl=full[at]-full[prev], dr=full[at+1]-full[prev+1];
            const double new_l=full[at]-compressed[at], new_r=full[at+1]-compressed[at+1];
            for (std::size_t m=0; m<mcount; ++m) {
                const double x=-lam[m]*step*.5, decay=std::exp(x);
                const double u=.5*phi1(x);
                const double fa=u*(in[2*m]*dl+in[2*m+1]*dr);
                const double fb=u*(in[2*m]*(new_l-prev_l)+in[2*m+1]*(new_r-prev_r));
                last[m]=error[m];
                half_a[m]=decay*exact[m]+fa;
                half_b[m]=decay*error[m]+fb;
                exact[m]=decay*half_a[m]+fa;
                error[m]=decay*half_b[m]+fb;
            }
            observe(half_a,half_b,v,metrics);
            observe(exact,error,v,metrics);
            enclose(last,half_b,v,metrics[4]);
            enclose(half_b,error,v,metrics[4]);
            prev_l=new_l; prev_r=new_r;
        }
        // After the final original tick both histories have the same endpoint.
        // Their difference then decays mode by mode. Zero is also a safe
        // interval endpoint for exactly conserved modal errors.
        const double zero[mcount]={};
        enclose(error,zero,v,metrics[4]);
        for (std::size_t i=0; i<5; ++i) if (!std::isfinite(metrics[i])) return 4;
    }
    return 0;
}
