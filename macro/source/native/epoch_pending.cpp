#include "epoch_pending.h"
#include "layered_solver.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr double pi=3.141592653589793238462643383279502884;
constexpr int faces=14, gaps=6, representative_gaps=3;
constexpr double min_sigma=40e-6, max_sigma=320e-6, age_max=1e-3, age_scale=50e-12;
constexpr int widths=25, ages=32, radial=257, bands=640;
constexpr double k_upper=240000.;
constexpr std::array<double,3> gauss_x{{-.7745966692414834,0.,.7745966692414834}};
constexpr std::array<double,3> gauss_w{{5./9.,8./9.,5./9.}};
using Vector=std::array<double,faces>;
using Matrix=std::array<Vector,faces>;
using Channels=std::array<double,representative_gaps*2*gaps>;
thread_local std::string last_error;

void need(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

struct Spectrum {
    Vector rate{};
    Matrix face{};
};

Spectrum spectrum(double k,double rho) {
    Vector cd{},gd{};
    std::array<double,faces-1> co{},go{};
    need(p2c_layers(k,rho,cd.data(),co.data(),gd.data(),go.data())==0,
         "pending layered admittance");
    Matrix li{}, gl{}, a{}, v{};
    Vector diagonal{};
    for (int i=0;i<faces;++i) {
        const double sub=i?co[i-1]/diagonal[i-1]:0.;
        diagonal[i]=std::sqrt(cd[i]-sub*sub);
        need(diagonal[i]>0.,"pending capacitance is not positive");
        for (int j=0;j<=i;++j)
            li[i][j]=((i==j?1.:0.)-(i?sub*li[i-1][j]:0.))/diagonal[i];
        v[i][i]=1.;
    }
    for (int i=0;i<faces;++i)
        for (int j=0;j<faces;++j)
            gl[i][j]=li[i][j]*gd[j]+(j?li[i][j-1]*go[j-1]:0.)+
                     (j+1<faces?li[i][j+1]*go[j]:0.);
    for (int i=0;i<faces;++i)
        for (int j=0;j<=i;++j) {
            double value=0.;
            for (int m=0;m<faces;++m) value+=gl[i][m]*li[j][m];
            a[i][j]=a[j][i]=value;
        }
    // Symmetric generalized eigenproblem in Cholesky coordinates.
    for (int sweep=0;sweep<40;++sweep) {
        bool rotated=false;
        for (int p=0;p+1<faces;++p) for (int q=p+1;q<faces;++q) {
            const double x=a[p][q],y=a[p][p],z=a[q][q];
            if (std::abs(x)<=4e-15*std::sqrt(std::abs(y))*std::sqrt(std::abs(z))) continue;
            const double d=.5*(z-y);
            const double slope=x/(d+std::copysign(std::hypot(d,x),d));
            const double c=1./std::sqrt(1.+slope*slope),s=slope*c;
            a[p][p]=y-slope*x;
            a[q][q]=z+slope*x;
            a[p][q]=a[q][p]=0.;
            for (int h=0;h<faces;++h) {
                const double vp=v[h][p],vq=v[h][q];
                v[h][p]=c*vp-s*vq;
                v[h][q]=s*vp+c*vq;
                if (h==p||h==q) continue;
                const double ap=a[h][p],aq=a[h][q];
                a[h][p]=a[p][h]=c*ap-s*aq;
                a[h][q]=a[q][h]=s*ap+c*aq;
            }
            rotated=true;
        }
        if (!rotated) break;
        need(sweep!=39,"pending generalized eigensolver did not converge");
    }
    Spectrum result;
    double largest=0.;
    for (int m=0;m<faces;++m) largest=std::max(largest,a[m][m]);
    for (int m=0;m<faces;++m) {
        need(std::isfinite(a[m][m]) && a[m][m]>=-32*std::numeric_limits<double>::epsilon()*largest,
             "pending negative physical rate");
        result.rate[m]=std::max(0.,a[m][m]);
        for (int f=0;f<faces;++f) {
            double value=0.;
            for (int j=f;j<faces;++j) value+=li[j][f]*v[j][m];
            result.face[f][m]=value;
        }
    }
    return result;
}

Channels impulse(const Spectrum& eig,double age) {
    Vector decay{};
    for (int m=0;m<faces;++m) decay[m]=std::exp(-eig.rate[m]*age);
    Channels result{};
    for (int g=0;g<representative_gaps;++g)
        for (int side=0;side<2;++side)
            for (int target=0;target<gaps;++target) {
                double v=0.;
                for (int m=0;m<faces;++m)
                    v+=eig.face[2*g+1+side][m]*decay[m]*
                       (eig.face[2*target+2][m]-eig.face[2*target+1][m]);
                result[(2*g+side)*gaps+target]=v;
            }
    return result;
}

struct Axis {
    int lower;
    double fraction;
};

Axis locate(double coord,int count) {
    const int lower=std::min(int(coord),count-2);
    return {lower,coord-lower};
}

double interpolate(double a,double b,double x) {
    return a+x*(b-a);
}

double taper(double x) {
    if (x<.72) return 1.;
    const double t=(1.-x)/.28;
    return t*t*t*(10.+t*(-15.+6.*t));
}

struct Sample {
    double k;
    std::array<double,radial> bessel;
    std::array<Channels,ages> transfer;
};

struct Kernel {
    double lx,lz,radius,radial_scale;
    const double width_scale=(widths-1)/std::log(max_sigma/min_sigma);
    const double time_scale=(ages-1)/std::log1p(age_max/age_scale);
    std::vector<Channels> table;
    std::array<std::array<double,2*gaps>,gaps> dc{};

    Kernel(double x,double z,double rho,double cutoff,unsigned threads):
        lx(x),lz(z),radius(cutoff),radial_scale((radial-1)/radius),
        table(ages*widths*radial) {
        std::vector<Sample> quadrature;
        quadrature.reserve(bands*gauss_x.size());
        const double dk=k_upper/bands;
        for (int i=0;i<bands;++i) for (std::size_t j=0;j<gauss_x.size();++j) {
            quadrature.emplace_back();
            auto& s=quadrature.back();
            s.k=(i+.5+.5*gauss_x[j])*dk;
            const auto eig=spectrum(s.k,rho);
            const double prefactor=s.k*gauss_w[j]*dk/(4.*pi);
            for (int r=0;r<radial;++r)
                s.bessel[r]=prefactor*std::cyl_bessel_j(0.,s.k*r/radial_scale);
            for (int it=0;it<ages;++it)
                s.transfer[it]=impulse(eig,age_scale*std::expm1(it/time_scale));
        }

        std::array<double,radial> window{}, moment{};
        const double dr=1./radial_scale;
        for (int r=0;r<radial;++r) window[r]=taper(double(r)/(radial-1));
        // Integrate r times the actual piecewise-linear radial interpolant.
        // Neumann reflection partitions the infinite plane into rectangle
        // copies. Its rectangle mass is this moment times 2*pi, even at walls.
        for (int r=0;r+1<radial;++r) {
            moment[r]+=dr*dr*(r*.5+1./6.);
            moment[r+1]+=dr*dr*(r*.5+1./3.);
        }
        double window_mass=0.;
        for (int r=0;r<radial;++r) window_mass+=window[r]*moment[r];

        std::array<Channels,ages*widths> mass{};

        // Each plane has an exclusive owner. Its quadrature summation order
        // is fixed for every OpenMP team size.
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(threads) if(threads > 1)
#endif
        for (int plane=0;plane<ages*widths;++plane) {
            const int age=plane/widths;
            const double sigma=min_sigma*std::exp((plane%widths)/width_scale);
            auto* grid=&table[std::size_t(plane)*radial];
            for (const auto& sample:quadrature) {
                const double u=sample.k*sigma;
                // exp(-.5*9.6^2)<1e-20 at minimum width and spectral limit.
                if (u>9.6) break;
                const double attenuation=std::exp(-.5*u*u);
                Channels transfer{};
                for (std::size_t i=0;i<transfer.size();++i)
                    transfer[i]=attenuation*sample.transfer[age][i];
                for (int r=0;r+1<radial;++r) {
                    const double f=sample.bessel[r];
                    for (std::size_t i=0;i<transfer.size();++i) grid[r][i]+=f*transfer[i];
                }
            }
            auto& integrated=mass[plane];
            for (int r=0;r<radial;++r)
                for (std::size_t i=0;i<integrated.size();++i) {
                    grid[r][i]*=window[r];
                    integrated[i]+=grid[r][i]*moment[r];
                }
        }

        // Use a common moment so the entire rectangle can be corrected from
        // the already-available 14-face epoch ledger at constant query cost.
        // The smooth local adjustment removes only the difference between
        // the raw age/width-dependent moment and this reference.
        constexpr double reference_sigma=.1e-3;
        const double reference_age=std::min(1e-6,.25*7.6*8.8541878128e-12*rho);
        const auto w=locate(width_scale*std::log(reference_sigma/min_sigma),widths);
        const auto t=locate(time_scale*std::log1p(reference_age/age_scale),ages);
        Channels common{};
        for (std::size_t i=0;i<common.size();++i) {
            const auto low=interpolate(mass[t.lower*widths+w.lower][i],
                                       mass[t.lower*widths+w.lower+1][i],w.fraction);
            const auto high=interpolate(mass[(t.lower+1)*widths+w.lower][i],
                                        mass[(t.lower+1)*widths+w.lower+1][i],w.fraction);
            common[i]=interpolate(low,high,t.fraction);
        }
        const double area_scale=2.*pi/(lx*lz);
        for (int target=0;target<gaps;++target)
            for (int g=0;g<gaps;++g) {
                const bool mirror=g>=representative_gaps;
                const int source=mirror?gaps-1-g:g;
                const int probe=mirror?gaps-1-target:target;
                for(int side=0;side<2;++side) {
                    const int face=mirror?1-side:side;
                    dc[target][2*g+side]=(mirror?-area_scale:area_scale)*
                                         common[(2*source+face)*gaps+probe];
                }
            }
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(threads) if(threads > 1)
#endif
        for (int plane=0;plane<ages*widths;++plane) {
            auto* grid=&table[std::size_t(plane)*radial];
            for (std::size_t i=0;i<common.size();++i) {
                const double correction=(mass[plane][i]-common[i])/window_mass;
                for (int r=0;r<radial;++r) grid[r][i]-=correction*window[r];
            }
        }
    }

    void accumulate(double sx,double sz,double x,double z,unsigned gap,double width,
                    double elapsed,double ql,double qh,double* output) const {
        if (ql==0.&&qh==0.) return;
        const auto w=locate(std::min(double(widths-1),width_scale*std::log(width/min_sigma)),widths);
        const auto t=locate(std::min(double(ages-1),time_scale*std::log1p(elapsed/age_scale)),ages);
        const bool mirror=gap>=representative_gaps;
        const unsigned channel=2*gaps*(mirror?gaps-1-gap:gap);
        if (mirror) std::swap(ql,qh);
        const auto* row00=&table[(t.lower*widths+w.lower)*radial];
        const auto* row01=row00+radial;
        const auto* row10=row00+widths*radial;
        const auto* row11=row10+radial;
        const double limit=radius*radius;
        for (double dx:{x-sx,x+sx,x+sx-2*lx}) {
            const double dx2=dx*dx;
            if (dx2>=limit) continue;
            for (double dz:{z-sz,z+sz,z+sz-2*lz}) {
                const double r2=dx2+dz*dz;
                if (r2>=limit) continue;
                const auto r=locate(std::min(double(radial-1),std::sqrt(r2)*radial_scale),radial);
                for (int g=0;g<gaps;++g) {
                    const unsigned c=channel+(mirror?gaps-1-g:g);
                    const auto mix=[&](const Channels* row) {
                        const double lo=interpolate(row[r.lower][c],row[r.lower+1][c],r.fraction);
                        const double hi=interpolate(row[r.lower][c+gaps],row[r.lower+1][c+gaps],r.fraction);
                        return ql*lo+qh*hi;
                    };
                    const double at0=interpolate(mix(row00),mix(row01),w.fraction);
                    const double at1=interpolate(mix(row10),mix(row11),w.fraction);
                    const double delta=interpolate(at0,at1,t.fraction);
                    output[g]+=mirror?-delta:delta;
                }
            }
        }
    }
};

bool coordinate(double v,double extent) {
    return v>=0.&&v<=extent;
}
}

void* p2c_epoch_pending_create(double lx,double lz,double rho,double radius,unsigned threads) {
    try {
        need(std::isfinite(lx)&&std::isfinite(lz)&&radius>=.001&&radius<=.004&&
             lx>=radius&&lz>=radius&&std::isfinite(rho)&&rho>=1e5&&rho<=1e10&&
             threads>=1&&threads<=256,
             "pending kernel geometry, radius, or resistivity");
        return new Kernel(lx,lz,rho,radius,threads);
    } catch (const std::exception& e) {
        last_error=e.what();
        return nullptr;
    }
}

void p2c_epoch_pending_destroy(void* kernel) {
    delete static_cast<Kernel*>(kernel);
}

const char* p2c_epoch_pending_error(void) {
    return last_error.c_str();
}

int p2c_epoch_pending_add(const void* handle,double sx,double sz,double x,double z,
                          unsigned gap,double sigma_eff,double age,double q_lo,
                          double q_hi,double* six) {
    try {
        need(handle&&six&&gap<gaps&&sigma_eff>=min_sigma&&sigma_eff<=max_sigma&&
             age>=0.&&age<=age_max&&std::isfinite(q_lo)&&std::isfinite(q_hi),
             "pending query domain (width, age, gap, or charge)");
        const auto& k=*static_cast<const Kernel*>(handle);
        need(coordinate(sx,k.lx)&&coordinate(x,k.lx)&&coordinate(sz,k.lz)&&coordinate(z,k.lz),
             "pending query outside board");
        k.accumulate(sx,sz,x,z,gap,sigma_eff,age,q_lo,q_hi,six);
        return 0;
    } catch (const std::exception& e) {
        last_error=e.what();
        return -1;
    }
}

int p2c_epoch_pending_remove_dc(const void *handle,const double *face_charge,double *six) {
    if(!handle||!face_charge||!six) return -1;
    const auto& k=*static_cast<const Kernel*>(handle);
    for(int g=0;g<gaps;++g) {
        double mean=0.;
        for(int f=0;f<2*gaps;++f) mean+=k.dc[g][f]*face_charge[f+1];
        six[g]-=mean;
    }
    return 0;
}
