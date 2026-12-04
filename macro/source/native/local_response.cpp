#include "local_response.h"
#include "layered_solver.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <deque>
#include <limits>
#include <immintrin.h>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
constexpr double pi=3.141592653589793238462643383279502884, eps0=8.8541878128e-12;
constexpr double dx=31.25e-6, dr=dx*.25, radius=.002, soft_from=.00130, soft_to=.00160;
// The tabulated taper is exactly zero from its next radial knot onward.
constexpr int stamp_radial=206;
constexpr double support=(stamp_radial-1)*dr;
constexpr double min_sigma=.04e-3, ds=.01e-3, max_sigma=.24e-3;
constexpr int radial=257, widths=21, gaps=6, channels=12, panel=40, order=5, low_n=25;
// Version 2 stores panel samples as binary32. The moment and pulse wire
// types stay binary64, and an older reader cannot silently reinterpret it.
constexpr uint64_t magic=0x32524e4c433250ULL;
using Field=std::array<double,channels>;
using PanelPixel=std::array<float,channels>;
constexpr int stamp_pitch=(stamp_radial+15)/16*16;
constexpr float inv_dr=1.f/static_cast<float>(dr);
// Keep the packed width table immutable. Each reflected panel access only
// blends the radial knots its supported pixels can address.
struct StampRow {
    alignas(64) float value[channels][stamp_pitch];
};
// A stamp is radial-major after mixing so a scalar cell index supplies
// all channels via contiguous loads. Panel state remains channel-major.
struct StampProfile {
    alignas(64) float value[stamp_pitch][channels];
    alignas(64) float slope[stamp_pitch][channels];
};

__m128 lerp4(__m128 a,__m128 d,__m128 f) {
#if defined(__FMA__)
    return _mm_fmadd_ps(f,d,a);
#else
    return _mm_add_ps(a,_mm_mul_ps(f,d));
#endif
}

int lookup_index(float x2,float z2) {
    return std::min(int(std::sqrt(x2+z2)*inv_dr),stamp_radial-2);
}
using Low=std::array<Field,low_n>;
using Clock=std::chrono::steady_clock;
thread_local std::string error;

void require(bool p,const char* msg) { if(!p) throw std::runtime_error(msg); }
double secs(Clock::time_point a,Clock::time_point b) {return std::chrono::duration<double>(b-a).count();}
double norm(unsigned n){return n?2.:1.;}

double smooth(double x) {
    if(x<=0.) return 1.;
    if(x>=1.) return 0.;
    const double v=std::min(x,1.-x), v2=v*v;
    const double w=v2*v2*(35.+v*(-84.+v*(70.-20.*v)));
    return x<=.5 ? 1.-w : w;
}
double low_weight(double k,double a,double b) {
    require(k>=0. && std::isfinite(k) && a>=0. && b>a && std::isfinite(b),"invalid near spectral transition");
    return smooth((k-a)/(b-a));
}
double bessel(double a) { return std::cyl_bessel_j(0.,std::abs(a)); }

/* Dense eigenvectors only during preparation of a one-dimensional, small
 * immutable kernel. No matrix per spatial mode is retained. */
using Mat=std::array<std::array<double,14>,14>;
std::array<Field,6> transfer(double k,double rho,double tau) {
    double cd[14],co[13],gd[14],go[13];
    require(p2c_layers(k,rho,cd,co,gd,go)==0,"near layered admittance");
    Mat l={}, linv={}, d={}, a={}, v={};
    for(int i=0;i<14;++i) {
        if(i) l[i][i-1]=co[i-1]/l[i-1][i-1];
        l[i][i]=std::sqrt(cd[i]-(i?l[i][i-1]*l[i][i-1]:0.));
        require(l[i][i]>0.,"near capacitance not positive");
        for(int j=0;j<=i;++j)
            linv[i][j]=((i==j?1.:0.)-(i?l[i][i-1]*linv[i-1][j]:0.))/l[i][i];
        v[i][i]=1.;
    }
    for(int i=0;i<14;++i) for(int j=0;j<14;++j)
        d[i][j]=linv[i][j]*gd[j]+(j?linv[i][j-1]*go[j-1]:0.)+(j<13?linv[i][j+1]*go[j]:0.);
    for(int i=0;i<14;++i) for(int j=0;j<=i;++j) {
        double s=0.;
        for(int m=0;m<14;++m) s+=d[i][m]*linv[j][m];
        a[i][j]=a[j][i]=s;
    }
    for(int sweep=0;sweep<32;++sweep) {
        bool again=false;
        for(int p=0;p<13;++p) for(int q=p+1;q<14;++q) {
            const double x=a[p][q], y=a[p][p], z=a[q][q];
            if(std::abs(x)<=2e-15*std::sqrt(std::abs(y))*std::sqrt(std::abs(z))) continue;
            const double u=(z-y)*.5;
            const double w=x/(u+std::copysign(std::hypot(u,x),u));
            const double c=1./std::sqrt(1.+w*w), s=w*c;
            a[p][p]=y-w*x;a[q][q]=z+w*x;a[p][q]=a[q][p]=0.;
            for(int h=0;h<14;++h) {
                const double b=v[h][p],e=v[h][q];
                v[h][p]=c*b-s*e;v[h][q]=s*b+c*e;
                if(h==p||h==q) continue;
                const double j=a[h][p],m=a[h][q];
                a[h][p]=a[p][h]=c*j-s*m;a[h][q]=a[q][h]=s*j+c*m;
            }
            again=true;
        }
        if(!again) break;
        require(sweep!=31,"near generalized eigensolver did not converge");
    }
    std::array<std::array<double,14>,6> u;
    std::array<double,14> damping;
    for(int m=0;m<14;++m) {
        require(a[m][m]>=0. && std::isfinite(a[m][m]),"negative near modal rate");
        damping[m]=std::exp(-.8*tau*a[m][m]);
        for(int g=0;g<6;++g) {
            double s=0.;
            for(int j=0;j<14;++j) s+=(linv[j][2*g+2]-linv[j][2*g+1])*v[j][m];
            u[g][m]=s;
        }
    }
    std::array<Field,6> result;
    const double e0=std::exp(-.8*.67),e1=std::exp(-.8*.85);
    for(int g=0;g<6;++g) for(int dst=0;dst<6;++dst) {
        double h0=0.,h1=0.;
        for(int m=0;m<14;++m) {
            const double f=-u[g][m]*u[dst][m];
            h0+=f;h1+=f*damping[m];
        }
        result[g][dst]=(h1-e1*h0)/(e0-e1);
        result[g][6+dst]=h0-result[g][dst];
    }
    return result;
}

struct Weight {
    int index;
    double fraction;
};
Weight axis_weight(double y,double step,int size) {
    const double coord=y/step;
    const int i=std::min(int(coord),size-2);
    return {i,coord-i};
}
double blend(double a,double b,double u){return a+u*(b-a);}

struct Kernel {
    std::vector<Field> rows;
    std::vector<StampRow> stamp_rows;
    std::vector<Low> projection;
    double lx,lz;
    std::array<double,2> lambda;
    Kernel(double x,double z,double rho,double a,double b):
       rows(widths*gaps*radial),stamp_rows(widths*gaps),projection(widths*gaps),lx(x),lz(z) {
        const double tau=eps0*5.5*rho;
        lambda={{.67/tau,.85/tau}};
        // Composite Gauss on the radial Hankel transform. The omitted
        // Gaussian factor beyond 240,000 m^-1 is < 1e-19 for the min width.
        constexpr double abscissa[]={-.7745966692414834,0.,.7745966692414834};
        constexpr double weight[]={5./9.,8./9.,5./9.};
        constexpr int bands=640;
        constexpr double end=240000., dk=end/bands;
        std::array<double,stamp_radial> j;
        for(int segment=0;segment<bands;++segment) for(int n=0;n<3;++n) {
            const double k=(segment+.5+.5*abscissa[n])*dk;
            const double h=1.-low_weight(k,a,b);
            if(h==0.) continue;
            const auto value=transfer(k,rho,tau);
            for(int r=0;r<int(j.size());++r) j[r]=bessel(k*dr*r);
            for(int s=0;s<widths;++s) {
                const double q=k*(min_sigma+ds*s);
                const double scale=k*(.5*dk*weight[n])/(2.*pi)*h*std::exp(-.5*q*q);
                for(int g=0;g<gaps;++g) for(int r=0;r<int(j.size());++r) {
                    auto& to=rows[(s*gaps+g)*radial+r];
                    const double f=scale*j[r];
                    for(int c=0;c<channels;++c) to[c]+=f*value[g][c];
                }
            }
        }
        for(int i=0;i<radial;++i) {
            const double window=smooth((i*dr-soft_from)/(soft_to-soft_from));
            for(int s=0;s<widths;++s) for(int g=0;g<gaps;++g)
                for(double& x:rows[(s*gaps+g)*radial+i]) x*=window;
        }
        for(int w=0;w<widths*gaps;++w)
            for(int c=0;c<channels;++c)
                for(int r=0;r<stamp_radial;++r)
                    stamp_rows[w].value[c][r]=static_cast<float>(rows[w*radial+r][c]);
        // Project the piecewise-linear radial interpolation after tapering.
        // DC is an analytic integral; higher smooth low moments use 3-point
        // Gauss per tiny radial interval. Reflection gives the even cosine
        // coefficients on the finite board, independent of source distance
        // from walls when the support is shorter than either board dimension.
        for(int i=0;i<order;++i) for(int q=0;q<order;++q) {
            const double k=pi*std::hypot(i/lx,q/lz);
            const double factor=norm(i)*norm(q)*(2.*pi/(lx*lz));
            for(int r=0;r+1<radial;++r) {
                double left=0.,right=0.;
                for(int n=0;n<3;++n) {
                    const double u=.5+.5*abscissa[n], x=(r+u)*dr;
                    const double v=factor*weight[n]*.5*dr*x*(k==0.?1.:bessel(k*x));
                    left+=(1.-u)*v;right+=u*v;
                }
                for(int s=0;s<widths*gaps;++s) for(int c=0;c<channels;++c)
                    projection[s][i*order+q][c]+=left*rows[s*radial+r][c]+right*rows[s*radial+r+1][c];
            }
        }
    }
    void add(unsigned gap,Weight width,double r,const std::array<double,2>& scale,Field& out) const {
        const auto h=axis_weight(r,dr,radial);
        const auto* l=&rows[(width.index*gaps+gap)*radial+h.index];
        const auto* u=l+gaps*radial;
        for(int c=0;c<channels;++c)
            out[c]+=scale[c/gaps]*blend(blend(l[0][c],l[1][c],h.fraction),
                                       blend(u[0][c],u[1][c],h.fraction),width.fraction);
    }
    // Both endpoints are interpolation cells, so the next knot is needed.
    void mix_stamp_range(unsigned gap,Weight w,const std::array<double,2>& scale,
                         int first,int last,StampProfile& table) const {
        const auto& l=stamp_rows[w.index*gaps+gap];
        const auto& u=stamp_rows[(w.index+1)*gaps+gap];
        const auto fraction=static_cast<float>(w.fraction);
        const auto f4=_mm_set1_ps(fraction);
        for(int k=0;k<channels;k+=4) {
            const auto amplitude=static_cast<float>(scale[k/gaps]);
            // The 4-channel block at k=4 straddles two pole amplitudes.
            const std::array<float,4> a={
                amplitude,static_cast<float>(scale[(k+1)/gaps]),
                static_cast<float>(scale[(k+2)/gaps]),static_cast<float>(scale[(k+3)/gaps])
            };
            const __m128 factors[4]={_mm_set1_ps(a[0]),_mm_set1_ps(a[1]),
                                     _mm_set1_ps(a[2]),_mm_set1_ps(a[3])};
            int i=first;
            for(;i+3<=last+1;i+=4) {
                __m128 values[4];
                for(int lane=0;lane<4;++lane) {
                    const auto lower=_mm_loadu_ps(l.value[k+lane]+i);
                    const auto upper=_mm_loadu_ps(u.value[k+lane]+i);
                    values[lane]=_mm_mul_ps(factors[lane],lerp4(lower,_mm_sub_ps(upper,lower),f4));
                }
                _MM_TRANSPOSE4_PS(values[0],values[1],values[2],values[3]);
                for(int lane=0;lane<4;++lane) _mm_store_ps(table.value[i+lane]+k,values[lane]);
            }
            for(;i<=last+1;++i)
                for(int lane=0;lane<4;++lane) {
                    const float lower=l.value[k+lane][i], upper=u.value[k+lane][i];
                    table.value[i][k+lane]=a[lane]*(lower+fraction*(upper-lower));
                }
        }
        for(int i=first;i<=last;++i)
            for(int k=0;k<channels;++k)
                table.slope[i][k]=table.value[i+1][k]-table.value[i][k];
    }
    std::array<double,2> decay(double time) const {
        if(time==0.) return {{1.,1.}};
        return {{std::exp(-time*lambda[0]),std::exp(-time*lambda[1])}};
    }
};

struct Pulse {double t,x,z,s,q; uint64_t source; unsigned gap;};
struct Stamp {Pulse pulse; std::array<double,2> amplitude;};
struct Panel {
    double time;
    alignas(64) float field[channels][panel*panel]{};
    Low projection{};
    explicit Panel(double t):time(t){}
};

std::array<double,6> spline(double t) {
    std::array<double,6> w{};
    for(int i=0;i<6;++i) {
        double v=1.;
        for(int j=0;j<6;++j)
            if(j!=i)v*=(t-(j-2))/double(i-j);
        w[i]=v;
    }
    return w;
}
double basis_average(double angle) {
    // Integrate the even cardinal shape used by the reflected six-point
    // interpolator. Eight-point Gauss with |angle| <= 4*pi*dx/L < .03.
    constexpr double x[]={.1834346424956498,.5255324099163290,.7966664774136267,.9602898564976261};
    constexpr double w[]={.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
    double sum=0.;
    for(int cell=0;cell<3;++cell) for(int i=0;i<4;++i) for(int sign:{-1,1}) {
        const double u=.5+.5*sign*x[i];
        sum+=w[i]*spline(u)[2-cell]*std::cos(angle*(cell+u));
    }
    return sum;
}
int refl(int i,int n) {return i<0?-i-1:(i>=n?2*n-i-1:i);}
int count(double l) {
    require(std::isfinite(l)&&l>=.008 && l<=.2+2e-16,"near board extent");
    const auto n=int(std::round(l/dx));
    require(std::abs(l-n*dx)<=5e-16,"near board requires whole owned cells");
    return n;
}
void age(Low& a,const std::array<double,2>& f) {
    for(auto& v:a) for(int k=0;k<channels;++k) v[k]*=f[k/gaps];
}

struct Near {
    double lx,lz,rho,merge,left,right;
    int nx,nz,tx,tz;
    bool high;
    // Zero retains the legacy path and the caller's OpenMP team setting.
    unsigned stamp_threads=0;
    Kernel kernel;
    double t=0., last_merge=0.;
    uint64_t window=0, first=0;
    std::array<uint64_t,5> stats{};
    std::array<double,3> timing{};
    std::deque<Pulse> pending;
    std::vector<std::deque<uint64_t>> spatial;
    std::vector<std::unique_ptr<Panel>> owns;
    struct Work {
        Low delta;
        double stamp_s,project_s;
    };
    std::vector<const Pulse*> keys;
    std::vector<Stamp> stamps;
    std::vector<std::vector<unsigned>> panel_visits;
    std::vector<int> touched_panels;
    std::vector<Work> work;
    Low recent{}, old{};
    std::vector<std::array<double,order>> px,pz;

    Near(double x,double z,double r,double m,double a,double b):lx(x),lz(z),rho(r),merge(m),left(a),right(b),
      nx(count(x)),nz(count(z)),tx((nx+panel-1)/panel),tz((nz+panel-1)/panel),
      high(r>=1e8),kernel(x,z,r,a,b),spatial(tx*tz),owns(tx*tz),
      panel_visits(tx*tz),px(nx),pz(nz) {
        require(std::isfinite(merge)&&merge>=1e-12,"invalid near merge cadence");
        require(std::isfinite(rho)&&rho>=1e5&&rho<=1e10,"invalid near rho");
        for(int n=0;n<order;++n) {
            const auto a=norm(n)*dx/lx*basis_average(pi*n*dx/lx);
            const auto b=norm(n)*dx/lz*basis_average(pi*n*dx/lz);
            for(int i=0;i<nx;++i) px[i][n]=a*std::cos(pi*n*dx*(i+.5)/lx);
            for(int i=0;i<nz;++i) pz[i][n]=b*std::cos(pi*n*dx*(i+.5)/lz);
        }
    }
    int owner(double x,double z) const {
        return std::min(tx-1,int(x/(panel*dx)))*tz+std::min(tz-1,int(z/(panel*dx)));
    }
    uint64_t epoch(double seconds) const {
        require(seconds/merge<1e17,"near window overflows");
        return uint64_t(seconds/merge);
    }
    Weight width(double s) const {return axis_weight(s-min_sigma,ds,widths);}
    void add_moment(const Pulse& p,double q) {
        std::array<double,order> a,b;
        for(int n=0;n<order;++n){a[n]=std::cos(pi*n*p.x/lx);b[n]=std::cos(pi*n*p.z/lz);}
        const Weight w=width(p.s);
        const Low& v=kernel.projection[w.index*gaps+p.gap];
        const Low& u=kernel.projection[(w.index+1)*gaps+p.gap];
        const auto f=kernel.decay(t-p.t);
        for(int i=0;i<order;++i) for(int j=0;j<order;++j) {
            const auto n=i*order+j;
            const double s=q*a[i]*b[j];
            for(int k=0;k<channels;++k) recent[n][k]+=s*f[k/gaps]*blend(v[n][k],u[n][k],w.fraction);
        }
    }
    void tick(double s) {
        age(recent,kernel.decay(s-t));
        t=s;
    }
    template<class F> void images(double x,double z,F f) const {
        const double xx[]={x,-x,2*lx-x};
        const double zz[]={z,-z,2*lz-z};
        for(auto a:xx) for(auto b:zz)
            if(a>=-support&&a<=lx+support&&b>=-support&&b<=lz+support) f(a,b);
    }
    // The support and geometry are decided in FP64. Only the supported
    // pixels enter this binary32 radial lookup.
    static void radial_weights(const float* z2,float x2,int begin,int end,
                               int* indices,float* fractions) {
        float coord[panel];
        int j=begin;
#if defined(__AVX2__)
        const auto xx256=_mm256_set1_ps(x2), scale256=_mm256_set1_ps(inv_dr);
        for(;j+8<=end;j+=8) {
            const auto rs=_mm256_add_ps(xx256,_mm256_loadu_ps(z2+j));
            _mm256_storeu_ps(coord+j,_mm256_mul_ps(_mm256_sqrt_ps(rs),scale256));
        }
#endif
        const auto xx128=_mm_set1_ps(x2), scale128=_mm_set1_ps(inv_dr);
        for(;j+4<=end;j+=4) {
            const auto rs=_mm_add_ps(xx128,_mm_loadu_ps(z2+j));
            _mm_storeu_ps(coord+j,_mm_mul_ps(_mm_sqrt_ps(rs),scale128));
        }
        for(;j<end;++j) coord[j]=std::sqrt(x2+z2[j])*inv_dr;
        for(j=begin;j<end;++j) {
            const int i=std::min(int(coord[j]),stamp_radial-2);
            indices[j]=i;
            fractions[j]=coord[j]-i;
        }
    }
    void add_stamp(Panel& tile,int p,const Stamp& e) {
        const auto w=width(e.pulse.s);
        StampProfile table;
        const int x0=p/tz*panel,z0=p%tz*panel;
        const int x1=std::min(nx,x0+panel),z1=std::min(nz,z0+panel);
        images(e.pulse.x,e.pulse.z,[&](double x,double z){
            const int a=std::max(x0,int(std::ceil((x-support)/dx-.5)));
            const int b=std::min(x1-1,int(std::floor((x+support)/dx-.5)));
            const int first=std::max(z0,int(std::ceil((z-support)/dx-.5)))-z0;
            const int last=std::min(z1-1,int(std::floor((z+support)/dx-.5)))-z0;
            if(first>last || a>b) return;
            double z2[panel];
            float z_lookup[panel];
            for(int j=first;j<=last;++j) {
                const double q=(j+z0+.5)*dx-z;
                z2[j]=q*q;
                z_lookup[j]=static_cast<float>(z2[j]);
            }
            const auto square_x=[&](int i) {
                const double h=(i+.5)*dx-x;
                return h*h;
            };
            // Extrema on the owned discrete lattice occur at its closest
            // cell centre and farthest corner. Use the same binary32 lookup
            // for the bounds and all interior pixels, including knot ties.
            const int ix=std::max(a,std::min(b,int(std::round(x/dx-.5))));
            const int iz=std::max(first,std::min(last,int(std::round(z/dx-.5))-z0));
            const double xmin2=square_x(ix), zmin2=z2[iz];
            if(xmin2+zmin2>=support*support) return;
            if(stamp_threads) {
                const double xmax2=std::max(square_x(a),square_x(b));
                const double zmax2=std::max(z2[first],z2[last]);
                const int radial_first=lookup_index(static_cast<float>(xmin2),z_lookup[iz]);
                const int radial_last=lookup_index(static_cast<float>(xmax2),static_cast<float>(zmax2));
                kernel.mix_stamp_range(e.pulse.gap,w,e.amplitude,radial_first,radial_last,table);
            }
            for(int i=a;i<=b;++i) {
                const double h=(i+.5)*dx-x, x2=h*h;
                int begin=first,end=last+1;
                while(begin<end && x2+z2[begin]>=support*support) ++begin;
                while(end>begin && x2+z2[end-1]>=support*support) --end;
                if(begin==end) continue;
                const int row=(i-x0)*panel;
                if(!stamp_threads) {
                    for(int j=begin;j<end;++j) {
                        Field value;
                        for(int k=0;k<channels;++k) value[k]=tile.field[k][row+j];
                        kernel.add(e.pulse.gap,w,std::sqrt(x2+z2[j]),e.amplitude,value);
                        for(int k=0;k<channels;++k)
                            tile.field[k][row+j]=static_cast<float>(value[k]);
                    }
                    continue;
                }
                int indices[panel];
                float fractions[panel];
                radial_weights(z_lookup,static_cast<float>(x2),begin,end,indices,fractions);
                int j=begin;
                for(;j+4<=end;j+=4) {
                    const __m128 f[4]={_mm_set1_ps(fractions[j]),_mm_set1_ps(fractions[j+1]),
                                       _mm_set1_ps(fractions[j+2]),_mm_set1_ps(fractions[j+3])};
                    for(int k=0;k<channels;k+=4) {
                        __m128 values[4];
                        for(int lane=0;lane<4;++lane) {
                            const int m=indices[j+lane];
                            const auto a=_mm_load_ps(table.value[m]+k);
                            const auto delta=_mm_load_ps(table.slope[m]+k);
                            values[lane]=lerp4(a,delta,f[lane]);
                        }
                        _MM_TRANSPOSE4_PS(values[0],values[1],values[2],values[3]);
                        for(int lane=0;lane<4;++lane) {
                            auto* to=tile.field[k+lane]+row+j;
                            _mm_storeu_ps(to,_mm_add_ps(_mm_loadu_ps(to),values[lane]));
                        }
                    }
                }
                for(;j<end;++j) {
                    const int m=indices[j];
                    for(int k=0;k<channels;++k) {
                        const float v=table.value[m][k];
                        const float delta=table.slope[m][k];
                        tile.field[k][row+j]+=v+fractions[j]*delta;
                    }
                }
            }
        });
    }
    Low project(int p,const Panel& tile) const {
        Low result{};
        const int x0=p/tz*panel,z0=p%tz*panel;
        for(int i=x0;i<std::min(nx,x0+panel);++i) {
            double row[channels][order]{};
            const int offset=(i-x0)*panel;
            for(int c=0;c<channels;++c) {
                const auto* values=tile.field[c]+offset;
                for(int j=z0;j<std::min(nz,z0+panel);++j)
                    for(int m=0;m<order;++m) row[c][m]+=pz[j][m]*double(values[j-z0]);
            }
            for(int n=0;n<order;++n) for(int m=0;m<order;++m) for(int c=0;c<channels;++c)
                result[n*order+m][c]+=px[i][n]*row[c][m];
        }
        return result;
    }
    void commit(double when) {
        if(pending.empty()) return;
        tick(when);
        const auto start=Clock::now();
        keys.clear();
        for(const auto& e:pending) keys.push_back(&e);
        // Stable source order retains the original chronological segment
        // summation for a given trajectory.
        std::stable_sort(keys.begin(),keys.end(),[](const Pulse* a,const Pulse* b){
            return std::tie(a->source,a->gap,a->x,a->z,a->s)<std::tie(b->source,b->gap,b->x,b->z,b->s);
        });
        stamps.clear();
        for(const auto* p:keys) {
            if(stamps.empty()||std::tie(p->source,p->gap,p->x,p->z,p->s)!=
                std::tie(stamps.back().pulse.source,stamps.back().pulse.gap,stamps.back().pulse.x,
                         stamps.back().pulse.z,stamps.back().pulse.s)) stamps.push_back({*p,{}});
            const auto f=kernel.decay(when-p->t);
            for(int j=0;j<2;++j) stamps.back().amplitude[j]+=p->q*f[j];
        }
        for(int id:touched_panels) panel_visits[id].clear();
        touched_panels.clear();
        for(unsigned n=0;n<stamps.size();++n) {
            const auto& e=stamps[n].pulse;
            const int xa=std::max(0,int((e.x-support)/(panel*dx))), xb=std::min(tx-1,int((e.x+support)/(panel*dx)));
            const int za=std::max(0,int((e.z-support)/(panel*dx))), zb=std::min(tz-1,int((e.z+support)/(panel*dx)));
            for(int i=xa;i<=xb;++i) for(int j=za;j<=zb;++j) {
                const int id=i*tz+j;
                auto& visits=panel_visits[id];
                if(visits.empty()) touched_panels.push_back(id);
                visits.push_back(n);
            }
        }
        std::sort(touched_panels.begin(),touched_panels.end());
        work.resize(touched_panels.size());
        for(int id:touched_panels) {
            if(!owns[id]) owns[id]=std::make_unique<Panel>(when);
            stats[4]+=panel_visits[id].size();
        }
        const auto ready=Clock::now();
#ifdef _OPENMP
        const int team=stamp_threads?int(stamp_threads):omp_get_max_threads();
#endif
        // Every panel has one writer and receives the same source sequence
        // on 1/2/4/8/16 threads. Global moments fold in fixed owner order.
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 4) if(work.size()>=32) num_threads(team)
#endif
        for(std::ptrdiff_t i=0;i<static_cast<std::ptrdiff_t>(work.size());++i) {
            auto& w=work[i];
            const int id=touched_panels[i];
            auto& tile=*owns[id];
            const auto begin=Clock::now();
            const auto f=kernel.decay(when-tile.time);
            w.delta=tile.projection;
            age(w.delta,f);
            for(int k=0;k<channels;++k) for(float& v:tile.field[k])
                v=static_cast<float>(double(v)*f[k/gaps]);
            for(unsigned n:panel_visits[id]) add_stamp(tile,id,stamps[n]);
            tile.time=when;
            const auto stamped=Clock::now();
            tile.projection=project(id,tile);
            for(int n=0;n<low_n;++n) for(int k=0;k<channels;++k)
                w.delta[n][k]=tile.projection[n][k]-w.delta[n][k];
            w.stamp_s=secs(begin,stamped);
            w.project_s=secs(stamped,Clock::now());
        }
        const auto projected=Clock::now();
        age(old,kernel.decay(when-last_merge));
        double stamp_total=0.,project_total=0.;
        for(const auto& w:work) {
            for(int n=0;n<low_n;++n) for(int k=0;k<channels;++k) old[n][k]+=w.delta[n][k];
            stamp_total+=w.stamp_s;
            project_total+=w.project_s;
        }
        last_merge=when;
        // Allocate the fused parallel wall in proportion to panel workloads.
        // Their work times overlap across threads, so do not report their sum.
        const double region=secs(ready,projected);
        const double sampled=stamp_total+project_total;
        const double stamp=sampled>0.?region*(stamp_total/sampled):0.;
        timing[0]+=secs(start,ready);
        timing[1]+=stamp;
        timing[2]+=region-stamp+secs(projected,Clock::now());
        ++stats[2];stats[3]+=stamps.size();
        for(const auto& p:pending) {
            auto& row=spatial[owner(p.x,p.z)];
            require(!row.empty()&&row.front()==first,"pending spatial order");
            row.pop_front();++first;
        }
        pending.clear();
        recent={};
    }
    void advance(double next) {
        require(std::isfinite(next)&&next>=t,"nonmonotonic near time");
        if(high) {
            const auto e=epoch(next);
            if(e>window) {
                if(!pending.empty()) commit(std::max(t,std::min(next,(window+1)*merge)));
                window=e;
            }
        }
        tick(next);
        if(!high) {
            const double horizon=36./kernel.lambda[0];
            while(!pending.empty()&&t-pending.front().t>horizon) {
                const auto& p=pending.front();
                add_moment(p,-p.q);
                auto& list=spatial[owner(p.x,p.z)];
                require(!list.empty()&&list.front()==first,"active spatial order");
                list.pop_front();++first;pending.pop_front();
            }
        }
    }
    void position(double x,double z) const {
        require(x>=0.&&x<=lx&&z>=0.&&z<=lz,"outside near board");
    }
    void deposit(Pulse p) {
        position(p.x,p.z);
        require(p.gap<gaps&&p.s>=min_sigma&&p.s<=max_sigma&&std::isfinite(p.q),"invalid near dipole");
        // Equal-time epoch deposits cannot advance the window. Repeated
        // unit decay would just traverse the 25x12 moment array again.
        if(!stamp_threads||p.t!=t) advance(p.t);
        if(p.q==0.) return;
        spatial[owner(p.x,p.z)].push_back(first+pending.size());
        pending.push_back(p);
        add_moment(p,p.q);
        ++stats[0];
    }
    void removed(double* out) const {
        require(out,"missing low output");
        const auto f=kernel.decay(t-last_merge);
        for(int n=0;n<low_n;++n) for(int k=0;k<gaps;++k)
            out[n*gaps+k]=recent[n][k]+recent[n][k+gaps]+f[0]*old[n][k]+f[1]*old[n][k+gaps];
    }
    void query(double time,double x,double z,double* out) {
        require(out,"missing near output");
        position(x,z);
        advance(time);
        Field v{};
        if(high) {
            const double xx=x/dx-.5,zz=z/dx-.5;
            const int ix=int(std::floor(xx)),iz=int(std::floor(zz));
            const auto u=spline(xx-ix), w=spline(zz-iz);
            struct Cached {int id;std::array<double,2> f;};
            std::array<Cached,4> tile_age;
            int cached=0;
            for(int i=0;i<6;++i) for(int j=0;j<6;++j) {
                const int a=refl(ix+i-2,nx),b=refl(iz+j-2,nz);
                const int p=(a/panel)*tz+b/panel;
                if(!owns[p]) continue;
                int old=0;
                for(;old<cached&&tile_age[old].id!=p;++old){}
                if(old==cached) tile_age[cached++]={p,kernel.decay(t-owns[p]->time)};
                const int cell=(a%panel)*panel+b%panel;
                const double weight=u[i]*w[j];
                for(int k=0;k<channels;++k)
                    v[k]+=weight*tile_age[old].f[k/gaps]*double(owns[p]->field[k][cell]);
            }
        }
        const int xa=std::max(0,int((x-support)/(panel*dx))),xb=std::min(tx-1,int((x+support)/(panel*dx)));
        const int za=std::max(0,int((z-support)/(panel*dx))),zb=std::min(tz-1,int((z+support)/(panel*dx)));
        for(int i=xa;i<=xb;++i) for(int j=za;j<=zb;++j) for(auto serial:spatial[i*tz+j]) {
            const auto& p=pending[serial-first];
            const double h=p.x-x,q=p.z-z;
            if(h*h+q*q>=support*support) continue;
            auto f=kernel.decay(t-p.t);
            for(double& a:f) a*=p.q;
            const auto w=width(p.s);
            images(p.x,p.z,[&](double a,double b) {
                const double s=a-x,r=b-z, r2=s*s+r*r;
                if(r2>=support*support) return;
                kernel.add(p.gap,w,std::sqrt(r2),f,v);
                ++stats[1];
            });
        }
        double low[low_n*gaps];
        removed(low);
        std::array<double,order> a,b;
        for(int n=0;n<order;++n){a[n]=std::cos(pi*n*x/lx);b[n]=std::cos(pi*n*z/lz);}
        for(int k=0;k<gaps;++k) out[k]=v[k]+v[k+gaps];
        for(int n=0;n<order;++n) for(int m=0;m<order;++m) {
            const double weight=a[n]*b[m];
            for(int k=0;k<gaps;++k) out[k]-=weight*low[(n*order+m)*gaps+k];
        }
    }
};

static_assert(sizeof(float)==4 && std::numeric_limits<float>::is_iec559 &&
              sizeof(double)==8 && std::numeric_limits<double>::is_iec559 &&
              sizeof(uint64_t)==8, "near mixed-precision wire ABI");
#if __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
#error Local wire requires explicit little endian platform
#endif

// Each read requests one complete typed wire frame. Pulse and panel sizes
// are fixed by the version, so the reader never consumes another object.
constexpr size_t header_bytes=4*sizeof(uint64_t)+8*sizeof(double)+
                              sizeof(decltype(Near::stats))+2*sizeof(Low);
constexpr size_t pulse_bytes=5*sizeof(double)+sizeof(uint64_t)+sizeof(uint32_t);
constexpr size_t panel_bytes=sizeof(uint32_t)+sizeof(double)+
                             panel*panel*sizeof(PanelPixel)+sizeof(Low);
constexpr size_t pulse_batch=(64*1024)/pulse_bytes;
static_assert(sizeof(decltype(Panel::field))==panel*panel*sizeof(PanelPixel) &&
              sizeof(Low)==low_n*sizeof(Field) && header_bytes<=panel_bytes &&
              pulse_batch*pulse_bytes<=panel_bytes, "local checkpoint frame");
static_assert(panel_bytes<4000000, "local checkpoint callback bound");

struct Stream {
    p2c_local_io fn;
    void* context;
    std::array<unsigned char,panel_bytes> buffer;
    size_t cursor=0;
    size_t available=0;
    Stream(p2c_local_io f,void* c):fn(f),context(c) {}
    void exchange(size_t n) {
        require(fn&&fn(context,buffer.data(),n)==0,"local checkpoint I/O");
    }
    void flush() {
        if(cursor) exchange(cursor);
        cursor=0;
    }
    void receive(size_t n) {
        require(cursor==available&&n<=buffer.size(),"invalid local checkpoint frame");
        exchange(n);
        cursor=0;
        available=n;
    }
    template<class T> void emit(const T& x) {
        static_assert(std::is_trivially_copyable<T>::value,"local wire value");
        require(sizeof(x)<=buffer.size()-cursor,"oversized local checkpoint frame");
        std::memcpy(buffer.data()+cursor,&x,sizeof(x));
        cursor+=sizeof(x);
    }
    template<class T> void operator()(T& x) {
        static_assert(std::is_trivially_copyable<T>::value,"local wire value");
        require(sizeof(x)<=available-cursor,"short local checkpoint frame");
        std::memcpy(&x,buffer.data()+cursor,sizeof(x));
        cursor+=sizeof(x);
    }
    template<class T> T pull() {T a;(*this)(a);return a;}
};

void write(const Near& near,Stream& wire) {
    wire.emit(magic);
    for(double s:{near.lx,near.lz,near.rho,near.merge,near.left,near.right,near.t,near.last_merge})
        wire.emit(s);
    wire.emit(near.window);
    wire.emit(near.first);
    for(uint64_t n:near.stats) wire.emit(n);
    wire.emit(near.recent);
    wire.emit(near.old);
    wire.emit(uint64_t(near.pending.size()));
    wire.flush();
    size_t count=0;
    for(const auto& p:near.pending) {
        for(double x:{p.t,p.x,p.z,p.s,p.q}) wire.emit(x);
        wire.emit(p.source);
        wire.emit(uint32_t(p.gap));
        if(++count==pulse_batch) {
            wire.flush();
            count=0;
        }
    }
    wire.flush();
    wire.emit(uint64_t(std::count_if(near.owns.begin(),near.owns.end(),[](const auto& p){return bool(p);})));
    wire.flush();
    for(size_t i=0;i<near.owns.size();++i) {
        if(!near.owns[i]) continue;
        wire.emit(uint32_t(i));
        const auto& p=*near.owns[i];
        wire.emit(p.time);
        // Cell-major binary32 samples; low moments retain their FP64 wire.
        for(int i=0;i<panel;++i) {
            std::array<PanelPixel,panel> row;
            for(int k=0;k<channels;++k) for(int j=0;j<panel;++j)
                row[j][k]=p.field[k][i*panel+j];
            wire.emit(row);
        }
        wire.emit(p.projection);
        wire.flush();
    }
}

template<class Block> void finite(const Block& values) {
    for(const auto& a:values) for(double x:a)
        require(std::isfinite(x),"nonfinite near checkpoint value");
}
void read(Near& near,Stream& wire) {
    require(near.t==0. && near.stats[0]==0 && near.pending.empty(),"near restore requires a fresh owner");
    wire.receive(header_bytes);
    require(wire.pull<uint64_t>()==magic,"near checkpoint format");
    for(double x:{near.lx,near.lz,near.rho,near.merge,near.left,near.right})
        require(wire.pull<double>()==x,"near checkpoint configuration changed");
    near.t=wire.pull<double>();
    near.last_merge=wire.pull<double>();
    require(std::isfinite(near.t)&&near.last_merge>=0. && near.last_merge<=near.t,"near checkpoint clocks");
    near.window=wire.pull<uint64_t>();
    require(near.window==(near.high?near.epoch(near.t):0),"near checkpoint window");
    near.first=wire.pull<uint64_t>();
    for(auto& n:near.stats) wire(n);
    wire(near.recent);
    wire(near.old);
    finite(near.recent);
    finite(near.old);
    const uint64_t count=wire.pull<uint64_t>();
    require(count<=near.stats[0]&&near.first==near.stats[0]-count&&count<=16000000,
            "invalid near checkpoint pulse count");
    double previous=0.;
    for(uint64_t i=0;i<count;++i) {
        if(i%pulse_batch==0) wire.receive(size_t(std::min<uint64_t>(count-i,pulse_batch))*pulse_bytes);
        const auto t=wire.pull<double>(),x=wire.pull<double>(),z=wire.pull<double>(),s=wire.pull<double>(),q=wire.pull<double>();
        const auto source=wire.pull<uint64_t>();
        const auto gap=wire.pull<uint32_t>();
        near.position(x,z);
        require(t>=previous&&t<=near.t&&s>=min_sigma&&s<=max_sigma&&gap<gaps&&q!=0.&&std::isfinite(q),
                "invalid near checkpoint pulse");
        if(near.high) require(near.epoch(t)==near.window,"invalid near checkpoint pulse window");
        near.pending.push_back({t,x,z,s,q,source,gap});
        near.spatial[near.owner(x,z)].push_back(near.first+i);
        previous=t;
    }
    wire.receive(sizeof(uint64_t));
    const uint64_t panels=wire.pull<uint64_t>();
    require(panels<=near.owns.size() && (near.high || panels==0),"invalid near checkpoint panel count");
    int prior=-1;
    for(uint64_t n=0;n<panels;++n) {
        wire.receive(panel_bytes);
        const auto id=wire.pull<uint32_t>();
        require(id<near.owns.size()&&int(id)>prior,"unordered near checkpoint panels");
        const auto t=wire.pull<double>();
        require(t>=0.&&t<=near.last_merge,"invalid owner timestamp");
        auto item=std::make_unique<Panel>(t);
        for(int i=0;i<panel;++i) {
            std::array<PanelPixel,panel> row;
            wire(row);
            for(int k=0;k<channels;++k) for(int j=0;j<panel;++j)
                item->field[k][i*panel+j]=row[j][k];
        }
        wire(item->projection);
        finite(item->field);
        finite(item->projection);
        near.owns[id]=std::move(item);
        prior=id;
    }
}
template<class F> int status(F f) {
    try {f();return 0;}
    catch(const std::exception& e){error=e.what();return 1;}
}
template<class T> T* check(T* p){require(p,"null near owner");return p;}
} // namespace

extern "C" {
double p2c_local_low_weight(double k,double a,double b) {
    double out=std::numeric_limits<double>::quiet_NaN();
    status([&]{out=low_weight(k,a,b);});
    return out;
}
void* p2c_local_create(double x,double z,double r,double m,double a,double b) {
    Near* p=nullptr;
    status([&]{p=new Near(x,z,r,m,a,b);});
    return p;
}
int p2c_local_set_threads(void* p,unsigned threads) {
    return status([&]{
        auto& n=*check(static_cast<Near*>(p));
        require(threads>=1&&threads<=16&&n.t==0.&&n.stats[0]==0&&n.pending.empty(),
                "epoch panel team must be configured on a fresh owner");
        n.stamp_threads=threads;
    });
}
void p2c_local_destroy(void* p){delete static_cast<Near*>(p);}
const char* p2c_local_error(){return error.c_str();}
int p2c_local_deposit(void* p,double t,double x,double z,unsigned g,uint64_t i,double s,double q) {
    return status([&]{check(static_cast<Near*>(p))->deposit({t,x,z,s,q,i,g});});
}
int p2c_local_query(void* p,double t,double x,double z,double* out) {
    return status([&]{check(static_cast<Near*>(p))->query(t,x,z,out);});
}
int p2c_local_finish(void* p,double t) {
    return status([&]{
        auto& near=*check(static_cast<Near*>(p));
        near.advance(t);
        if(near.high) near.commit(t);
    });
}
int p2c_local_counts(const void *p,uint64_t* a,double* s) {
    return status([&]{
        const auto& n=*check(static_cast<const Near*>(p));
        require(a,"missing near telemetry");
        std::copy(n.stats.begin(),n.stats.end(),a);
        a[5]=std::count_if(n.owns.begin(),n.owns.end(),[](const auto& x){return bool(x);});
        a[6]=n.pending.size();
        if(s) std::copy(n.timing.begin(),n.timing.end(),s);
    });
}
int p2c_local_removed(const void* p,double* out) {
    return status([&]{check(static_cast<const Near*>(p))->removed(out);});
}
int p2c_local_write(const void* p,p2c_local_io io,void* context) {
    return status([&]{Stream wire(io,context);write(*check(static_cast<const Near*>(p)),wire);});
}
int p2c_local_read(void* p,p2c_local_io io,void* context) {
    return status([&]{Stream wire(io,context);read(*check(static_cast<Near*>(p)),wire);});
}
}
