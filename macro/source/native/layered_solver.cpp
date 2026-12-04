#include "layered_solver.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr int faces=14;
constexpr double eps0=8.8541878128e-12;
constexpr double pi=3.141592653589793238462643383279502884;
constexpr double rs=1.0e6;
constexpr double width=0.001;
constexpr double sqrt2=1.414213562373095048801688724209698079;

// Boundary coordinates and permittivities of the SHA-pinned CONFIG17_DS.dat.
// Even-index layers are insulating, odd-index layers are glass.
constexpr std::array<double,16> y{{
    0,0.0011999999999999999,0.0017699999999999999,0.0019199999999999998,
    0.00249,0.00264,0.0032100000000000002,0.0033600000000000001,
    0.0039300000000000003,0.0040800000000000003,0.0046500000000000001,
    0.0048000000000000004,0.0053700000000000006,0.0055200000000000006,
    0.0060900000000000008,0.0072900000000000005
}};
using Vec=std::array<double,faces>;

struct Sum {
    double value=0., carry=0.;
    void add(double x) {
        const double a=x-carry;
        const double next=value+a;
        carry=(next-value)-a;
        value=next;
    }
};

void require(bool condition,const char* explanation) {
    if (!condition) throw std::runtime_error(explanation);
}

struct Bands {
    Vec d{}, low{};                        // low[i] is the edge i-1 -> i.
    double dot(const double* x,int i) const {
        double value=d[i]*x[i];
        if (i>0) value+=low[i]*x[i-1];
        if (i+1<faces) value+=low[i+1]*x[i+1];
        return value;
    }
};

struct Mode {
    Bands c,g;
    bool zero=false;
    double conductance(const double* x,int i) const {
        if (zero) return g.d[i]*(x[i]-x[i^1]);
        return g.dot(x,i);
    }
};

std::pair<double,double> layer_factors(double k,double d) {
    const double x=k*d;
    if (x<1.0e-4) {
        const double z=x*x;
        return {(1.+z*(1./3.+z*(-1./45.+z*(2./945.))))/d,
                (1.+z*(-1./6.+z*(7./360.-z*(31./15120.))))/d};
    }
    const double e=std::exp(-x);
    const double scale=k/(-std::expm1(-2.*x));
    return {scale*(1.+e*e),scale*(2.*e)};
}

Mode assemble(double k,double rho) {
    require(std::isfinite(k)&&k>=0.&&std::isfinite(rho)&&rho>0.,
            "invalid kappa or glass resistivity");
    Mode m;
    m.zero=k==0.;
    for (int j=0;j<15;++j) {
        const auto f=layer_factors(k,y[j+1]-y[j]);
        const double er=(j==0||j==14)?4.4000000000000004:(j%2?5.5:1.);
        const double glass=j%2?1./rho:0.;
        const double cap=eps0*er;
        if (j>0) {
            m.c.d[j-1]+=cap*f.first;
            m.g.d[j-1]+=glass*f.first;
        }
        if (j<faces) {
            m.c.d[j]+=cap*f.first;
            m.g.d[j]+=glass*f.first;
        }
        if (j>0&&j<faces) {
            m.c.low[j]=-cap*f.second;
            m.g.low[j]=-glass*f.second;
        }
    }
    const double graphite=(k/rs)*k;
    m.g.d.front()+=graphite;
    m.g.d.back()+=graphite;
    for (int i=0;i<faces;++i)
        require(std::isfinite(m.c.d[i])&&std::isfinite(m.c.low[i])&&
                std::isfinite(m.g.d[i])&&std::isfinite(m.g.low[i]),
                "nonfinite admittance");
    return m;
}

struct Factor {
    Vec diag{}, one{}, two{}, three{};
    bool zero;                             // k=0 uses mean/contrast basis.

    Factor(const Mode& m,double cs,double gs):zero(m.zero) {
        if (!zero) {
            for (int i=0;i<faces;++i) {
                const double a=cs*m.c.low[i]+gs*m.g.low[i];
                one[i]=i?a/diag[i-1]:0.;
                diag[i]=cs*m.c.d[i]+gs*m.g.d[i]-one[i]*a;
                require(diag[i]>0.&&std::isfinite(diag[i]),"nonpositive line pivot");
            }
            return;
        }

        // Rotate each insulated glass pair with [mean, contrast]. In this
        // basis G is exactly zero on seven coordinates; no large stiff
        // diagonal/off-diagonal subtraction is needed in the line factor.
        for (int i=0;i<faces;i+=2) {
            const double c=(m.c.d[i]+m.c.d[i+1])*.5;
            diag[i]=cs*(c+m.c.low[i+1]);
            diag[i+1]=cs*(c-m.c.low[i+1])+gs*(2.*m.g.d[i]);
            one[i+1]=cs*((m.c.d[i]-m.c.d[i+1])*.5);
            if (i) {
                const double a=cs*.5*m.c.low[i];
                one[i]=-a;                 // previous contrast, current mean
                two[i]=a;                  // previous mean, current mean
                two[i+1]=-a;               // previous contrast, current contrast
                three[i+1]=a;              // previous mean, current contrast
            }
        }
        for (int i=0;i<faces;++i) {
            for (int j=std::max(0,i-3);j<i;++j) {
                double a=band(i,j);
                for (int p=std::max(0,i-3);p<j;++p)
                    a-=band(i,p)*diag[p]*band(j,p);
                band(i,j)=a/diag[j];
            }
            for (int j=std::max(0,i-3);j<i;++j) diag[i]-=band(i,j)*diag[j]*band(i,j);
            require(diag[i]>0.&&std::isfinite(diag[i]),"nonpositive mean/contrast pivot");
        }
    }

    double& band(int i,int j) {
        if (i-j==1) return one[i];
        if (i-j==2) return two[i];
        return three[i];
    }
    double band(int i,int j) const {
        if (i-j==1) return one[i];
        if (i-j==2) return two[i];
        return three[i];
    }
    void solve(const double* rhs,double* out,bool rotated_rhs=false) const {
        if (!zero) {
            out[0]=rhs[0];
            for (int i=1;i<faces;++i) out[i]=rhs[i]-one[i]*out[i-1];
            for (int i=0;i<faces;++i) out[i]/=diag[i];
            for (int i=faces-2;i>=0;--i) out[i]-=one[i+1]*out[i+1];
            return;
        }
        constexpr double s=sqrt2*.5;
        if (rotated_rhs) {
            std::copy_n(rhs,faces,out);
        } else {
            for (int i=0;i<faces;i+=2) {
                const double a=rhs[i],b=rhs[i+1];
                out[i]=s*(a+b);
                out[i+1]=s*(a-b);
            }
        }
        for (int i=0;i<faces;++i)
            for (int j=std::max(0,i-3);j<i;++j) out[i]-=band(i,j)*out[j];
        for (int i=0;i<faces;++i) out[i]/=diag[i];
        for (int i=faces-2;i>=0;--i)
            for (int j=i+1;j<std::min(faces,i+4);++j) out[i]-=band(j,i)*out[j];
        for (int i=0;i<faces;i+=2) {
            const double a=out[i],b=out[i+1];
            out[i]=s*(a+b);
            out[i+1]=s*(a-b);
        }
    }
};

double cos_edge(int n,bool right) {
    return n==0?1.:(right&&(n%2)?-sqrt2:sqrt2);
}

double cos_average(int n,double lo,double hi,double length) {
    if (!n) return 1.;
    const double w=n*pi/length;
    const double x=w*(hi-lo)*.5;
    return sqrt2*std::cos(w*(lo+hi)*.5)*(x==0.?1.:std::sin(x)/x);
}

struct Row {
    int face;
    std::vector<double> weights;
};
struct Contact {
    std::vector<std::size_t> modes;
    std::vector<Row> rows;
};

struct Layered {
    std::vector<Mode> modes;
    std::vector<Contact> groups;
    double area;
    std::size_t rows=0;

    Layered(int nx,int nz,double lx,double lz,double rho,int kind):area(lx*lz) {
        require(nx>0&&nz>0&&nx<=4096&&nz<=4096&&std::size_t(nx)*nz<=1048576,
                "invalid modal dimensions");
        require(lx>0.&&lz>0.&&std::isfinite(area)&&area>0.,"invalid board dimensions");
        require(kind>=0&&kind<=3&&(kind!=2||nx>=2),"invalid contact kind or edge rank");
        modes.reserve(std::size_t(nx)*nz);
        for (int ix=0;ix<nx;++ix) for (int iz=0;iz<nz;++iz)
            modes.push_back(assemble(std::hypot(pi*ix/lx,pi*iz/lz),rho));

        if (kind==1||kind==2) {
            groups.resize(nz);
            const int edges=kind;
            for (int iz=0;iz<nz;++iz) {
                auto& group=groups[iz];
                for (int ix=0;ix<nx;++ix) group.modes.push_back(index(ix,iz,nz));
                for (int j=0;j<edges;++j) {
                    std::vector<double> weights(nx);
                    for (int ix=0;ix<nx;++ix) weights[ix]=cos_edge(ix,j!=0);
                    group.rows.push_back({0,weights});
                    group.rows.push_back({faces-1,std::move(weights)});
                }
                rows+=group.rows.size();
            }
        }
        if (kind==3) {
            require(lx>=width&&lz>=width,"finite 1 mm contact exceeds board");
            Contact group;
            group.modes.resize(modes.size());
            std::iota(group.modes.begin(),group.modes.end(),std::size_t(0));
            for (int face:{0,faces-1}) {
                const auto xr=intervals(nx,lx,face==0);
                const auto zr=intervals(nz,lz,face==0);
                const auto contact_rows=2*xr.size()*zr.size();
                require(contact_rows<=256&&contact_rows*modes.size()<=32*1024*1024,
                        "finite-patch dense Schur exceeds the Step 1 oracle budget");
                for (const auto& ax:xr) for (const auto& az:zr) {
                    std::vector<double> wx(nx),wz(nz);
                    for (int ix=0;ix<nx;++ix) wx[ix]=cos_average(ix,ax.first,ax.second,lx);
                    for (int iz=0;iz<nz;++iz) wz[iz]=cos_average(iz,az.first,az.second,lz);
                    Row row{face,std::vector<double>(modes.size())};
                    for (int ix=0;ix<nx;++ix) for (int iz=0;iz<nz;++iz)
                        row.weights[index(ix,iz,nz)]=wx[ix]*wz[iz];
                    group.rows.push_back(std::move(row));
                }
            }
            rows=group.rows.size();
            groups.push_back(std::move(group));
        }
    }

    static std::size_t index(int ix,int iz,int nz) { return std::size_t(ix)*nz+iz; }
    static std::vector<std::pair<double,double>> intervals(int n,double l,bool upper) {
        const double lo=upper?l-width:0.,hi=upper?l:width;
        std::vector<std::pair<double,double>> cells;
        for (int i=0;i<n;++i) {
            const double a=std::max(lo,l*i/n), b=std::min(hi,l*(i+1)/n);
            if (b-a>16.*l*2.2204460492503131e-16) cells.emplace_back(a,b);
        }
        return cells;
    }

    std::size_t dofs() const { return modes.size()*faces; }
    void apply(double cs,double gs,const double* x,double* result,std::size_t begin=0) const {
        require(std::isfinite(cs)&&std::isfinite(gs)&&x&&result,"invalid apply");
        for (std::size_t i=begin;i<modes.size();++i) {
            const auto& mode=modes[i];
            Vec work;
            const auto* in=x+i*faces;
            for (int j=0;j<faces;++j)
                work[j]=cs*mode.c.dot(in,j)+gs*mode.conductance(in,j);
            std::copy(work.begin(),work.end(),result+i*faces);
        }
    }
    void row(int r,double* out) const {
        require(out&&r>=0&&std::size_t(r)<rows,"invalid contact row");
        std::size_t ord=r;
        for (const auto& group:groups) {
            if (ord<group.rows.size()) {
                const auto& row=group.rows[ord];
                std::fill_n(out,dofs(),0.);
                for (std::size_t i=0;i<group.modes.size();++i)
                    out[group.modes[i]*faces+row.face]=row.weights[i];
                return;
            }
            ord-=group.rows.size();
        }
    }
};

struct Schur {
    std::vector<double> chol,scale;
    std::size_t n;
    template<class Factors>
    Schur(const Contact& group,const Factors& a):
        chol(group.rows.size()*group.rows.size()),scale(group.rows.size()),n(scale.size()) {
        std::vector<std::array<double,3>> boundary(group.modes.size());
        Vec e0{},e1{};
        e0.front()=e1.back()=1.;
        for (std::size_t j=0;j<group.modes.size();++j) {
            const auto& line=a[group.modes[j]];
            Vec x,z;
            line.solve(e0.data(),x.data());
            line.solve(e1.data(),z.data());
            boundary[j]={{x.front(),.5*(x.back()+z.front()),z.back()}};
        }
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<=i;++j) {
            const auto& x=group.rows[i];
            const auto& z=group.rows[j];
            const int band=(x.face!=0)+(z.face!=0);
            Sum v;
            for (std::size_t q=0;q<boundary.size();++q)
                v.add(x.weights[q]*z.weights[q]*boundary[q][band]);
            chol[i*n+j]=v.value;
        }
        for (std::size_t i=0;i<n;++i) {
            require(chol[i*n+i]>0.&&std::isfinite(chol[i*n+i]),"nonpositive contact norm");
            scale[i]=1./std::sqrt(chol[i*n+i]);
        }
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<=i;++j) {
            double a=scale[i]*chol[i*n+j]*scale[j];
            for (std::size_t k=0;k<j;++k) a-=chol[i*n+k]*chol[j*n+k];
            if (i==j) {
                require(a>0.&&std::isfinite(a),"dependent or indefinite contact moments");
                chol[i*n+i]=std::sqrt(a);
            } else {
                chol[i*n+j]=a/chol[j*n+j];
            }
        }
    }
    void solve(double* x) const {
        for (std::size_t i=0;i<n;++i) {
            x[i]*=scale[i];
            for (std::size_t j=0;j<i;++j) x[i]-=chol[i*n+j]*x[j];
            x[i]/=chol[i*n+i];
        }
        for (std::size_t i=n;i--;) {
            for (std::size_t j=i+1;j<n;++j) x[i]-=chol[j*n+i]*x[j];
            x[i]/=chol[i*n+i];
        }
        for (std::size_t i=0;i<n;++i) x[i]*=scale[i];
    }
};

struct System {
    const Layered& problem;
    std::vector<Factor> a;
    std::vector<Schur> contact;
    System(const Layered& m,double cs,double gs):problem(m) {
        require(std::isfinite(cs)&&cs>0.&&std::isfinite(gs)&&gs>=0.,
                "line solve requires positive C and nonnegative G factors");
        a.reserve(m.modes.size());
        for (const auto& mode:m.modes) a.emplace_back(mode,cs,gs);
        contact.reserve(m.groups.size());
        for (const auto& group:m.groups) contact.emplace_back(group,a);
    }
    void solve(const double* rhs,const double* g,double* out,double* lambda,
               bool rotated_first=false) const {
        require(rhs&&out,"missing KKT vectors");
        a[0].solve(rhs,out,rotated_first);
        for (std::size_t i=1;i<a.size();++i) a[i].solve(rhs+i*faces,out+i*faces);
        std::size_t cursor=0;
        for (std::size_t k=0;k<contact.size();++k) {
            const auto& group=problem.groups[k];
            std::vector<double> rhs(group.rows.size());
            for (std::size_t j=0;j<rhs.size();++j) {
                const auto& row=group.rows[j];
                Sum value;
                for (std::size_t q=0;q<group.modes.size();++q)
                    value.add(row.weights[q]*out[group.modes[q]*faces+row.face]);
                rhs[j]=value.value-(g?g[cursor+j]:0.);
            }
            contact[k].solve(rhs.data());
            if (lambda) std::copy(rhs.begin(),rhs.end(),lambda+cursor);
            for (std::size_t q=0;q<group.modes.size();++q) {
                Sum bottom,top;
                for (std::size_t j=0;j<rhs.size();++j) {
                    const auto& row=group.rows[j];
                    (row.face?top:bottom).add(rhs[j]*row.weights[q]);
                }
                Vec force{},delta;
                force.front()=bottom.value;
                force.back()=top.value;
                const auto i=group.modes[q];
                a[i].solve(force.data(),delta.data());
                for (int f=0;f<faces;++f) out[i*faces+f]-=delta[f];
            }
            cursor+=rhs.size();
        }
    }
};

const Layered& layer(const void* h) {
    require(h!=nullptr,"missing solver context");
    return *static_cast<const Layered*>(h);
}

double at(const double* x,std::size_t q) { return x?x[q]:0.; }

void trbdf2(const Layered& p,double dt,const double* u0,const double* b0,
            const double* bg,const double* b1,const double* f0,const double* fg,
            const double* f1,const double* vg,const double* v1,double* u1,double* charge) {
    require(std::isfinite(dt)&&dt>0.&&u0&&u1,"invalid step");
    constexpr double gamma=2.-sqrt2, alpha=gamma*.5, a=1./(gamma*(2.-gamma));
    const double h=alpha*dt;
    const std::size_t n=p.dofs();
    System solver(p,1.,h);
    std::vector<double> rhs(n), middle(n), lambda(p.rows);
    // At k=0 a stiff differential flux has no mean component: assemble
    // the inactive RHS before the flux is added to the contrast coordinate.
    // Forming the raw-face RHS and then summing can lose the floating charge.
    constexpr double s=sqrt2*.5;
    const auto& zero=p.modes.front();
    for (int i=0;i<faces;i+=2) {
        const double low=zero.c.dot(u0,i)+h*(at(f0,i)+at(fg,i))-(at(bg,i)-at(b0,i));
        const double high=zero.c.dot(u0,i+1)+h*(at(f0,i+1)+at(fg,i+1))-(at(bg,i+1)-at(b0,i+1));
        rhs[i]=s*(low+high);
        rhs[i+1]=s*((low-high)-(2.*h)*zero.conductance(u0,i));
    }
    p.apply(1.,-h,u0,rhs.data(),1);
    for (std::size_t i=faces;i<n;++i)
        rhs[i]+=h*(at(f0,i)+at(fg,i))-(at(bg,i)-at(b0,i));
    solver.solve(rhs.data(),vg,middle.data(),charge?lambda.data():nullptr,true);
    for (std::size_t i=0;i<n;++i) middle[i]=u0[i]+a*(middle[i]-u0[i]);
    p.apply(1.,0.,middle.data(),rhs.data());
    for (std::size_t i=0;i<n;++i)
        rhs[i]+=h*at(f1,i)-((at(b1,i)-at(b0,i))-a*(at(bg,i)-at(b0,i)));
    solver.solve(rhs.data(),v1,u1,charge);
    if (charge) for (std::size_t i=0;i<p.rows;++i) charge[i]+=a*lambda[i];
}

thread_local std::string error;
template<class Run> int guarded(Run run) {
    try { run(); error.clear(); return 0; }
    catch(const std::exception& e) { error=e.what(); return 1; }
    catch(...) { error="unknown native failure"; return 1; }
}

} // namespace

extern "C" {

int p2c_layers(double kappa,double rho,double* cd,double* co,double* gd,double* go) {
    return guarded([&]{
        require(cd&&co&&gd&&go,"missing admittance outputs");
        const auto m=assemble(kappa,rho);
        std::copy(m.c.d.begin(),m.c.d.end(),cd);
        std::copy(m.c.low.begin()+1,m.c.low.end(),co);
        std::copy(m.g.d.begin(),m.g.d.end(),gd);
        std::copy(m.g.low.begin()+1,m.g.low.end(),go);
    });
}

void* p2c_create(int nx,int nz,double lx,double lz,double rho,int kind) {
    Layered* p=nullptr;
    guarded([&]{ p=new Layered(nx,nz,lx,lz,rho,kind); });
    return p;
}
void p2c_destroy(void* h) { delete static_cast<Layered*>(h); }
const char* p2c_error() { return error.c_str(); }
int p2c_constraint_count(const void* h) {
    if (!h) return -1;
    return static_cast<int>(static_cast<const Layered*>(h)->rows);
}
int p2c_contact_row(const void* h,int r,double* out) {
    return guarded([&]{ layer(h).row(r,out); });
}
int p2c_apply(const void* h,double cs,double gs,const double* x,double* y) {
    return guarded([&]{ layer(h).apply(cs,gs,x,y); });
}
int p2c_solve(const void* h,double cs,double gs,const double* rhs,
              const double* g,double* u,double* lambda) {
    return guarded([&]{ System(layer(h),cs,gs).solve(rhs,g,u,lambda); });
}
int p2c_step(const void* h,double dt,const double* u0,const double* b0,
             const double* bg,const double* b1,const double* f0,const double* fg,
             const double* f1,const double* vg,const double* v1,double* u1,double* charge) {
    return guarded([&]{ trbdf2(layer(h),dt,u0,b0,bg,b1,f0,fg,f1,vg,v1,u1,charge); });
}
int p2c_charges(const void* h,const double* u,const double* b,double* q) {
    return guarded([&]{
        const auto& p=layer(h);
        require(u&&q,"missing floating charge vectors");
        const auto& c=p.modes.front().c;
        for (int j=1;j<=5;++j) {
            const int a=2*j;
            Sum value;
            value.add(c.dot(u,a));
            value.add(c.dot(u,a+1));
            value.add(at(b,a));
            value.add(at(b,a+1));
            q[j-1]=p.area*value.value;
        }
    });
}

} // extern "C"
