// Translation unit opt-in. Keep the exact prior C/G, k=0 rotation and
// contact rows in the original numerical implementation.
// This FP64 solver keeps the separate roundings in its zero-mode rotation,
// compensated sums and contact factors even when the mixed kernels use FMA.
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#include "layered_solver.cpp"
#include <limits>
#include "prepared_layered.h"

namespace {
constexpr double dg=2.-sqrt2, da=dg*.5, mix=1./(dg*(2.-dg));

double step_size(double dt) {
    require(std::isfinite(dt)&&dt>0.,"invalid prepared step");
    return da*dt;
}

// Positive modes of CONFIG17 have two outer capacitances and repeated
// glass/gap bands. The original y coordinates are binary64, so equal
// physical thicknesses can differ by a few ulps after subtraction.
struct CompactMode {
    double outer_bottom_c, outer_top_c, inner_c, glass_c, gas_c;
    double outer_g, inner_g, glass_g;

    explicit CompactMode(const Mode& m):
        outer_bottom_c(m.c.d.front()),outer_top_c(m.c.d.back()),
        inner_c(m.c.d[faces/2]),glass_c(m.c.low[faces/2]),gas_c(m.c.low[faces/2+1]),
        outer_g(m.g.d.front()),inner_g(m.g.d[faces/2]),glass_g(m.g.low[faces/2]) {}

    double c_diagonal(int i) const {
        return i==0?outer_bottom_c:(i==faces-1?outer_top_c:inner_c);
    }
    double c_lower(int i) const { return i%2?glass_c:gas_c; }
    double g_diagonal(int i) const { return (i==0||i==faces-1)?outer_g:inner_g; }
    double g_lower(int i) const { return i%2?glass_g:-0.; }

    bool represents(const Mode& m) const {
        const auto same=[&](double a,double b) {
            return a==b||std::abs(a-b)<=128.*std::numeric_limits<double>::epsilon()*
                std::max(std::abs(a),std::abs(b));
        };
        if (m.zero) return false;
        for(int i=0;i<faces;++i) {
            if(!same(c_diagonal(i),m.c.d[i])||!same(g_diagonal(i),m.g.d[i]))
                return false;
            if(i&&(!same(c_lower(i),m.c.low[i])||!same(g_lower(i),m.g.low[i])))
                return false;
        }
        return true;
    }

    double capacitance(const double* x,int i) const {
        double value=c_diagonal(i)*x[i];
        if(i>0) value+=c_lower(i)*x[i-1];
        if(i+1<faces) value+=c_lower(i+1)*x[i+1];
        return value;
    }
    double conductance(const double* x,int i) const {
        double value=g_diagonal(i)*x[i];
        if(i>0) value+=g_lower(i)*x[i-1];
        if(i+1<faces) value+=g_lower(i+1)*x[i+1];
        return value;
    }
};
static_assert(sizeof(CompactMode)==8*sizeof(double),"compact mode exceeds eight FP64 coefficients");

std::vector<CompactMode> compact_modes(const Layered& p) {
    std::vector<CompactMode> result;
    result.reserve(p.modes.size()-1);
    for(std::size_t j=1;j<p.modes.size();++j) {
        result.emplace_back(p.modes[j]);
        // Preserve the original bands for any board/geometry outside this
        // representation, including materially different subnormal bands.
        if(!result.back().represents(p.modes[j])) return {};
    }
    return result;
}

// All positive-k lines are tridiagonal. Keep the rotated k=0 bands
// separate and reuse the canonical Schur construction for either storage.
struct TridiagonalFactor {
    Vec inv_diag{}, one{};

    TridiagonalFactor(const Mode& m,double h) {
        double previous=0.;
        for (int i=0;i<faces;++i) {
            const double a=1.*m.c.low[i]+h*m.g.low[i];
            one[i]=i?a/previous:0.;
            const double diag=1.*m.c.d[i]+h*m.g.d[i]-one[i]*a;
            require(diag>0.&&std::isfinite(diag),"nonpositive line pivot");
            inv_diag[i]=1./diag;
            previous=diag;
        }
    }

    void solve(double* line) const {
        for (int i=1;i<faces;++i) line[i]-=one[i]*line[i-1];
        for (int i=0;i<faces;++i) line[i]*=inv_diag[i];
        for (int i=faces-2;i>=0;--i) line[i]-=one[i+1]*line[i+1];
    }
    void solve(const double* rhs,double* out) const {
        std::copy_n(rhs,faces,out);
        solve(out);
    }
};

struct PreparedFactors {
    Factor zero;
    std::vector<TridiagonalFactor> positive;

    PreparedFactors(const Layered& p,double h):zero(p.modes.front(),1.,h) {
        positive.reserve(p.modes.size()-1);
        for(std::size_t i=1;i<p.modes.size();++i) positive.emplace_back(p.modes[i],h);
    }

    struct Line {
        const PreparedFactors& factors;
        std::size_t mode;
        void solve(const double* rhs,double* out) const {
            if(mode==0) factors.zero.solve(rhs,out);
            else factors.positive[mode-1].solve(rhs,out);
        }
    };
    Line operator[](std::size_t mode) const {return Line{*this,mode};}
};

struct Prepared {
    const Layered& p;
    const double h;
    const unsigned threads;
    const std::vector<CompactMode> compact;
    PreparedFactors factors;
    std::vector<Schur> contact;
    std::vector<double> middle,lg,mu;
    std::vector<std::size_t> row_offsets;

    Prepared(const Layered& model,double dt,unsigned team):p(model),h(step_size(dt)),threads(team),compact(compact_modes(p)),factors(p,h),
       middle(p.dofs()),lg(p.rows),mu(p.rows) {
        row_offsets.push_back(0);
        contact.reserve(p.groups.size());
        for(const auto& g:p.groups) {
            row_offsets.push_back(row_offsets.back()+g.rows.size());
            contact.emplace_back(g,factors);
        }
    }

    // Strip groups have disjoint original nz modes. The corner patch is
    // one group. Keep all the per-row and per-mode sums in their old order.
    void constrain(std::size_t i,const double* prescribed,double* out,double* reaction) {
        const auto& g=p.groups[i];
        const auto offset=row_offsets[i];
        double* force=mu.data()+offset;
        for(std::size_t j=0;j<g.rows.size();++j) {
            const auto& row=g.rows[j];
            Sum value;
            for(std::size_t q=0;q<g.modes.size();++q)
                value.add(row.weights[q]*out[g.modes[q]*faces+row.face]);
            force[j]=value.value-(prescribed?prescribed[offset+j]:0.);
        }
        contact[i].solve(force);
        if(reaction) std::copy_n(force,g.rows.size(),reaction+offset);
        for(std::size_t q=0;q<g.modes.size();++q) {
            Sum bottom,top;
            for(std::size_t j=0;j<g.rows.size();++j) {
                const auto& row=g.rows[j];
                (row.face?top:bottom).add(force[j]*row.weights[q]);
            }
            Vec load{},delta;
            load.front()=bottom.value;load.back()=top.value;
            const auto k=g.modes[q];
            factors[k].solve(load.data(),delta.data());
            for(int f=0;f<faces;++f) out[k*faces+f]-=delta[f];
        }
    }

    void step(const double* u0,const double* b0,const double* bg,const double* b1,
              const double* f0,const double* fg,const double* f1,const double* vg,
              const double* v1,double* u1,double* reaction) {
        require(u0&&u1,"missing prepared TR-BDF2 state");
        constexpr double s=sqrt2*.5;
        const auto& zero=p.modes.front();
        const auto count=static_cast<std::ptrdiff_t>(p.modes.size());
        const auto groups=static_cast<std::ptrdiff_t>(p.groups.size());
        const bool steady_source=!b0&&!bg&&!b1&&f0==fg&&fg==f1;
        double* stage_one_reaction=reaction?lg.data():nullptr;

        #pragma omp parallel num_threads(threads) if(threads>1&&(count>=4096||groups>=16))
        {
            // The positive-mode loop's barrier also joins the k=0 solve.
            #pragma omp single nowait
            {
                Vec line;
                for(int i=0;i<faces;i+=2) {
                    const double a=zero.c.dot(u0,i)+h*(at(f0,i)+at(fg,i))-(at(bg,i)-at(b0,i));
                    const double b=zero.c.dot(u0,i+1)+h*(at(f0,i+1)+at(fg,i+1))-(at(bg,i+1)-at(b0,i+1));
                    line[i]=s*(a+b);
                    line[i+1]=s*((a-b)-(2.*h)*zero.conductance(u0,i));
                }
                factors.zero.solve(line.data(),middle.data(),true);
            }
            #pragma omp for schedule(static)
            for(std::ptrdiff_t j=1;j<count;++j) {
                const auto offset=j*faces;
                const auto* in=u0+offset;
                Vec line;
                if(compact.empty()) {
                    const auto& mode=p.modes[j];
                    for(int i=0;i<faces;++i)
                        line[i]=mode.c.dot(in,i)+(-h)*mode.conductance(in,i);
                } else {
                    const auto& mode=compact[j-1];
                    for(int i=0;i<faces;++i)
                        line[i]=mode.capacitance(in,i)+(-h)*mode.conductance(in,i);
                }
                if(steady_source) {
                    const double* f=f0?f0+offset:nullptr;
                    for(int i=0;i<faces;++i) {
                        const double value=at(f,i);
                        line[i]+=h*(value+value);
                    }
                } else {
                    for(int i=0;i<faces;++i) {
                        const auto k=offset+i;
                        line[i]+=h*(at(f0,k)+at(fg,k))-(at(bg,k)-at(b0,k));
                    }
                }
                factors.positive[j-1].solve(line.data(),middle.data()+offset);
            }
            #pragma omp for schedule(static)
            for(std::ptrdiff_t i=0;i<groups;++i)
                constrain(i,vg,middle.data(),stage_one_reaction);

            #pragma omp single nowait
            {
                Vec line;
                for(int i=0;i<faces;++i) middle[i]=u0[i]+mix*(middle[i]-u0[i]);
                for(int i=0;i<faces;++i) {
                    line[i]=zero.c.dot(middle.data(),i)+0.*zero.conductance(middle.data(),i);
                    line[i]+=h*at(f1,i)-((at(b1,i)-at(b0,i))-mix*(at(bg,i)-at(b0,i)));
                }
                factors.zero.solve(line.data(),u1);
            }
            #pragma omp for schedule(static)
            for(std::ptrdiff_t j=1;j<count;++j) {
                const auto offset=j*faces;
                const auto* old=u0+offset;
                auto* mid=middle.data()+offset;
                for(int i=0;i<faces;++i) mid[i]=old[i]+mix*(mid[i]-old[i]);
                Vec line;
                if(compact.empty()) {
                    const auto& mode=p.modes[j];
                    for(int i=0;i<faces;++i)
                        line[i]=mode.c.dot(mid,i)+0.*mode.conductance(mid,i);
                } else {
                    const auto& mode=compact[j-1];
                    for(int i=0;i<faces;++i)
                        line[i]=mode.capacitance(mid,i)+0.*mode.conductance(mid,i);
                }
                if(steady_source) {
                    const double* f=f1?f1+offset:nullptr;
                    for(int i=0;i<faces;++i) line[i]+=h*at(f,i);
                } else {
                    for(int i=0;i<faces;++i) {
                        const auto k=offset+i;
                        line[i]+=h*at(f1,k)-((at(b1,k)-at(b0,k))-mix*(at(bg,k)-at(b0,k)));
                    }
                }
                factors.positive[j-1].solve(line.data(),u1+offset);
            }
            #pragma omp for schedule(static)
            for(std::ptrdiff_t i=0;i<groups;++i)
                constrain(i,v1,u1,reaction);
        }
        if(reaction) for(std::size_t i=0;i<p.rows;++i) reaction[i]+=mix*lg[i];
    }

};
} // namespace

extern "C" {
void* p2c_prepare(const void* problem,double dt) {
    return p2c_prepare_threads(problem,dt,1);
}
void* p2c_prepare_threads(const void* problem,double dt,unsigned threads) {
    Prepared* result=nullptr;
    guarded([&]{
        require(threads>0&&threads<=16,"invalid prepared thread count");
        result=new Prepared(layer(problem),dt,threads);
    });
    return result;
}
void p2c_prepared_destroy(void* h) { delete static_cast<Prepared*>(h); }
int p2c_prepared_step(void* h,const double* u0,const double* b0,const double* bg,
                       const double* b1,const double* f0,const double* fg,const double* f1,
                       const double* vg,const double* v1,double* u1,double* reaction) {
    return guarded([&]{
        require(h,"missing prepared context");
        static_cast<Prepared*>(h)->step(u0,b0,bg,b1,f0,fg,f1,vg,v1,u1,reaction);
    });
}
}
#pragma GCC pop_options
