#include "engine.h"
#include "layered_solver.h"
#include "local_response.h"
#include "records.h"
#ifdef P2C_EPOCH_BATCHED
#include "epoch_grid.h"
#include "epoch_pending.h"
#include "prepared_layered.h"
#endif

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
constexpr double pi=3.141592653589793238462643383279502884;
constexpr double root2=1.414213562373095048801688724209698079;
constexpr double gap_width=150e-6, probe=40e-6;
constexpr double glass_permittivity=8.8541878128e-12*5.5;
constexpr unsigned nodes=97, faces=14, columns=116;
constexpr std::size_t max_file=4000000;
using Gas=std::array<double,nodes>;
using Face=std::array<double,faces>;
using Clock=std::chrono::steady_clock;
void need(bool test,const char* message) { if (!test) throw std::runtime_error(message); }
void layer_ok(int rc) { if (rc) throw std::runtime_error(p2c_error()); }
void local_ok(int rc) { if (rc) throw std::runtime_error(p2c_local_error()); }
double wall(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}
void add(double& sum,double& carry,double amount) {
    const double y=amount-carry, next=sum+y;
    carry=(next-sum)-y;
    sum=next;
}
std::uint64_t word(std::uint64_t x) {
    x+=UINT64_C(0x9e3779b97f4a7c15);
    x=(x^(x>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    x=(x^(x>>27))*UINT64_C(0x94d049bb133111eb);
    return x^(x>>31);
}
std::size_t uniform(std::uint64_t state,std::size_t n) {
    need(n>0,"P2C_EMPTY_MATCHED_VOLTAGE_POOL");
    const std::uint64_t limit=(-std::uint64_t(n))%n;
    do { state=word(state); } while (state<limit);
    return state%n;
}
std::vector<unsigned char> read_file(const std::string& name) {
    std::ifstream f(name,std::ios::binary|std::ios::ate);
    need(bool(f),"missing per-rho source file");
    const auto n=f.tellg();
    need(n>=0&&n<=std::streamoff(max_file),"source file exceeds decimal bound");
    std::vector<unsigned char> data(static_cast<std::size_t>(n));
    f.seekg(0);
    need(bool(f.read(reinterpret_cast<char*>(data.data()),n)),"short source read");
    return data;
}
std::uint64_t decode(const unsigned char* p,unsigned bytes) {
    std::uint64_t v=0;
    for (unsigned i=0;i<bytes;++i) v|=std::uint64_t(p[i])<<(8*i);
    return v;
}
double binary64(const unsigned char* p) {
    const auto bits=decode(p,8);
    double v;
    static_assert(sizeof(v)==sizeof(bits),"binary64");
    std::memcpy(&v,&bits,sizeof(v));
    return v;
}
struct Charge {
    std::array<double,2> face{};
    Gas gas{};
};
Charge difference(const Charge& a,const Charge& b,double scale) {
    Charge c;
    for (unsigned i=0;i<2;++i) c.face[i]=(a.face[i]-b.face[i])*scale;
    for (unsigned i=0;i<nodes;++i) c.gas[i]=(a.gas[i]-b.gas[i])*scale;
    return c;
}
struct Profile {
    unsigned shard,gap,arm,offset,knots;
    bool closed, bounded=false, admitted=false;
    std::uint64_t lineage=0;
    const unsigned char* wire=nullptr;
#ifdef P2C_EPOCH_BATCHED
    std::array<double,2> terminal{};
    double terminal_gas=0.;
    std::vector<std::array<double,4>> mean_rows{};
    std::vector<double> mean_times{};
#endif
    const unsigned char* row(unsigned knot) const { return wire+columns*8*knot; }
    double at(unsigned knot) const { return binary64(row(knot)); }
    Charge charge(unsigned knot) const {
        const auto* p=row(knot);
        Charge c;
        for (unsigned i=0;i<2;++i) {
            const auto* f=p+8*(1+3*i);
            c.face[i]=(binary64(f)+binary64(f+8))+binary64(f+16);
        }
        for (unsigned i=0;i<nodes;++i) c.gas[i]=binary64(p+8*(7+i));
        return c;
    }
    double terminal_magnitude() const {
        if (!knots) return 0.;
        const auto f=charge(knots-1).face;
        return .5*(std::abs(f[0])+std::abs(f[1]));
    }
};

struct SourceBank {
    using Pool=std::map<std::pair<std::uint64_t,unsigned>,std::uint32_t>;
    std::map<std::uint32_t,Profile> profiles;
    std::map<unsigned,std::vector<unsigned char>> pages;
    std::map<double,Pool> catalogue;
    std::map<std::pair<double,double>,std::vector<std::pair<std::uint32_t,std::uint32_t>>> paired;
    std::string directory;
    SourceBank(const char* path,const p2c_palette_row* rows,std::size_t count,double rho,unsigned arm) {
        need(path&&rows&&count>0&&count<=5040,"missing TRAIN palette");
        directory=path;
        const auto idx=read_file(directory+"/index.bin");
        need(idx.size()>=28&&std::memcmp(idx.data(),"P2CRSRC1",8)==0,"invalid source index magic");
        need(decode(idx.data()+8,4)==1&&double(decode(idx.data()+12,8))==rho&&
             decode(idx.data()+24,4)==columns,"invalid source index version/rho");
        const auto n=decode(idx.data()+20,4);
        need(n==5040&&idx.size()==28+24*n,"invalid source index extent");
        for (std::size_t i=0;i<n;++i) {
            const auto* p=idx.data()+28+24*i;
            const auto id=static_cast<std::uint32_t>(decode(p,4));
            const auto close=decode(p+16,4);
            Profile item{unsigned(decode(p+4,2)),p[6],p[7],unsigned(decode(p+8,4)),
                         unsigned(decode(p+12,4)),close==1};
            need(close<=1&&decode(p+20,4)==0&&item.gap<6&&item.arm<2&&
                 item.knots<=max_file/(columns*8)&&profiles.emplace(id,item).second,"invalid source index row");
        }
        for (std::size_t i=0;i<count;++i) {
            const auto& r=rows[i];
            auto it=profiles.find(r.member_id);
            need(it!=profiles.end()&&r.allow_bounded_open_tail<=1&&
                 std::isfinite(r.voltage)&&r.voltage>=1000.&&r.voltage<=2100.,"bad TRAIN palette row");
            auto& m=it->second;
            if (m.arm!=arm) continue;
            need(!m.admitted,"duplicate TRAIN palette member");
            m.admitted=true;m.lineage=r.lineage;m.bounded=bool(r.allow_bounded_open_tail);
            need(catalogue[r.voltage].emplace(std::make_pair(r.lineage,m.gap),r.member_id).second,
                 "duplicate train lineage/voltage/gap");
        }
        need(!catalogue.empty()&&catalogue.begin()->first==1000.&&catalogue.rbegin()->first==2100.,
             "P2C_INCOMPLETE_CERTIFIED_VOLTAGE_DOMAIN");
        for (auto left=catalogue.begin(),right=std::next(left);right!=catalogue.end();++left,++right) {
            auto& ids=paired[{left->first,right->first}];
            for (const auto& entry:left->second) {
                const auto match=right->second.find(entry.first);
                if (match!=right->second.end()) ids.emplace_back(entry.second,match->second);
            }
        }
    }
    Profile& loaded(unsigned id,unsigned arm) {
        auto it=profiles.find(id);
        need(it!=profiles.end()&&it->second.arm==arm&&it->second.admitted,
             "pair must reference certified TRAIN arm");
        auto& p=it->second;
        if (!p.wire&&p.knots) {
            auto page=pages.find(p.shard);
            if (page==pages.end()) {
                std::ostringstream filename;
                filename<<directory<<"/data_"<<std::setw(4)<<std::setfill('0')<<p.shard<<".bin";
                page=pages.emplace(p.shard,read_file(filename.str())).first;
            }
            need(p.offset%8==0&&p.offset<=page->second.size()&&
                 std::size_t(p.knots)*columns*8<=page->second.size()-p.offset,"source record exceeds shard");
            p.wire=page->second.data()+p.offset;
            need(p.at(0)==0.,"source must start at birth");
            for (unsigned i=1;i<p.knots;++i)
                need(std::isfinite(p.at(i))&&p.at(i)>p.at(i-1),"source age order");
#ifdef P2C_EPOCH_BATCHED
            const auto last=p.charge(p.knots-1);
            p.terminal=last.face;
            double carry=0.;
            for(double v:last.gas) add(p.terminal_gas,carry,v);
#endif
        }
        return p;
    }
    p2c::Pair choose(double v,std::uint64_t seed) const {
        auto hi=catalogue.lower_bound(v);
        need(hi!=catalogue.end(),"P2C_OUT_OF_DOMAIN_VOLTAGE");
        if (hi->first==v) {
            const auto k=uniform(seed,hi->second.size());
            const auto id=std::next(hi->second.begin(),k)->second;
            return {id,id,1.,0.};
        }
        need(hi!=catalogue.begin(),"P2C_OUT_OF_DOMAIN_VOLTAGE");
        const auto lo=std::prev(hi);
        const auto& common=paired.at({lo->first,hi->first});
        need(!common.empty(),"P2C_NO_COMMON_TRAIN_LINEAGE");
        const auto p=common[uniform(seed,common.size())];
        const double a=(v-lo->first)/(hi->first-lo->first);
        return {p.first,p.second,1.-a,a};
    }
};

struct Weights { Gas low{},high{}; };
double average_positive(double a,double b,double k) {
    if (k*gap_width<1.e-8) return .5*(a+b)/gap_width;
    const double delta=k*(b-a);
    return std::exp(k*(b-gap_width))*(-std::expm1(-k*(a+b)))*(-std::expm1(-delta))/
           (delta*(-std::expm1(-2.*k*gap_width)));
}
Weights weights(double k) {
    Weights out;
    const double step=gap_width/(nodes-1);
    for (unsigned j=0;j<nodes;++j) {
        const auto a=std::max(0.,(double(j)-.5)*step);
        const auto b=std::min(gap_width,(double(j)+.5)*step);
        out.high[j]=average_positive(a,b,k);
        out.low[j]=k==0.?1.-out.high[j]:average_positive(gap_width-b,gap_width-a,k);
    }
    return out;
}
std::array<double,2> body_projection(const Gas& gas,const Weights& w) {
    double lo=0.,hi=0.;
    for (unsigned j=0;j<nodes;++j) {
        lo+=gas[j]*w.low[j];
        hi+=gas[j]*w.high[j];
    }
    return {lo,hi}; // negative of the gas offset b_rho
}
std::vector<double> axis(unsigned n,double l,double x,double sigma) {
    std::vector<double> v(n,1.);
    for (unsigned i=1;i<n;++i) {
        const double k=i*pi/l;
        v[i]=root2*std::cos(k*x)*std::exp(-.5*(k*sigma)*(k*sigma));
    }
    return v;
}
struct Branch {
    std::uint64_t key;
    unsigned member,gap,cursor=0;
    double birth,x,z,w,sigma;
    bool finished=false;
    const Profile* p;
    Charge slope{};
    std::vector<double> wx,wz;
};
struct LayerDrop { void operator()(void* p) const { p2c_destroy(p); } };
struct LocalDrop { void operator()(void* p) const { p2c_local_destroy(p); } };

#ifdef P2C_EPOCH_BATCHED
#include "epoch_data.inc"
#endif

class Engine {
public:
    p2c_engine_config c;
    SourceBank bank;
    std::unique_ptr<void,LayerDrop> layer;
    std::unique_ptr<void,LocalDrop> local;
    p2c::Reservoir reservoir;
    p2c_engine_stats stats{};
    const double area;
    const std::size_t modes,dofs;
    std::vector<double> state,next_state,force,force_carry,jump,jump_state,lambda,contact,contact_carry;
    std::vector<Weights> kernels;
    std::vector<double> low;
    const Weights near_weights=weights(pi/.0001);
    Face body{},body_carry{},body_rate{},body_rate_carry{};
    std::map<std::uint64_t,Branch> branches;
    using Knot=std::pair<double,std::uint64_t>;
    std::priority_queue<Knot,std::vector<Knot>,std::greater<Knot>> knots;
    std::vector<std::uint64_t> ends;
    std::uint64_t last_id=0;
    double retired_carry=0.;
#ifdef P2C_EPOCH_BATCHED
    std::unique_ptr<EpochData> epoch;
#endif

    Engine(const p2c_engine_config& config,const char* path,const p2c_palette_row* p,std::size_t n
#ifdef P2C_EPOCH_BATCHED
           ,double epoch_s=0.,unsigned width_channels=3
#endif
           )
        : c(config),bank(path,p,n,c.rho,c.arm),reservoir(c.reservoir_capacity,c.guard_s,c.reservoir_seed),
          area(c.lx*c.lz),modes(std::size_t(c.nx)*c.nz),dofs(modes*faces),
          state(dofs),next_state(dofs),force(dofs),force_carry(dofs),jump(dofs),jump_state(dofs),
          kernels(
#ifdef P2C_EPOCH_BATCHED
              epoch_s>0.?1:
#endif
              modes),low(modes,1.) {
        layer.reset(p2c_create(c.nx,c.nz,c.lx,c.lz,c.rho,c.contact));
        need(bool(layer),p2c_error());
        const auto nrows=p2c_constraint_count(layer.get());
        need(nrows>=0,"invalid contact constraints");
        lambda.resize(nrows);contact.resize(nrows);contact_carry.resize(nrows);
        if (c.local_enabled) {
            local.reset(p2c_local_create(c.lx,c.lz,c.rho,c.near_merge_s,c.low_start_k,c.low_end_k));
            need(bool(local),p2c_local_error());
        }
#ifdef P2C_EPOCH_BATCHED
        if(epoch_s>0.) {
            kernels.front()=weights(0.);
            if(local) local_ok(p2c_local_set_threads(local.get(),c.threads));
            epoch.reset(new EpochData(c,layer.get(),epoch_s,width_channels));
            epoch->grid.refresh(state.data());
            return;
        }
#endif
        for (std::size_t m=0;m<modes;++m) {
            const double k=std::hypot(double(m/c.nz)*pi/c.lx,double(m%c.nz)*pi/c.lz);
            if (local) low[m]=p2c_local_low_weight(k,c.low_start_k,c.low_end_k);
            if (low[m]!=0.) kernels[m]=weights(k);
        }
    }

    Branch branch(std::uint64_t key,unsigned member,unsigned gap,double birth,double x,double z,
                  double weight,double sigma) {
        auto& profile=bank.loaded(member,c.arm);
        return {key,member,gap,0,birth,x,z,weight,sigma,false,&profile,{},
                axis(c.nx,c.lx,x,sigma),axis(c.nz,c.lz,z,sigma)};
    }
    void push_next(const Branch& b) {
        if (b.cursor+1<b.p->knots) {
            const double at=b.birth+b.p->at(b.cursor+1);
            need(at>stats.time_s,"source knots collide on absolute binary64 clock");
            knots.emplace(at,b.key);
        }
    }
    Charge next_rate(const Branch& b) const {
        if (b.cursor+1>=b.p->knots) return {};
        const auto a=b.cursor, d=a+1;
        const double dt=(b.birth+b.p->at(d))-(b.birth+b.p->at(a));
        need(dt>0.,"source knots collide on absolute binary64 clock");
        return difference(b.p->charge(d),b.p->charge(a),1./dt);
    }
    void project(const Branch& b,const Charge& q,std::vector<double>& dest,
                 std::vector<double>* carry,Face& gas,Face& gas_carry) {
        const unsigned g=2*b.gap+1;
        const auto mean=body_projection(q.gas,kernels.front());
        const double w=b.w/area;
        add(gas[g],gas_carry[g],-w*mean[0]);
        add(gas[g+1],gas_carry[g+1],-w*mean[1]);
        // Disjoint mode owners and fixed FP64 axial dot order.
        #pragma omp parallel for schedule(static) num_threads(c.threads) if(c.threads>1 && modes>=16)
        for (std::int64_t mm=0;mm<static_cast<std::int64_t>(modes);++mm) {
            const auto m=static_cast<std::size_t>(mm);
            if (low[m]==0.) continue;
            const double amplitude=w*low[m]*b.wx[m/c.nz]*b.wz[m%c.nz];
            const auto projected=body_projection(q.gas,kernels[m]);
            for (unsigned i=0;i<2;++i) {
                const auto col=m*faces+g+i;
                const double impulse=amplitude*(q.face[i]+projected[i]);
                if (carry) add(dest[col],(*carry)[col],impulse);
                else dest[col]+=impulse;
            }
        }
    }
    void deposit_local(const Branch& b,const Charge& q,double when,double dt=1.) {
        if (!local) return;
        const auto begin=Clock::now();
        const auto projected=body_projection(q.gas,near_weights);
        // Effective near dipole at one representative high-k. This is a
        // model approximation, while the two ports enter the layered solve.
        const double dipole=.5*b.w*dt*((q.face[0]+projected[0])-(q.face[1]+projected[1]));
        if (dipole!=0.) {
            local_ok(p2c_local_deposit(local.get(),when,b.x,b.z,b.gap,b.key,
                                      std::hypot(b.sigma,probe),dipole));
            ++stats.local_inputs;
        }
        stats.local_wall_s+=wall(begin);
    }
    void collect_contact() {
        for (std::size_t i=0;i<contact.size();++i) add(contact[i],contact_carry[i],lambda[i]);
    }
    void apply_jump(bool changed) {
        if (!changed) return;
        const auto begin=Clock::now();
        layer_ok(p2c_solve(layer.get(),1.,0.,jump.data(),nullptr,jump_state.data(),lambda.data()));
        for (std::size_t i=0;i<dofs;++i) state[i]+=jump_state[i];
        std::fill(jump.begin(),jump.end(),0.);
        collect_contact();
        ++stats.impulses;
        stats.global_wall_s+=wall(begin);
    }
    void retire_after_endpoint() {
        bool changed=false;
        for (const auto key:ends) {
            auto it=branches.find(key);
            need(it!=branches.end()&&it->second.finished,"missing terminal source");
            auto& b=it->second;
            const auto old=b.p->charge(b.cursor);
            if (!b.p->closed) {
                need(b.p->bounded,"P2C_UNQUALIFIED_OPEN_TAIL_BEYOND_SUPPORT");
                Charge removal;
                double signed_gas=0., carry=0.;
                for (unsigned i=0;i<nodes;++i) {
                    removal.gas[i]=-old.gas[i];
                    add(signed_gas,carry,old.gas[i]);
                }
                add(stats.retired_open_signed_gas_C,retired_carry,b.w*signed_gas);
                ++stats.retired_open_sources;
                if (std::any_of(removal.gas.begin(),removal.gas.end(),[](double x){return x!=0.;})) {
                    project(b,removal,jump,nullptr,body,body_carry);
                    deposit_local(b,removal,stats.time_s);
                    changed=true;
                }
            }
            branches.erase(it);
        }
        ends.clear();
        if (branches.empty()) {
            std::fill(force.begin(),force.end(),0.);
            std::fill(force_carry.begin(),force_carry.end(),0.);
            body_rate.fill(0.);
            body_rate_carry.fill(0.);
        }
        apply_jump(changed);
    }
    void integrate(double dest,void* fixed_solver=nullptr,double fixed_step=0.) {
        const double dt=fixed_solver?fixed_step:dest-stats.time_s;
        need(dt>0.&&std::isfinite(dt),"increasing coordinator substep");
        const auto begin=Clock::now();
        const auto* f=branches.empty()?nullptr:force.data();
#ifdef P2C_EPOCH_BATCHED
        if(fixed_solver)
            layer_ok(p2c_prepared_step(fixed_solver,state.data(),nullptr,nullptr,nullptr,f,f,f,
                                      nullptr,nullptr,next_state.data(),lambda.data()));
        else
#endif
            layer_ok(p2c_step(layer.get(),dt,state.data(),nullptr,nullptr,nullptr,f,f,f,
                              nullptr,nullptr,next_state.data(),lambda.data()));
        state.swap(next_state);
        collect_contact();
        ++stats.global_steps;
        stats.global_wall_s+=wall(begin);
        if (local)
            for (const auto& item:branches)
                if (!item.second.finished) deposit_local(item.second,item.second.slope,stats.time_s+.5*dt,dt);
        for (unsigned i=0;i<faces;++i) add(body[i],body_carry[i],body_rate[i]*dt);
        stats.time_s=dest;
    }
    void move(double dest) {
        if (dest==stats.time_s) return;
        retire_after_endpoint();
        while (stats.time_s<dest) integrate(std::min(dest,stats.time_s+c.max_step_s));
    }
    void next_knot(std::uint64_t key) {
        auto& b=branches.at(key);
        need(!b.finished&&b.cursor+1<b.p->knots,"invalid source agenda");
        const auto old=b.slope;
        ++b.cursor;
        b.slope=next_rate(b);
        if (b.cursor+1==b.p->knots) {
            b.finished=true;
            ends.push_back(key);
        } else {
            push_next(b);
        }
        project(b,difference(b.slope,old,1.),force,&force_carry,body_rate,body_rate_carry);
        ++stats.source_knots;
    }
#ifdef P2C_EPOCH_BATCHED
#include "epoch_methods.inc"
#endif
    void advance(double until) {
#ifdef P2C_EPOCH_BATCHED
        if(epoch) {epoch_advance(until);return;}
#endif
        need(std::isfinite(until)&&until>=stats.time_s,"causal absolute time went backwards");
        while (!knots.empty()&&knots.top().first<=until) {
            const auto item=knots.top();
            knots.pop();
            move(item.first);
            next_knot(item.second);
        }
        move(until);
    }
    void query(double x,double z,double* result) {
        need(result&&std::isfinite(x)&&std::isfinite(z)&&x>=0.&&x<=c.lx&&z>=0.&&z<=c.lz,"query outside physical board");
        const auto begin=Clock::now();
#ifdef P2C_EPOCH_BATCHED
        if(epoch) {
            epoch_query(x,z,result);
            for(unsigned i=0;i<6;++i) need(std::isfinite(result[i]),"nonfinite epoch field");
            stats.query_wall_s+=wall(begin);
            return;
        }
#endif
        const auto px=axis(c.nx,c.lx,x,probe),pz=axis(c.nz,c.lz,z,probe);
        std::array<double,6> delta{};
        if (local) {
            const auto now=Clock::now();
            local_ok(p2c_local_query(local.get(),stats.time_s,x,z,delta.data()));
            stats.local_wall_s+=wall(now);
        }
        for (unsigned g=0;g<6;++g) {
            double v=0.,carry=0.;
            for (std::size_t i=0;i<modes;++i)
                add(v,carry,px[i/c.nz]*pz[i%c.nz]*(state[i*faces+2*g+2]-state[i*faces+2*g+1]));
            result[g]=c.base_gap+v+delta[g];
            need(std::isfinite(result[g]),"nonfinite gap voltage");
        }
        stats.query_wall_s+=wall(begin);
    }


    bool birth(std::uint64_t key,unsigned member,unsigned gap,double weight,double sigma,
               double x,double z) {
        if (weight==0.) return false;
        auto& profile=bank.loaded(member,c.arm);
        if (!profile.knots) return false;
#ifdef P2C_EPOCH_BATCHED
        if(epoch) {
            need(profile.closed||profile.bounded,"P2C_UNQUALIFIED_OPEN_TAIL_BEYOND_SUPPORT");
            prepare_mean_rows(profile,kernels.front());
            epoch->push({key,member,gap,&profile,stats.time_s,x,z,weight,sigma},stats.time_s);
            ++stats.source_knots;
            return false;
        }
#endif
        auto b=branch(key,member,gap,stats.time_s,x,z,weight,sigma);
        const auto first=profile.charge(0);
        const bool changes=first.face[0]!=0.||first.face[1]!=0.||
             std::any_of(first.gas.begin(),first.gas.end(),[](double x){return x!=0.;});
        if (changes) {
            project(b,first,jump,nullptr,body,body_carry);
            deposit_local(b,first,stats.time_s);
        }
        ++stats.source_knots;
        if (profile.knots==1) {
            b.finished=true;
            ends.push_back(key);
        } else {
            b.slope=next_rate(b);
            project(b,b.slope,force,&force_carry,body_rate,body_rate_carry);
            push_next(b);
        }
        need(branches.emplace(key,std::move(b)).second,"duplicate active branch");
        return changes;
    }
    void event(std::uint64_t id,double when,double x,double z,const p2c_engine_pair* fixed,
               p2c_engine_record& output) {
        const auto begin=Clock::now();
        need(!stats.beam_off,"UNQUALIFIED_BEAMOFF_TO_BEAMON");
        need((stats.events==0||id>last_id)&&id<=(UINT64_MAX-11)/12,
             "strict stable MIP IDs required");
        advance(when);
        p2c::Record r;
        r.id=id;r.time_s=when;r.x_m=x;r.z_m=z;
        query(x,z,r.voltage.data());
        std::array<double,6> sigma{};
        for (unsigned g=0;g<6;++g) {
            const double v=r.voltage[g];
            need(v>=1000.&&v<=2100.,"P2C_OUT_OF_DOMAIN_VOLTAGE");
            auto chosen=fixed?p2c::Pair{fixed[g].left,fixed[g].right,fixed[g].left_weight,fixed[g].right_weight}:
                         bank.choose(v,word(c.selection_seed^UINT64_C(0x4d49505f444f4e52)^word(id)^word(g)));
            need(std::isfinite(chosen.left_weight)&&std::isfinite(chosen.right_weight)&&
                 chosen.left_weight>=0.&&chosen.right_weight>=0.&&
                 std::abs(chosen.left_weight+chosen.right_weight-1.)<=4.*std::numeric_limits<double>::epsilon(),
                 "invalid paired donor convex weights");
            if (!fixed && chosen.left!=chosen.right) {
                if (chosen.left_weight>0. && chosen.right_weight>0.) {
                    const auto& left=bank.profiles.at(chosen.left);
                    const auto& right=bank.profiles.at(chosen.right);
                    need(left.lineage==right.lineage&&left.gap==right.gap,"paired donor lineage mismatch");
                }
                // Draw independently of the lineage plan and reservoir using the stable event/gap counter.
                const std::uint64_t counter=6*id+g;
                const auto draw=word(word(c.selection_seed^UINT64_C(0x53494e474c455632))^word(counter));
                const double u=static_cast<double>(draw>>11)*0x1p-53;
                const auto member=u<chosen.right_weight?chosen.right:chosen.left;
                chosen={member,member,1.,0.};
            }
            const auto& left=bank.loaded(chosen.left,c.arm);
            const auto& right=bank.loaded(chosen.right,c.arm);
            const double q=chosen.left_weight*left.terminal_magnitude()+
                           chosen.right_weight*right.terminal_magnitude();
            sigma[g]=std::hypot(37.5e-6,72e-6*std::pow(q/(.3e-12),.31));
            r.donors[g]=chosen;
        }
        // All six decisions are based on the same pre-birth field.
        bool changed=false;
        for (unsigned g=0;g<6;++g) {
            const auto q=r.donors[g];
            if (q.left==q.right) {
                changed=birth(12*id+2*g,q.left,g,1.,sigma[g],x,z)||changed;
            } else {
                changed=birth(12*id+2*g,q.left,g,q.left_weight,sigma[g],x,z)||changed;
                changed=birth(12*id+2*g+1,q.right,g,q.right_weight,sigma[g],x,z)||changed;
            }
            output.donors[g]={q.left,q.right,q.left_weight,q.right_weight};
            output.voltage[g]=r.voltage[g];
        }
        apply_jump(changed);
        reservoir.observe(r);
        ++stats.events;
        last_id=id;
        output.id=id;output.time_s=when;output.x_m=x;output.z_m=z;
        stats.coordinator_wall_s+=wall(begin);
    }
    void quiet_integrate(double finish,unsigned steps,double max_quiet_step,
                         double quiet_origin,double relative_step) {
        const double start=stats.time_s,span=finish-start;
        const double scale=std::log1p(span/1.e-8);
        const double denom=std::expm1(scale);
        const double tau=glass_permittivity*c.rho;
#ifdef P2C_EPOCH_BATCHED
        std::unique_ptr<void,PreparedDrop> fixed;
#endif
        for(unsigned i=1;i<=steps;++i) {
            const double target=i==steps?finish:start+span*(std::expm1(scale*double(i)/steps)/denom);
            while(stats.time_s<target) {
                const double elapsed=stats.time_s-quiet_origin;
                const double step=std::min(max_quiet_step,relative_step*(tau+elapsed));
                const double at=std::min(target,stats.time_s+step);
                need(at>stats.time_s,"recovery max_step_s does not advance the physical clock");
#ifdef P2C_EPOCH_BATCHED
                if(epoch&&step==max_quiet_step&&target-stats.time_s>step) {
                    if(!fixed) {
                        fixed.reset(p2c_prepare_threads(layer.get(),step,c.threads));
                        layer_ok(fixed?0:1);
                    }
                    integrate(at,fixed.get(),step);
                } else
#endif
                integrate(at);
            }
        }
    }
    void recover(double duration,unsigned steps) {
        need(!stats.beam_off&&std::isfinite(duration)&&duration>0.,"invalid BeamOff schedule");
        recover_impl(stats.time_s+duration,steps,c.max_step_s,.02);
    }
    void recover_to(double finish,unsigned quiet_steps,bool refined=false) {
        need(std::isfinite(finish)&&finish>stats.time_s&&quiet_steps>0&&quiet_steps<=16384,
             "invalid absolute BeamOff schedule");
        const double h=(finish-stats.time_s)/quiet_steps;
        // Resolve the earliest quiet transient on a logarithmic mesh.
        // Later observations split capped steps without re-starting at 1e-8 s.
        unsigned log_steps=stats.beam_off?1:64;
#ifdef P2C_EPOCH_BATCHED
        if(epoch&&!epoch->detached) log_steps=64;
#endif
        recover_impl(finish,log_steps,std::min(c.max_step_s,h),refined?.01:.02);
    }
    void recover_impl(double finish,unsigned steps,double max_quiet_step,double relative_step) {
        need(std::isfinite(finish)&&finish>stats.time_s&&steps>0&&steps<=16384&&max_quiet_step>0.,
             "invalid BeamOff schedule");
        stats.beam_off=1;
#ifdef P2C_EPOCH_BATCHED
        if(epoch) {epoch_recover(finish,steps,max_quiet_step,relative_step);return;}
#endif
        while (!knots.empty()&&knots.top().first<=finish) advance(knots.top().first);
        if (stats.time_s<finish) {
            retire_after_endpoint();
            if (!branches.empty()) {
                // Still-active histories remain at the true recovery endpoint.
                advance(finish);
            } else {
                quiet_integrate(finish,steps,max_quiet_step,stats.time_s,relative_step);
            }
        }
        if (local) local_ok(p2c_local_finish(local.get(),stats.time_s));
    }
    void checkpoint_config(p2c::Writer& w) const {
        for (double v:{c.lx,c.lz,c.rho,c.base_gap,c.max_step_s,c.near_merge_s,c.low_start_k,c.low_end_k,c.guard_s}) w.put_f64(v);
        for (auto v:{c.selection_seed,c.reservoir_seed,c.reservoir_capacity}) w.put_u64(v);
        for (auto v:{c.nx,c.nz,c.contact,c.arm,c.local_enabled}) w.put_u32(v);
    }
    void check_config(p2c::Reader& r) const {
        for (double v:{c.lx,c.lz,c.rho,c.base_gap,c.max_step_s,c.near_merge_s,c.low_start_k,c.low_end_k,c.guard_s})
            need(r.get_f64()==v,"checkpoint physical configuration differs");
        for (auto v:{c.selection_seed,c.reservoir_seed,c.reservoir_capacity})
            need(r.get_u64()==v,"checkpoint selection configuration differs");
        for (auto v:{c.nx,c.nz,c.contact,c.arm,c.local_enabled})
            need(r.get_u32()==v,"checkpoint boundary/arm configuration differs");
    }
    void zero_charge(Face& u,Face& b) {
#ifdef P2C_EPOCH_BATCHED
        if(epoch) {
            epoch->update_zero(stats.time_s,area,body);
            u=epoch->zero_state;
            for(unsigned i=0;i<faces;++i) b[i]=body[i]+epoch->gas_delta[i];
            return;
        }
#endif
        std::copy_n(state.data(),faces,u.begin());
        b=body;
    }
    void save(p2c_engine_write write,void* context);
    void restore(p2c_engine_read read,void* context);
};

void Engine::save(p2c_engine_write write,void* context) {
    p2c::Writer w(write,context);
#ifdef P2C_EPOCH_BATCHED
    if(epoch) epoch->update_zero(stats.time_s,area,body);
    w.put_u64(epoch?(epoch->width_channels==3?UINT64_C(0x45504f4348303031):UINT64_C(0x45504f4348303032)):
              UINT64_C(0x32504c4350325331));
#else
    w.put_u64(UINT64_C(0x32504c4350325331)); // v1 engine state
#endif
    checkpoint_config(w);
    w.put_f64(stats.time_s);w.put_u64(last_id);w.put_u32(stats.beam_off);
    for (auto n:{stats.events,stats.source_knots,stats.global_steps,stats.impulses,stats.local_inputs,stats.retired_open_sources})
        w.put_u64(n);
    w.put_f64(stats.retired_open_signed_gas_C);w.put_f64(retired_carry);
    for (const auto* a:{&state,&force,&force_carry,&contact,&contact_carry})
        w.put_f64s(a->data(),a->size());
    for (const auto* a:{&body,&body_carry,&body_rate,&body_rate_carry})
        for (double d:*a) w.put_f64(d);
#ifdef P2C_EPOCH_BATCHED
    if(epoch) epoch_write(w);
#endif
    w.put_u64(branches.size());
    for (const auto& item:branches) {
        const auto& b=item.second;
        w.put_u64(b.key);w.put_u32(b.member);w.put_u32(b.gap);w.put_u32(b.cursor);w.put_u8(b.finished);
        for (auto d:{b.birth,b.x,b.z,b.w,b.sigma}) w.put_f64(d);
    }
    w.put_u64(ends.size());
    for (auto key:ends) w.put_u64(key);
    reservoir.save(w);
    if (local) {
        auto relay=[](void* p,void* bytes,std::size_t n)->int {
            try { static_cast<p2c::Writer*>(p)->bytes(bytes,n); return 0; }
            catch (...) { return 1; }
        };
        local_ok(p2c_local_write(local.get(),relay,&w));
    }
}

void Engine::restore(p2c_engine_read read,void* context) {
    need(stats.events==0&&stats.time_s==0.&&branches.empty(),"fresh coordinator required");
    p2c::Reader r(read,context);
#ifdef P2C_EPOCH_BATCHED
    const auto magic=epoch?(epoch->width_channels==3?UINT64_C(0x45504f4348303031):UINT64_C(0x45504f4348303032)):
                           UINT64_C(0x32504c4350325331);
    need(r.get_u64()==magic,"engine checkpoint mode or width channels");
#else
    need(r.get_u64()==UINT64_C(0x32504c4350325331),"engine checkpoint magic");
#endif
    check_config(r);
    stats.time_s=r.get_f64();last_id=r.get_u64();stats.beam_off=r.get_u32();
    need(std::isfinite(stats.time_s)&&stats.time_s>=0.&&stats.beam_off<=1,"bad checkpoint clock/mode");
    for (auto* p:{&stats.events,&stats.source_knots,&stats.global_steps,&stats.impulses,&stats.local_inputs,&stats.retired_open_sources})
        *p=r.get_u64();
    const auto finite=[&](){
        const auto v=r.get_f64();
        need(std::isfinite(v),"nonfinite checkpoint value");
        return v;
    };
    stats.retired_open_signed_gas_C=finite();retired_carry=finite();
    for (auto* a:{&state,&force,&force_carry,&contact,&contact_carry})
        r.get_finite_f64s(a->data(),a->size());
    for (auto* a:{&body,&body_carry,&body_rate,&body_rate_carry})
        for (auto& d:*a) d=finite();
#ifdef P2C_EPOCH_BATCHED
    if(epoch) epoch_read(r);
#endif
    const auto n=r.get_u64();
    need(n<=1000000,"active source restore bound");
    std::uint64_t previous=0,finished_count=0;
    for (std::uint64_t i=0;i<n;++i) {
        const auto key=r.get_u64();const auto member=r.get_u32();
        const auto g=r.get_u32(),cur=r.get_u32();const auto done=r.get_u8();
        const auto birth=finite(),x=finite(),z=finite(),weight=finite(),sigma=finite();
        need((i==0||key>previous)&&key/12<=last_id&&(key%12)/2==g&&g<6&&done<=1
             &&birth>=0.&&birth<=stats.time_s&&x>=0.&&x<=c.lx&&z>=0.&&z<=c.lz
             &&weight>0.&&weight<=1.&&sigma>0.,"active source restore identity");
        previous=key;
        auto b=branch(key,member,g,birth,x,z,weight,sigma);
        need(cur<b.p->knots&&bool(done)==(cur+1==b.p->knots)
             && b.birth+b.p->at(cur)<=stats.time_s,"active source restore cursor");
        b.cursor=cur;b.finished=bool(done);
        if (b.finished) ++finished_count;
        else {
            b.slope=next_rate(b);
            push_next(b);
        }
        branches.emplace(key,std::move(b));
    }
    const auto ne=r.get_u64();
    need(ne==finished_count,"incorrect terminal source map");
    for (std::uint64_t i=0;i<ne;++i) {
        const auto key=r.get_u64();
        need(branches.at(key).finished&&std::find(ends.begin(),ends.end(),key)==ends.end(),
             "incorrect terminal source route");
        ends.push_back(key);
    }
    reservoir.restore(r);
    need(reservoir.seen()==stats.events,"checkpoint logical count mismatch");
    if (local) {
        auto relay=[](void* p,void* bytes,std::size_t n)->int {
            try { static_cast<p2c::Reader*>(p)->bytes(bytes,n); return 0; }
            catch (...) { return 1; }
        };
        local_ok(p2c_local_read(local.get(),relay,&r));
    }
}


thread_local std::string error;
Engine& as_engine(void* h) {
    need(h!=nullptr,"missing coordinator");
    return *static_cast<Engine*>(h);
}
template<class Work> int guarded(Work work) {
    try { work();error.clear();return 0; }
    catch (const std::exception& e) { error=e.what();return 1; }
    catch (...) { error="unknown P2-C coordinator exception";return 1; }
}
}
extern "C" {
static void* create_engine(const p2c_engine_config* c,const char* dir,const p2c_palette_row* p,std::size_t n,
                           double epoch_s,unsigned channels=3) {
    Engine* made=nullptr;
    guarded([&]{
        need(c&&std::isfinite(c->lx)&&std::isfinite(c->lz)&&c->lx>0.&&c->lz>0.&&
             std::isfinite(c->lx*c->lz)&&c->lx*c->lz>0.&&std::isfinite(c->rho)&&c->rho>0.&&
             std::isfinite(c->base_gap)&&c->base_gap>=1000.&&c->base_gap<=2100.&&
             std::isfinite(c->max_step_s)&&c->max_step_s>0.&&c->nx>0&&c->nx<=1024&&c->nz>0&&c->nz<=1024&&
             c->contact<=3&&c->arm<=1&&c->threads>0&&c->threads<=16&&c->local_enabled<=1&&
             std::isfinite(c->near_merge_s)&&std::isfinite(c->low_start_k)&&std::isfinite(c->low_end_k)&&
             c->reservoir_capacity>0&&c->reservoir_capacity<=100000&&std::isfinite(c->guard_s)&&c->guard_s>=0.,
             "invalid P2-C coordinator configuration");
        if (c->local_enabled)
            need(c->low_start_k>=0.&&c->low_end_k>c->low_start_k&&c->near_merge_s>0.,"invalid near/global partition");
#ifdef P2C_EPOCH_BATCHED
        need(epoch_s==0.||(std::isfinite(epoch_s)&&epoch_s>=1.e-7&&epoch_s<=1.e-3),
             "invalid fixed epoch duration");
        need(epoch_s<=.5*glass_permittivity*c->rho,"P2C_EPOCH_EXCEEDS_HALF_GLASS_TAU");
        need(channels==3||(epoch_s>0.&&channels==2),"invalid epoch width channels");
        made=new Engine(*c,dir,p,n,epoch_s,channels);
#else
        (void)epoch_s;(void)channels;
        made=new Engine(*c,dir,p,n);
#endif
    });
    return made;
}
void* p2c_engine_create(const p2c_engine_config* c,const char* dir,const p2c_palette_row* p,std::size_t n) {
    return create_engine(c,dir,p,n,0.);
}
#ifdef P2C_EPOCH_BATCHED
void* p2c_engine_create_epoch(const p2c_engine_config* c,const char* dir,const p2c_palette_row* p,
                              std::size_t n,double epoch_s) {
    if(!(epoch_s>0.)) {error="positive epoch duration required";return nullptr;}
    return create_engine(c,dir,p,n,epoch_s);
}
void* p2c_engine_create_epoch_step3(const p2c_engine_config* c,const char* dir,const p2c_palette_row* p,
                                     std::size_t n,double epoch_s,uint32_t channels) {
    if(!(epoch_s>0.)) {error="positive epoch duration required";return nullptr;}
    return create_engine(c,dir,p,n,epoch_s,channels);
}
int p2c_engine_strip_profile(void* h,double* out) {
    return guarded([&]{
        auto& e=as_engine(h);
        need(e.epoch&&out,"missing epoch outer sheet profile");
        const auto z=axis(e.c.nz,e.c.lz,.5*e.c.lz,0.);
        for(unsigned i=0;i<9;++i) {
            const auto x=axis(e.c.nx,e.c.lx,(double(i)/8.)*e.c.lx,0.);
            double bot=0.,bt=0.,top=0.,tp=0.;
            for(std::size_t m=0;m<e.modes;++m) {
                const double b=x[m/e.c.nz]*z[m%e.c.nz];
                add(bot,bt,b*e.state[m*faces]);add(top,tp,b*e.state[m*faces+faces-1]);
            }
            out[i]=bot;out[9+i]=top;
        }
    });
}
int p2c_engine_near_metrics(void* h,double* times,uint64_t* counts) {
    return guarded([&]{
        auto& e=as_engine(h);
        need(e.local&&times&&counts,"missing local response telemetry");
        local_ok(p2c_local_counts(e.local.get(),counts,times));
    });
}
int p2c_engine_epoch_metrics(void* h,double* times,uint64_t* counts) {
    return guarded([&]{
        auto& e=as_engine(h);
        need(e.epoch&&times&&counts,"missing epoch telemetry output");
        std::copy(e.epoch->timings.begin(),e.epoch->timings.end(),times);
        std::copy(e.epoch->counts.begin(),e.epoch->counts.end(),counts);
    });
}
int p2c_engine_face_charges(void* h,double* q) {
    return guarded([&]{
        auto& e=as_engine(h);
        need(q,"missing face charge output");
        Face u{},b{},diagonal{},off{},g{},go{};
        e.zero_charge(u,b);
        layer_ok(p2c_layers(0.,e.c.rho,diagonal.data(),off.data(),g.data(),go.data()));
        for(unsigned i=0;i<faces;++i) {
            double value=diagonal[i]*u[i];
            if(i) value+=off[i-1]*u[i-1];
            if(i+1<faces) value+=off[i]*u[i+1];
            q[i]=e.area*(value+b[i]);
        }
    });
}
int p2c_engine_reservoir_info(void* h,uint64_t* out) {
    return guarded([&]{
        auto& e=as_engine(h);need(out,"missing reservoir output");
        out[0]=e.reservoir.seen();out[1]=e.reservoir.samples().size();out[2]=e.reservoir.ring_size();
    });
}
#endif
void p2c_engine_destroy(void* h) { delete static_cast<Engine*>(h); }
const char* p2c_engine_error() { return error.c_str(); }
int p2c_engine_event(void* h,std::uint64_t id,double t,double x,double z,const p2c_engine_pair* fixed,p2c_engine_record* r) {
    return guarded([&]{need(r,"missing logical record output");as_engine(h).event(id,t,x,z,fixed,*r);});
}
int p2c_engine_advance(void* h,double until) {
    return guarded([&]{as_engine(h).advance(until);});
}
int p2c_engine_recover(void* h,double duration,std::uint32_t quiet_steps) {
    return guarded([&]{as_engine(h).recover(duration,quiet_steps);});
}
int p2c_engine_recover_to(void* h,double absolute_time,std::uint32_t quiet_steps) {
    return guarded([&]{as_engine(h).recover_to(absolute_time,quiet_steps);});
}
int p2c_engine_recover_refined_to(void* h,double absolute_time,std::uint32_t quiet_steps) {
    return guarded([&]{as_engine(h).recover_to(absolute_time,quiet_steps,true);});
}
int p2c_engine_measure(void* h,p2c_engine_stats* s) {
    return guarded([&]{need(s,"missing statistics output");*s=as_engine(h).stats;});
}
int p2c_engine_query(void* h,double x,double z,double* voltage) {
    return guarded([&]{as_engine(h).query(x,z,voltage);});
}
int p2c_engine_charges(void* h,double* q,double* contact,std::size_t count) {
    return guarded([&]{
        auto& e=as_engine(h);
        need(q&&(count==e.contact.size()||(!contact&&count==0)),"missing or mismatched charge extent");
#ifdef P2C_EPOCH_BATCHED
        if(e.epoch) {
            Face u{},b{};e.zero_charge(u,b);
            layer_ok(p2c_charges(e.layer.get(),u.data(),b.data(),q));
        } else
#endif
        layer_ok(p2c_charges(e.layer.get(),e.state.data(),e.body.data(),q));
        if (contact)
            for (std::size_t i=0;i<count;++i) contact[i]=e.area*e.contact[i];
    });
}
int p2c_engine_contact_count(void* h) {
    return h?static_cast<int>(static_cast<Engine*>(h)->contact.size()):-1;
}
int p2c_engine_save(void* h,p2c_engine_write fn,void* context) {
    return guarded([&]{as_engine(h).save(fn,context);});
}
int p2c_engine_restore(void* h,p2c_engine_read fn,void* context) {
    return guarded([&]{as_engine(h).restore(fn,context);});
}
}

