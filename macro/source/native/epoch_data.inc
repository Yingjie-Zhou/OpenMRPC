
/* Included inside the coordinator translation unit after SourceBank and
 * Charge. The journal owns all arrivals since the last materialized epoch.
 * An ordered contiguous list carries the cursor of each moving source. */
struct PreparedDrop { void operator()(void* p) const { p2c_prepared_destroy(p); } };
struct PendingDrop { void operator()(void* p) const { p2c_epoch_pending_destroy(p); } };
using Ports=std::array<double,4>; // first two: effective forcing; last two: gas contribution

struct EpochSource {
    uint64_t key;
    unsigned member,gap;
    const Profile* profile;
    double birth,x,z,w,sigma;
    double end=0.;
    double terminal_time() const { return end; }
};
Ports ports(const Charge& q,const Weights& kernels) {
    const auto projected=body_projection(q.gas,kernels);
    return {q.face[0]+projected[0],q.face[1]+projected[1],projected[0],projected[1]};
}
void prepare_mean_rows(Profile& p,const Weights& w) {
    if(!p.mean_rows.empty()) return;
    p.mean_rows.reserve(p.knots);
    p.mean_times.reserve(p.knots);
    for(unsigned j=0;j<p.knots;++j) {
        p.mean_rows.push_back(ports(p.charge(j),w));
        p.mean_times.push_back(p.at(j));
    }
}
Ports mean_at_cursor(const EpochSource& s,double t,unsigned a) {
    const auto& p=*s.profile;
    const double lo=s.birth+p.mean_times[a];
    Ports out=p.mean_rows[a];
    if(lo==t||a+1==p.knots) return out;
    const double u=(t-lo)/((s.birth+p.mean_times[a+1])-lo);
    for(unsigned j=0;j<out.size();++j) out[j]+=u*(p.mean_rows[a+1][j]-out[j]);
    return out;
}
Ports realized_mean(const EpochSource& s,double t) {
    if(t<s.birth) return {};
    const auto& p=*s.profile;
    if(t>s.terminal_time()) return {p.terminal[0],p.terminal[1],0.,0.};
    unsigned a=0,b=p.knots;
    while(b-a>1) {
        const unsigned m=a+(b-a)/2;
        if(s.birth+p.mean_times[m]<=t) a=m;
        else b=m;
    }
    return mean_at_cursor(s,t,a);
}
Charge realized(const EpochSource& s,double t) {
    Charge out;
    if(t<s.birth) return out;
    const auto& p=*s.profile;
    if(t>s.terminal_time()) {out.face=p.terminal;return out;}
    unsigned a=0,b=p.knots;
    while(b-a>1) {
        const unsigned m=a+(b-a)/2;
        if(s.birth+p.at(m)<=t) a=m;
        else b=m;
    }
    const double lo=s.birth+p.at(a);
    const auto first=p.charge(a);
    if(lo==t||a+1==p.knots) return first;
    const double u=(t-lo)/((s.birth+p.at(a+1))-lo);
    const auto d=difference(p.charge(a+1),first,u);
    for(unsigned i=0;i<2;++i) out.face[i]=first.face[i]+d.face[i];
    for(unsigned i=0;i<nodes;++i) out.gas[i]=first.gas[i]+d.gas[i];
    return out;
}
struct EpochData {
    const double h,lx,lz,radius=.003;
    const unsigned bx,bz,width_channels;
    uint64_t number=0;
    double start=0.,zero_time=0.;
    bool detached=false,zero_dirty=false;
    p2c::EpochGrid grid;
    std::unique_ptr<void,PreparedDrop> prepared;
    std::unique_ptr<void,PendingDrop> pending;
    std::unique_ptr<void,LayerDrop> zero_layer;
    std::vector<EpochSource> journal;
    std::vector<std::vector<std::size_t>> bins;
    struct LiveCursor { std::size_t id; unsigned knot; };
    std::vector<LiveCursor> live;
    Face endpoint{},endpoint_error{},mean{},zero_state{},gas_delta{};
    std::array<double,4> timings{};
    std::array<uint64_t,4> counts{};

    EpochData(const p2c_engine_config& c,void* layer,double dt,unsigned channels):
        h(dt),lx(c.lx),lz(c.lz),bx(unsigned(std::ceil(lx/radius))),bz(unsigned(std::ceil(lz/radius))),
        width_channels(channels),
        grid(c.nx,c.nz,c.lx,c.lz,c.local_enabled?c.low_start_k:0.,c.local_enabled?c.low_end_k:0.,probe,c.threads,channels),
        prepared(p2c_prepare_threads(layer,h,c.threads)),
        pending(c.local_enabled?p2c_epoch_pending_create(lx,lz,c.rho,radius,c.threads):nullptr),
        zero_layer(p2c_create(1,1,lx,lz,c.rho,0)),bins(std::size_t(bx)*bz) {
        layer_ok(prepared&&zero_layer?0:1);
        need(!c.local_enabled||bool(pending),"cannot build pending Green function");
    }
    double boundary() const { return double(number+1)*h; }
    unsigned ix(double x) const { return std::min(bx-1,unsigned(x/radius)); }
    unsigned iz(double z) const { return std::min(bz-1,unsigned(z/radius)); }

    void push(EpochSource b,double t) {
        const std::size_t id=journal.size();
        b.end=b.birth+b.profile->mean_times.back();
        const auto i=2*b.gap+1;
        const auto baseline=b.birth<start?realized_mean(b,start):Ports{};
        for(unsigned side=0;side<2;++side)
            add(endpoint[i+side],endpoint_error[i+side],b.w*(b.profile->terminal[side]-baseline[side]));
        if(b.terminal_time()>=t) live.push_back({id,0});
        bins[std::size_t(ix(b.x))*bz+iz(b.z)].push_back(id);
        journal.push_back(b);
        zero_dirty=true;
    }
    void reset_index() {
        journal.clear();
        for(auto& box:bins) box.clear();
        live.clear();
        endpoint={};endpoint_error={};mean={};gas_delta={};zero_dirty=false;
    }
    void update_zero(double t,double area,const Face& body) {
        if(t==zero_time&&!zero_dirty) return;
        Face desired=endpoint,carry=endpoint_error,gas{},gas_err{};
        std::size_t keep=0;
        for(auto entry:live) {
            const auto& src=journal[entry.id];
            if(t>src.end) continue;
            const auto& ages=src.profile->mean_times;
            while(entry.knot+1<ages.size()&&src.birth+ages[entry.knot+1]<=t)
                ++entry.knot;
            live[keep++]=entry;
            const auto q=mean_at_cursor(src,t,entry.knot);
            const auto i=2*src.gap+1;
            for(unsigned k=0;k<2;++k) {
                add(desired[i+k],carry[i+k],src.w*(q[k]-src.profile->terminal[k]));
                add(gas[i+k],gas_err[i+k],-src.w*q[2+k]/area);
            }
            ++counts[3];
        }
        live.resize(keep);
        for(unsigned i=0;i<faces;++i) gas_delta[i]=gas[i]-body[i];
        Face forcing{},next{};
        const double dt=t-zero_time;
        need(dt>=0.,"zero mode clock order");
        for(unsigned i=0;i<faces;++i)
            forcing[i]=(desired[i]-mean[i])/(area*(dt>0.?dt:1.));
        if(dt>0.) {
            layer_ok(p2c_step(zero_layer.get(),dt,zero_state.data(),nullptr,nullptr,nullptr,
                       forcing.data(),forcing.data(),forcing.data(),nullptr,nullptr,next.data(),nullptr));
            zero_state=next;
        } else if(desired!=mean) {
            layer_ok(p2c_solve(zero_layer.get(),1.,0.,forcing.data(),nullptr,next.data(),nullptr));
            for(unsigned i=0;i<faces;++i) zero_state[i]+=next[i];
        }
        mean=desired;zero_time=t;zero_dirty=false;
    }
    void observe(double t,double x,double z,double* values) {
        if(!pending||journal.empty()) return;
        need(p2c_epoch_pending_remove_dc(pending.get(),mean.data(),values)==0,
             "pending rectangle DC removal");
        const unsigned x0=ix(x),z0=iz(z);
        const unsigned hi_x=std::min(x0+1,bx-1),hi_z=std::min(z0+1,bz-1);
        for(unsigned i=x0?x0-1:0;i<=hi_x;++i)
        for(unsigned j=z0?z0-1:0;j<=hi_z;++j)
        for(const auto id:bins[std::size_t(i)*bz+j]) {
            const auto& src=journal[id];
            const double dx=x-src.x,dz=z-src.z;
            if(dx*dx+dz*dz>=radius*radius) continue;
            const auto q=realized_mean(src,t);
            const auto prev=src.birth<start?realized_mean(src,start):Ports{};
            // Resolve still-open histories by their exact cumulative charges.
            // Represent interval forcing by one Green response at its
            // midpoint age; this is verified against EXACT_KNOT, not assumed.
            const double first=std::max(start,src.birth);
            const double end=std::max(first,std::min(t,src.terminal_time()));
            const double age=std::max(0.,t-(first+.5*(end-first)));
            need(p2c_epoch_pending_add(pending.get(),src.x,src.z,x,z,src.gap,
                 std::hypot(src.sigma,probe),age,src.w*(q[0]-prev[0]),src.w*(q[1]-prev[1]),values)==0,
                 "pending response rejected an in-domain source");
        }
    }
};

