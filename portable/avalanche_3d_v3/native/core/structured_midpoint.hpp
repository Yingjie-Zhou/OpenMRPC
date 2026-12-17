#pragma once

#include "p3_compact_monotone_fv_v01.hpp"

namespace p1v02 {
using Counts = std::vector<double>;

struct IndexBox {
  std::array<std::size_t,3> lo, hi;
  bool empty = true;

  explicit IndexBox(const std::array<std::size_t,3>& dims) : lo(dims), hi{} {}

  void include(std::size_t i, std::size_t j, std::size_t k) {
    const std::array<std::size_t,3> p{i,j,k};
    for (unsigned a=0; a<3; ++a) {
      lo[a] = std::min(lo[a],p[a]);
      hi[a] = std::max(hi[a],p[a]+1);
    }
    empty = false;
  }

  void pad(const std::array<std::size_t,3>& dims, std::size_t layers=1) {
    if (empty) return;
    for (unsigned a=0; a<3; ++a) {
      lo[a] -= std::min(layers,lo[a]);
      hi[a] += std::min(layers,dims[a]-hi[a]);
    }
  }

  bool contains(const IndexBox& other) const {
    if (other.empty) return true;
    if (empty) return false;
    for (unsigned a=0; a<3; ++a)
      if (other.lo[a]<lo[a] || other.hi[a]>hi[a]) return false;
    return true;
  }

  void unite(const IndexBox& other) {
    if (other.empty) return;
    for (unsigned a=0; a<3; ++a) {
      lo[a]=std::min(lo[a],other.lo[a]);
      hi[a]=std::max(hi[a],other.hi[a]);
    }
    empty=false;
  }

};

struct StencilGrid {
  const p1ion::Geometry* geometry = nullptr;
  std::array<std::size_t,3> dims{}, stride{};
  std::array<double,3> pitch{};
  std::array<Counts,3> width, edge;
  Counts zcentre;

  template<class Visit>
  void cells(const IndexBox& box, Visit&& visit) const {
    if (box.empty) return;
    for (std::size_t k=box.lo[2]; k<box.hi[2]; ++k)
      for (std::size_t j=box.lo[1]; j<box.hi[1]; ++j)
        for (std::size_t i=box.lo[0], q=k*stride[2]+j*stride[1]+i; i<box.hi[0]; ++i,++q)
          visit(q,std::array<std::size_t,3>{i,j,k});
  }

  IndexBox domain() const {
    IndexBox b(dims);
    b.lo = {};
    b.hi = dims;
    b.empty = false;
    return b;
  }

  IndexBox support(const Counts& a, const Counts* b=nullptr) const {
    IndexBox box(dims);
    cells(domain(),[&](std::size_t q, const std::array<std::size_t,3>& p) {
      if (a[q]!=0. || (b && (*b)[q]!=0.)) box.include(p[0],p[1],p[2]);
    });
    return box;
  }

  p1::Status bind(const p1ion::Geometry& g) {
    if (g.axisymmetric_RZ || g.nx<2 || g.ny<2 || g.nz<2 ||
        g.volume_m3.size()!=g.nx*g.ny*g.nz)
      return p1::Status::invalid_layout;
    if (&g==geometry && dims==std::array<std::size_t,3>{g.nx,g.ny,g.nz} &&
        edge[0]==g.x_faces_m && edge[1]==g.y_faces_m && edge[2]==g.z_faces_m)
      return p1::Status::ok;
    geometry=nullptr;
    dims={g.nx,g.ny,g.nz};
    stride={1,g.nx,g.nx*g.ny};
    const std::vector<double>* src[3]={&g.x_faces_m,&g.y_faces_m,&g.z_faces_m};
    for (unsigned a=0; a<3; ++a) {
      if (src[a]->size()!=dims[a]+1) return p1::Status::invalid_layout;
      edge[a]=*src[a];
      pitch[a]=(edge[a].back()-edge[a].front())/double(dims[a]);
      if (!std::isfinite(pitch[a]) || !(pitch[a]>0.)) return p1::Status::invalid_layout;
      width[a].resize(dims[a]);
      for (std::size_t j=0; j<dims[a]; ++j) {
        const double low=edge[a][j], high=edge[a][j+1], w=high-low;
        const double e=std::numeric_limits<double>::epsilon();
        if (!std::isfinite(low) || !std::isfinite(high) || !(w>0.) ||
            std::abs(w-pitch[a])>std::max(64.*e*pitch[a],8.*e*std::max(std::abs(low),std::abs(high))))
          return p1::Status::unsupported_field;
        width[a][j]=w;
      }
    }
    zcentre.resize(g.nz);
    for (std::size_t k=0; k<g.nz; ++k) zcentre[k]=.5*(edge[2][k]+edge[2][k+1]);
    bool valid=true;
    cells(domain(),[&](std::size_t q, const std::array<std::size_t,3>& p) {
      const double volume=(width[0][p[0]]*width[1][p[1]])*width[2][p[2]];
      valid &= std::isfinite(volume) && volume>0. && volume==g.volume_m3[q];
    });
    if (!valid) return p1::Status::invalid_layout;
    geometry=&g;
    return p1::Status::ok;
  }

  double area(unsigned a, const std::array<std::size_t,3>& p) const {
    if(a==0) return width[1][p[1]]*width[2][p[2]];
    if(a==1) return width[0][p[0]]*width[2][p[2]];
    return width[0][p[0]]*width[1][p[1]];
  }

  std::size_t patch(unsigned a, const std::array<std::size_t,3>& p) const {
    if (a==0) return p[2]*dims[1]+p[1];
    if (a==1) return p[2]*dims[0]+p[0];
    return p[1]*dims[0]+p[0];
  }

  std::array<bool,6> walls(const std::array<std::size_t,3>& p) const {
    return {p[0]==0,p[0]+1==dims[0],p[1]==0,p[1]+1==dims[1],p[2]==0,p[2]+1==dims[2]};
  }
};

struct DiffusionTensorSoA {
  std::array<Counts,6> coordinate;

  void resize(std::size_t n) {
    for (auto& component:coordinate) component.resize(n);
  }

  std::size_t size() const { return coordinate[0].size(); }

  void set(std::size_t q, const p1compact::Tensor& d) {
    coordinate[0][q]=d.xx; coordinate[1][q]=d.yy; coordinate[2][q]=d.zz;
    coordinate[3][q]=d.xy; coordinate[4][q]=d.xz; coordinate[5][q]=d.yz;
  }

  p1compact::Tensor get(std::size_t q) const {
    return {coordinate[0][q],coordinate[1][q],coordinate[2][q],
            coordinate[3][q],coordinate[4][q],coordinate[5][q]};
  }
};

struct StructuredDiffusion {
  struct Axis {
    Counts forward, backward;
    void size(std::size_t n) {
      forward.resize(n);backward.resize(n);
    }
  };
  std::array<Axis,3> axes;
  Counts wall_by_cell, oldrho, rho, mid, rhs, diag, inv_diag, linear, raw;
  std::array<Counts,6> wall_rate;
  const std::vector<p1compact::Tensor>* tensor=nullptr;
  const DiffusionTensorSoA* soa=nullptr;
  IndexBox output_support{std::array<std::size_t,3>{}};
  double last_dust_clipped_fraction=0.;
  double last_dust_represented_increase_fraction=0.;
  double last_dust_compensation_roundoff_fraction=0.;
  double last_dust_relative_z_moment=0.;
  double last_active_box_cell_fraction=0.;
  p1compact::BoundaryTensorTrace trace{};
  IndexBox valid{std::array<std::size_t,3>{}}, base{std::array<std::size_t,3>{}};
  IndexBox footprint{std::array<std::size_t,3>{}};
  std::array<std::size_t,3> density_shape{};
  bool partial=false;
  double rate_bound=0.;

  static double component(const p1compact::Tensor& d, unsigned a, unsigned b) {
    if (a>b) std::swap(a,b);
    if (a==0) return b==0 ? d.xx : (b==1 ? d.xy : d.xz);
    if (a==1) return b==1 ? d.yy : d.yz;
    return d.zz;
  }

  static std::array<unsigned,2> transverse(unsigned a) {
    if (a==0) return {1,2};
    if (a==1) return {0,2};
    return {0,1};
  }

  IndexBox face_owners(const IndexBox& box, unsigned axis, bool touching) const {
    auto owner=box;
    if (!owner.empty) {
      if (touching && owner.lo[axis]) --owner.lo[axis];
      owner.hi[axis]=std::min(owner.hi[axis],valid.hi[axis]-1);
      owner.empty=owner.lo[axis]>=owner.hi[axis];
    }
    return owner;
  }

  template<class Visit>
  void faces(const StencilGrid& g, const IndexBox& box, bool touching, Visit&& visit) const {
    for (unsigned a=0; a<3; ++a) {
      const auto step=g.stride[a];
      g.cells(face_owners(box,a,touching),[&](std::size_t q,const std::array<std::size_t,3>& p) {
        visit(a,q,q+step,p);
      });
    }
  }

  template<class Visit>
  void boundary(const StencilGrid& g, const IndexBox& box, Visit&& visit) const {
    if (box.empty) return;
    for (unsigned a=0; a<3; ++a)
      for (unsigned side=0; side<2; ++side) {
        const auto coordinate=side ? g.dims[a]-1 : 0;
        if (coordinate<box.lo[a] || coordinate>=box.hi[a]) continue;
        auto b=box;
        b.lo[a]=coordinate;
        b.hi[a]=coordinate+1;
        g.cells(b,[&](std::size_t q,const std::array<std::size_t,3>& p) {
          visit(a,side,q,p,g.patch(a,p));
        });
      }
  }

  // Walk disjoint slabs of an enclosing box minus an interior box.
  template<class Visit>
  static void new_slabs(IndexBox box, const IndexBox& inner, Visit&& visit) {
    if (inner.empty) { visit(box); return; }
    for (unsigned a=0; a<3; ++a) {
      if (box.lo[a]<inner.lo[a]) {
        auto slab=box;
        slab.hi[a]=inner.lo[a];
        visit(slab);
        box.lo[a]=inner.lo[a];
      }
      if (box.hi[a]>inner.hi[a]) {
        auto slab=box;
        slab.lo[a]=inner.hi[a];
        visit(slab);
        box.hi[a]=inner.hi[a];
      }
    }
  }

  p1::Status prepare(const StencilGrid& g, const std::vector<p1compact::Tensor>& D,
                     const p1compact::BoundaryTensorTrace& input_trace,
                     const IndexBox* supplied=nullptr, double global_rate_bound=0.) {
    tensor=&D;soa=nullptr;
    const auto status=prepare_storage(g,D.size(),input_trace,supplied,global_rate_bound);
    if (status!=p1::Status::ok) tensor=nullptr;
    return status;
  }

  p1::Status prepare(const StencilGrid& g, const DiffusionTensorSoA& D,
                     const p1compact::BoundaryTensorTrace& input_trace,
                     const IndexBox* supplied=nullptr, double global_rate_bound=0.) {
    tensor=nullptr;soa=&D;
    const auto status=prepare_storage(g,D.size(),input_trace,supplied,global_rate_bound);
    if (status!=p1::Status::ok) soa=nullptr;
    return status;
  }

  p1::Status prepare_storage(const StencilGrid& g, std::size_t tensor_size,
                             const p1compact::BoundaryTensorTrace& input_trace,
                             const IndexBox* supplied, double global_rate_bound) {
    const auto n=g.geometry->volume_m3.size();
    if (tensor_size!=n || !input_trace.field_epoch || !input_trace.source_epoch ||
        (!input_trace.normal_by_face && (!input_trace.context || !input_trace.evaluate)))
      return p1::Status::invalid_layout;
    auto domain=g.domain();
    valid=supplied?*supplied:domain;
    if (valid.empty || !domain.contains(valid)) return p1::Status::invalid_layout;
    for (unsigned a=0; a<3; ++a)
      if (valid.lo[a]>=valid.hi[a]) return p1::Status::invalid_layout;
    partial=!valid.contains(domain);
    if (partial && (!std::isfinite(global_rate_bound) || !(global_rate_bound>0.)))
      return p1::Status::not_ready;
    trace=input_trace;
    base=IndexBox(g.dims);
    // Incoming densities from a prior call never participate in this solve.
    if (density_shape!=g.dims) {
      density_shape=g.dims;
      oldrho.assign(n,0.);rho.assign(n,0.);mid.assign(n,0.);linear.assign(n,0.);
      footprint=IndexBox(g.dims);
    }
    for (auto& a:axes) a.size(n);
    rhs.resize(n);diag.resize(n);inv_diag.resize(n);
    raw.resize(n);wall_by_cell.resize(n);
    for (unsigned a=0; a<3; ++a) {
      const auto nfaces=n/g.dims[a];
      for (unsigned f=2*a; f<2*a+2; ++f) {
        wall_rate[f].resize(nfaces);
        if (trace.normal_by_face && (*trace.normal_by_face)[f].size()!=nfaces)
          return p1::Status::invalid_layout;
      }
    }
    rate_bound=global_rate_bound;
    // For complete inputs preserve validation and the legacy substep rule.
    // A cheap upper bound need only prove a single substep. In all ambiguous
    // cases solve() computes the original global cap in the original order.
    bool good=true;
    double dmax=0.;
    g.cells(valid,[&](std::size_t q,const std::array<std::size_t,3>&) {
      const auto d=soa?soa->get(q):(*tensor)[q];
      good &= p1compact::spd(d);
      dmax=std::max({dmax,d.xx,d.yy,d.zz});
    });
    if (!good) return p1::Status::invalid_layout;
    if (partial) return p1::Status::ok;
    rate_bound=std::numeric_limits<double>::infinity();
    if (trace.normal_by_face) {
      double bound=0.;
      for (unsigned a=0; a<3; ++a) {
        double wall_max=0.;
        for (unsigned side=0; side<2; ++side)
          for (double x:(*trace.normal_by_face)[2*a+side]) {
            if (!std::isfinite(x) || !(x>0.)) return p1::Status::nonfinite;
            wall_max=std::max(wall_max,x);
          }
        const auto w=*std::min_element(g.width[a].begin(),g.width[a].end());
        bound += 64.*dmax/(w*g.pitch[a])+4.*wall_max/(w*w);
      }
      // Padding covers rounding in area, volume and face averaging.
      if (std::isfinite(bound) && bound>0.) rate_bound=bound*(1.+64.*std::numeric_limits<double>::epsilon());
    }
    return p1::Status::ok;
  }

  p1::Status ensure_walls(const StencilGrid& g, IndexBox box) {
    if (base.contains(box)) return p1::Status::ok;
    if (!valid.contains(box)) return p1::Status::not_ready;
    box.unite(base);
    auto status=p1::Status::ok;
    new_slabs(box,base,[&](const IndexBox& slab) {
      if (status!=p1::Status::ok) return;
      g.cells(slab,[&](std::size_t q,const std::array<std::size_t,3>&) {wall_by_cell[q]=0.;});
      boundary(g,slab,[&](unsigned a,unsigned side,std::size_t q,const std::array<std::size_t,3>& p,std::size_t patch) {
        if (status!=p1::Status::ok) return;
        const auto face=2*a+side;
        double normal;
        if (trace.normal_by_face) normal=(*trace.normal_by_face)[face][patch];
        else {
          std::array<double,3> point{};
          for (unsigned b=0; b<3; ++b) point[b]=.5*(g.edge[b][p[b]]+g.edge[b][p[b]+1]);
          point[a]=side?g.edge[a].back():g.edge[a].front();
          p1compact::Tensor d;
          std::uint64_t fe=0,se=0;
          status=trace.evaluate(trace.context,face,{point[0],point[1],point[2]},
                                trace.field_epoch,trace.source_epoch,&d,&fe,&se);
          if (status!=p1::Status::ok) return;
          if (fe!=trace.field_epoch || se!=trace.source_epoch || !p1compact::spd(d)) {
            status=p1::Status::invalid_layout;
            return;
          }
          normal=component(d,a,a);
        }
        const double conductance=g.area(a,p)*normal/(.5*g.width[a][p[a]]);
        if (!std::isfinite(conductance) || !(conductance>0.)) {status=p1::Status::nonfinite;return;}
        wall_rate[face][patch]=conductance;
        wall_by_cell[q]+=conductance;
      });
    });
    if (status==p1::Status::ok) base=box;
    return status;
  }

  p1::Status cycles_for(const StencilGrid& g, double dt, std::size_t& result) {
    if (dt*rate_bound<=1.8) {result=1;return p1::Status::ok;}
    if (partial) return p1::Status::not_ready;
    const auto volume=g.geometry->volume_m3.data();
    const auto domain=g.domain();
    const auto status=ensure_walls(g,domain);
    if (status!=p1::Status::ok) return status;
    std::fill(raw.begin(),raw.end(),0.);
    bool finite=true;
    faces(g,domain,false,[&](unsigned a,std::size_t q,std::size_t r,const std::array<std::size_t,3>& p) {
      const double cap=32.*face_normal(g,a,q,r,p);
      finite &= std::isfinite(cap) && cap>0.;
      raw[q]+=cap;raw[r]+=cap;
    });
    if (!finite) return p1::Status::nonfinite;
    double legacy=0.;
    for (std::size_t q=0; q<raw.size(); ++q)
      legacy=std::max(legacy,(raw[q]+wall_by_cell[q])/volume[q]);
    const double cycles=std::max(1.,std::ceil(dt*legacy/1.8));
    if (!std::isfinite(cycles) || cycles>1000000.)
      return stop(p1::Status::resource_stop,StopReason::fv_solver,"structured_midpoint/subcycle_cap");
    result=std::size_t(cycles);
    return p1::Status::ok;
  }

  double face_component(std::size_t q, std::size_t r, unsigned a, unsigned b) const {
    if (soa) {
      constexpr unsigned index[3][3]={{0,3,4},{3,1,5},{4,5,2}};
      const auto& data=soa->coordinate[index[a][b]];
      return .5*(data[q]+data[r]);
    }
    return .5*(component((*tensor)[q],a,b)+component((*tensor)[r],a,b));
  }

  double face_normal(const StencilGrid& g,unsigned a,std::size_t q,std::size_t r,
                     const std::array<std::size_t,3>& p) const {
    return g.area(a,p)*face_component(q,r,a,a)/g.pitch[a];
  }

  double gradient(const StencilGrid& g, const Counts& v, std::size_t q, std::size_t r,
                  unsigned b, const std::array<std::size_t,3>& index) const {
    const auto s=g.stride[b];
    if(index[b]==0) return (.5*(v[q+s]+v[r+s])+3.*(.5*(v[q]+v[r])))/(3.*g.pitch[b]);
    if(index[b]+1==g.dims[b]) return -(.5*(v[q-s]+v[r-s])+3.*(.5*(v[q]+v[r])))/(3.*g.pitch[b]);
    return (.5*(v[q+s]+v[r+s])-.5*(v[q-s]+v[r-s]))/(2.*g.pitch[b]);
  }

  bool rates(const StencilGrid& g,unsigned a,std::size_t q,std::size_t r,
             const std::array<std::size_t,3>& index,double& f,double& b,
             p1compact::Diagnostics& observed) const {
    const double area=g.area(a,index);
    f=b=area*face_component(q,r,a,a)/g.pitch[a];
    if (!std::isfinite(f) || !(f>0.)) return false;
    // At a doubly zero face the donor is absent and both reconstructed
    // rates equal T regardless of neighboring transverse density.
    if(mid[q]==0. && mid[r]==0.) return true;
    const auto t=transverse(a);
    const double cross1=-area*face_component(q,r,a,t[0]);
    const double cross2=-area*face_component(q,r,a,t[1]);
    if (cross1==0. && cross2==0.) return true;
    const double cross=(cross1==0.?0.:cross1*gradient(g,mid,q,r,t[0],index))+
                       (cross2==0.?0.:cross2*gradient(g,mid,q,r,t[1],index));
    if(!std::isfinite(cross)) return false;
    if(cross==0.) return true;
    const bool positive=cross>0.;
    const double demand=std::abs(cross), donor=positive?mid[q]:mid[r], receiver=positive?mid[r]:mid[q];
    const double capacity=f*receiver;
    if(!p1compact::finite_nonnegative(capacity)) return false;
    const double delta=std::min(demand,capacity), remaining=demand-delta;
    const double receiving=receiver>0.?(delta==capacity?0.:f-delta/receiver):f;
    if(!p1compact::finite_nonnegative(receiving) || !p1compact::finite_nonnegative(remaining)) return false;
    double donating=f;
    if(remaining>0.) {
      if(donor==0.) ++observed.limited_zero_front_faces;
      else {
        const double cap=32.*f, addition=remaining/donor;
        if(!std::isfinite(cap)) return false;
        if(!std::isfinite(addition)||addition>cap-f) {donating=cap;++observed.limited_ratio_cap_faces;}
        else donating=f+addition;
      }
    }
    if(positive) {f=donating;b=receiving;}
    else {f=receiving;b=donating;}
    return true;
  }

  double incoming(const StencilGrid& g,std::size_t q,const std::array<std::size_t,3>& p) const {
    double value=0.;
    for(unsigned a=0; a<3; ++a) {
      const auto s=g.stride[a];
      if(p[a]) value+=axes[a].forward[q-s]*linear[q-s];
      if(p[a]+1<g.dims[a]) value+=axes[a].backward[q]*linear[q+s];
    }
    return value;
  }

  double incoming_interior(std::size_t q, std::size_t sy, std::size_t sz) const {
    double value=0.;
    value+=axes[0].forward[q-1]*linear[q-1];
    value+=axes[0].backward[q]*linear[q+1];
    value+=axes[1].forward[q-sy]*linear[q-sy];
    value+=axes[1].backward[q]*linear[q+sy];
    value+=axes[2].forward[q-sz]*linear[q-sz];
    value+=axes[2].backward[q]*linear[q+sz];
    return value;
  }

  template<class Update>
  void colour_rows(const StencilGrid& g, const IndexBox& b, unsigned colour, Update&& update) {
    const auto sy=g.stride[1],sz=g.stride[2];
    for (std::size_t k=b.lo[2]; k<b.hi[2]; ++k)
      for (std::size_t j=b.lo[1]; j<b.hi[1]; ++j) {
        const auto row=k*sz+j*sy;
        auto i=b.lo[0]+((b.lo[0]+j+k+colour)&1);
        if (j==0 || j+1==g.dims[1] || k==0 || k+1==g.dims[2]) {
          for (; i<b.hi[0]; i+=2) update(row+i,i,j,k,incoming(g,row+i,{i,j,k}));
          continue;
        }
        if (i==0 && i<b.hi[0]) {
          update(row,i,j,k,incoming(g,row,{i,j,k}));
          i+=2;
        }
        const auto interior_end=std::min(b.hi[0],g.dims[0]-1);
        for (; i<interior_end; i+=2) update(row+i,i,j,k,incoming_interior(row+i,sy,sz));
        if (i<b.hi[0]) update(row+i,i,j,k,incoming(g,row+i,{i,j,k}));
      }
  }

  p1::Status solve(const StencilGrid& g, const Counts& N,double dt,p1compact::Step& result,
                   p1compact::Diagnostics& observed,p1compact::RuntimeGuard guard,
                   const IndexBox* trusted_support=nullptr,Counts* private_copy=nullptr);
};

inline p1::Status StructuredDiffusion::solve(const StencilGrid& g,const Counts& N,double dt,
    p1compact::Step& output,p1compact::Diagnostics& observed,p1compact::RuntimeGuard guard,
    const IndexBox* trusted_support,Counts* private_copy) {
  const auto& volume=g.geometry->volume_m3;
  const auto n=volume.size();
  if ((!tensor && !soa) || N.size()!=n || !p1compact::finite_nonnegative(dt))
    return p1::Status::invalid_layout;
  const auto domain=g.domain();
  const auto input=trusted_support?*trusted_support:domain;
  if (!domain.contains(input)) return p1::Status::invalid_layout;
  if (!input.empty)
    for (unsigned a=0; a<3; ++a)
      if (input.lo[a]>=input.hi[a]) return p1::Status::invalid_layout;
  p1compact::Sum initial;
  IndexBox state(g.dims);
  bool valid_counts=true;
  // Trusted callers carry the proven support of the preceding operation.
  // Old callers without a support box still receive full input validation.
  g.cells(input,[&](std::size_t q,const std::array<std::size_t,3>& p) {
    const double count=N[q];
    valid_counts &= p1compact::finite_nonnegative(count);
    initial.add(count);
    if (count!=0.) state.include(p[0],p[1],p[2]);
  });
  if (!valid_counts) return p1::Status::negative_population;
  p1compact::Step result;
  if(private_copy){
      if(private_copy!=&N)return p1::Status::invalid_layout;
      result.counts.swap(*private_copy);
    }else result.counts=N;
  result.bottom_n.assign(g.dims[0]*g.dims[1],0.);
  result.top_n=result.bottom_n;
  observed=p1compact::Diagnostics{};
  observed.nonlinear_equation_relative_residual=0.;
  observed.frozen_reconstructed_matrix_relative_residual=0.;
  auto report_support=[&](const IndexBox& b) {
    output_support=b;
    std::size_t cells=b.empty?0:1;
    for (unsigned a=0; a<3 && !b.empty; ++a) cells*=b.hi[a]-b.lo[a];
    last_active_box_cell_fraction=double(cells)/double(n);
  };
  if (dt==0. || state.empty) {
    report_support(state);
    last_dust_clipped_fraction=last_dust_represented_increase_fraction=0.;
    last_dust_compensation_roundoff_fraction=last_dust_relative_z_moment=0.;
    result.diagnostics=observed;
    output=std::move(result);
    return p1::Status::ok;
  }
  if (!valid.contains(state)) return p1::Status::not_ready;
  if (!std::isfinite(initial.v) || !(initial.v>0.)) return p1::Status::nonfinite;
  const double dust_floor=1.e-22*(initial.v/double(n));
  std::size_t cycles=0;
  auto status=cycles_for(g,dt,cycles);
  if (status!=p1::Status::ok) return status;

  // Densities outside this call's touched region are exactly zero. Keep the
  // footprint through errors too, since a retry can reuse this workspace.
  g.cells(footprint,[&](std::size_t q,const std::array<std::size_t,3>&) {oldrho[q]=rho[q]=mid[q]=linear[q]=0.;});
  footprint=state;
  double elapsed=0.;
  for (std::size_t sub=0; sub<cycles; ++sub) {
    const double target=sub+1==cycles?dt:dt*double(sub+1)/double(cycles);
    const double h=target-elapsed,half=.5*h;
    p1compact::Sum mass;
    bool good=true;
    g.cells(state,[&](std::size_t q,const std::array<std::size_t,3>&) {
      mass.add(result.counts[q]);
      oldrho[q]=rho[q]=result.counts[q]/volume[q];
      mid[q]=.5*oldrho[q]+.5*rho[q];
      good &= p1compact::finite_nonnegative(rho[q]);
    });
    if (!good) return p1::Status::nonfinite;
    if (!(h>0.) || !std::isfinite(mass.v) || !(mass.v>0.)) return p1::Status::invalid_layout;
    bool accepted=false;
    IndexBox rate_rows(g.dims);
    p1compact::Diagnostics rate_counts;
    for (unsigned outer=0; outer<64; ++outer) {
      observed.picard_iterations=std::max<std::uint64_t>(observed.picard_iterations,outer+1);
      if (guard.keep_running && !guard.keep_running(guard.context))
        return stop(p1::Status::resource_stop,StopReason::wall_budget,"structured_midpoint/Picard_wall",outer);
      g.cells(state,[&](std::size_t q,const std::array<std::size_t,3>&) { linear[q]=rho[q]; });
      IndexBox matrix(g.dims);
      double stiffness=0.;
      const auto ensure_matrix=[&](const IndexBox& needed) {
        if (matrix.contains(needed)) return p1::Status::ok;
        auto rows=needed;
        rows.unite(matrix);
        for (unsigned a=0; a<3; ++a) {
          if (rows.lo[a] < valid.lo[a]+(valid.lo[a]!=0) ||
              rows.hi[a] > valid.hi[a]-(valid.hi[a]!=g.dims[a]))
            return p1::Status::not_ready;
        }
        auto code=ensure_walls(g,rows);
        if (code!=p1::Status::ok) return code;
        auto wanted_rates=rows;
        wanted_rates.unite(rate_rows);
        bool ok=true;
        for (unsigned a=0; a<3; ++a) {
          const auto step=g.stride[a];
          const auto prior=face_owners(rate_rows,a,true);
          const auto want=face_owners(wanted_rates,a,true);
          new_slabs(want,prior,[&](const IndexBox& slab) {
            g.cells(slab,[&](std::size_t q,const std::array<std::size_t,3>& p) {
              double f=0.,b=0.;
              ok &= rates(g,a,q,q+step,p,f,b,rate_counts);
              axes[a].forward[q]=half*f;
              axes[a].backward[q]=half*b;
            });
          });
        }
        if (!ok) return p1::Status::nonfinite;
        rate_rows=wanted_rates;
        new_slabs(rows,matrix,[&](const IndexBox& slab) {
          g.cells(slab,[&](std::size_t q,const std::array<std::size_t,3>& p) {
            double diagonal=volume[q],right=result.counts[q];
            for (unsigned a=0; a<3; ++a) {
              const auto step=g.stride[a];
              const auto& ax=axes[a];
              if (p[a]) {
                const auto left=q-step;
                diagonal+=ax.backward[left];
                right+=ax.forward[left]*oldrho[left]-ax.backward[left]*oldrho[q];
              }
              if (p[a]+1<g.dims[a]) {
                diagonal+=ax.forward[q];
                right-=ax.forward[q]*oldrho[q]-ax.backward[q]*oldrho[q+step];
              }
            }
            const double loss=half*wall_by_cell[q];
            diagonal+=loss;
            right-=loss*oldrho[q];
            diag[q]=diagonal;
            rhs[q]=right;
            inv_diag[q]=1./diagonal;
            if (h>=5e-11) stiffness=std::max(stiffness,1.-volume[q]*inv_diag[q]);
            ok &= std::isfinite(diagonal) && diagonal>0. && std::isfinite(inv_diag[q]) &&
                  p1compact::finite_nonnegative(right);
          });
        });
        if (!ok) return p1::Status::negative_population;
        matrix=rows;
        return p1::Status::ok;
      };

      auto rhs_box=state;
      rhs_box.pad(g.dims);
      status=ensure_matrix(rhs_box);
      if (status!=p1::Status::ok) return status;
      auto active=state;
      g.cells(rhs_box,[&](std::size_t q,const std::array<std::size_t,3>& p) {
        if (rhs[q]>0. && rhs[q]>=dust_floor) active.include(p[0],p[1],p[2]);
      });
      // Near-diagonal tail steps converge faster without relaxation.
      const bool stiff=h>=5e-11 && stiffness>=.10;
      double omega=stiff?1.35:1.;
      bool solved=false;
      for (unsigned sweep=0; sweep<512; ++sweep) {
        if ((sweep%8)==0 && guard.keep_running && !guard.keep_running(guard.context))
          return stop(p1::Status::resource_stop,StopReason::wall_budget,"structured_midpoint/linear_wall",sweep);
        ++observed.linear_iterations;
        for (unsigned colour=0; colour<2; ++colour) {
          auto shell=active;
          shell.pad(g.dims);
          status=ensure_matrix(shell);
          if (status!=p1::Status::ok) return status;
          auto expanded=active;
          bool reject_sor=false,valid_shell=true;
          const auto sweep_colour=[&](bool relax) {
            colour_rows(g,active,colour,[&](std::size_t q,std::size_t,std::size_t,std::size_t,double incoming_n) {
              const double gs=(rhs[q]+incoming_n)*inv_diag[q];
              if (relax) {
                const double trial=gs+(omega-1.)*(gs-linear[q]);
                if (p1compact::finite_nonnegative(trial)) {
                  linear[q]=trial;
                  return;
                }
                reject_sor=true;
              }
              linear[q]=gs;
            });
            new_slabs(shell,active,[&](const IndexBox& slab) {
              colour_rows(g,slab,colour,[&](std::size_t q,std::size_t i,std::size_t j,std::size_t k,double incoming_n) {
                const double candidate=(rhs[q]+incoming_n)*inv_diag[q];
                const double count=candidate*volume[q];
                valid_shell &= p1compact::finite_nonnegative(count);
                if (count>0. && count>=dust_floor) {
                  linear[q]=candidate;
                  expanded.include(i,j,k);
                } else linear[q]=0.;
              });
            });
          };
          sweep_colour(omega>1.);
          if (reject_sor) omega=1.;
          active=expanded;
          footprint.unite(active);
          if (!valid_shell) return p1::Status::nonfinite;
        }
        const unsigned cadence=stiff?4:2;
        if ((sweep+1)%cadence && sweep+1<512) continue;
        auto residual_box=active;
        residual_box.pad(g.dims);
        status=ensure_matrix(residual_box);
        if (status!=p1::Status::ok) return status;
        p1compact::Sum residual;
        // Include the full face halo, including rows that failed the support
        // floor. No omitted RHS or boundary flux is dropped from this test.
        g.cells(residual_box,[&](std::size_t q,const std::array<std::size_t,3>& p) {
          residual.add(std::abs(diag[q]*linear[q]-rhs[q]-incoming(g,q,p)));
        });
        const double relative=residual.v/mass.v;
        if (!std::isfinite(relative)) return p1::Status::nonfinite;
        if (relative<=1e-14) {
          observed.frozen_reconstructed_matrix_relative_residual=
            std::max(observed.frozen_reconstructed_matrix_relative_residual,relative);
          solved=true;
          break;
        }
      }
      if (!solved)
        return stop(p1::Status::partial_unresolved,StopReason::fv_solver,"structured_midpoint/linear_iteration_limit",512);
      observed.limited_zero_front_faces+=rate_counts.limited_zero_front_faces;
      observed.limited_ratio_cap_faces+=rate_counts.limited_ratio_cap_faces;
      rho.swap(linear);
      state.unite(active);
      auto outflow=state;
      outflow.pad(g.dims);
      status=ensure_walls(g,outflow);
      if (status!=p1::Status::ok) return status;
      bool ok=true;
      g.cells(outflow,[&](std::size_t q,const std::array<std::size_t,3>&) {
        ok &= p1compact::finite_nonnegative(rho[q]);
        mid[q]=.5*oldrho[q]+.5*rho[q];
        raw[q]=wall_by_cell[q]*mid[q];
      });
      if (!ok) return p1::Status::negative_population;
      // Reconstruct the new midpoint once. The certified raw flux uses
      // unscaled rates and includes the face halo. On another Picard pass,
      // the matrix reuses these same weighted rates in every interior row.
      rate_counts={};
      faces(g,state,true,[&](unsigned a,std::size_t q,std::size_t r,const std::array<std::size_t,3>& p) {
        double f=0.,b=0.;
        ok &= rates(g,a,q,r,p,f,b,rate_counts);
        const double flux=f*mid[q]-b*mid[r];
        raw[q]+=flux;raw[r]-=flux;
        axes[a].forward[q]=half*f;
        axes[a].backward[q]=half*b;
      });
      if (!ok) return p1::Status::nonfinite;
      rate_rows=state;
      observed.limited_zero_front_faces+=rate_counts.limited_zero_front_faces;
      observed.limited_ratio_cap_faces+=rate_counts.limited_ratio_cap_faces;
      p1compact::Sum fresh;
      g.cells(outflow,[&](std::size_t q,const std::array<std::size_t,3>&) {
        fresh.add(std::abs(volume[q]*rho[q]-result.counts[q]+h*raw[q]));
      });
      const double relative=fresh.v/mass.v;
      if (!std::isfinite(relative)) return p1::Status::nonfinite;
      if (relative<=1e-12) {
        observed.nonlinear_equation_relative_residual=
          std::max(observed.nonlinear_equation_relative_residual,relative);
        accepted=true;
        break;
      }
    }
    if (!accepted)
      return stop(p1::Status::partial_unresolved,StopReason::fv_solver,"structured_midpoint/Picard_iteration_limit",64);
    g.cells(state,[&](std::size_t q,const std::array<std::size_t,3>&) {result.counts[q]=volume[q]*rho[q];});
    bool ok=true;
    boundary(g,state,[&](unsigned a,unsigned side,std::size_t q,const std::array<std::size_t,3>& p,std::size_t patch) {
      const auto face=2*a+side;
      const double amount=h*wall_rate[face][patch]*mid[q];
      ok &= p1compact::finite_nonnegative(amount);
      result.outward_n[face]+=amount;
      const double z=a==2?(side?g.edge[2].back():g.edge[2].front()):g.zcentre[p[2]];
      result.outward_z_moment_n_m[face]+=amount*z;
      if (a==2) (side?result.top_n:result.bottom_n)[patch]+=amount;
    });
    if (!ok) return p1::Status::negative_population;
    elapsed=target;
  }
  p1compact::Sum clipped,clipped_moment;
  IndexBox kept(g.dims);
  double peak_count=0.,peak_z_fraction=0.;
  std::size_t peak=0;
  const double z_origin=g.edge[2].front();
  const double z_span=g.edge[2].back()-z_origin;
  g.cells(state,[&](std::size_t q,const std::array<std::size_t,3>& p) {
    const double count=result.counts[q];
    if (count==0.) return;
    if (count<dust_floor) {
      clipped.add(count);
      clipped_moment.add(count*((g.zcentre[p[2]]-z_origin)/z_span));
      result.counts[q]=0.;
      return;
    }
    kept.include(p[0],p[1],p[2]);
    if (count>peak_count) {
      peak=q;
      peak_count=count;
      peak_z_fraction=(g.zcentre[p[2]]-z_origin)/z_span;
    }
  });
  const double clip_fraction=clipped.v/initial.v;
  double represented=0.;
  if (!std::isfinite(clip_fraction) || clip_fraction>1e-18 || (clipped.v>0. && kept.empty))
    return p1::Status::charge_budget_stop;
  if (clipped.v>0.) {
    // Target conservation returns the entire compensated dust sum to the
    // lexicographically first peak fluid cell. The binary64 increment may
    // round to zero; measure that shortfall rather than claiming exact bits.
    result.counts[peak]=peak_count+clipped.v;
    if (!std::isfinite(result.counts[peak])) return p1::Status::nonfinite;
    represented=result.counts[peak]-peak_count;
  }
  const double rounded=(represented-clipped.v)/initial.v;
  const double moment=(represented*peak_z_fraction-clipped_moment.v)/initial.v;
  if (!std::isfinite(rounded) || std::abs(rounded)>clip_fraction ||
      !std::isfinite(moment) || std::abs(moment)>1e-20)
    return p1::Status::charge_budget_stop;
  p1compact::Sum final;
  result.minimum_count=kept.contains(domain)?std::numeric_limits<double>::infinity():0.;
  g.cells(kept,[&](std::size_t q,const std::array<std::size_t,3>&) {
    final.add(result.counts[q]);
    result.minimum_count=std::min(result.minimum_count,result.counts[q]);
  });
  for (double value:result.outward_n) final.add(value);
  result.relative_number_residual=(final.v-initial.v)/initial.v;
  if (!std::isfinite(result.relative_number_residual)||std::abs(result.relative_number_residual)>1e-10)
    return p1::Status::charge_budget_stop;
  result.diagnostics=observed;
  last_dust_clipped_fraction=clip_fraction;
  last_dust_represented_increase_fraction=represented/initial.v;
  last_dust_compensation_roundoff_fraction=rounded;
  last_dust_relative_z_moment=moment;
  report_support(kept);
  output=std::move(result);
  return p1::Status::ok;
}
} // namespace p1v02
