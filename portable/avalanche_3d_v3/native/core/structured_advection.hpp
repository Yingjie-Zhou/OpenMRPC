#pragma once

#include "positive_advection_v02.hpp"
#include "structured_midpoint.hpp"

namespace p1v02 {

inline bool valid_support(const StencilGrid& g,const IndexBox& box) {
  if(box.empty) return true;
  for(unsigned a=0;a<3;++a) if(box.lo[a]>=box.hi[a] || box.hi[a]>g.dims[a]) return false;
  return true;
}

inline bool support_contains(const IndexBox& outer,const IndexBox& inner) {
  if(inner.empty) return true;
  if(outer.empty) return false;
  for(unsigned a=0;a<3;++a)
    if(outer.lo[a]>inner.lo[a] || outer.hi[a]<inner.hi[a]) return false;
  return true;
}

inline std::size_t support_cells(const IndexBox& box) {
  if(box.empty) return 0;
  return (box.hi[0]-box.lo[0])*(box.hi[1]-box.lo[1])*(box.hi[2]-box.lo[2]);
}

inline IndexBox join_support(IndexBox a,const IndexBox& b) {
  if(b.empty) return a;
  a.include(b.lo[0],b.lo[1],b.lo[2]);
  a.include(b.hi[0]-1,b.hi[1]-1,b.hi[2]-1);
  return a;
}

// Skip a run of exact zeros only after Kahan reaches a fixed point. The first
// zero can change a previously compensated value, particularly after signed
// cancellation. This preserves the dense fold including that rounding.
inline void add_zero_run(p1compact::Sum& sum,std::size_t n) {
  while(n--) {
    const auto previous=sum;
    sum.add(0.);
    if(sum.v==previous.v && sum.c==previous.c &&
       std::signbit(sum.v)==std::signbit(previous.v) &&
       std::signbit(sum.c)==std::signbit(previous.c)) return;
  }
}

template<class Visit,class Skip>
void visit_support_in_order(const StencilGrid& g,const IndexBox& box,Visit visit,Skip skip) {
  std::size_t q=0;
  if(!box.empty) {
    for(std::size_t k=box.lo[2];k<box.hi[2];++k)
      for(std::size_t j=box.lo[1];j<box.hi[1];++j) {
        const auto begin=k*g.stride[2]+j*g.stride[1]+box.lo[0];
        if(begin!=q) skip(begin-q);
        q=begin;
        for(std::size_t i=box.lo[0];i<box.hi[0];++i,++q)
          visit(q,std::array<std::size_t,3>{i,j,k});
      }
  }
  if(q!=g.geometry->volume_m3.size()) skip(g.geometry->volume_m3.size()-q);
}

struct StructuredAdvection {
  std::array<Counts,3> velocity;
  IndexBox output_support{{}};
  std::uint64_t last_work_cells=0, last_work_observations=0;

  // The optional engine-owned input box encloses every nonzero count.
  // External inputs default to a validated full-domain scan.
  p1::Status solve(const StencilGrid& g,const Counts& N,double dt,p1compact::Step& output,
                   AdvectionDiagnostics& diag,p1compact::RuntimeGuard guard,
                   const IndexBox* sampled_velocity=nullptr,
                   double global_rate_upper=std::numeric_limits<double>::infinity(),
                   const IndexBox* trusted_support=nullptr,Counts* private_copy=nullptr);

private:
  struct Axis {
    Counts increment, face, lower_wall;
    Counts inv_left, inv_right, inv_span, half_width;
  };
  std::array<Axis,3> axes;
  const p1ion::Geometry* geometry=nullptr;
  std::array<Counts,3> edges;
  Counts rho,first,second,inverse_volume,zero_row;
  bool scalar_volume=false;

  // Exact support of this explicit FE, bounded independently for each x row.
  // g(q) may be nonzero only one face from a nonempty input cell (level 1).
  // Its face owners are in level 2. Both sides of those faces are in level 3.
  // No tolerance is used. The members persist only as scratch capacity.
  struct Span {
    std::size_t lo=0, hi=0;
    void include(const Span& b) {
      if(b.lo>=b.hi)return;
      if(lo>=hi){lo=b.lo;hi=b.hi;return;}
      lo=std::min(lo,b.lo);hi=std::max(hi,b.hi);
    }
  };
  std::array<std::vector<Span>,4> s12_rows;
  void footprint12(const StencilGrid& g,const IndexBox& work) {
    const auto ny=g.dims[1],stride=g.stride[1];
    for(auto& b:s12_rows)b.resize(ny*g.dims[2]);
    const auto l=work.lo[0],r=work.hi[0];
    for(std::size_t k=work.lo[2];k<work.hi[2];++k)
      for(std::size_t j=work.lo[1];j<work.hi[1];++j){
        const auto row=k*ny+j;
        const double* p=rho.data()+row*stride;
        auto a=l,b=r;
        while(a<b&&p[a]==0.)++a;
        while(a<b&&p[b-1]==0.)--b;
        s12_rows[0][row]={a,b};
      }
    for(unsigned lev=1;lev<=3;++lev){
      const auto& prev=s12_rows[lev-1];
      for(std::size_t k=work.lo[2];k<work.hi[2];++k)
        for(std::size_t j=work.lo[1];j<work.hi[1];++j){
          const auto row=k*ny+j;
          auto a=prev[row];
          if(a.lo<a.hi){
            if(a.lo>l)--a.lo;
            if(a.hi<r)++a.hi;
          }
          if(j>work.lo[1])a.include(prev[row-1]);
          if(j+1<work.hi[1])a.include(prev[row+1]);
          if(k>work.lo[2])a.include(prev[row-ny]);
          if(k+1<work.hi[2])a.include(prev[row+ny]);
          s12_rows[lev][row]=a;
        }
    }
  }

  void prepare(const StencilGrid& g) {
    if(geometry==g.geometry && edges==g.edge) return;
    geometry=g.geometry;
    edges=g.edge;
    const auto& volume=geometry->volume_m3;
    const auto n=volume.size();
    rho.resize(n);
    first.resize(n);
    second.resize(n);
    inverse_volume.resize(n);
    zero_row.assign(g.dims[0],0.);
    scalar_volume=true;
    for(std::size_t q=0;q<n;++q) {
      inverse_volume[q]=1./volume[q];
      scalar_volume &= volume[q]==volume[0];
    }
    for(unsigned a=0;a<3;++a) {
      auto& m=axes[a];
      m.increment.resize(n);
      m.face.resize(n);
      m.lower_wall.resize(n/g.dims[a]);
      m.inv_left.resize(g.dims[a]);
      m.inv_right.resize(g.dims[a]);
      m.inv_span.resize(g.dims[a]);
      m.half_width.resize(g.dims[a]);
      const auto& width=g.width[a];
      for(std::size_t j=0;j<width.size();++j) {
        const double h=width[j];
        const double left=j?.5*(h+width[j-1]):h;
        const double right=j+1<width.size()?.5*(h+width[j+1]):h;
        m.inv_left[j]=1./left;
        m.inv_right[j]=1./right;
        m.inv_span[j]=1./(left+right);
        m.half_width[j]=.5*h;
      }
    }
  }

  double rate_bound(const StencilGrid& g,const IndexBox& box) const {
    double bound=0.;
    const auto& volume=g.geometry->volume_m3;
    g.cells(box,[&](std::size_t q,const std::array<std::size_t,3>& p) {
      double outgoing=0.;
      for(unsigned a=0;a<3;++a) {
        const auto s=g.stride[a];
        const auto& v=velocity[a];
        const double lo=p[a]?.5*(v[q-s]+v[q]):v[q];
        const double hi=p[a]+1<g.dims[a]?.5*(v[q]+v[q+s]):v[q];
        outgoing+=2.*g.area(a,p)*(std::max(-lo,0.)+std::max(hi,0.))/volume[q];
      }
      bound=std::isfinite(outgoing)?std::max(bound,outgoing):std::numeric_limits<double>::infinity();
    });
    return bound;
  }

  template <unsigned A>
  void make_faces(const StencilGrid& g,const IndexBox& src,const IndexBox& work,
                  double h,p1compact::Step& flux) {
    auto& m=axes[A];
    const auto stride=g.stride[A];
    const auto& v=velocity[A];
    const auto& dx=g.width[0];
    const auto& dy=g.width[1];
    const auto& dz=g.width[2];
    const auto increment=[&](std::size_t q,std::size_t p,double left,double right) {
      const double centre=rho[q];
      const double a=2.*(centre-left)*m.inv_left[p];
      const double b=(right-left)*m.inv_span[p];
      const double c=2.*(right-centre)*m.inv_right[p];
      const double grad=std::max(0.,std::min(a,std::min(b,c)))+
                        std::min(0.,std::max(a,std::max(b,c)));
      return std::max(-centre,std::min(centre,m.half_width[p]*grad));
    };

    // Exterior neighbours of the geometric volume are vacuum. Peel just the
    // two physical boundary planes so interior stencil lanes need no tests.
    auto mid=src;
    mid.lo[A]=std::max(mid.lo[A],std::size_t(1));
    mid.hi[A]=std::min(mid.hi[A],g.dims[A]-1);
    for(std::size_t k=work.lo[2];k<work.hi[2];++k)
      for(std::size_t j=work.lo[1];j<work.hi[1];++j) {
        const auto q0=k*g.stride[2]+j*g.stride[1];
        const bool live_row=k>=src.lo[2] && k<src.hi[2] && j>=src.lo[1] && j<src.hi[1];
        const auto low=q0+work.lo[0], high=q0+work.hi[0];
        const auto begin=live_row?q0+src.lo[0]:high;
        const auto end=live_row?q0+src.hi[0]:high;
        std::fill(m.increment.begin()+low,m.increment.begin()+begin,0.);
        std::fill(m.increment.begin()+end,m.increment.begin()+high,0.);
      }
    for(std::size_t k=mid.lo[2];k<mid.hi[2];++k)
      for(std::size_t j=mid.lo[1];j<mid.hi[1];++j) {
        const auto q0=k*g.stride[2]+j*g.stride[1];
        const auto bounds=s12_rows[3][k*g.dims[1]+j];
        const auto hi12=std::min(bounds.hi,mid.hi[0]);
        for(std::size_t i=std::max(bounds.lo,mid.lo[0]);i<hi12;++i) {
          const auto q=q0+i;
          const auto p=A==0?i:(A==1?j:k);
          m.increment[q]=increment(q,p,rho[q-stride],rho[q+stride]);
        }
      }

    for(unsigned side=0;side<2;++side) {
      const auto p=side?g.dims[A]-1:0;
      if(p<src.lo[A] || p>=src.hi[A]) continue;
      auto edge=src;
      edge.lo[A]=p;
      edge.hi[A]=p+1;
      g.cells(edge,[&](std::size_t q,const std::array<std::size_t,3>&) {
        m.increment[q]=increment(q,p,side?rho[q-stride]:0.,side?0.:rho[q+stride]);
      });
    }

    auto faces=work;
    --faces.hi[A];
    for(std::size_t k=faces.lo[2];k<faces.hi[2];++k)
      for(std::size_t j=faces.lo[1];j<faces.hi[1];++j) {
        const auto q0=k*g.stride[2]+j*g.stride[1];
        const double row_area=A==0?dy[j]*dz[k]:(A==1?dz[k]:dy[j]);
        const auto bounds=s12_rows[2][k*g.dims[1]+j];
        const auto hi12=std::min(bounds.hi,faces.hi[0]);
        for(std::size_t i=std::max(bounds.lo,faces.lo[0]);i<hi12;++i) {
          const auto q=q0+i;
          const auto r=q+stride;
          const double vf=.5*(v[q]+v[r]);
          const double area=A==0?row_area:dx[i]*row_area;
          const double transport=std::max(vf,0.)*(rho[q]+m.increment[q])+
                                 std::min(vf,0.)*(rho[r]-m.increment[r]);
          m.face[q]=(h*area)*transport;
        }
      }

    // A face beyond the active halo has zero flux. A physical wall instead
    // absorbs positive outward flow; preserve the per-face k-j-i fold.
    auto outer=work;
    outer.lo[A]=outer.hi[A]-1;
    g.cells(outer,[&](std::size_t q,const std::array<std::size_t,3>&) {m.face[q]=0.;});
    for(unsigned side=0;side<2;++side) {
      const auto p=side?g.dims[A]-1:0;
      if(p<work.lo[A] || p>=work.hi[A]) continue;
      auto wall=work;
      wall.lo[A]=p;
      wall.hi[A]=p+1;
      const auto f=2*A+side;
      g.cells(wall,[&](std::size_t q,const std::array<std::size_t,3>& cell) {
        const double speed=side?v[q]:-v[q];
        double amount=0.;
        if(speed>0. && rho[q]!=0.) {
          const double density=side?rho[q]+m.increment[q]:rho[q]-m.increment[q];
          amount=h*(g.area(A,cell)*speed*density);
          flux.outward_n[f]+=amount;
          const double z=A==2?(side?g.edge[2].back():g.edge[2].front()):g.zcentre[cell[2]];
          flux.outward_z_moment_n_m[f]+=amount*z;
          if(A==2) (side?flux.top_n:flux.bottom_n)[g.patch(A,cell)]=amount;
        }
        if(side) m.face[q]=amount;
        else m.lower_wall[g.patch(A,cell)]=amount;
      });
    }
  }

  p1::Status fe(const StencilGrid& g,const Counts& source,const IndexBox& src,double h,
                Counts& dest,IndexBox& box,p1compact::Step& flux,p1compact::RuntimeGuard guard) {
    flux.bottom_n.assign(g.stride[2],0.);
    flux.top_n.assign(g.stride[2],0.);
    box=IndexBox(g.dims);
    if(src.empty) return p1::Status::ok;
    auto work=src;
    work.pad(g.dims);
    last_work_cells+=support_cells(work);
    ++last_work_observations;
    for(std::size_t k=work.lo[2];k<work.hi[2];++k) {
      if((k-work.lo[2])%4==0 && guard.keep_running && !guard.keep_running(guard.context))
        return stop(p1::Status::resource_stop,StopReason::wall_budget,"structured_MUSCL/FE_wall");
      for(std::size_t j=work.lo[1];j<work.hi[1];++j) {
        const auto q0=k*g.stride[2]+j*g.stride[1];
        const bool live_row=k>=src.lo[2] && k<src.hi[2] && j>=src.lo[1] && j<src.hi[1];
        const auto low=q0+work.lo[0], high=q0+work.hi[0];
        const auto begin=live_row?q0+src.lo[0]:high;
        const auto end=live_row?q0+src.hi[0]:high;
        std::fill(dest.begin()+low,dest.begin()+begin,0.);
        std::fill(dest.begin()+end,dest.begin()+high,0.);
        std::fill(rho.begin()+low,rho.begin()+begin,0.);
        std::fill(rho.begin()+end,rho.begin()+high,0.);
        if(scalar_volume) {
          const double inv_v=inverse_volume[0];
          for(auto q=begin;q<end;++q) {
            dest[q]=source[q];
            rho[q]=source[q]*inv_v;
          }
        } else {
          for(auto q=begin;q<end;++q) {
            dest[q]=source[q];
            rho[q]=source[q]*inverse_volume[q];
          }
        }
      }
    }

    footprint12(g,work);
    make_faces<0>(g,src,work,h,flux);
    make_faces<1>(g,src,work,h,flux);
    make_faces<2>(g,src,work,h,flux);
    const auto* zero=zero_row.data();
    for(std::size_t k=work.lo[2];k<work.hi[2];++k)
      for(std::size_t j=work.lo[1];j<work.hi[1];++j) {
        const auto q0=k*g.stride[2]+j*g.stride[1];
        const auto* fx=axes[0].face.data()+q0;
        const auto* fy=axes[1].face.data()+q0;
        const auto* fz=axes[2].face.data()+q0;
        const auto* below=k>work.lo[2]?fz-g.stride[2]:zero;
        const auto* back=j>work.lo[1]?fy-g.stride[1]:zero;
        const auto* wall_y=j==0?axes[1].lower_wall.data()+k*g.dims[0]:zero;
        const auto* wall_z=k==0?axes[2].lower_wall.data()+j*g.dims[0]:zero;
        auto* out=dest.data()+q0;
        const auto i0=work.lo[0];
        // The frozen cell-major scatter adds incoming z,y,x before this
        // cell's outgoing x,y,z. Gather in that order to preserve rounding.
        const double left_wall=i0==0?axes[0].lower_wall[k*g.dims[1]+j]:0.;
        const auto slice=s12_rows[1][k*g.dims[1]+j];
        if(slice.lo>=slice.hi)continue; // dest is already initialized from the input or zero
        if(slice.lo==i0){
        double edge=out[i0]+below[i0];
        edge+=back[i0];
        edge-=left_wall;
        edge-=fx[i0];
        edge-=wall_y[i0];
        edge-=fy[i0];
        edge-=wall_z[i0];
        out[i0]=edge-fz[i0];
        }
        if(j>0 && k>0) {
          for(std::size_t i=std::max(i0+1,slice.lo);i<slice.hi;++i) {
            double value=out[i]+below[i];
            value+=back[i];
            value+=fx[i-1];
            value-=fx[i];
            value-=fy[i];
            out[i]=value-fz[i];
          }
        } else {
          for(std::size_t i=std::max(i0+1,slice.lo);i<slice.hi;++i) {
            double value=out[i]+below[i];
            value+=back[i];
            value+=fx[i-1];
            value-=fx[i];
            value-=wall_y[i];
            value-=fy[i];
            value-=wall_z[i];
            out[i]=value-fz[i];
          }
        }
      }

    bool valid=true;
    g.cells(work,[&](std::size_t q,const std::array<std::size_t,3>& p) {
      const double x=dest[q];
      valid &= p1compact::finite_nonnegative(x);
      if(x>0.) box.include(p[0],p[1],p[2]);
    });
    return valid?p1::Status::ok:p1::Status::negative_population;
  }
};

inline p1::Status StructuredAdvection::solve(const StencilGrid& g,const Counts& N,double dt,
    p1compact::Step& output,AdvectionDiagnostics& diagnostic,p1compact::RuntimeGuard guard,
    const IndexBox* sampled_velocity,double global_rate_upper,const IndexBox* trusted_support,Counts* private_copy) {
  const auto n=g.geometry->volume_m3.size();
  if(N.size()!=n || !p1compact::finite_nonnegative(dt)) return p1::Status::invalid_layout;
  const auto domain=g.domain();
  if((sampled_velocity && !valid_support(g,*sampled_velocity)) ||
     (trusted_support && !valid_support(g,*trusted_support))) return p1::Status::invalid_layout;
  p1compact::Sum initial;
  IndexBox live(g.dims);
  bool valid=true;
  visit_support_in_order(g,trusted_support?*trusted_support:domain,
      [&](std::size_t q,const std::array<std::size_t,3>& p) {
        const double count=N[q];
        valid &= p1compact::finite_nonnegative(count);
        initial.add(count);
        if(count>0.) live.include(p[0],p[1],p[2]);
      },[&](std::size_t zeroes){add_zero_run(initial,zeroes);});
  if(!valid) return p1::Status::negative_population;
  last_work_cells=last_work_observations=0;
  diagnostic={};
  p1compact::Step result;
  if(dt==0. || live.empty) {
    if(private_copy){
      if(private_copy!=&N)return p1::Status::invalid_layout;
      result.counts.swap(*private_copy);
    }else result.counts=N;
    result.bottom_n.assign(g.stride[2],0.);
    result.top_n.assign(g.stride[2],0.);
    output_support=live;
    output=std::move(result);
    return p1::Status::ok;
  }
  for(const auto& axis:velocity) if(axis.size()!=n) return p1::Status::invalid_layout;

  auto rate_box=live;
  rate_box.pad(g.dims);
  const bool partial=sampled_velocity && !support_contains(*sampled_velocity,domain);
  if(partial) {
    // Rate probes look one more cell beyond the second FE source box.
    auto needed=rate_box;
    needed.pad(g.dims);
    if(!(global_rate_upper>=0. && dt*global_rate_upper<=.45) || !support_contains(*sampled_velocity,needed))
      return p1::Status::not_ready;
  }
  double maxout=rate_bound(g,rate_box);
  if(dt*maxout>.45) {
    if(partial) return p1::Status::not_ready;
    maxout=rate_bound(g,g.domain());
  }
  const double wanted=std::max(1.,std::ceil(dt*maxout/.45));
  if(!std::isfinite(wanted) || wanted>1000000.)
    return stop(p1::Status::resource_stop,StopReason::fv_solver,"structured_MUSCL/subcycle_cap");
  const auto cycles=std::size_t(wanted);
  prepare(g);
  if(private_copy){
      if(private_copy!=&N)return p1::Status::invalid_layout;
      result.counts.swap(*private_copy);
    }else result.counts=N;
  result.bottom_n.assign(g.stride[2],0.);
  result.top_n.assign(g.stride[2],0.);
  double elapsed=0.;
  for(std::size_t step=0;step<cycles;++step) {
    const double target=step+1==cycles?dt:dt*double(step+1)/double(cycles), h=target-elapsed;
    if(!(h>0.)) return p1::Status::partial_unresolved;
    p1compact::Step flow0,flow1;
    IndexBox box0(g.dims),box1(g.dims);
    auto status=fe(g,result.counts,live,h,first,box0,flow0,guard);
    if(status!=p1::Status::ok) return status;
    status=fe(g,first,box0,h,second,box1,flow1,guard);
    if(status!=p1::Status::ok) return status;
    const auto blend=join_support(live,box1);
    live=IndexBox(g.dims);
    g.cells(blend,[&](std::size_t q,const std::array<std::size_t,3>& p) {
      const bool have=!box1.empty && p[0]>=box1.lo[0] && p[0]<box1.hi[0] &&
          p[1]>=box1.lo[1] && p[1]<box1.hi[1] && p[2]>=box1.lo[2] && p[2]<box1.hi[2];
      auto& x=result.counts[q];
      x=.5*x+.5*(have?second[q]:0.);
      if(x>0.) live.include(p[0],p[1],p[2]);
    });
    for(unsigned f=0;f<6;++f) {
      result.outward_n[f]+=.5*(flow0.outward_n[f]+flow1.outward_n[f]);
      result.outward_z_moment_n_m[f]+=.5*(flow0.outward_z_moment_n_m[f]+flow1.outward_z_moment_n_m[f]);
    }
    for(std::size_t q=0;q<result.bottom_n.size();++q) {
      result.bottom_n[q]+=.5*(flow0.bottom_n[q]+flow1.bottom_n[q]);
      result.top_n[q]+=.5*(flow0.top_n[q]+flow1.top_n[q]);
    }
    elapsed=target;
    ++diagnostic.substeps;
    diagnostic.max_fe_outgoing_fraction=std::max(diagnostic.max_fe_outgoing_fraction,h*maxout);
  }
  p1compact::Sum final;
  result.minimum_count=support_contains(live,domain)?std::numeric_limits<double>::infinity():0.;
  visit_support_in_order(g,live,[&](std::size_t q,const std::array<std::size_t,3>&) {
    const double count=result.counts[q];
    final.add(count);
    result.minimum_count=std::min(result.minimum_count,count);
  },[&](std::size_t zeroes){add_zero_run(final,zeroes);});
  for(double x:result.outward_n) final.add(x);
  result.relative_number_residual=(final.v-initial.v)/initial.v;
  if(!std::isfinite(result.relative_number_residual) || std::abs(result.relative_number_residual)>1e-10)
    return p1::Status::charge_budget_stop;
  output_support=live;
  output=std::move(result);
  return p1::Status::ok;
}

} // namespace p1v02
