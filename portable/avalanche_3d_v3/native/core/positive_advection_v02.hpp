#pragma once
#include "p3_compact_monotone_fv_v01.hpp"
#include "numeric_stop_v02.hpp"
namespace p1v02 {
struct AdvectionDiagnostics{std::uint64_t substeps=0;double max_fe_outgoing_fraction=0.;};
inline double minmod3(double a,double b,double c)noexcept{
  if(a>0.&&b>0.&&c>0.)return std::min(a,std::min(b,c));
  if(a<0.&&b<0.&&c<0.)return std::max(a,std::max(b,c));return 0.;
}
inline double component(p1::Vec3 v,unsigned a)noexcept{return a==0?v.x:(a==1?v.y:v.z);}
inline p1::Status advect(const p1ion::Geometry&g,const std::vector<p1::Vec3>&velocity,
                        const std::vector<double>&N,double dt,p1compact::Step&output,
                        AdvectionDiagnostics&diagnostic,p1compact::RuntimeGuard guard={}){
  const std::size_t n=g.volume_m3.size(),dims[3]={g.nx,g.ny,g.nz},strides[3]={1,g.nx,g.nx*g.ny};
  if(g.axisymmetric_RZ||N.size()!=n||velocity.size()!=n||n!=g.nx*g.ny*g.nz||!std::isfinite(dt)||dt<0.)return p1::Status::invalid_layout;
  const std::vector<double>*edge[3]={&g.x_faces_m,&g.y_faces_m,&g.z_faces_m};
  for(unsigned a=0;a<3;++a)if(edge[a]->size()!=dims[a]+1||dims[a]<2)return p1::Status::invalid_layout;
  auto index=[&](std::size_t q,unsigned a){return a==0?q%g.nx:(a==1?(q/g.nx)%g.ny:q/(g.nx*g.ny));};
  auto width=[&](std::size_t q,unsigned a){auto i=index(q,a);return (*edge[a])[i+1]-(*edge[a])[i];};
  auto area=[&](std::size_t q,unsigned a){return a==0?width(q,1)*width(q,2):(a==1?width(q,0)*width(q,2):width(q,0)*width(q,1));};
  double maxout=0.;p1compact::Sum initial;
  for(std::size_t q=0;q<n;++q){if(!p1compact::finite_nonnegative(N[q])||!(g.volume_m3[q]>0.))return p1::Status::invalid_layout;initial.add(N[q]);double out=0.;
    for(unsigned a=0;a<3;++a){if(!(width(q,a)>0.)||!std::isfinite(component(velocity[q],a)))return p1::Status::invalid_layout;const auto j=index(q,a);
      const double low=j?.5*(component(velocity[q-strides[a]],a)+component(velocity[q],a)):component(velocity[q],a),
        high=j+1<dims[a]?.5*(component(velocity[q],a)+component(velocity[q+strides[a]],a)):component(velocity[q],a);
      out+=2.*area(q,a)*(std::max(-low,0.)+std::max(high,0.))/g.volume_m3[q];
    }if(!std::isfinite(out))return p1::Status::nonfinite;maxout=std::max(maxout,out);
  }
  p1compact::Step result;result.counts=N;result.bottom_n.assign(g.nx*g.ny,0.);result.top_n=result.bottom_n;
  diagnostic=AdvectionDiagnostics{};if(dt==0.||initial.v==0.){output=std::move(result);return p1::Status::ok;}
  // Reconstructed face densities lie in[0,2*rho]. Therefore FE is positive
  // when dt*maxout<=1. The stricter .45 is a published stability parameter.
  const double wanted=std::max(1.,std::ceil(dt*maxout/.45));if(!std::isfinite(wanted)||wanted>1000000.)return stop(p1::Status::resource_stop,StopReason::fv_solver,"MUSCL/subcycle_cap");
  const std::size_t cycles=std::size_t(wanted);std::vector<double>rho(n),slope(3*n),first(n),second(n);
  auto fe=[&](const std::vector<double>&input,double h,std::vector<double>&next,p1compact::Step&flux)->p1::Status{
    next=input;flux.bottom_n.assign(g.nx*g.ny,0.);flux.top_n=flux.bottom_n;
    for(std::size_t q=0;q<n;++q){rho[q]=input[q]/g.volume_m3[q];if(!p1compact::finite_nonnegative(rho[q]))return p1::Status::nonfinite;}
    for(std::size_t q=0;q<n;++q)for(unsigned a=0;a<3;++a){const auto j=index(q,a);const double hq=width(q,a),
      dl=j?.5*(hq+width(q-strides[a],a)):hq,dr=j+1<dims[a]?.5*(hq+width(q+strides[a],a)):hq,
      L=j?rho[q-strides[a]]:0.,R=j+1<dims[a]?rho[q+strides[a]]:0.;
      double value=minmod3(2.*(rho[q]-L)/dl,(R-L)/(dl+dr),2.*(R-rho[q])/dr);
      // Store the face increment, capped after multiplication. This avoids
      // a multiply/divide rounding turning an exact zero face negative.
      const double increment=.5*hq*value;slope[3*q+a]=std::max(-rho[q],std::min(rho[q],increment));
    }
    auto boundary=[&](std::size_t q,unsigned a,unsigned side,double rate){
      const unsigned face=2*a+side;const double amount=h*rate;next[q]-=amount;flux.outward_n[face]+=amount;
      const double z=a==2?(side?g.z_faces_m.back():g.z_faces_m.front()):.5*(g.z_faces_m[index(q,2)]+g.z_faces_m[index(q,2)+1]);
      flux.outward_z_moment_n_m[face]+=amount*z;if(a==2)(side?flux.top_n:flux.bottom_n)[q%(g.nx*g.ny)]+=amount;
    };
    for(std::size_t q=0;q<n;++q){if((q%4096)==0&&guard.keep_running&&!guard.keep_running(guard.context))return stop(p1::Status::resource_stop,StopReason::wall_budget,"MUSCL/FE_wall");
      for(unsigned a=0;a<3;++a){const auto j=index(q,a);const double A=area(q,a),hq=width(q,a),v=component(velocity[q],a);
        if(j==0&&v<0.)boundary(q,a,0,A*(-v)*(rho[q]-slope[3*q+a]));
        if(j+1==dims[a]){if(v>0.)boundary(q,a,1,A*v*(rho[q]+slope[3*q+a]));continue;}
        const auto r=q+strides[a];const double vf=.5*(v+component(velocity[r],a)),left=rho[q]+slope[3*q+a],right=rho[r]-slope[3*r+a];
        if(left<0.||right<0.)return p1::Status::negative_population;
        const double amount=h*A*(vf>=0.?vf*left:vf*right);next[q]-=amount;next[r]+=amount;
      }
    }for(double v:next)if(!p1compact::finite_nonnegative(v))return p1::Status::negative_population;
    return p1::Status::ok;
  };
  double elapsed=0.;for(std::size_t k=0;k<cycles;++k){const double target=k+1==cycles?dt:dt*double(k+1)/double(cycles),h=target-elapsed;if(!(h>0.))return p1::Status::partial_unresolved;
    p1compact::Step f0,f1;auto s=fe(result.counts,h,first,f0);if(s!=p1::Status::ok)return s;s=fe(first,h,second,f1);if(s!=p1::Status::ok)return s;
    for(std::size_t q=0;q<n;++q)result.counts[q]=.5*result.counts[q]+.5*second[q];
    for(unsigned face=0;face<6;++face){result.outward_n[face]+=.5*(f0.outward_n[face]+f1.outward_n[face]);result.outward_z_moment_n_m[face]+=.5*(f0.outward_z_moment_n_m[face]+f1.outward_z_moment_n_m[face]);}
    for(std::size_t q=0;q<result.bottom_n.size();++q){result.bottom_n[q]+=.5*(f0.bottom_n[q]+f1.bottom_n[q]);result.top_n[q]+=.5*(f0.top_n[q]+f1.top_n[q]);}
    elapsed=target;++diagnostic.substeps;diagnostic.max_fe_outgoing_fraction=std::max(diagnostic.max_fe_outgoing_fraction,h*maxout);
  }
  p1compact::Sum final;for(double value:result.counts)final.add(value);for(double value:result.outward_n)final.add(value);
  result.relative_number_residual=(final.v-initial.v)/initial.v;if(!std::isfinite(result.relative_number_residual)||std::abs(result.relative_number_residual)>1e-10)return p1::Status::charge_budget_stop;
  result.minimum_count=*std::min_element(result.counts.begin(),result.counts.end());output=std::move(result);return p1::Status::ok;
}
} // namespace p1v02
