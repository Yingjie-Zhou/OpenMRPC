#pragma once
// R07 source candidate. No numerical or production qualification asserted.
#include "ion_fv_transport_v01.hpp"
#include "numeric_stop_v02.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace p1compact {
using Vector=std::vector<double>;
using Tensor=p1core::DiffusionTensor;
struct Sum {double v=0.,c=0.;void add(double x){double y=x-c,t=v+y;c=(t-v)-y;v=t;}};
struct BoundaryTensorTrace {
  void* context=nullptr;std::uint64_t field_epoch=0,source_epoch=0;
  p1::Status(*evaluate)(void*,unsigned,p1::Vec3,std::uint64_t,std::uint64_t,Tensor*,std::uint64_t*,std::uint64_t*)=nullptr;
  const std::array<Vector,6>* normal_by_face=nullptr;
};
struct Face {std::size_t i=0,j=0;unsigned axis=0;double T=0.;double cross[3]{};};
struct Wall {std::size_t i=0,xy_patch=0;unsigned face=0;double g=0.,z_m=0.;};
struct Plan {
  p1ion::Geometry geometry;std::vector<p1::Vec3> centres;
  std::vector<Face> faces;std::vector<Wall> walls;
  double h[3]{};std::uint64_t field_epoch=0,source_epoch=0;
};
struct Diagnostics {
  std::uint64_t picard_iterations=0,linear_iterations=0;
  std::uint64_t limited_zero_front_faces=0,limited_ratio_cap_faces=0;
  double nonlinear_equation_relative_residual=std::numeric_limits<double>::infinity();
  double original_equation_relative_residual=std::numeric_limits<double>::infinity();
  double frozen_reconstructed_matrix_relative_residual=std::numeric_limits<double>::infinity();
};
struct Step {
  Vector counts,bottom_n,top_n;double outward_n[6]{},outward_z_moment_n_m[6]{};
  double minimum_count=0.,relative_number_residual=0.;Diagnostics diagnostics;
};
struct RuntimeGuard {void* context=nullptr;bool(*keep_running)(void*)=nullptr;};
inline bool finite_nonnegative(double x){return std::isfinite(x)&&x>=0.;}
inline bool spd(const Tensor&d){
  for(double x:{d.xx,d.yy,d.zz,d.xy,d.xz,d.yz})if(!std::isfinite(x))return false;
  if(!(d.xx>0.)||!(d.yy>0.)||!(d.zz>0.))return false;
  const double s=std::max({d.xx,d.yy,d.zz}),a=d.xx/s,b=d.yy/s,c=d.zz/s,x=d.xy/s,y=d.xz/s,z=d.yz/s;
  return a*b-x*x>0.&&a*(b*c-z*z)-x*(x*c-y*z)+y*(x*z-b*y)>0.;
}
inline std::size_t id(std::size_t i,std::size_t j,std::size_t k,const p1ion::Geometry&g){return (k*g.ny+j)*g.nx+i;}
inline p1::Status build(const p1ion::Geometry&g,const std::vector<Tensor>&D,const BoundaryTensorTrace&t,Plan&output)noexcept{
  const auto n=g.nx*g.ny*g.nz;
  if(g.axisymmetric_RZ||g.nx<2||g.ny<2||g.nz<2||n!=D.size()||n!=g.volume_m3.size()||g.x_faces_m.size()!=g.nx+1||g.y_faces_m.size()!=g.ny+1||g.z_faces_m.size()!=g.nz+1)return p1::Status::invalid_layout;
  if(!t.context||!t.evaluate||!t.field_epoch||!t.source_epoch)return p1::Status::unbound_service;
  try{
    Plan p;p.geometry=g;p.field_epoch=t.field_epoch;p.source_epoch=t.source_epoch;p.centres.resize(n);
    const std::vector<double>*axis[3]={&g.x_faces_m,&g.y_faces_m,&g.z_faces_m};const std::size_t dim[3]={g.nx,g.ny,g.nz},stride[3]={1,g.nx,g.nx*g.ny};
    for(unsigned a=0;a<3;++a){p.h[a]=(axis[a]->back()-axis[a]->front())/double(dim[a]);if(!std::isfinite(p.h[a])||p.h[a]<=0.)return p1::Status::invalid_layout;for(std::size_t j=0;j<dim[a];++j){double w=(*axis[a])[j+1]-(*axis[a])[j];if(!std::isfinite((*axis[a])[j])||!std::isfinite((*axis[a])[j+1])||w<=0.||std::abs(w-p.h[a])>std::max(64.*std::numeric_limits<double>::epsilon()*p.h[a],8.*std::numeric_limits<double>::epsilon()*std::max(std::abs((*axis[a])[j]),std::abs((*axis[a])[j+1]))))return p1::Status::unsupported_field;}}
    for(std::size_t k=0;k<g.nz;++k)for(std::size_t j=0;j<g.ny;++j)for(std::size_t i=0;i<g.nx;++i){auto q=id(i,j,k,g);const double dx=g.x_faces_m[i+1]-g.x_faces_m[i],dy=g.y_faces_m[j+1]-g.y_faces_m[j],dz=g.z_faces_m[k+1]-g.z_faces_m[k];if(!std::isfinite(g.volume_m3[q])||g.volume_m3[q]<=0.||g.volume_m3[q]!=(dx*dy)*dz||!spd(D[q]))return p1::Status::invalid_layout;p.centres[q]={.5*(g.x_faces_m[i]+g.x_faces_m[i+1]),.5*(g.y_faces_m[j]+g.y_faces_m[j+1]),.5*(g.z_faces_m[k]+g.z_faces_m[k+1])};}
    for(std::size_t k=0;k<g.nz;++k)for(std::size_t j=0;j<g.ny;++j)for(std::size_t i=0;i<g.nx;++i){auto q=id(i,j,k,g);const std::size_t ijk[3]={i,j,k};const double w[3]={g.x_faces_m[i+1]-g.x_faces_m[i],g.y_faces_m[j+1]-g.y_faces_m[j],g.z_faces_m[k+1]-g.z_faces_m[k]};
      for(unsigned a=0;a<3;++a){const double area=a==0?w[1]*w[2]:(a==1?w[0]*w[2]:w[0]*w[1]);
        if(ijk[a]+1<dim[a]){const auto r=q+stride[a];const Tensor d={.5*(D[q].xx+D[r].xx),.5*(D[q].yy+D[r].yy),.5*(D[q].zz+D[r].zz),.5*(D[q].xy+D[r].xy),.5*(D[q].xz+D[r].xz),.5*(D[q].yz+D[r].yz)};if(!spd(d))return p1::Status::nonfinite;Face f;f.i=q;f.j=r;f.axis=a;double nn=a==0?d.xx:(a==1?d.yy:d.zz);f.T=area*nn/p.h[a];if(!(f.T>0.)||!std::isfinite(f.T))return p1::Status::nonfinite;const double row[3]={a==0?d.xx:(a==1?d.xy:d.xz),a==0?d.xy:(a==1?d.yy:d.yz),a==0?d.xz:(a==1?d.yz:d.zz)};for(unsigned b=0;b<3;++b)if(b!=a){f.cross[b]=-area*row[b];if(!std::isfinite(f.cross[b]))return p1::Status::nonfinite;}p.faces.push_back(f);}
        for(unsigned side=0;side<2;++side){if(side?ijk[a]+1!=dim[a]:ijk[a]!=0)continue;auto point=p.centres[q];double xyz[3]={point.x,point.y,point.z};xyz[a]=side?axis[a]->back():axis[a]->front();point={xyz[0],xyz[1],xyz[2]};Tensor d;std::uint64_t fe=0,se=0;auto s=t.evaluate(t.context,2*a+side,point,p.field_epoch,p.source_epoch,&d,&fe,&se);if(s!=p1::Status::ok)return s;if(fe!=p.field_epoch||se!=p.source_epoch)return p1::Status::not_ready;if(!spd(d))return p1::Status::invalid_layout;const double nn=a==0?d.xx:(a==1?d.yy:d.zz),conductance=area*nn/(.5*w[a]);if(!std::isfinite(conductance)||conductance<=0.)return p1::Status::nonfinite;p.walls.push_back({q,a==2?j*g.nx+i:0,2*a+side,conductance,point.z});}
      }
    }
    output=std::move(p);return p1::Status::ok;
  }catch(...){return p1v02::capture_exception(p1::Status::resource_stop,__func__);}
}
inline double cross_flux(const Plan&p,const Face&f,const Vector&rho){
  const std::size_t stride[3]={1,p.geometry.nx,p.geometry.nx*p.geometry.ny},dim[3]={p.geometry.nx,p.geometry.ny,p.geometry.nz},idx[3]={f.i%p.geometry.nx,f.i/p.geometry.nx%p.geometry.ny,f.i/(p.geometry.nx*p.geometry.ny)};
  const double bar=.5*(rho[f.i]+rho[f.j]);double c=0.;
  for(unsigned t=0;t<3;++t)if(t!=f.axis){double grad;if(idx[t]==0){double next=.5*(rho[f.i+stride[t]]+rho[f.j+stride[t]]);grad=(next+3.*bar)/(3.*p.h[t]);}else if(idx[t]+1==dim[t]){double previous=.5*(rho[f.i-stride[t]]+rho[f.j-stride[t]]);grad=-(previous+3.*bar)/(3.*p.h[t]);}else{double next=.5*(rho[f.i+stride[t]]+rho[f.j+stride[t]]),previous=.5*(rho[f.i-stride[t]]+rho[f.j-stride[t]]);grad=(next-previous)/(2.*p.h[t]);}c+=f.cross[t]*grad;}
  return c;
}
// Independent original signed normal+cross flux. This never reads the
// Picard conductances or a limited/zero-front replacement flux.
inline p1::Status original_outflow(const Plan&p,const Vector&rho,Vector&out)noexcept{
  if(rho.size()!=p.geometry.volume_m3.size())return p1::Status::invalid_layout;
  try{Vector q(rho.size(),0.);for(double x:rho)if(!std::isfinite(x))return p1::Status::nonfinite;for(const auto&f:p.faces){const double flux=f.T*(rho[f.i]-rho[f.j])+cross_flux(p,f,rho);if(!std::isfinite(flux))return p1::Status::nonfinite;q[f.i]+=flux;q[f.j]-=flux;}for(const auto&w:p.walls)q[w.i]+=w.g*rho[w.i];for(double x:q)if(!std::isfinite(x))return p1::Status::nonfinite;out=std::move(q);return p1::Status::ok;}catch(...){return p1v02::capture_exception(p1::Status::resource_stop,__func__);}
}
inline p1::Status reconstructed_rates(const Plan&p,const Vector&rho,Vector&gf,Vector&gb,Diagnostics&observed) {
  for(std::size_t k=0;k<p.faces.size();++k){const auto&f=p.faces[k];double c=cross_flux(p,f,rho);if(!std::isfinite(c))return p1::Status::nonfinite;double forward=f.T,backward=f.T;
        if(c!=0.){const bool positive=c>0.;const double demand=std::abs(c),donor=positive?rho[f.i]:rho[f.j],receiver=positive?rho[f.j]:rho[f.i],capacity=f.T*receiver;if(!finite_nonnegative(capacity))return p1::Status::nonfinite;const double delta=std::min(demand,capacity),remaining=demand-delta;double receiving=receiver>0.?(delta==capacity?0.:f.T-delta/receiver):f.T,donating=f.T;if(!finite_nonnegative(receiving)||!finite_nonnegative(remaining))return p1::Status::nonfinite;
          if(remaining>0.){if(donor==0.)++observed.limited_zero_front_faces;else{const double cap=32.*f.T;if(!std::isfinite(cap))return p1::Status::nonfinite;const double addition=remaining/donor;if(!std::isfinite(addition)||addition>cap-f.T){donating=cap;++observed.limited_ratio_cap_faces;}else donating=f.T+addition;}}
          if(positive){forward=donating;backward=receiving;}else{forward=receiving;backward=donating;}
        }
        if(!finite_nonnegative(forward)||!finite_nonnegative(backward))return p1::Status::nonfinite;gf[k]=forward;gb[k]=backward;
      }
  return p1::Status::ok;
}
inline p1::Status nonlinear_outflow(const Plan&p,const Vector&rho,Vector&out,Diagnostics&observed)noexcept{
  if(rho.size()!=p.geometry.volume_m3.size())return p1::Status::invalid_layout;
  try{for(double x:rho)if(!finite_nonnegative(x))return p1::Status::negative_population;Vector forward(p.faces.size()),backward(p.faces.size()),q(rho.size(),0.);auto s=reconstructed_rates(p,rho,forward,backward,observed);if(s!=p1::Status::ok)return s;for(std::size_t k=0;k<p.faces.size();++k){const auto&f=p.faces[k];double flux=forward[k]*rho[f.i]-backward[k]*rho[f.j];if(!std::isfinite(flux))return p1::Status::nonfinite;q[f.i]+=flux;q[f.j]-=flux;}for(const auto&w:p.walls)q[w.i]+=w.g*rho[w.i];for(double x:q)if(!std::isfinite(x))return p1::Status::nonfinite;out=std::move(q);return p1::Status::ok;}catch(...){return p1v02::capture_exception(p1::Status::resource_stop,__func__);}
}
inline p1::Status backward_euler(const Plan&p,const Vector&N,double dt,Step&output,Diagnostics&observed,std::uint64_t fe,std::uint64_t se,RuntimeGuard guard={})noexcept{
  if(fe!=p.field_epoch||se!=p.source_epoch)return p1::Status::not_ready;
  const auto n=p.geometry.volume_m3.size();if(N.size()!=n||!finite_nonnegative(dt))return p1::Status::invalid_layout;
  observed=Diagnostics{};
  try{
    Sum initial;Vector rho(n);for(std::size_t i=0;i<n;++i){if(!finite_nonnegative(N[i]))return p1::Status::negative_population;initial.add(N[i]);rho[i]=N[i]/p.geometry.volume_m3[i];if(!finite_nonnegative(rho[i]))return p1::Status::nonfinite;}const double total=initial.v;if(!std::isfinite(total))return p1::Status::nonfinite;
    Step result;result.bottom_n.assign(p.geometry.nx*p.geometry.ny,0.);result.top_n=result.bottom_n;if(total==0.||dt==0.){result.counts=N;observed.nonlinear_equation_relative_residual=0.;observed.original_equation_relative_residual=0.;observed.frozen_reconstructed_matrix_relative_residual=0.;result.diagnostics=observed;output=std::move(result);return p1::Status::ok;}
    Vector gf(p.faces.size()),gb(p.faces.size()),diag(n),linear(n),next(n),residual(n),raw;
    bool done=false;
    for(unsigned outer=0;outer<64;++outer){if(guard.keep_running&&!guard.keep_running(guard.context))return p1::Status::resource_stop;observed.picard_iterations=outer+1;
      auto rate_status=reconstructed_rates(p,rho,gf,gb,observed);if(rate_status!=p1::Status::ok)return rate_status;
      diag=p.geometry.volume_m3;for(std::size_t k=0;k<p.faces.size();++k){const auto&f=p.faces[k];diag[f.i]+=dt*gf[k];diag[f.j]+=dt*gb[k];}for(const auto&w:p.walls)diag[w.i]+=dt*w.g;for(double x:diag)if(!std::isfinite(x)||x<=0.)return p1::Status::nonfinite;
      linear=rho;bool solved=false;
      for(unsigned inner=0;inner<512;++inner){if((inner%8)==0&&guard.keep_running&&!guard.keep_running(guard.context))return p1::Status::resource_stop;++observed.linear_iterations;next=N;for(std::size_t k=0;k<p.faces.size();++k){const auto&f=p.faces[k];next[f.i]+=dt*gb[k]*linear[f.j];next[f.j]+=dt*gf[k]*linear[f.i];}for(std::size_t i=0;i<n;++i){next[i]/=diag[i];if(!finite_nonnegative(next[i]))return p1::Status::negative_population;residual[i]=diag[i]*next[i]-N[i];}for(std::size_t k=0;k<p.faces.size();++k){const auto&f=p.faces[k];residual[f.i]-=dt*gb[k]*next[f.j];residual[f.j]-=dt*gf[k]*next[f.i];}Sum norm;for(double x:residual)norm.add(std::abs(x));observed.frozen_reconstructed_matrix_relative_residual=norm.v/total;if(!std::isfinite(observed.frozen_reconstructed_matrix_relative_residual))return p1::Status::nonfinite;linear.swap(next);if(observed.frozen_reconstructed_matrix_relative_residual<=1e-14){solved=true;break;}}
      if(!solved)return p1v02::stop(p1::Status::partial_unresolved,p1v02::StopReason::fv_solver,"legacy_BE/linear_iteration_limit",512);rho.swap(linear);auto s=original_outflow(p,rho,raw);if(s!=p1::Status::ok)return s;Sum true_norm;for(std::size_t i=0;i<n;++i)true_norm.add(std::abs(p.geometry.volume_m3[i]*rho[i]-N[i]+dt*raw[i]));observed.original_equation_relative_residual=true_norm.v/total;if(!std::isfinite(observed.original_equation_relative_residual))return p1::Status::nonfinite;Vector actual_nonlinear;auto nonlinear_status=nonlinear_outflow(p,rho,actual_nonlinear,observed);if(nonlinear_status!=p1::Status::ok)return nonlinear_status;Sum nonlinear_norm;for(std::size_t i=0;i<n;++i)nonlinear_norm.add(std::abs(p.geometry.volume_m3[i]*rho[i]-N[i]+dt*actual_nonlinear[i]));observed.nonlinear_equation_relative_residual=nonlinear_norm.v/total;if(!std::isfinite(observed.nonlinear_equation_relative_residual))return p1::Status::nonfinite;if(observed.nonlinear_equation_relative_residual<=1e-12){done=true;break;}
    }
    if(!done)return p1v02::stop(p1::Status::partial_unresolved,p1v02::StopReason::fv_solver,"legacy_BE/Picard_iteration_limit",64);
    result.counts.resize(n);Sum after;for(std::size_t i=0;i<n;++i){result.counts[i]=rho[i]*p.geometry.volume_m3[i];if(!finite_nonnegative(result.counts[i]))return p1::Status::negative_population;after.add(result.counts[i]);}result.minimum_count=*std::min_element(result.counts.begin(),result.counts.end());for(const auto&w:p.walls){const double flux=dt*w.g*rho[w.i];if(!finite_nonnegative(flux))return p1::Status::nonfinite;result.outward_n[w.face]+=flux;result.outward_z_moment_n_m[w.face]+=flux*w.z_m;if(w.face==4)result.bottom_n[w.xy_patch]+=flux;if(w.face==5)result.top_n[w.xy_patch]+=flux;after.add(flux);}result.relative_number_residual=(after.v-total)/total;if(!std::isfinite(result.relative_number_residual)||std::abs(result.relative_number_residual)>1e-10)return p1::Status::charge_budget_stop;result.diagnostics=observed;output=std::move(result);return p1::Status::ok;
  }catch(...){return p1v02::capture_exception(p1::Status::resource_stop,__func__);}
}
} // namespace p1compact
