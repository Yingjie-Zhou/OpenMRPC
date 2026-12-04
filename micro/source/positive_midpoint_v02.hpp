#pragma once
#include "limiter_measure_v02.hpp"
#include "numeric_stop_v02.hpp"
namespace p1v02 {
// Implicit midpoint of the actual nonlinear capped flux, not BE hidden
// inside a Strang wrapper. Positive RHS is ensured by a priori rate bounds.
inline p1::Status diffuse_midpoint(const p1compact::Plan&p,const std::vector<double>&N,
    double dt,p1compact::Step&output,p1compact::Diagnostics&observed,
    LimiterMeasure&impact,p1compact::RuntimeGuard guard={}){
  const auto n=p.geometry.volume_m3.size();if(N.size()!=n||!std::isfinite(dt)||dt<0.)return p1::Status::invalid_layout;
  p1compact::Sum initial;std::vector<double>upper(n,0.);
  for(std::size_t i=0;i<n;++i){if(!p1compact::finite_nonnegative(N[i])||!(p.geometry.volume_m3[i]>0.))return p1::Status::invalid_layout;initial.add(N[i]);}
  for(const auto&f:p.faces){upper[f.i]+=32.*f.T;upper[f.j]+=32.*f.T;}for(const auto&w:p.walls)upper[w.i]+=w.g;
  double bound=0.;for(std::size_t i=0;i<n;++i)bound=std::max(bound,upper[i]/p.geometry.volume_m3[i]);
  const double wanted=std::max(1.,std::ceil(dt*bound/1.8));if(!std::isfinite(wanted)||wanted>1000000.)return stop(p1::Status::resource_stop,StopReason::fv_solver,"midpoint/subcycle_cap");
  const auto cycles=std::size_t(wanted);p1compact::Step result;result.counts=N;result.bottom_n.assign(p.geometry.nx*p.geometry.ny,0.);result.top_n=result.bottom_n;
  observed=p1compact::Diagnostics{};observed.nonlinear_equation_relative_residual=0.;observed.original_equation_relative_residual=0.;observed.frozen_reconstructed_matrix_relative_residual=0.;impact=LimiterMeasure{};
  if(dt==0.||initial.v==0.){result.diagnostics=observed;output=std::move(result);return p1::Status::ok;}
  std::vector<double>oldrho(n),rho(n),mid(n),gf(p.faces.size()),gb(gf.size()),diag(n),rhs(n),linear(n),next(n),residual(n),raw;
  double elapsed=0.;for(std::size_t sub=0;sub<cycles;++sub){const double target=sub+1==cycles?dt:dt*double(sub+1)/double(cycles),h=target-elapsed;const auto before=result.counts;
    p1compact::Sum mass;for(std::size_t i=0;i<n;++i){oldrho[i]=before[i]/p.geometry.volume_m3[i];rho[i]=oldrho[i];mass.add(before[i]);}
    if(!(h>0.)||!std::isfinite(mass.v)||mass.v<=0.)return p1::Status::invalid_layout;
    bool accepted=false;std::uint64_t outer_used=0;
    for(unsigned outer=0;outer<64;++outer){outer_used=outer+1;if(guard.keep_running&&!guard.keep_running(guard.context))return stop(p1::Status::resource_stop,StopReason::wall_budget,"midpoint/Picard_wall",outer);
      for(std::size_t i=0;i<n;++i)mid[i]=.5*oldrho[i]+.5*rho[i];
      auto s=p1compact::reconstructed_rates(p,mid,gf,gb,observed);if(s!=p1::Status::ok)return s;
      diag=p.geometry.volume_m3;rhs=before;
      for(std::size_t k=0;k<p.faces.size();++k){const auto&f=p.faces[k];diag[f.i]+=.5*h*gf[k];diag[f.j]+=.5*h*gb[k];const double transfer=.5*h*(gf[k]*oldrho[f.i]-gb[k]*oldrho[f.j]);rhs[f.i]-=transfer;rhs[f.j]+=transfer;}
      for(const auto&w:p.walls){diag[w.i]+=.5*h*w.g;rhs[w.i]-=.5*h*w.g*oldrho[w.i];}
      for(std::size_t i=0;i<n;++i)if(!(diag[i]>0.)||!std::isfinite(diag[i])||!p1compact::finite_nonnegative(rhs[i]))return p1::Status::negative_population;
      linear=rho;bool solved=false;
      for(unsigned inner=0;inner<512;++inner){if((inner%8)==0&&guard.keep_running&&!guard.keep_running(guard.context))return stop(p1::Status::resource_stop,StopReason::wall_budget,"midpoint/linear_wall",inner);++observed.linear_iterations;
        next=rhs;for(std::size_t k=0;k<p.faces.size();++k){const auto&f=p.faces[k];next[f.i]+=.5*h*gb[k]*linear[f.j];next[f.j]+=.5*h*gf[k]*linear[f.i];}
        for(std::size_t i=0;i<n;++i){next[i]/=diag[i];if(!p1compact::finite_nonnegative(next[i]))return p1::Status::negative_population;residual[i]=diag[i]*next[i]-rhs[i];}
        for(std::size_t k=0;k<p.faces.size();++k){const auto&f=p.faces[k];residual[f.i]-=.5*h*gb[k]*next[f.j];residual[f.j]-=.5*h*gf[k]*next[f.i];}
        p1compact::Sum norm;for(double x:residual)norm.add(std::abs(x));const double relative=norm.v/mass.v;
        if(!std::isfinite(relative))return p1::Status::nonfinite;linear.swap(next);if(relative<=1e-14){observed.frozen_reconstructed_matrix_relative_residual=std::max(observed.frozen_reconstructed_matrix_relative_residual,relative);solved=true;break;}
      }
      if(!solved)return stop(p1::Status::partial_unresolved,StopReason::fv_solver,"midpoint/linear_iteration_limit",512);
      rho.swap(linear);for(std::size_t i=0;i<n;++i)mid[i]=.5*oldrho[i]+.5*rho[i];
      s=p1compact::nonlinear_outflow(p,mid,raw,observed);if(s!=p1::Status::ok)return s;p1compact::Sum fresh;
      for(std::size_t i=0;i<n;++i)fresh.add(std::abs(p.geometry.volume_m3[i]*rho[i]-before[i]+h*raw[i]));
      const double relative=fresh.v/mass.v;if(!std::isfinite(relative))return p1::Status::nonfinite;
      if(relative<=1e-12){observed.nonlinear_equation_relative_residual=std::max(observed.nonlinear_equation_relative_residual,relative);accepted=true;break;}
    }
    observed.picard_iterations=std::max(observed.picard_iterations,outer_used);
    if(!accepted)return stop(p1::Status::partial_unresolved,StopReason::fv_solver,"midpoint/Picard_iteration_limit",64);
    for(std::size_t i=0;i<n;++i)result.counts[i]=p.geometry.volume_m3[i]*rho[i];
    LimiterMeasure single;auto s=measure(p,mid,before,result.counts,h,single);if(s!=p1::Status::ok)return s;
    if(single.max_limited_relative_residual>1e-12)return stop(p1::Status::partial_unresolved,StopReason::fv_solver,"midpoint/accepted_measure_mismatch");
    impact.add(single);observed.original_equation_relative_residual=std::max(observed.original_equation_relative_residual,single.max_original_relative_residual);
    for(const auto&w:p.walls){const double amount=h*w.g*mid[w.i];if(!p1compact::finite_nonnegative(amount))return p1::Status::negative_population;result.outward_n[w.face]+=amount;result.outward_z_moment_n_m[w.face]+=amount*w.z_m;if(w.face==4)result.bottom_n[w.xy_patch]+=amount;if(w.face==5)result.top_n[w.xy_patch]+=amount;}
    elapsed=target;
  }
  p1compact::Sum final;for(double value:result.counts)final.add(value);for(double value:result.outward_n)final.add(value);
  result.relative_number_residual=(final.v-initial.v)/initial.v;if(!std::isfinite(result.relative_number_residual)||std::abs(result.relative_number_residual)>1e-10)return p1::Status::charge_budget_stop;
  result.minimum_count=*std::min_element(result.counts.begin(),result.counts.end());result.diagnostics=observed;output=std::move(result);return p1::Status::ok;
}
} // namespace p1v02
