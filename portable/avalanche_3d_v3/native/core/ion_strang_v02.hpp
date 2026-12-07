#pragma once
#include "xyz_full_tensor_transport_v01.hpp"
#include "positive_midpoint_v02.hpp"
#include <chrono>
namespace p1v02 {
inline p1::Status strang(const p1ion::Geometry&g,const std::vector<p1full::Cell>&cells,
    const std::vector<double>&plus,const std::vector<double>&minus,double dt,
    const p1compact::BoundaryTensorTrace(&trace)[2],p1full::Result&output,
    p1compact::Diagnostics(&observed)[2],p1compact::RuntimeGuard guard){
  const auto n=g.volume_m3.size();if(plus.size()!=n||minus.size()!=n||cells.size()!=n||!std::isfinite(dt)||dt<0.)return p1::Status::invalid_layout;
  std::vector<p1core::DiffusionTensor>D[2];std::vector<p1::Vec3>v[2];p1compact::Plan plans[2];
  for(unsigned s=0;s<2;++s){D[s].resize(n);v[s].resize(n);for(std::size_t i=0;i<n;++i){D[s][i]=cells[i].diffusion[s];v[s][i]=cells[i].velocity_m_s[s];}auto status=p1compact::build(g,D[s],trace[s],plans[s]);if(status!=p1::Status::ok)return status;}
  p1full::Result result;result.transport.positive_n=plus;result.transport.negative_n=minus;result.recombined_pairs_by_cell.assign(n,0.);
  for(unsigned s=0;s<2;++s){result.transport.bottom_n[s].assign(g.nx*g.ny,0.);result.transport.top_n[s]=result.transport.bottom_n[s];}
  using Clock=std::chrono::steady_clock;
  auto reaction=[&](double h)->p1::Status{
    const auto began=Clock::now();for(std::size_t i=0;i<n;++i){if((i%4096)==0&&guard.keep_running&&!guard.keep_running(guard.context))return stop(p1::Status::resource_stop,StopReason::wall_budget,"Strang/reaction_wall");
      p1core::PairStep pair;auto status=p1core::recombine_counts(result.transport.positive_n[i],result.transport.negative_n[i],g.volume_m3[i],cells[i].alpha_m3_s,h,pair);if(status!=p1::Status::ok)return status;
      result.transport.positive_n[i]=pair.positive_n;result.transport.negative_n[i]=pair.negative_n;result.recombined_pairs_by_cell[i]+=pair.removed_pairs_n;}
    result.reaction_wall_s+=std::chrono::duration<double>(Clock::now()-began).count();return p1::Status::ok;
  };
  auto accumulate=[&](unsigned s,const p1compact::Step&step){
    result.max_relative_number_residual=std::max(result.max_relative_number_residual,std::abs(step.relative_number_residual));
    for(unsigned face=0;face<6;++face){result.transport.outward_n[face][s]+=step.outward_n[face];result.transport.outward_z_moment_n_m[face][s]+=step.outward_z_moment_n_m[face];}
    for(std::size_t j=0;j<step.bottom_n.size();++j){result.transport.bottom_n[s][j]+=step.bottom_n[j];result.transport.top_n[s][j]+=step.top_n[j];}
  };
  auto advection=[&](double h)->p1::Status{
    const auto began=Clock::now();for(unsigned s=0;s<2;++s){auto&state=s==0?result.transport.positive_n:result.transport.negative_n;p1compact::Step step;AdvectionDiagnostics diag;
      auto status=advect(g,v[s],state,h,step,diag,guard);if(status!=p1::Status::ok)return status;state.swap(step.counts);accumulate(s,step);result.advection[s].substeps+=diag.substeps;result.advection[s].max_fe_outgoing_fraction=std::max(result.advection[s].max_fe_outgoing_fraction,diag.max_fe_outgoing_fraction);}
    result.drift_wall_s+=std::chrono::duration<double>(Clock::now()-began).count();return p1::Status::ok;
  };
  auto status=reaction(.5*dt);if(status!=p1::Status::ok)return status;status=advection(.5*dt);if(status!=p1::Status::ok)return status;
  auto began=Clock::now();for(unsigned s=0;s<2;++s){auto&state=s==0?result.transport.positive_n:result.transport.negative_n;p1compact::Step step;
    status=diffuse_midpoint(plans[s],state,dt,step,observed[s],result.limiter[s],guard);if(status!=p1::Status::ok)return status;state.swap(step.counts);accumulate(s,step);}
  result.diffusion_wall_s=std::chrono::duration<double>(Clock::now()-began).count();status=advection(.5*dt);if(status!=p1::Status::ok)return status;status=reaction(.5*dt);if(status!=p1::Status::ok)return status;
  p1compact::Sum pairs,initial,final,scale;for(std::size_t i=0;i<n;++i){pairs.add(result.recombined_pairs_by_cell[i]);initial.add(plus[i]-minus[i]);final.add(result.transport.positive_n[i]-result.transport.negative_n[i]);scale.add(plus[i]+minus[i]);}
  result.transport.recombined_pairs_n=pairs.v;for(const auto&face:result.transport.outward_n)final.add(face[0]-face[1]);result.transport.relative_signed_number_residual=scale.v>0.?(final.v-initial.v)/scale.v:0.;
  if(!std::isfinite(result.transport.relative_signed_number_residual)||std::abs(result.transport.relative_signed_number_residual)>1e-10)return p1::Status::charge_budget_stop;
  result.max_relative_number_residual=std::max(result.max_relative_number_residual,std::abs(result.transport.relative_signed_number_residual));output=std::move(result);return p1::Status::ok;
}
} // namespace p1v02
