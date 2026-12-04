#pragma once
#include "p3_compact_monotone_fv_v01.hpp"
namespace p1v02 {
struct LimiterMeasure {
  std::uint64_t accepted_steps=0,accepted_faces=0,capped_faces=0,zero_front_faces=0;
  double requested_cross_transfer_n=0.,missing_transfer_n=0.;
  double original_absolute_transfer_n=0.,limited_absolute_transfer_n=0.;
  double incident_population_n=0.,initial_population_n=0.,affected_population_n=0.,state_L1_residual_difference_n=0.;
  double max_original_relative_residual=0.,max_limited_relative_residual=0.;
  void add(const LimiterMeasure&b){
    accepted_steps+=b.accepted_steps;accepted_faces+=b.accepted_faces;capped_faces+=b.capped_faces;zero_front_faces+=b.zero_front_faces;
    requested_cross_transfer_n+=b.requested_cross_transfer_n;missing_transfer_n+=b.missing_transfer_n;
    original_absolute_transfer_n+=b.original_absolute_transfer_n;limited_absolute_transfer_n+=b.limited_absolute_transfer_n;
    incident_population_n+=b.incident_population_n;initial_population_n+=b.initial_population_n;affected_population_n+=b.affected_population_n;state_L1_residual_difference_n+=b.state_L1_residual_difference_n;
    max_original_relative_residual=std::max(max_original_relative_residual,b.max_original_relative_residual);
    max_limited_relative_residual=std::max(max_limited_relative_residual,b.max_limited_relative_residual);
  }
};
// One evaluation at an ACCEPTED state (or midpoint) only. Iterative diagnostic
// counters remain separate. Each face occurs once per species/accepted step.
inline p1::Status measure(const p1compact::Plan&p,const std::vector<double>&rho,
                         const std::vector<double>&initial,const std::vector<double>&final,
                         double dt,LimiterMeasure&output){
  const auto n=p.geometry.volume_m3.size();if(rho.size()!=n||initial.size()!=n||final.size()!=n||!std::isfinite(dt)||dt<=0.)return p1::Status::invalid_layout;
  bool positive=false;for(double x:initial)if(x>0.)positive=true;if(!positive){output=LimiterMeasure{};return p1::Status::ok;}
  std::vector<double> f(p.faces.size()),b(f.size()),defect(n,0.),raw(n,0.),limited(n,0.);
  p1compact::Diagnostics scratch;auto status=p1compact::reconstructed_rates(p,rho,f,b,scratch);if(status!=p1::Status::ok)return status;
  LimiterMeasure result;result.accepted_steps=1;result.accepted_faces=p.faces.size();result.capped_faces=scratch.limited_ratio_cap_faces;result.zero_front_faces=scratch.limited_zero_front_faces;
  std::vector<unsigned char>affected(n,0);p1compact::Sum mass,original_norm,limited_norm,delta_norm;
  for(std::size_t k=0;k<p.faces.size();++k){const auto&face=p.faces[k];
    const double cross=p1compact::cross_flux(p,face,rho),original=face.T*(rho[face.i]-rho[face.j])+cross,
      actual=f[k]*rho[face.i]-b[k]*rho[face.j],delta=original-actual;
    if(!std::isfinite(original)||!std::isfinite(actual)||!std::isfinite(delta))return p1::Status::nonfinite;
    result.requested_cross_transfer_n+=dt*std::abs(cross);result.missing_transfer_n+=dt*std::abs(delta);
    result.original_absolute_transfer_n+=dt*std::abs(original);result.limited_absolute_transfer_n+=dt*std::abs(actual);
    raw[face.i]+=original;raw[face.j]-=original;limited[face.i]+=actual;limited[face.j]-=actual;
    defect[face.i]+=dt*delta;defect[face.j]-=dt*delta;
    // Exactly the same cap/zero-front predicate as reconstructed_rates;
    // no numerical epsilon identifies the active support.
    if(cross!=0.){const bool positive=cross>0.;const double donor=positive?rho[face.i]:rho[face.j],receiver=positive?rho[face.j]:rho[face.i];
      const double remaining=std::abs(cross)-std::min(std::abs(cross),face.T*receiver);
      if(remaining>0.&&(donor==0.||!std::isfinite(remaining/donor)||remaining/donor>31.*face.T))affected[face.i]=affected[face.j]=1;
    }
  }
  for(const auto&w:p.walls){const double flux=w.g*rho[w.i];raw[w.i]+=flux;limited[w.i]+=flux;}
  for(std::size_t i=0;i<n;++i){mass.add(initial[i]);result.incident_population_n+=rho[i]*p.geometry.volume_m3[i];if(affected[i])result.affected_population_n+=rho[i]*p.geometry.volume_m3[i];original_norm.add(std::abs(final[i]-initial[i]+dt*raw[i]));limited_norm.add(std::abs(final[i]-initial[i]+dt*limited[i]));delta_norm.add(std::abs(defect[i]));}
  result.state_L1_residual_difference_n=delta_norm.v;result.initial_population_n=mass.v;
  if(mass.v>0.){result.max_original_relative_residual=original_norm.v/mass.v;result.max_limited_relative_residual=limited_norm.v/mass.v;}
  output=result;return p1::Status::ok;
}
} // namespace p1v02
