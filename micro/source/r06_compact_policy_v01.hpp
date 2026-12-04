#pragma once
#include "p1_engine_abi_draft_v03.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

namespace p1r06 {
inline constexpr double retired_electron_fraction=1e-15;
struct Cadence {unsigned regime=0;double interval_s=0.,origin_s=0.;};
inline p1::Status cadence(double time_s,double live_electron_n,double ion_dt_s,Cadence& out)noexcept{
  if(!std::isfinite(time_s)||time_s<0.||!std::isfinite(live_electron_n)||live_electron_n<0.||!std::isfinite(ion_dt_s)||ion_dt_s<=0.)return p1::Status::invalid_layout;
  Cadence c;
  if(live_electron_n>0.)c=time_s<.6e-9?Cadence{0,2e-12,0.}:Cadence{1,10e-12,.6e-9};
  else if(time_s<50e-9)c={2,ion_dt_s,0.};
  else if(time_s<400e-9)c={3,std::max(ion_dt_s,2e-9),50e-9};
  else c={4,std::max(ion_dt_s,5e-9),400e-9};
  out=c;return p1::Status::ok;
}
inline p1::Status next_target(double now,const Cadence& c,double& out)noexcept{
  if(!std::isfinite(now)||!std::isfinite(c.interval_s)||c.interval_s<=0.||!std::isfinite(c.origin_s)||now<c.origin_s)return p1::Status::invalid_layout;
  double index=std::floor((now-c.origin_s)/c.interval_s)+1.;
  if(!std::isfinite(index)||index<1.||index>=9007199254740992.)return p1::Status::unsupported_scenario;
  double target=c.origin_s+index*c.interval_s;
  for(unsigned i=0;target<=now&&i<4;++i){index+=1.;target=c.origin_s+index*c.interval_s;}
  if(!std::isfinite(target)||!(target>now))return p1::Status::partial_unresolved;out=target;return p1::Status::ok;
}
inline p1::Status capacity(std::uint64_t requested,std::uint64_t axis_nodes,std::uint64_t readouts,std::uint64_t limit,std::uint64_t& out)noexcept{
  if(!requested||!axis_nodes||axis_nodes>=100000||readouts>=100000||limit>=5000000||limit<=16384+8*axis_nodes+1)return p1::Status::invalid_layout;
  const std::uint64_t words=1+3*axis_nodes+6+12+readouts;
  const auto n=std::min(requested,(limit-16384-8*axis_nodes-1)/(8*words));
  if(!n||8*(axis_nodes+n*words)+16384>=limit)return p1::Status::output_bound;
  out=n;return p1::Status::ok;
}
inline p1::Status retirement_allowed(double live,std::uint64_t pending,double original_birth_scale,bool& out)noexcept{
  if(!std::isfinite(live)||live<0.||!std::isfinite(original_birth_scale)||original_birth_scale<1.)return p1::Status::invalid_layout;
  out=pending==0&&live>0.&&live<=retired_electron_fraction*original_birth_scale;return p1::Status::ok;
}
} // namespace p1r06
