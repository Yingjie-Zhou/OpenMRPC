#pragma once
#include "p1_engine_abi_draft_v03.hpp"
#include <algorithm>
#include <cmath>
namespace p1v02 {
struct TailRamp {
  double origin_s=-1.;
  // Resumed primary electrons reset the origin. The time is the accepted
  // engine frontier, not an estimated time or the first particle's clock.
  p1::Status propose(double now,bool electron_phase,double fine_dt,double& dt)noexcept{
    if(!std::isfinite(now)||now<0.||!std::isfinite(fine_dt)||fine_dt<=0.)return p1::Status::invalid_layout;
    if(electron_phase){origin_s=-1.;dt=fine_dt;return p1::Status::ok;}
    if(origin_s<0.)origin_s=now;
    const double age=now-origin_s;
    if(age<0.)return p1::Status::invalid_layout;
    if(now<origin_s+2e-9)dt=std::min(50e-12,origin_s+2e-9-now);
    else if(now<origin_s+20e-9)dt=std::min(200e-12,origin_s+20e-9-now);
    else dt=1e-9;
    return std::isfinite(dt)&&dt>0.?p1::Status::ok:p1::Status::partial_unresolved;
  }
};
} // namespace p1v02
