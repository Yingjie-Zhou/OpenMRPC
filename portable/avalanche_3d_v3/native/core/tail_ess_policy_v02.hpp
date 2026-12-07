#pragma once
#include "p1_engine_abi_draft_v03.hpp"
#include <cmath>
namespace p1v02 {
inline bool tail_regrowth(bool enabled,p1::Phase phase,double mass,double threshold)noexcept{
  return enabled&&phase==p1::Phase::controlled_tail&&std::isfinite(mass)&&std::isfinite(threshold)&&threshold>0.&&mass>=threshold;
}
} // namespace p1v02
