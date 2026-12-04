#pragma once
#include "p1_engine_abi_draft_v03.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
namespace p1v02 {
// The declared domain is authoritative. No epsilon admits an outside point.
inline p1::Status bracket(const double* x,std::size_t n,double p,
                         std::size_t& left,double& fraction)noexcept{
  if(!x||n<2||!std::isfinite(p))return p1::Status::invalid_layout;
  if(p<x[0]||p>x[n-1])return p1::Status::outside_domain;
  if(p==x[n-1]){left=n-2;fraction=1.;return p1::Status::ok;}
  const auto hi=std::upper_bound(x,x+n,p);if(hi==x||hi==x+n)return p1::Status::invalid_layout;
  left=std::size_t(hi-x)-1;const double width=x[left+1]-x[left];
  if(!(width>0.)||!std::isfinite(width))return p1::Status::invalid_layout;
  fraction=(p-x[left])/width;
  if(!std::isfinite(fraction)||fraction<0.||fraction>1.)return p1::Status::invalid_layout;
  return p1::Status::ok;
}
} // namespace p1v02
