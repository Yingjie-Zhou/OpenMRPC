#pragma once
#include "ion_fv_transport_v01.hpp"
namespace p1ion {
p1::Status transport_step_gold(const Geometry&,const std::vector<CellProperties>&,
                               const std::vector<double>&,const std::vector<double>&,
                               double,TransportResult&)noexcept;
}
