#pragma once
#include "p1_engine_abi_draft_v03.hpp"
#include <vector>
namespace p1deposit {
constexpr double elementary_C=1.602176634e-19;
struct NodalSpecies {
  std::vector<double> electron_C,positive_C,negative_C;
  explicit NodalSpecies(std::size_t nodes):electron_C(nodes),positive_C(nodes),negative_C(nodes){}
};
struct Receipt {
  double original_positive_n=0.,original_negative_n=0.;
  double deposited_positive_C=0.,deposited_negative_C=0.;
};
// F z has Nz+1 endpoints/half volumes, C counts have Nz FV centres.
// x/y cell centres coincide. The allocation and all validation precede
// publication; each ion cell's count goes half to each adjacent z node.
p1::Status ions_to_nodes(const p1::GridView& field,const std::vector<double>& plus,
                         const std::vector<double>& minus,NodalSpecies& out,
                         Receipt& receipt) noexcept;
p1::Status electron_to_nodes(const p1::FieldServices&,p1::Vec3 position,
                             std::uint64_t field_epoch,double number_weight,
                             NodalSpecies& inout) noexcept;
p1::Status net_charge(const NodalSpecies&,std::vector<double>& out) noexcept;
} // namespace p1deposit
