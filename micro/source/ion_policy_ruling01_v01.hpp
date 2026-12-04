#pragma once
#include "p1_numeric_core_v01.hpp"
#include <cmath>
#include <string>
namespace p1ion {
constexpr double ruling_upper_Td=505.9631767513777;
constexpr double conditional_binary_alpha_m3_s=6.886079686020721e-15;
enum class HighFieldPolicy {strict_unsupported,explicit_boundary_hold_gate3_only};
struct Sum {
  double value=0.,correction=0.;
  void add(double x){const double y=x-correction,t=value+y;correction=(t-value)-y;value=t;}
};
struct Telemetry {
  double max_local_X_Td_observed=0.;
  Sum ion_number_time_s,ion_number_time_above_s,recombined_pairs,recombined_pairs_above;
  std::uint64_t accepted_cell_steps=0,high_field_cell_steps=0;
  // Number-time has exactly the same ratio as signed-magnitude ion C-time,
  // since both effective ions have unit |e|. Counts already include dV.
  p1::Status add_accepted(double X_Td,double plus_begin_n,double minus_begin_n,
                         double plus_end_n,double minus_end_n,double dt_s,
                         double removed_pairs_n) noexcept;
  p1::Status add_actual_integral(double X_Td,double ion_number_time_s,double removed_pairs_n) noexcept;
  bool ion_fraction(double& out)const noexcept;
  bool pair_fraction(double& out)const noexcept;
};
class Policy {
  p1core::IonProperties properties_;
  std::string requested_,resolved_,status_,provenance_;
  HighFieldPolicy high_;
  std::uint32_t gate_;double N_;
 public:
  Policy(const std::string& csv,const std::string& scenario,double number_density_m3,
         HighFieldPolicy high_policy,std::uint32_t gate,
         const std::string& ruling_sha256);
  p1::Status evaluate(double local_X_Td,p1::IonCoefficients& out)const noexcept;
  p1::IonPropertyServices services()noexcept;
  const std::string& resolved_scenario()const{return resolved_;}
  const std::string& interpretation()const{return status_;}
  std::pair<double,double> transport_envelope() const {
    if(gate_!=3||!boundary_hold_enabled())return {};
    if(resolved_!="REFINE02_WORKING"&&resolved_!="REFINE02_BINARY_PROBE"&&
       resolved_!="REFINE02_NO_REC_WORKING_MU")return {};
    return properties_.transport_envelope("WORKING");
  }
  bool boundary_hold_enabled()const{return high_==HighFieldPolicy::explicit_boundary_hold_gate3_only;}
};
} // namespace p1ion
