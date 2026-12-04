#include "ion_policy_ruling01_v01.hpp"
#include <stdexcept>
namespace p1ion {
p1::Status Telemetry::add_accepted(double X,double pb,double mb,double pe,double me,double dt,double pairs)noexcept{
  for(double x:{X,pb,mb,pe,me,dt,pairs})if(!std::isfinite(x)||x<0.)return p1::Status::invalid_layout;
  const double mass_time=((.5*pb+.5*mb)+(.5*pe+.5*me))*dt;
  if(!std::isfinite(mass_time))return p1::Status::nonfinite;
  max_local_X_Td_observed=std::max(max_local_X_Td_observed,X);
  ion_number_time_s.add(mass_time);recombined_pairs.add(pairs);++accepted_cell_steps;
  if(X>ruling_upper_Td){ion_number_time_above_s.add(mass_time);recombined_pairs_above.add(pairs);++high_field_cell_steps;}
  return p1::Status::ok;
}
p1::Status Telemetry::add_actual_integral(double X,double time_integral,double pairs)noexcept{
  for(double x:{X,time_integral,pairs})if(!std::isfinite(x)||x<0.)return p1::Status::invalid_layout;
  max_local_X_Td_observed=std::max(max_local_X_Td_observed,X);ion_number_time_s.add(time_integral);recombined_pairs.add(pairs);++accepted_cell_steps;if(X>ruling_upper_Td){ion_number_time_above_s.add(time_integral);recombined_pairs_above.add(pairs);++high_field_cell_steps;}return p1::Status::ok;
}
bool Telemetry::ion_fraction(double& out)const noexcept{if(ion_number_time_s.value==0.)return false;out=ion_number_time_above_s.value/ion_number_time_s.value;return true;}
bool Telemetry::pair_fraction(double& out)const noexcept{if(recombined_pairs.value==0.)return false;out=recombined_pairs_above.value/recombined_pairs.value;return true;}
Policy::Policy(const std::string& csv,const std::string& scenario,double N,HighFieldPolicy high,std::uint32_t gate,const std::string& ruling_sha)
 :properties_(csv),requested_(scenario),resolved_(scenario),high_(high),gate_(gate),N_(N){
  if(!std::isfinite(N)||N<=0.||gate<1||gate>4)throw std::invalid_argument("ION_POLICY_GAS_OR_GATE");
  if(high_==HighFieldPolicy::explicit_boundary_hold_gate3_only&&gate_!=3)throw std::invalid_argument("BOUNDARY_HOLD_AUTHORIZED_GATE3_ONLY");
  if(high_!=HighFieldPolicy::strict_unsupported&&high_!=HighFieldPolicy::explicit_boundary_hold_gate3_only)throw std::invalid_argument("ION_HIGH_FIELD_POLICY_UNKNOWN");
  if(scenario=="BOPP_LOWER")resolved_="REFINE02_BINARY_PROBE";
  if(scenario=="WORKING")resolved_="REFINE02_WORKING";
  if(resolved_!="BASELINE_V04"&&resolved_!="REFINE02_WORKING"&&resolved_!="REFINE02_NO_REC_WORKING_MU"&&resolved_!="REFINE02_BINARY_PROBE"&&resolved_!="FIELD_CURVATURE"&&resolved_!="SPECIES"&&resolved_!="ANGULAR_SAME_DRIFT")throw std::invalid_argument("ION_SCENARIO_NOT_BOUND");
  if(resolved_!="BASELINE_V04"&&ruling_sha!="e372cd3d5237b488c9986f53a04177934d05c86cae77b7619e508a12a8ed3d5c")throw std::invalid_argument("ION_RULING01_PIN_REQUIRED");
  if(properties_.domain("WORKING").second!=ruling_upper_Td)throw std::invalid_argument("CSV_RULING_ENDPOINT_IDENTITY");
  status_=resolved_=="REFINE02_BINARY_PROBE"?"CONDITIONAL_NOMINAL_BINARY_PROBE_NOT_LOWER_BOUND_NOT_FIELD_CURVE_NOT_CALIBRATED":"CONDITIONAL_EFFECTIVE_ION_PROPERTIES_NOT_IDENTIFIED";
  if(resolved_=="BASELINE_V04")status_="BASELINE_V04_CONSTANT_UNMODIFIED";
  provenance_="{\"schema\":\"P1_GATE3_RULING01_ACTUAL_EVALUATOR\",\"ruling_sha256\":\""+ruling_sha+"\",\"property_identification\":\"NOT_IDENTIFIED\",\"charge_time_quadrature\":\"accepted physical-step trapezoid of per-cell counts; counts include volume\",\"threshold_Td_literal\":\"505.9631767513777\",\"default\":\"strict unsupported\"}";
}
p1::Status Policy::evaluate(double X,p1::IonCoefficients& out)const noexcept{
  if(!std::isfinite(X))return p1::Status::nonfinite;
  if(X<0.)return p1::Status::outside_domain;
  if(resolved_=="BASELINE_V04")return properties_.evaluate("BASELINE_V04",X,out);
  double query=X;
  if(X>ruling_upper_Td){if(high_!=HighFieldPolicy::explicit_boundary_hold_gate3_only||gate_!=3)return p1::Status::outside_domain;query=ruling_upper_Td;}
  const bool refined=resolved_=="REFINE02_WORKING"||resolved_=="REFINE02_NO_REC_WORKING_MU"||resolved_=="REFINE02_BINARY_PROBE";
  p1::IonCoefficients value;const auto status=properties_.evaluate(refined?"WORKING":resolved_,query,value);
  if(status!=p1::Status::ok)return status;
  // Explicit scenario override after endpoint lookup: never replace the
  // chosen alpha with the working endpoint while holding high-field data.
  if(resolved_=="REFINE02_NO_REC_WORKING_MU")value.alpha_m3_s=0.;
  if(resolved_=="REFINE02_BINARY_PROBE")value.alpha_m3_s=conditional_binary_alpha_m3_s;
  out=value;return p1::Status::ok;
}
p1::IonPropertyServices Policy::services()noexcept{
  p1::IonPropertyServices out;out.context=this;out.number_density_m3=N_;out.scenario_id={resolved_.data(),resolved_.size()};out.provenance_json={provenance_.data(),provenance_.size()};
  out.evaluate_Td=[](void* ctx,double X,p1::IonCoefficients* c){if(!ctx||!c)return p1::Status::invalid_layout;return static_cast<Policy*>(ctx)->evaluate(X,*c);};return out;
}
} // namespace p1ion
