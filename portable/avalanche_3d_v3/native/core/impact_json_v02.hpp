#pragma once
#include "limiter_measure_v02.hpp"
#include <iomanip>
#include <sstream>
namespace p1v02 {
inline std::string ratio_json(double numerator,double denominator){if(denominator==0.)return "null";std::ostringstream s;s<<std::setprecision(17)<<numerator/denominator;return s.str();}
inline std::string impact_json(const LimiterMeasure&m){
  std::ostringstream s;s<<std::setprecision(17)<<"{\"accepted_species_substeps\":"<<m.accepted_steps<<",\"physical_face_evaluations_once_per_accepted_species_substep\":"<<m.accepted_faces
    <<",\"capped_faces\":"<<m.capped_faces<<",\"zero_front_faces\":"<<m.zero_front_faces
    <<",\"requested_cross_transfer_n\":"<<m.requested_cross_transfer_n<<",\"absolute_pre_post_flux_difference_transfer_n\":"<<m.missing_transfer_n
    <<",\"absolute_pre_post_flux_difference_transfer_C\":"<<m.missing_transfer_n*1.602176634e-19
    <<",\"original_absolute_transfer_n\":"<<m.original_absolute_transfer_n<<",\"limited_absolute_transfer_n\":"<<m.limited_absolute_transfer_n
    <<",\"affected_cell_population_n_species_substeps\":"<<m.affected_population_n<<",\"all_cell_population_n_species_substeps\":"<<m.incident_population_n
    <<",\"net_divergence_L1_difference_n\":"<<m.state_L1_residual_difference_n
    <<",\"net_redistribution_TV_n\":"<<.5*m.state_L1_residual_difference_n<<",\"net_redistribution_TV_C\":"<<.5*m.state_L1_residual_difference_n*1.602176634e-19
    <<",\"accepted_initial_population_n_species_substeps\":"<<m.initial_population_n
    <<",\"net_redistribution_TV_fraction\":"<<ratio_json(.5*m.state_L1_residual_difference_n,m.initial_population_n)
    <<",\"charge_weighted_cross_flux_difference_fraction\":"<<ratio_json(m.missing_transfer_n,m.requested_cross_transfer_n)
    <<",\"affected_population_fraction\":"<<ratio_json(m.affected_population_n,m.incident_population_n)
    <<",\"max_original_tensor_relative_residual\":"<<m.max_original_relative_residual<<",\"max_limited_true_NL_relative_residual\":"<<m.max_limited_relative_residual
    <<",\"denominator_zero_semantics\":\"null_when_no_requested_cross_transfer_or_population;not_zero_measured_error\""
    <<",\"scope\":\"accepted_state_or_implicit_midpoint_only;counts_distinct_from_repeated_Picard_reconstructions;sum_absolute_transfers_not_net_charge_loss_or_unique_ions\"}";
  return s.str();
}
} // namespace p1v02
