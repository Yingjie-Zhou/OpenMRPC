#pragma once
#include "electron_math_v01.hpp"
#include <memory>
#include <queue>
namespace p1electron {
inline constexpr double ess_resample_fraction=.75;
inline constexpr std::array<std::size_t,3> resample_XYZ_fine{{32,32,48}},resample_XYZ_floor{{8,8,8}};
inline constexpr std::array<std::size_t,3> resample_RZ_fine{{64,1,64}},resample_RZ_floor{{16,1,16}};
struct PopulationConfig {
  std::size_t representatives=1024,integer_limit=1024;
  p1::Vec3 lower_m{},upper_m{};
  bool axisymmetric_RZ=false,protect_tail_regrowth=false;double radial_limit_m=250e-6;
  double position_tolerance_m=1e-9,energy_tolerance_eV=1e-5,reward_relative_tolerance=1e-3;
  double tail_mass_trigger_n=64.;std::size_t max_candidates_per_frontier=10000000;
  double applied_field_magnitude_V_m=0.;
};
struct FaceArrival {double time_s=0.;p1::Vec3 position_m{};std::uint32_t face=0;double electron_n=0.;};
struct PopulationStep {
  std::vector<p1::PairSourceSample> ion_sources;
  std::vector<FaceArrival> collected;
  double ionization_n=0.,attachment_n=0.,resampling_number_residual=0.;
  double max_energy_defect_eV=0.,hazard_roundoff=0.,max_boundary_roundoff_m=0.,max_current_quadrature_defect_n_m=0.;
  double last_electron_fate_time_s=0.;
  p1::Vec3 weighted_displacement_n_m{};
  std::uint64_t candidates=0,accepted_collisions=0,null_collisions=0,joint_rejections=0,internal_flight_steps=0,weighted_accepted_collisions=0,integer_flight_steps=0,weighted_flight_steps=0,tail_flight_steps=0;
};
struct WeightStatistics {
  double sum_w=0.,ess=0.,maximum_weight=0.,maximum_energy_eV=0.;
  std::size_t positive_particles=0;
};
// Pure helpers shared by production and the one cold semantic precheck.
// Zero weights are not sampled; every strictly positive subnormal is kept.
p1::Status weight_statistics(const std::vector<State>&,WeightStatistics&)noexcept;
bool canonicalize_final_horizon_time(double begin,double horizon,double requested_dt,Flight&,bool real_collision=false)noexcept;
p1::Status adaptive_local_cells(const std::vector<State>&,const PopulationConfig&,
                               std::vector<LocalParticle>&,std::array<std::size_t,3>&,
                               std::size_t& occupied)noexcept;
class Population {
  friend struct PopulationColdFixtureV02;
  struct Particle {
    State state{};double hazard=0.;bool alive=true;p1core::OpenRandom rng;
    Particle(std::uint64_t seed):rng(seed){}
  };
  struct Plan {
    std::size_t particle=0;Flight flight{};RewardQuadrature reward{};
    double bound_per_s=0.,ordering_time_s=0.,clock_projection_s=0.;bool collision=false;
  };
  struct Later {bool operator()(const Plan& a,const Plan& b)const{return a.ordering_time_s>b.ordering_time_s||(a.ordering_time_s==b.ordering_time_s&&a.particle>b.particle);}};
  std::string failure_detail_;std::uint64_t diagnostic_field_epoch_=0;
  p1::Status fail_trace(p1::Status,const char*,std::size_t,double,double,const char* exception="")noexcept;
  PopulationConfig config_;const p1core::CollisionModel& model_;p1::FieldServices field_;
  p1::TransportSeeds seeds_;p1core::OpenRandom prefix_rng_,resample_rng_;
  std::vector<Particle> particles_;std::vector<double> spine_cdf_linear_,spine_cdf_log_,spine_factor_linear_,spine_factor_log_;
  p1::Phase phase_=p1::Phase::integer_prefix;std::uint64_t next_identity_=0;
  double current_time_s_=0.,pending_resampling_residual_=0.;std::size_t alive_count_=0,peak_alive_=0;bool prefix_seen_=false;std::string prefix_proof_;
  std::uint64_t ess_resamples_=0,ess_checks_=0,resample_calls_=0,tail_regrowth_returns_=0;
  std::uint64_t accepted_field_observations_=0;double min_accepted_parallel_field_ratio_=0.,accepted_electron_exposure_n_s_=0.,below_half_bias_exposure_n_s_=0.;
  std::uint64_t initial_switch_resamples_=0,late_inject_resamples_=0,nonfinite_energy_observations_=0;
  std::uint64_t post_resample_observations_=0;
  std::uint64_t final_horizon_clock_projections_=0;double max_final_clock_projection_s_=0.;
  double minimum_post_resample_ess_=0.,max_snapshot_weight_fraction_=0.;
  double min_ess_observed_=0.,max_single_particle_weight_=0.,max_electron_energy_eV_=0.,max_accepted_electron_energy_eV_=0.;
  std::array<std::size_t,3> last_resample_grid_{{0,0,0}};std::size_t last_occupied_cells_=0;
  void observe_accepted(const State&)noexcept;
  enum class ResampleCause {initial_switch,late_inject,periodic_ess};
  void capture_prefix_proof(std::uint64_t,const PopulationStep&);
  p1::Status plan(std::size_t,double,std::uint64_t,Plan&)noexcept;
  p1::Status collide(std::size_t,PopulationStep&)noexcept;
  p1::Status synchronize(double,std::uint64_t,PopulationStep&)noexcept;
  p1::Status compact_resample(PopulationStep&,ResampleCause,double target_clock)noexcept;
  void commit_flight(std::size_t,const Plan&,PopulationStep&);
  k31::Input native_input(const State&)const;
  void native_velocity(State&,const k31::Input&)const;
  std::uint64_t new_identity();
 public:
  Population(PopulationConfig,const p1core::CollisionModel&,p1::FieldServices,p1::TransportSeeds);
  p1::Status inject(const p1::PrimaryBirth&)noexcept;
  p1::Status advance(double horizon_s,std::uint64_t field_epoch,PopulationStep&)noexcept;
  const std::string& failure_detail()const noexcept{return failure_detail_;}
  const std::string& prefix_proof()const noexcept{return prefix_proof_;}
  std::size_t peak_alive()const noexcept{return peak_alive_;}
  std::vector<State> states()const;
  double live_number()const noexcept;
  p1::Status align_empty_frontier(double actual_fate_time_s)noexcept;
  p1::Status advance_empty_frontier(double horizon_s)noexcept;
  p1::Status controlled_retire(double exact_clock,double original_birth_scale,
                              std::uint64_t pending_primary_electrons,double& retired_n)noexcept;
  double time_s()const noexcept{return current_time_s_;}
  p1::Phase phase()const noexcept{return phase_;}
  std::uint64_t ess_resamples()const noexcept{return ess_resamples_;}
  std::uint64_t ess_checks()const noexcept{return ess_checks_;}
  std::uint64_t tail_regrowth_returns()const noexcept{return tail_regrowth_returns_;}
  std::uint64_t accepted_field_observations()const noexcept{return accepted_field_observations_;}
  double min_accepted_parallel_field_ratio()const noexcept{return min_accepted_parallel_field_ratio_;}
  double accepted_electron_exposure_n_s()const noexcept{return accepted_electron_exposure_n_s_;}
  double below_half_bias_exposure_n_s()const noexcept{return below_half_bias_exposure_n_s_;}
  std::uint64_t resample_calls()const noexcept{return resample_calls_;}
  std::uint64_t initial_switch_resamples()const noexcept{return initial_switch_resamples_;}
  std::uint64_t late_inject_resamples()const noexcept{return late_inject_resamples_;}
  std::uint64_t nonfinite_energy_observations()const noexcept{return nonfinite_energy_observations_;}
  double minimum_post_resample_ess()const noexcept{return minimum_post_resample_ess_;}
  double max_snapshot_weight_fraction()const noexcept{return max_snapshot_weight_fraction_;}
  std::uint64_t final_horizon_clock_projections()const noexcept{return final_horizon_clock_projections_;}
  double max_final_clock_projection_s()const noexcept{return max_final_clock_projection_s_;}
  double min_ess_observed()const noexcept{return min_ess_observed_;}
  double max_single_particle_weight()const noexcept{return max_single_particle_weight_;}
  double max_electron_energy_eV()const noexcept{return max_electron_energy_eV_;}
  double max_accepted_electron_energy_eV()const noexcept{return max_accepted_electron_energy_eV_;}
  std::uint64_t resample_rng_draws()const noexcept{return resample_rng_.draws;}
  std::array<std::size_t,3> last_resample_grid()const noexcept{return last_resample_grid_;}
  std::size_t last_occupied_cells()const noexcept{return last_occupied_cells_;}
};
} // namespace p1electron
