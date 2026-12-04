#pragma once
#include "p1_numeric_core_v01.hpp"
#include <vector>

namespace p1electron {
using p1::Vec3;using p1::Status;
struct State {Vec3 position_m{},velocity_m_s{};double time_s=0.,weight=1.;std::uint64_t identity=0;};
// Same nonrelativistic energy convention as the frozen microscopic consumer,
// expressed in SI binary64; no artificial 0.025eV mesh or energy-floor step.
constexpr double electron_mass_energy_eV=510998.910;
constexpr double c_m_s=299792458.;
constexpr double speed_squared_per_eV=2.*c_m_s*c_m_s/electron_mass_energy_eV;
double energy_eV(const State&) noexcept;
Status from_native(Vec3 position_m,double time_s,double weight,
                   const k31::Input&,State& out) noexcept;
Status to_native(const State&,k31::Input& out) noexcept;
struct Flight {
  State end{},midpoint{};double duration_s=0.;
  Vec3 original_start_field_V_m{};
  double work_eV=0.,energy_residual_eV=0.,boundary_roundoff_m=0.;
  double velocity_defect_m_s=0.,position_defect_m=0.;
  // -1 means no face. All six exits are recorded, never silently wrapped.
  int outward_face=-1;std::uint64_t field_epoch=0;
};
// Exact frozen-uniform-field parabolic primitive, also used for first-face
// search inside Velocity-Verlet. Every first positive root is analytic.
Status uniform_flight(const State&,Vec3 field_V_m,Vec3 domain_lower_m,
                      Vec3 domain_upper_m,double requested_dt_s,
                      std::uint64_t field_epoch,Flight& out) noexcept;
// Spatially varying frozen-epoch field, second-order Velocity-Verlet. The
// returned defects must be checked by the caller before any publication.
Status velocity_verlet(const State&,const p1::FieldServices&,Vec3 lower_m,
                       Vec3 upper_m,double requested_dt_s,
                       std::uint64_t field_epoch,Flight& out) noexcept;
struct Reward {double weight=0.,ionization_n=0.,attachment_n=0.,exposure_n_s=0.,signed_number_residual=0.;};
Status constant_reward(double weight,double beta_per_s,double alpha_per_s,
                       double duration_s,Reward& out) noexcept;
Status allocate_source_counts(double total,const double raw[3],double sum_raw,double out[3]) noexcept;
struct RewardQuadrature {
  Reward value{};double coefficient_defect=0.;
  p1::Vec3 weighted_displacement_n_m{};double current_quadrature_defect_n_m=0.;
  p1::PairSourceSample source[3]{};
};
// Simpson/midpoint defect is exposed, not accepted automatically. Caller
// controls step tolerance, publishes all three source nodes atomically and
// accounts for unresolved error before advancing a coupled field epoch.
Status flight_reward(const p1core::CollisionModel&,const State& begin,
                     const Flight&,RewardQuadrature& out) noexcept;
class PrimaryTimeline {
  std::vector<p1::PrimaryBirth> births_;std::size_t next_=0;std::uint64_t generation_=0;
 public:
  struct Slice {const p1::PrimaryBirth* data=nullptr;std::size_t begin=0,count=0;std::uint64_t generation=0;};
  PrimaryTimeline(const p1::PrimaryBatch&,Vec3 lower_m,Vec3 upper_m);
  double next_time_s()const noexcept;
  Status prepare_due(double time_s,Slice& out)const noexcept;
  Status commit_due(const Slice&)noexcept;
  // Admission is independent of integer/mean/tail phase: a late birth is
  // never thrown away or converted into a zero source. Exact input order.
  std::size_t consumed()const noexcept{return next_;}
  std::size_t size()const noexcept{return births_.size();}
};
struct LocalParticle {State state{};std::uint64_t cell=0;};
struct ResampleReceipt {double mass_before=0.,mass_after=0.,max_cell_relative_residual=0.;std::uint64_t occupied_cells=0;};
// Each occupied cell retains its exact total number (last weight is the
// residual). A destination too small to keep every cell is explicitly refused.
// Spatial/energy moments may change; real field/projection error remains a
// separate convergence/epoch qualification, not claimed by mass preservation.
Status resample_local(const std::vector<LocalParticle>&,std::size_t target,
                      p1core::OpenRandom&,std::vector<LocalParticle>& out,
                      ResampleReceipt& receipt) noexcept;
} // namespace p1electron
