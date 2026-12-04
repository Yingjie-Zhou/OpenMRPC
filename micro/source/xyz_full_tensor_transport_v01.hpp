#pragma once
#include "p3_compact_monotone_fv_v01.hpp"
#include "limiter_measure_v02.hpp"
#include "structured_advection.hpp"
namespace p1full {
// A frozen spatial/temporal coefficient operand, not an implicit average of
// field vectors. The engine must establish its real time/epoch provenance.
struct Cell {
  p1::Vec3 velocity_m_s[2]{};
  p1core::DiffusionTensor diffusion[2]{};
  double alpha_m3_s=0.;
};
using Support=std::array<p1v02::IndexBox,2>;
struct Result {
  p1ion::TransportResult transport;
  // The engine attributes each actual pair removal to its actual field and
  // time. No fabricated high-field attribution is computed in this kernel.
  std::vector<double> recombined_pairs_by_cell;
  double drift_wall_s=0.,diffusion_wall_s=0.,reaction_wall_s=0.;
  double max_relative_number_residual=0.;
  Support support{p1v02::IndexBox({}),p1v02::IndexBox({})};
  p1v02::IndexBox recombination_support{{}};
  bool support_valid=false;
  double max_dust_clipped_fraction=0.,max_dust_compensation_roundoff_fraction=0.;
  double max_dust_relative_z_moment=0.,max_dust_represented_increase_fraction=0.;
  // One observation per nonempty MUSCL FE stencil box / diffusion output box.
  double active_box_cell_fraction_sum=0.,active_box_mean_cell_fraction=0.;
  std::uint64_t active_box_observations=0;
  p1v02::LimiterMeasure limiter[2];p1v02::AdvectionDiagnostics advection[2];
};
struct Workspace {
  p1v02::StencilGrid grid;
  std::array<p1v02::StructuredDiffusion,2> diffusion;
  std::array<p1v02::StructuredAdvection,2> advection;
  std::array<p1v02::DiffusionTensorSoA,2> tensor_input;
};
struct Options {
  bool symmetric_second_order=false,accepted_limiter_measure=false;
  Workspace* workspace=nullptr;
  const p1v02::IndexBox* sampled_cells=nullptr;
  double drift_rate_upper=0.,diffusion_rate_upper=0.;
  // Engine invariant: each species is exactly zero outside its box.
  // Ordinary callers leave this null and the input is validated over the domain.
  const Support* trusted_support=nullptr;
};
p1::Status transport_frozen_epoch(const p1ion::Geometry&,
  const std::vector<Cell>&,const std::vector<double>&positive_n,
  const std::vector<double>&negative_n,double dt_s,
  const p1compact::BoundaryTensorTrace (&wall_trace)[2],
  Result&,p1compact::Diagnostics (&observed)[2],p1compact::RuntimeGuard={},Options={})noexcept;
} // namespace p1full
