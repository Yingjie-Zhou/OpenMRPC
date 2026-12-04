#pragma once
#include "ion_policy_ruling01_v01.hpp"
#include <vector>
namespace p1ion {
struct FaceTransport {
  double area_m2=0.,distance_m=0.,velocity_m_s=0.,diffusion_m2_s=0.;
};
struct FVLineResult {
  std::vector<double> counts;double outward_low_n=0.,outward_high_n=0.,relative_number_residual=0.;
};
// A=0 is an explicit reflecting face (e.g. regular RZ axis), not a particle
// clamp. All nonzero end faces are absorbing. Distances are geometric half
// cells at boundaries. Continuous counts, no signed/negative-population fixup.
p1::Status implicit_sg_line(const std::vector<double>& counts,
                            const std::vector<double>& volume_m3,
                            const std::vector<FaceTransport>& faces,double dt_s,
                            FVLineResult& out)noexcept;
struct LineWorkspace {std::vector<double> forward,backward,diag,lower,upper,rhs,solution;};
p1::Status implicit_sg_line_workspace(const std::vector<double>&,const std::vector<double>&,const std::vector<FaceTransport>&,double,LineWorkspace&,FVLineResult&)noexcept;
struct Geometry {
  bool axisymmetric_RZ=false;
  std::size_t nx=0,ny=0,nz=0;
  std::vector<double> x_faces_m,y_faces_m,z_faces_m,volume_m3;
  std::vector<double> x_centres_m; // Required exact annular area-centroid r for RZ.
  // RZ x is r, ny=1, volume=pi*(rhi^2-rlo^2)*dz. No zero-radius cell.
};
struct CellProperties {
  p1::Vec3 E_V_m{};p1::IonCoefficients coefficients{};double X_Td=0.;
  double validated_norm_V_m=0.;bool norm_prevalidated=false;
};
struct TransportResult {
  std::vector<double> positive_n,negative_n;
  std::vector<double> bottom_n[2],top_n[2]; // Species+,−; exact xy FV patch flux.
  double outward_n[6][2]{},outward_z_moment_n_m[6][2]{};double recombined_pairs_n=0.;
  double relative_signed_number_residual=0.;Telemetry telemetry{};
};
// Positive implicit axis sweeps and paired reaction. For oblique anisotropic
// diffusion this revision explicitly returns unsupported_field; it never
// silently discards off-diagonal tensor coefficients. BASELINE isotropic and
// exactly axis-aligned field cases are supported. Gate3 qualification waits
// the positive full tensor flux implementation and real convergence evidence.
p1::Status transport_step(const Geometry&,const std::vector<CellProperties>&,
                          const std::vector<double>& positive_n,
                          const std::vector<double>& negative_n,double dt_s,
                          TransportResult& out)noexcept;
} // namespace p1ion

namespace p1ion {
// Baseline source-fold only: each staged source carries its actual number*time
// age at the sync point. A positive one-jump SG action folds that first age
// moment; nothing is advanced for a time before its birth. Caller must prove
// donor positivity/CFL and validate the multirate error against fine stepping.
p1::Status fold_pending_sources(const Geometry&,const std::vector<CellProperties>&,
                                const std::vector<double>& plus_source,
                                const std::vector<double>& minus_source,
                                const std::vector<double>& plus_age_number_s,
                                const std::vector<double>& minus_age_number_s,
                                TransportResult& out,double* max_source_out_fraction)noexcept;
}
