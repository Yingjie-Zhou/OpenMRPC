#pragma once
#include "p1_engine_abi_draft_v03.hpp"
namespace p1 {
// Optional supplement; v03 ABI and all frozen controls stay unchanged.
// Static geometry only is prepared/cached. E and its norm always belong to
// the requested successful field/source epoch, never an older solved field.
struct IonCentreCacheReceiptV1 {
  std::uint64_t field_epoch=0,source_epoch=0,points=0;
  double max_X_independent_norm_V_m=0.;
};
struct IonCentreSamplerV1 {
  std::uint32_t version=1;void* context=nullptr;
  std::uint64_t count=0;Text geometry_identity{},point_bits_sha256{};
  Status (*sample)(void*,std::uint64_t field_epoch,std::uint64_t source_epoch,
                   Vec3* E_V_m,double* exact_norm_V_m,std::uint64_t count,
                   IonCentreCacheReceiptV1*)=nullptr;
  // Same prepared indices/weights and n-order component arithmetic as the
  // ordinary FieldServices sample at these exact points. Norm is original
  // hypot(hypot(Ex,Ey),Ez), finite-checked. Vertex bound/potential are unused
  // by ion properties and are not returned. No flight-bound claim.
};
// Proposed C entries, not yet compiled or enabled:
Status engine_ion_centres_v1(const Engine*,const Vec3**,std::uint64_t*,Text*) noexcept;
Status engine_bind_ion_centre_sampler_v1(Engine*,const IonCentreSamplerV1*) noexcept;
// Private v2b extension; keep the archived V1 sampler and engine ABI intact.
struct LiveIonOperands {
  void* context=nullptr;
  double mobility_upper=0.,diffusivity_upper=0.;
  Status (*sample)(void*,std::size_t,std::uint64_t,Vec3*,double*)=nullptr;
  // Upper bound of each positive-plus-negative component envelope.
  Status (*field_bounds)(void*,std::uint64_t,std::uint64_t,Vec3*)=nullptr;
};
Status engine_bind_live_ion_operands(Engine*,const LiveIonOperands*) noexcept;
} // namespace p1
