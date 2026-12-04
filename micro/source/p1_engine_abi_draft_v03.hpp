#pragma once
#include <cstddef>
#include <cstdint>

// UNSIGNED DRAFT v03: C/F/A must bind centering, temporal bins and consumers.
// All numerical scalars are IEEE binary64. Units: m, s, V/m, C, eV and
// particle-number weights. No owner transfer through a borrowed view.
namespace p1 {
constexpr std::uint32_t abi_version=1;
enum class Status:std::uint32_t {
  ok=0,invalid_layout,invalid_primary,unbound_service,outside_domain,
  unsupported_energy,unsupported_field,unsupported_scenario,
  invalid_majorant,nonfinite,negative_population,charge_budget_stop,
  resource_stop,output_bound,partial_unresolved,not_ready
};
enum class Species:std::uint32_t {electron=0,positive_effective=1,negative_effective=2};
enum class Face:std::uint32_t {x_low=0,x_high=1,y_low=2,y_high=3,z_low=4,z_high=5};
enum class Phase:std::uint32_t {integer_prefix=0,weighted_mean=1,controlled_tail=2,finished=3,typed_stop=4};
enum class Lattice:std::uint32_t {cell_centres=0,nodes=1,explicit_coordinates=2};
enum class TransverseFieldBoundary:std::uint32_t {periodic_fft=0,zero_normal_dct=1,open_infinite_lattice=2};
enum class ReadoutBasis:std::uint32_t {planar_dielectric_reference=0,wp1_five_port=1,externally_defined=2};
struct Text {const char* data;std::uint64_t size;};
struct Vec3 {double x,y,z;};
struct GridView {
  std::uint32_t version=abi_version;Lattice lattice=Lattice::explicit_coordinates;
  std::uint64_t nx=0,ny=0,nz=0;
  // x fastest: (iz*ny+iy)*nx+ix. Coordinates and volumes are explicit so a
  // nodal Poisson lattice is never mistaken for transport control volumes.
  const double *x_m=nullptr,*y_m=nullptr,*z_m=nullptr,*volume_m3=nullptr;
  Vec3 lower_m{},upper_m{};
  TransverseFieldBoundary field_boundary=TransverseFieldBoundary::periodic_fft;
  Text identity_json{};
};
struct PrimaryBirth {
  std::uint64_t original_row=0,cluster_id=0,vertex_id=0;
  // UINT64_MAX denotes genuinely unknown pairing identity, never invented.
  std::uint64_t pair_id=UINT64_MAX;
  Species species=Species::electron;
  Vec3 position_m{},direction{};
  // In archived-calendar mode direction is the archived deterministic
  // launch transformed from the original azimuth; never sampled again.
  double time_s=0.,energy_eV=0.,particle_weight=1.;
  // time_s is relative to original gap entry. Native zero energy/direction
  // are retained here; an explicit separate launch policy may realize them from the frozen calendar.
};
struct TransportSeeds {
  std::uint64_t namespace_seed=0,collision=0,mean=0,resample=0,tail=0;
  // Exact archived five independent streams; no regenerated/derived seeds.
};
struct PrimaryBatch {
  std::uint32_t version=abi_version;
  const PrimaryBirth* births=nullptr;std::uint64_t count=0;
  std::uint64_t primary_seed=0;TransportSeeds seeds{};
  std::uint32_t gap=0;
  Text case_id{},primary_bytes_sha256{},primary_provenance_json{};
  // Input order is retained. A freezes stable(time,positive before electron,
  // cluster original index,species native index) and exact native-time
  // subtraction before one ns-to-s conversion. Never 0.5ps truncation.
};
struct FieldSample {
  Vec3 electric_V_m{};
  double potential_V=0.,proven_norm_bound_V_m=0.;
  std::uint64_t field_epoch=0;
  std::uint32_t norm_bound_valid=0;
};
struct Stencil {
  std::uint64_t index[8]{};double weight[8]{};
  std::uint32_t count=0;std::uint64_t field_epoch=0;
  // A missing/outside stencil is a typed error, not a renormalized loss.
  // F x/y are periodic centres; z includes both boundaries. C ions use
  // separate FV centres and conservative half-cell-to-node transfer.
};
struct FieldServices {
  std::uint32_t version=abi_version;void* context=nullptr;
  Status (*grid)(void*,GridView*)=nullptr;
  Status (*solve)(void*,const double* nodal_free_charge_C,std::uint64_t,
                  const double* bottom_surface_charge_C,const double* top_surface_charge_C,
                  std::uint64_t face_nodes,std::uint64_t source_epoch,std::uint64_t* field_epoch)=nullptr;
  // Each surface entry is signed free C per xy patch, not C/m2. F divides
  // by patch area internally. It is never also deposited into gas nodes.
  Status (*sample)(void*,Vec3,std::uint64_t epoch,FieldSample*)=nullptr;
  Status (*stencil)(void*,Vec3,std::uint64_t epoch,Stencil*)=nullptr;
  // Optional geometry-prepared sampling. The requested live epoch is checked
  // against the provider. The cached stencil's creation epoch is not reused.
  Status (*sample_prepared)(void*,const Stencil*,std::uint64_t requested_epoch,FieldSample*)=nullptr;
};
struct IonCoefficients {
  double mu_plus_m2_V_s=0.,mu_minus_m2_V_s=0.;
  double DL_plus_m2_s=0.,DT_plus_m2_s=0.,DL_minus_m2_s=0.,DT_minus_m2_s=0.;
  double alpha_m3_s=0.;
};
struct IonPropertyServices {
  std::uint32_t version=abi_version;void* context=nullptr;
  double number_density_m3=0.;Text scenario_id{},provenance_json{};
  Status (*evaluate_Td)(void*,double field_magnitude_Td,IonCoefficients*)=nullptr;
  // Domain and derived scenarios are configuration, not physical truth.
  // Unbound BOPP/NO_REC or outside the frozen curve returns unsupported.
};
struct ChargeLedger {
  double primary_electron_n=0.,primary_positive_n=0.;
  double ionization_pairs_n=0.,attached_electron_to_negative_n=0.,recombined_pairs_n=0.;
  double live_n[3]{},outward_face_n[6][3]{};
  double unresolved_live_n_bound[3]{},unresolved_induced_C_bound=0.;
  double initial_signed_C=0.,current_signed_C=0.,charge_residual_C=0.;
  double total_absolute_charge_scale_C=0.;
};
struct PairSourceSample {
  double time_s=0.;Vec3 position_m{};
  double ionization_n=0.,attachment_n=0.;
  // One same event implies electron_delta=ionization-attachment,
  // positive_delta=ionization, negative_delta=attachment. Recombination
  // debits the identical pair amount from both effective ion populations.
};
struct AxisProjection {
  const double* local_z_nodes_m=nullptr;std::uint64_t count=0;
  Text WP1_Y_pin{},geometry_pin{},local_xyz_to_WP1_XYZ_json{};
};
struct ReadoutServices {
  void* context=nullptr;ReadoutBasis basis=ReadoutBasis::externally_defined;
  std::uint64_t count=0;Text port_order_json{},sign_and_units_json{},operator_pin{};
  Status (*weight_gradient)(void*,Vec3,std::uint64_t readout,Vec3*)=nullptr;
};
enum class InitialElectronLaunch:std::uint32_t {native_values=0,legacy_v04_archived_calendar=1};
struct Config {
  std::uint32_t version=abi_version,representatives=1024,integer_limit=1024;
  InitialElectronLaunch launch=InitialElectronLaunch::native_values;
  double gap_V=0.,gap_m=150e-6,temperature_K=293.15,pressure_Pa=101325.;
  GridView ion_transport_grid{};
  AxisProjection projection_axis{};
  std::uint64_t max_samples=2048,max_compact_bytes=4999999;
  double residual_mass_relative_bound=1e-5;
  Text native_collision_manifest{},numerical_config_json{};
};
struct Services {FieldServices field{};IonPropertyServices ions{};ReadoutServices readout{};};
struct StepReceipt {
  Status status=Status::not_ready;Phase phase=Phase::integer_prefix;
  double start_time_s=0.,end_time_s=0.,wall_s=0.,process_cpu_s=0.;
  std::uint64_t collisions=0,null_collisions=0,steps=0,field_epoch=0;
  ChargeLedger ledger{};Text typed_detail_json{};
};
struct CompactView {
  std::uint32_t version=abi_version;
  Text schema{},case_id{},primary_sha256{},manifest_json{};
  // Conservative time bins are not original per-face UID records. The
  // actual WP3 adapter must bind interpolation/ACK semantics explicitly.
  std::uint64_t sample_count=0,axis_nodes=0,readouts=0,storage_bytes=0;
  const double *times_s=nullptr,*axis_local_z_m=nullptr;
  const double *Qgas_species_C=nullptr; // [sample,axis_node,3(e,+,-)] signed C
  // Net gas Q is a consumer sum, not a duplicate stored array. Species
  // currents/populations must not be inferred from net charge.
  const double *face_delta_C=nullptr; // [sample,2(z low/high),3 species]
  const double *lateral_escape_delta_C=nullptr; // [sample,4,3]
  const double *induced_current_A=nullptr; // [sample,readout]
  ChargeLedger ledger{};
};
struct Engine;
Status engine_create(const Config*,const PrimaryBatch*,const Services*,Engine**) noexcept;
Status engine_advance(Engine*,double must_not_pass_time_s,StepReceipt*) noexcept;
Status engine_compact_view(const Engine*,CompactView*) noexcept;
void engine_destroy(Engine*) noexcept;
} // namespace p1
