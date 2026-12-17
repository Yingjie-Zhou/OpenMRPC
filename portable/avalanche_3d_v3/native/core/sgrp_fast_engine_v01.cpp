#include "p1_engine_abi_draft_v03.hpp"
#include "electron_population_v01.hpp"
#include "r06_compact_policy_v01.hpp"
#include "grid_deposition_v01.hpp"
#include "ion_fv_transport_v01.hpp"
#include "xyz_full_tensor_transport_v01.hpp"
#include "ion_timing_v02.hpp"
#include "numeric_stop_v02.hpp"
#include "impact_json_v02.hpp"
#include "workspace_equivalence_v01.hpp"
#include "ion_field_cache_v01.hpp"
#include "portable_sha256.hpp"
#include <cstring>
#include "json_cold_v01.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <ctime>
#include <numeric>
#include <sstream>
#include <iomanip>
#include <stdexcept>
namespace p1 {
namespace {
constexpr double eC=p1deposit::elementary_C;
thread_local std::string last_error;thread_local bool bounded_error_only=false;
struct WallScope {double& bucket;std::chrono::steady_clock::time_point begin=std::chrono::steady_clock::now();explicit WallScope(double& target):bucket(target){}~WallScope(){bucket+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();}};
std::string text(Text t){if(t.size&&!t.data)throw std::invalid_argument("TEXT_NULL");return t.size?std::string(t.data,t.size):std::string();}
double sum(const std::vector<double>& v){double s=0.,c=0.;for(double x:v){double y=x-c,t=s+y;c=(t-s)-y;s=t;}return s;}
void need(Status s){if(s!=Status::ok)throw s;}
std::vector<double> array(json_object* object,const char* key){auto value=p1cold::get(object,key);if(!value||!json_object_is_type(value,json_type_array))throw std::invalid_argument("JSON_REQUIRED_NUMERICAL_ARRAY");std::vector<double> out;for(std::size_t i=0;i<json_object_array_length(value);++i){double x=json_object_get_double(json_object_array_get_idx(value,i));if(!std::isfinite(x))throw std::invalid_argument("ARRAY_NONFINITE");out.push_back(x);}return out;}
}
struct Engine {
  oblique::Capture* prompt_capture=nullptr;
  Config config;Services services;GridView field_grid{};p1ion::Geometry geometry;
  std::unique_ptr<p1core::CollisionModel> collision;
  std::unique_ptr<p1electron::Population> electrons;
  std::unique_ptr<p1electron::PrimaryTimeline> primaries;
  std::unique_ptr<p1core::CompactStorage> compact;
  std::vector<double> plus,minus,bottom_surface_C,top_surface_C,axis,ion_z;
  std::vector<p1ion::CellProperties> properties;
  std::string case_id,primary_sha,manifest,detail,operation="construct";double max_boundary_roundoff=0.,max_current_integral_defect=0.;std::uint64_t weighted_collisions=0,integer_flights=0,weighted_flights=0,tail_flights=0;
  double max_charge_relative_residual_observed=0.;
  double now=0.,last_output=0.,next_output=0.,field_dt=1e-12,output_dt=2e-12,ion_dt=.5e-9,max_wall=180.,numeric_wall=0.;
  double electron_tail_retired_n=0.,electron_tail_retired_time_s=-1.,electron_tail_retired_scale=0.;
  unsigned last_compact_regime=99;std::uint64_t forced_compact_frames=0;double cadence_boundary_frame_time_s[3]{-1.,-1.,-1.};
  p1ion::Sum readout_produced_audit[2],readout_emitted_audit[2],face_emitted_audit[6][3];double last_successful_output_outward[6][3]{};
  double electron_finish_s=-1.,last_electron_fate_s=0.;std::uint64_t pending_primary_electrons=0;
  double max_X_seen=0.;std::uint64_t field_observations=0;
  double ionization=0.,attachment=0.,recombination=0.,primary_e=0.,primary_p=0.,source_ion_age_delay_bound_n_s=0.,resampling_error=0.;
  double outward[6][3]{},last_output_outward[6][3]{},integrated_readout_C[2]{};
  std::uint64_t epoch=0,source_epoch=0,steps=0,candidates=0,collisions=0,nulls=0;
  Phase phase=Phase::integer_prefix;Status sticky=Status::ok;bool rz=false;
  double profile_electron=0.,profile_field=0.,profile_ion_inclusive=0.,profile_ion_coeff=0.,profile_sources=0.,profile_assembly=0.,profile_output_ledger=0.;
  bool baseline_constant_fastpath=false,baseline_constant_ready=false,cache_gold_done=false,baseline_constant_gold_done=false;IonCoefficients baseline_constant{};double cache_gold_wall_s=0.;std::uint64_t cache_gold_points=0;
  bool workspace_check_enabled=false,workspace_checked=false;double workspace_gold_wall_s=0.,workspace_gold_dt=0.,workspace_gold_plus=0.,workspace_gold_minus=0.;std::uint64_t workspace_gold_epoch=0,cache_gold_epoch=0;
  p1ion::Telemetry telemetry;ChargeLedger ledger{};
  std::chrono::steady_clock::time_point full_active_wall_start{};
  std::uint64_t full_electron_fv_steps=0,full_tail_fv_steps=0,full_source_birth_events=0;double full_max_electron_dt_s=0.,full_max_tail_dt_s=0.,full_max_birth_frontier_lag_s=0.;
  bool v02_higher_order=false,v02_tail_guard=false,diagnose_limiter_enabled=false;
  double full_max_number_residual=0.;
  std::uint64_t electron_fine_field_solves=0,full_wall_field_samples=0;
  p1::LiveIonOperands live_ion;
  p1full::Support live_support{p1v02::IndexBox({}),p1v02::IndexBox({})};
  std::uint64_t ion_subset_steps=0,ion_subset_fallbacks=0,ion_subset_cells=0;
  std::uint64_t ion_support_observations=0,ion_coeff_sampling_attempts=0;
  double ion_support_fraction_sum=0.,ion_coeff_sampled_fraction_sum=0.;
  double max_dust_clipped_fraction=0.,max_dust_compensation_roundoff_fraction=0.,max_dust_relative_z_moment=0.;
  p1full::Workspace structured_ion_work;
  std::array<std::vector<Stencil>,6> refine_wall_stencils;
  std::array<std::vector<double>,6> refine_wall_normals[2];
  p1v02::TailRamp v02_ramp;p1v02::LimiterMeasure v02_impact[2];std::uint64_t v02_adv_substeps=0;double v02_adv_max_fe_fraction=0.;
  double live_electron_cap=50000000.;
  bool refine_live=false;std::vector<p1full::Cell> refine_full_cells;std::string full_last_stage="not_called";std::uint64_t full_wall_observations=0,full_tensor_steps=0,full_last_status=0,full_zero_front_reconstructions=0,full_ratio_cap_reconstructions=0,full_max_Picard_iterations=0,full_residual_observations=0;double full_max_true_NL=0.,full_drift_s=0.,full_diffusion_s=0.,full_reaction_s=0.;
  bool multirate=false;double ion_electron_dt=1e-12,ion_last_time=0.,ion_history_time=0.,max_ion_lag=0.,max_source_out_fraction=0.,tail_max_dt=1e-9;std::uint64_t ion_sync_calls=0,max_interval_samples=0,max_interval_epoch_span=0,ion_history_samples=0,ion_first_epoch=0,ion_last_epoch=0,ion_fv_calls=0,source_fold_calls=0,tail_large_steps=0,fine_field_tick=1;
  std::vector<double> pending_plus,pending_minus,pending_plus_age,pending_minus_age,step_source_plus,step_source_minus,step_source_plus_age,step_source_minus_age;std::vector<Vec3> ion_E_time,ion_first_E;std::vector<p1ion::CellProperties> averaged_properties;
  Vec3 lower{},upper{};std::vector<Vec3> fixed_ion_centres,cached_ion_E;std::vector<double> cached_ion_norm;std::string ion_points_sha;p1::IonCentreSamplerV1 ion_sampler{};std::uint64_t cached_ion_observations=0;

  Engine(const Config& c,const PrimaryBatch& batch,const Services& svc):config(c),services(svc){
    if(c.version!=abi_version||batch.version!=abi_version||!svc.field.grid||!svc.field.solve||!svc.field.sample||!svc.field.stencil||!svc.ions.evaluate_Td||!std::isfinite(svc.ions.number_density_m3)||svc.ions.number_density_m3<=0.)throw Status::unbound_service;
    static_assert(sizeof(Vec3)==24&&sizeof(IonCoefficients)==56,"exact double-only same-step comparisons require no padding");
    last_error="CTOR_configuration";auto options=p1cold::parse(text(c.numerical_config_json));auto* opt=options.get();
    workspace_check_enabled=p1cold::number(opt,"validate_workspace_once",0.)==1.;baseline_constant_fastpath=p1cold::number(opt,"baseline_constant_fastpath",0.)==1.;if(baseline_constant_fastpath&&text(svc.ions.scenario_id)!="BASELINE_V04")throw Status::unsupported_scenario;
    v02_higher_order=p1cold::number(opt,"v02_higher_order",0.)==1.;v02_tail_guard=p1cold::number(opt,"v02_tail_guard",0.)==1.;
    const double limiter_option=p1cold::number(opt,"diag_limiter",0.);
    const double substep_option=p1cold::number(opt,"electron_ion_substep",1.);
    if((limiter_option!=0.&&limiter_option!=1.)||substep_option!=1.)
      throw Status::invalid_layout;
    diagnose_limiter_enabled=limiter_option==1.;
    refine_live=p1cold::text(opt,"ion_transport_timing_mode")=="REFINE02_LIVE_1PS_ELECTRON_1NS_TAIL";
    multirate=p1cold::number(opt,"age_aware_multirate",0.)==1.;ion_electron_dt=p1cold::number(opt,"ion_electron_dt_s",field_dt);tail_max_dt=p1cold::number(opt,"ion_tail_max_dt_s",.5e-9);
    const auto mode=p1cold::text(opt,"mode");if(mode!="XYZ"&&mode!="RZ")throw Status::invalid_layout;rz=mode=="RZ";
    field_dt=p1cold::number(opt,"field_dt_s",1e-12);output_dt=p1cold::number(opt,"electron_output_dt_s",2e-12);ion_dt=p1cold::number(opt,"ion_dt_s",.5e-9);max_wall=p1cold::number(opt,"max_numeric_wall_s",rz?180.:300.);
    ion_electron_dt=p1cold::number(opt,"ion_electron_dt_s",field_dt);
    if(multirate&&(!std::isfinite(ion_electron_dt+tail_max_dt)||rz||text(svc.ions.scenario_id)!="BASELINE_V04"||ion_electron_dt<field_dt||ion_electron_dt>50e-12||tail_max_dt<.5e-9||tail_max_dt>2e-9))throw Status::unsupported_scenario;
    if(!(field_dt>0.)||!(output_dt>0.)||!(ion_dt>0.)||!std::isfinite(field_dt+output_dt+ion_dt+max_wall)||max_wall<=0.||max_wall>5400.)throw Status::invalid_layout;
    if(refine_live&&(rz||multirate||baseline_constant_fastpath||workspace_check_enabled||field_dt!=1e-12||ion_electron_dt!=1e-12||ion_dt!=1e-9||tail_max_dt!=1e-9))throw Status::unsupported_scenario;
    last_error="CTOR_field_grid";need(svc.field.grid(svc.field.context,&field_grid));const auto& g=field_grid;
    if(g.version!=abi_version||g.nz<2||!g.nx||!g.ny||!g.x_m||!g.y_m||!g.z_m||!g.volume_m3)throw Status::invalid_layout;
    const std::string field_identity=text(g.identity_json);
    if(rz&&field_identity.find("axisymmetric_RZ_annular")==std::string::npos)throw Status::unsupported_field;
    if(!rz&&g.ny==1)throw Status::unsupported_field;
    if(g.z_m[0]!=0.||g.z_m[g.nz-1]-g.z_m[0]!=c.gap_m)throw Status::invalid_layout;
    geometry.axisymmetric_RZ=rz;geometry.nx=g.nx;geometry.ny=g.ny;geometry.nz=g.nz-1;geometry.z_faces_m.assign(g.z_m,g.z_m+g.nz);
    geometry.x_centres_m.assign(g.x_m,g.x_m+g.nx);
    const std::size_t nx=g.nx,ny=g.ny,nz=g.nz-1,nxy=nx*ny,n=nxy*nz;
    lower=g.lower_m;upper=g.upper_m;
    if(rz){geometry.x_faces_m=array(opt,"RZ_actual_r_faces_m");if(geometry.x_faces_m.size()!=nx+1||geometry.x_faces_m.front()!=0.)throw Status::invalid_layout;const double R=geometry.x_faces_m.back();lower={-R,-R,g.z_m[0]};upper={R,R,g.z_m[nz]};geometry.y_faces_m={0.,1.};}
    else{for(std::size_t i=0;i<=nx;++i)geometry.x_faces_m.push_back(lower.x+(upper.x-lower.x)*double(i)/double(nx));for(std::size_t j=0;j<=ny;++j)geometry.y_faces_m.push_back(lower.y+(upper.y-lower.y)*double(j)/double(ny));}
    geometry.volume_m3.resize(n);
    for(std::size_t k=0;k<nz;++k)for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){const auto id=(k*ny+j)*nx+i;const double area=rz?std::acos(-1.)*(geometry.x_faces_m[i+1]*geometry.x_faces_m[i+1]-geometry.x_faces_m[i]*geometry.x_faces_m[i]):(geometry.x_faces_m[i+1]-geometry.x_faces_m[i])*(geometry.y_faces_m[j+1]-geometry.y_faces_m[j]);geometry.volume_m3[id]=area*(g.z_m[k+1]-g.z_m[k]);if(!(geometry.volume_m3[id]>0.))throw Status::invalid_layout;}
    for(std::size_t k=0;k<nz;++k)ion_z.push_back(.5*(g.z_m[k]+g.z_m[k+1]));
    if(refine_live){
      live_support={p1v02::IndexBox({nx,ny,nz}),p1v02::IndexBox({nx,ny,nz})};
      refine_full_cells.resize(n);
      if(services.field.sample_prepared&&!diagnose_limiter_enabled)prepare_live_wall_stencils();
    }
    plus.assign(n,0.);minus=plus;properties.resize(n);pending_plus=plus;pending_minus=plus;pending_plus_age=plus;pending_minus_age=plus;step_source_plus=plus;step_source_minus=plus;step_source_plus_age=plus;step_source_minus_age=plus;ion_E_time.resize(n);ion_first_E.resize(n);averaged_properties.resize(n);bottom_surface_C.assign(nxy,0.);top_surface_C=bottom_surface_C;
    fixed_ion_centres.resize(n);cached_ion_E.resize(n);cached_ion_norm.resize(n);SHA256_CTX centre_hash;SHA256_Init(&centre_hash);
    for(std::size_t id=0;id<n;++id){const auto k=id/nxy,j=(id/nx)%ny,i=id%nx;fixed_ion_centres[id]={g.x_m[i],rz?0.:g.y_m[j],ion_z[k]};for(double value:{fixed_ion_centres[id].x,fixed_ion_centres[id].y,fixed_ion_centres[id].z}){std::uint64_t bits;std::memcpy(&bits,&value,8);unsigned char encoded[8];for(unsigned b=0;b<8;++b)encoded[b]=static_cast<unsigned char>(bits>>(8*b));SHA256_Update(&centre_hash,encoded,8);}}
    unsigned char centre_digest[32];SHA256_Final(centre_digest,&centre_hash);std::ostringstream centre_hex;for(auto byte:centre_digest)centre_hex<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(byte);ion_points_sha=centre_hex.str();
    last_error="CTOR_collision_table";collision.reset(new p1core::CollisionModel(text(c.native_collision_manifest)));
    p1electron::PopulationConfig pc;pc.representatives=c.representatives;pc.integer_limit=c.integer_limit;pc.lower_m=lower;pc.upper_m=upper;pc.axisymmetric_RZ=rz;pc.radial_limit_m=rz?upper.x:0.;pc.position_tolerance_m=p1cold::number(opt,"position_tolerance_m",1e-9);pc.energy_tolerance_eV=p1cold::number(opt,"energy_tolerance_eV",1e-5);pc.reward_relative_tolerance=p1cold::number(opt,"reward_relative_tolerance",1e-3);
    pc.protect_tail_regrowth=v02_tail_guard;pc.applied_field_magnitude_V_m=std::abs(config.gap_V/config.gap_m);
    electrons.reset(new p1electron::Population(pc,*collision,svc.field,batch.seeds));primaries.reset(new p1electron::PrimaryTimeline(batch,lower,upper));
    case_id=text(batch.case_id);primary_sha=text(batch.primary_bytes_sha256);for(std::size_t i=0;i<batch.count;++i)if(batch.births[i].species==Species::electron)++pending_primary_electrons;
    axis.assign(g.z_m,g.z_m+g.nz);
    if(c.projection_axis.count){if(c.projection_axis.count!=axis.size()||!c.projection_axis.local_z_nodes_m)throw Status::invalid_layout;for(std::size_t i=0;i<axis.size();++i)if(c.projection_axis.local_z_nodes_m[i]!=axis[i])throw Status::invalid_layout;}
    const std::size_t words=1+3*axis.size()+6+12+services.readout.count;
    if(c.max_compact_bytes<=16384+8*axis.size())throw Status::output_bound;
    std::uint64_t capacity=0;need(p1r06::capacity(c.max_samples,axis.size(),services.readout.count,c.max_compact_bytes,capacity));
    compact.reset(new p1core::CompactStorage(axis,services.readout.count,capacity,c.max_compact_bytes));
    if(compact->sample_capacity()!=capacity||compact->bytes()+capacity*8*words+16384>=c.max_compact_bytes)throw Status::output_bound;
    if(services.readout.basis!=ReadoutBasis::planar_dielectric_reference||services.readout.count!=2||!services.readout.weight_gradient)throw Status::unbound_service;
    last_error="CTOR_initial_admit";admit_due();last_error="CTOR_initial_field";refresh_field();last_error="CTOR_initial_ledger";check_charge();last_error="CTOR_initial_emit";emit();last_error.clear();p1r06::Cadence initial_cadence;need(p1r06::cadence(now,electrons->live_number(),ion_dt,initial_cadence));last_compact_regime=initial_cadence.regime;need(p1r06::next_target(now,initial_cadence,next_output));
  }
  Vec3 centre(std::size_t id)const{return fixed_ion_centres[id];}
  void deposit_ion(Vec3 position,double birth,double attach,std::vector<double>& plus,
                   std::vector<double>& minus,p1full::Support* support=nullptr){
    const auto nx=geometry.nx,ny=geometry.ny,nz=geometry.nz;const double x=rz?std::hypot(position.x,position.y):position.x;
    if(x<(rz?0.:lower.x)||x>(rz?upper.x:upper.x)||(!rz&&(position.y<lower.y||position.y>upper.y))||position.z<lower.z||position.z>upper.z)throw Status::outside_domain;
    auto weights=[](const double* coords,std::size_t n,double p,std::size_t (&idx)[2],double (&w)[2]){if(p<=coords[0]){idx[0]=idx[1]=0;w[0]=1.;w[1]=0.;return;}if(p>=coords[n-1]){idx[0]=idx[1]=n-1;w[0]=1.;w[1]=0.;return;}const auto hi=std::size_t(std::upper_bound(coords,coords+n,p)-coords);idx[0]=hi-1;idx[1]=hi;w[1]=(p-coords[hi-1])/(coords[hi]-coords[hi-1]);w[0]=1.-w[1];};
    std::size_t ix[2],iy[2],iz[2];double wx[2],wy[2],wz[2];weights(field_grid.x_m,nx,x,ix,wx);if(rz){iy[0]=iy[1]=0;wy[0]=1.;wy[1]=0.;}else weights(field_grid.y_m,ny,position.y,iy,wy);
    weights(ion_z.data(),nz,position.z,iz,wz);
    for(unsigned k=0;k<2;++k)for(unsigned j=0;j<2;++j)for(unsigned i=0;i<2;++i){
      const auto id=(iz[k]*ny+iy[j])*nx+ix[i];
      const double w=wx[i]*wy[j]*wz[k];
      plus[id]+=birth*w;minus[id]+=attach*w;
      if(support){
        if(plus[id]!=0.) (*support)[0].include(ix[i],iy[j],iz[k]);
        if(minus[id]!=0.) (*support)[1].include(ix[i],iy[j],iz[k]);
      }
    }
  }
  void add_ion(Vec3 position,double birth,double attach){
    deposit_ion(position,birth,attach,plus,minus,refine_live?&live_support:nullptr);
  }
  void queue_ion(Vec3 position,double birth,double attach,double born){if(born>now||born<ion_last_time)throw Status::invalid_primary;deposit_ion(position,birth,attach,pending_plus,pending_minus);const double age=now-born;deposit_ion(position,birth*age,attach*age,pending_plus_age,pending_minus_age);deposit_ion(position,birth,attach,step_source_plus,step_source_minus);deposit_ion(position,birth*age,attach*age,step_source_plus_age,step_source_minus_age);}
  double live_plus(std::size_t i)const{return plus[i]+(multirate?pending_plus[i]:0.);}
  double live_minus(std::size_t i)const{return minus[i]+(multirate?pending_minus[i]:0.);}
  double total_plus()const{return sum(plus)+(multirate?sum(pending_plus):0.);}
  double total_minus()const{return sum(minus)+(multirate?sum(pending_minus):0.);}

  void admit_due(){p1electron::PrimaryTimeline::Slice slice;need(primaries->prepare_due(now,slice));for(std::size_t i=0;i<slice.count;++i){const auto& b=slice.data[i];if(b.time_s!=now)throw Status::invalid_primary;if(b.species==Species::electron){need(electrons->inject(b));--pending_primary_electrons;primary_e+=b.particle_weight;}else{if(multirate)queue_ion(b.position_m,b.particle_weight,0.,b.time_s);else add_ion(b.position_m,b.particle_weight,0.);primary_p+=b.particle_weight;}}need(primaries->commit_due(slice));}
  void refresh_field(){
    const std::size_t nodes=field_grid.nx*field_grid.ny*field_grid.nz;std::vector<double> charge;
    {WallScope timer(profile_assembly);p1deposit::NodalSpecies nodal(nodes);p1deposit::Receipt receipt;if(multirate){std::vector<double> all_plus(plus.size()),all_minus(minus.size());for(std::size_t i=0;i<plus.size();++i){all_plus[i]=live_plus(i);all_minus[i]=live_minus(i);}need(p1deposit::ions_to_nodes(field_grid,all_plus,all_minus,nodal,receipt));}else need(p1deposit::ions_to_nodes(field_grid,plus,minus,nodal,receipt));for(const auto& e:electrons->states())need(p1deposit::electron_to_nodes(services.field,e.position_m,epoch,e.weight,nodal));need(p1deposit::net_charge(nodal,charge));}
    {WallScope timer(profile_field);need(services.field.solve(services.field.context,charge.data(),charge.size(),bottom_surface_C.data(),top_surface_C.data(),bottom_surface_C.size(),++source_epoch,&epoch));}
  }
  void coefficients(){
    if(ion_sampler.sample){IonCentreCacheReceiptV1 receipt;need(ion_sampler.sample(ion_sampler.context,epoch,source_epoch,cached_ion_E.data(),cached_ion_norm.data(),plus.size(),&receipt));if(receipt.field_epoch!=epoch||receipt.source_epoch!=source_epoch||receipt.points!=plus.size())throw Status::not_ready;cached_ion_observations+=receipt.points;
      if(!cache_gold_done&&source_epoch>=2){const auto start=std::chrono::steady_clock::now();for(std::size_t id=0;id<plus.size();++id){FieldSample scalar;need(services.field.sample(services.field.context,centre(id),epoch,&scalar));const double norm=std::hypot(std::hypot(scalar.electric_V_m.x,scalar.electric_V_m.y),scalar.electric_V_m.z);if(std::memcmp(&scalar.electric_V_m,&cached_ion_E[id],sizeof(Vec3))||std::memcmp(&norm,&cached_ion_norm[id],8))throw std::runtime_error("CURRENT_E_COMPONENT_NORM_GOLD_BIT_MISMATCH");}cache_gold_done=true;cache_gold_epoch=epoch;cache_gold_points=plus.size();cache_gold_wall_s+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();}
    }
    if(baseline_constant_fastpath&&!baseline_constant_ready){need(services.ions.evaluate_Td(services.ions.context,0.,&baseline_constant));baseline_constant_ready=true;}
    for(std::size_t id=0;id<plus.size();++id){Vec3 E;double magnitude;
      if(ion_sampler.sample){E=cached_ion_E[id];magnitude=cached_ion_norm[id];if(!std::isfinite(E.x)||!std::isfinite(E.y)||!std::isfinite(E.z)||!std::isfinite(magnitude)||magnitude<0.)throw Status::nonfinite;}
      else{FieldSample sample;need(services.field.sample(services.field.context,centre(id),epoch,&sample));E=sample.electric_V_m;magnitude=std::hypot(std::hypot(E.x,E.y),E.z);}
      const double X=magnitude/services.ions.number_density_m3/1e-21;if(!std::isfinite(X)||X<0.)throw Status::nonfinite;
      auto& cell=properties[id];cell.E_V_m=E;cell.X_Td=X;cell.validated_norm_V_m=magnitude;cell.norm_prevalidated=baseline_constant_fastpath;max_X_seen=std::max(max_X_seen,X);++field_observations;
      if(baseline_constant_fastpath)cell.coefficients=baseline_constant;else need(services.ions.evaluate_Td(services.ions.context,X,&cell.coefficients));
      if(baseline_constant_fastpath&&workspace_check_enabled&&!baseline_constant_gold_done){IonCoefficients original;need(services.ions.evaluate_Td(services.ions.context,X,&original));if(std::memcmp(&original,&cell.coefficients,sizeof(IonCoefficients)))throw std::runtime_error("BASELINE_CONSTANT_GOLD_BIT_MISMATCH");}
    }
    if(baseline_constant_fastpath&&workspace_check_enabled)baseline_constant_gold_done=true;
  }
  void collect_electron(const p1electron::FaceArrival& arrival){const auto f=arrival.face;if(f>=6)throw Status::invalid_layout;outward[f][0]+=arrival.electron_n;if(f==4||f==5){Stencil s;need(services.field.stencil(services.field.context,arrival.position_m,epoch,&s));auto& surface=f==4?bottom_surface_C:top_surface_C;for(unsigned i=0;i<s.count;++i)surface[s.index[i]%surface.size()]-=eC*arrival.electron_n*s.weight[i];}}
#include "r09_engine_full_tensor_methods.inc"
  void move_ions(double dt,const std::vector<p1ion::CellProperties>* prepared=nullptr,bool merge_root_telemetry=true){
    WallScope ion_timer(profile_ion_inclusive);if(sum(plus)+sum(minus)==0.)return;if(!prepared){WallScope coefficient_timer(profile_ion_coeff);coefficients();}const auto& operator_properties=prepared?*prepared:properties;double before_moment=0.;for(std::size_t i=0;i<plus.size();++i)before_moment+=(plus[i]-minus[i])*centre(i).z;
    p1ion::TransportResult result;need(p1ion::transport_step(geometry,operator_properties,plus,minus,dt,result));
    if(workspace_check_enabled&&!workspace_checked&&sum(plus)>0.&&sum(minus)>0.){const auto check_begin=std::chrono::steady_clock::now();p1ion::TransportResult gold;need(p1ion::transport_step_gold(geometry,operator_properties,plus,minus,dt,gold));
      auto vector_same=[](const std::vector<double>& a,const std::vector<double>& b){return a.size()==b.size()&&(a.empty()||std::memcmp(a.data(),b.data(),a.size()*8)==0);};
      bool same=vector_same(result.positive_n,gold.positive_n)&&vector_same(result.negative_n,gold.negative_n)&&std::memcmp(result.outward_n,gold.outward_n,sizeof(result.outward_n))==0&&std::memcmp(result.outward_z_moment_n_m,gold.outward_z_moment_n_m,sizeof(result.outward_z_moment_n_m))==0;
      for(unsigned species=0;species<2;++species)same=same&&vector_same(result.bottom_n[species],gold.bottom_n[species])&&vector_same(result.top_n[species],gold.top_n[species]);
      same=same&&std::memcmp(&result.recombined_pairs_n,&gold.recombined_pairs_n,8)==0&&std::memcmp(&result.relative_signed_number_residual,&gold.relative_signed_number_residual,8)==0;
      const double telemetry_a[]={result.telemetry.max_local_X_Td_observed,result.telemetry.ion_number_time_s.value,result.telemetry.ion_number_time_s.correction,result.telemetry.ion_number_time_above_s.value,result.telemetry.ion_number_time_above_s.correction,result.telemetry.recombined_pairs.value,result.telemetry.recombined_pairs.correction,result.telemetry.recombined_pairs_above.value,result.telemetry.recombined_pairs_above.correction};
      const double telemetry_b[]={gold.telemetry.max_local_X_Td_observed,gold.telemetry.ion_number_time_s.value,gold.telemetry.ion_number_time_s.correction,gold.telemetry.ion_number_time_above_s.value,gold.telemetry.ion_number_time_above_s.correction,gold.telemetry.recombined_pairs.value,gold.telemetry.recombined_pairs.correction,gold.telemetry.recombined_pairs_above.value,gold.telemetry.recombined_pairs_above.correction};
      same=same&&std::memcmp(telemetry_a,telemetry_b,sizeof(telemetry_a))==0&&result.telemetry.accepted_cell_steps==gold.telemetry.accepted_cell_steps&&result.telemetry.high_field_cell_steps==gold.telemetry.high_field_cell_steps;
      if(!same)throw std::runtime_error("WORKSPACE_ACTUAL_OPERAND_GOLD_BIT_MISMATCH_NO_PUBLICATION");workspace_gold_dt=dt;workspace_gold_plus=sum(plus);workspace_gold_minus=sum(minus);workspace_gold_epoch=epoch;workspace_checked=true;workspace_gold_wall_s+=std::chrono::duration<double>(std::chrono::steady_clock::now()-check_begin).count();
    }
    double after_moment=0.;for(std::size_t i=0;i<plus.size();++i)after_moment+=(result.positive_n[i]-result.negative_n[i])*centre(i).z;
    // Each z-face retains its actual transverse FV column. No spatially
    // uniform redistribution of collected physical charge is permitted.
    for(std::size_t j=0;j<bottom_surface_C.size();++j){bottom_surface_C[j]+=eC*(result.bottom_n[0][j]-result.bottom_n[1][j]);top_surface_C[j]+=eC*(result.top_n[0][j]-result.top_n[1][j]);}
    for(unsigned f=0;f<6;++f){for(unsigned s=0;s<2;++s){outward[f][s+1]+=result.outward_n[f][s];after_moment+=(s==0?1.:-1.)*result.outward_z_moment_n_m[f][s];}}
    plus.swap(result.positive_n);minus.swap(result.negative_n);recombination+=result.recombined_pairs_n;
    if(merge_root_telemetry){telemetry.max_local_X_Td_observed=std::max(telemetry.max_local_X_Td_observed,result.telemetry.max_local_X_Td_observed);telemetry.ion_number_time_s.add(result.telemetry.ion_number_time_s.value);telemetry.ion_number_time_above_s.add(result.telemetry.ion_number_time_above_s.value);telemetry.recombined_pairs.add(result.telemetry.recombined_pairs.value);telemetry.recombined_pairs_above.add(result.telemetry.recombined_pairs_above.value);telemetry.accepted_cell_steps+=result.telemetry.accepted_cell_steps;telemetry.high_field_cell_steps+=result.telemetry.high_field_cell_steps;}
    ++ion_fv_calls;
    for(unsigned port=0;port<2;++port){Vec3 gradient;need(services.readout.weight_gradient(services.readout.context,{0.,0.,.5*config.gap_m},port,&gradient));add_readout(port,-eC*(after_moment-before_moment)*gradient.z);}
  }
  void check_charge(){WallScope timer(profile_output_ledger);ledger.primary_electron_n=primary_e;ledger.primary_positive_n=primary_p;ledger.ionization_pairs_n=ionization;ledger.attached_electron_to_negative_n=attachment;ledger.recombined_pairs_n=recombination;ledger.live_n[0]=electrons->live_number();ledger.live_n[1]=total_plus();ledger.live_n[2]=total_minus();double signed_number=ledger.live_n[1]-ledger.live_n[0]-ledger.live_n[2];for(unsigned f=0;f<6;++f)for(unsigned s=0;s<3;++s){ledger.outward_face_n[f][s]=outward[f][s];signed_number+=(s==1?1.:-1.)*outward[f][s];}ledger.initial_signed_C=eC*(primary_p-primary_e);ledger.current_signed_C=eC*signed_number;ledger.charge_residual_C=ledger.current_signed_C-ledger.initial_signed_C;ledger.total_absolute_charge_scale_C=eC*std::max(1.,primary_p+primary_e+2.*ionization+2.*attachment);if(!std::isfinite(ledger.charge_residual_C))throw Status::nonfinite;max_charge_relative_residual_observed=std::max(max_charge_relative_residual_observed,std::abs(ledger.charge_residual_C)/ledger.total_absolute_charge_scale_C);if(std::abs(ledger.charge_residual_C)>1e-8*ledger.total_absolute_charge_scale_C)throw Status::charge_budget_stop;}
  void add_readout(unsigned port,double charge){integrated_readout_C[port]+=charge;readout_produced_audit[port].add(charge);if(prompt_capture)prompt_capture->charge(port,charge);}
  bool retire_electron_tail(){
    const double scale=std::max(1.,primary_p+primary_e+2.*ionization),mass=electrons->live_number();bool allowed=false;need(p1r06::retirement_allowed(mass,pending_primary_electrons,scale,allowed));if(!allowed)return false;
    double retired=0.;need(electrons->controlled_retire(now,scale,pending_primary_electrons,retired));
    electron_tail_retired_n+=retired;electron_tail_retired_time_s=now;electron_tail_retired_scale=scale;electron_finish_s=now;
    ledger.unresolved_live_n_bound[0]=electron_tail_retired_n;
    ledger.unresolved_induced_C_bound=eC*electron_tail_retired_n;
    return true;
  }
  void final_unresolved_bounds(){ledger.unresolved_live_n_bound[0]=electron_tail_retired_n;ledger.unresolved_live_n_bound[1]=total_plus();ledger.unresolved_live_n_bound[2]=total_minus();ledger.unresolved_induced_C_bound=eC*(electron_tail_retired_n+total_plus()+total_minus());}
  void output_frontier(bool force){
    p1r06::Cadence cadence;need(p1r06::cadence(now,electrons->live_number(),ion_dt,cadence));const bool changed=cadence.regime!=last_compact_regime;
    if(force||changed||now>=next_output){
      if(now>last_output){emit();if(force||changed)++forced_compact_frames;}
      if(cadence.regime==1&&cadence_boundary_frame_time_s[0]<0.)cadence_boundary_frame_time_s[0]=now;
      if(cadence.regime==3&&cadence_boundary_frame_time_s[1]<0.)cadence_boundary_frame_time_s[1]=now;
      if(cadence.regime==4&&cadence_boundary_frame_time_s[2]<0.)cadence_boundary_frame_time_s[2]=now;
      last_compact_regime=cadence.regime;need(p1r06::next_target(now,cadence,next_output));
    }
  }
  void emit(){
    WallScope timer(profile_output_ledger);
    // Local field-z nodal physical charges, never preprojected global WP1Y.
    // The A adapter applies the actual right-hat separately for each receiver.
    const auto nxy=field_grid.nx*field_grid.ny;std::vector<double> gas(axis.size()*3);
    for(const auto& electron:electrons->states()){Stencil stencil;need(services.field.stencil(services.field.context,electron.position_m,epoch,&stencil));for(unsigned j=0;j<stencil.count;++j)gas[(stencil.index[j]/nxy)*3]-=eC*electron.weight*stencil.weight[j];}
    for(std::size_t id=0;id<plus.size();++id){const auto k=id/nxy;const double qp=.5*eC*live_plus(id),qm=-.5*eC*live_minus(id);gas[k*3+1]+=qp;gas[(k+1)*3+1]+=qp;gas[k*3+2]+=qm;gas[(k+1)*3+2]+=qm;}
    double face[6]{},lateral[12]{},current[2]{};for(unsigned f=0;f<6;++f)for(unsigned species=0;species<3;++species){double q=(species==1?eC:-eC)*(outward[f][species]-last_output_outward[f][species]);if(f>=4)face[(f-4)*3+species]=q;else lateral[f*3+species]=q;last_output_outward[f][species]=outward[f][species];}
    if(now>last_output)for(unsigned port=0;port<2;++port)current[port]=integrated_readout_C[port]/(now-last_output);
    need(compact->append(now,gas.data(),face,lateral,current));
    for(unsigned port=0;port<2;++port)readout_emitted_audit[port].add(integrated_readout_C[port]);
    for(unsigned f=0;f<6;++f)for(unsigned species=0;species<3;++species){face_emitted_audit[f][species].add(f>=4?face[(f-4)*3+species]:lateral[f*3+species]);last_successful_output_outward[f][species]=outward[f][species];}
    integrated_readout_C[0]=integrated_readout_C[1]=0.;last_output=now;
    const double audit_scale=std::max(eC,ledger.total_absolute_charge_scale_C);
    for(unsigned port=0;port<2;++port)if(std::abs(readout_emitted_audit[port].value-readout_produced_audit[port].value)>1e-8*audit_scale)throw Status::charge_budget_stop;
    for(unsigned f=0;f<6;++f)for(unsigned species=0;species<3;++species){const double signed_e=species==1?eC:-eC;if(std::abs(face_emitted_audit[f][species].value-signed_e*last_successful_output_outward[f][species])>1e-8*audit_scale)throw Status::charge_budget_stop;}

  }
  void accumulate_ion_history(double dt){
    if(ion_history_samples==0){ion_first_epoch=epoch;for(std::size_t i=0;i<plus.size();++i)ion_first_E[i]=properties[i].E_V_m;}
    ion_last_epoch=epoch;++ion_history_samples;ion_history_time+=dt;
    for(std::size_t i=0;i<plus.size();++i){const auto E=properties[i].E_V_m;ion_E_time[i].x+=E.x*dt;ion_E_time[i].y+=E.y*dt;ion_E_time[i].z+=E.z*dt;pending_plus_age[i]+=pending_plus[i]*dt;pending_minus_age[i]+=pending_minus[i]*dt;}
  }
  const std::vector<p1ion::CellProperties>& ion_interval_properties(){
    if(!(ion_history_time>0.)||ion_history_samples==0)throw Status::invalid_layout;
    if(ion_history_samples==1)return properties;
    for(std::size_t i=0;i<plus.size();++i){auto& p=averaged_properties[i];p.coefficients=baseline_constant;p.E_V_m={ion_E_time[i].x/ion_history_time,ion_E_time[i].y/ion_history_time,ion_E_time[i].z/ion_history_time};p.validated_norm_V_m=std::hypot(std::hypot(p.E_V_m.x,p.E_V_m.y),p.E_V_m.z);if(!std::isfinite(p.validated_norm_V_m))throw Status::nonfinite;p.norm_prevalidated=true;p.X_Td=p.validated_norm_V_m/services.ions.number_density_m3/1e-21;}
    return averaged_properties;
  }
  void synchronize_ions(double until){
    const double dt=until-ion_last_time;if(!(dt>0.))return;++ion_sync_calls;max_interval_samples=std::max(max_interval_samples,ion_history_samples);max_interval_epoch_span=std::max(max_interval_epoch_span,ion_last_epoch-ion_first_epoch);max_ion_lag=std::max(max_ion_lag,dt);const auto& op=ion_interval_properties();
    move_ions(dt,&op,false);
    if(sum(pending_plus)+sum(pending_minus)>0.){WallScope timer(profile_ion_inclusive);double before=0.;for(std::size_t i=0;i<plus.size();++i)before+=(pending_plus[i]-pending_minus[i])*centre(i).z;
      p1ion::TransportResult source;double out_fraction=0.;need(p1ion::fold_pending_sources(geometry,op,pending_plus,pending_minus,pending_plus_age,pending_minus_age,source,&out_fraction));max_source_out_fraction=std::max(max_source_out_fraction,out_fraction);
      double after=0.;for(std::size_t i=0;i<plus.size();++i){after+=(source.positive_n[i]-source.negative_n[i])*centre(i).z;plus[i]+=source.positive_n[i];minus[i]+=source.negative_n[i];}
      for(std::size_t j=0;j<bottom_surface_C.size();++j){bottom_surface_C[j]+=eC*(source.bottom_n[0][j]-source.bottom_n[1][j]);top_surface_C[j]+=eC*(source.top_n[0][j]-source.top_n[1][j]);}
      for(unsigned face=0;face<6;++face)for(unsigned species=0;species<2;++species){outward[face][species+1]+=source.outward_n[face][species];after+=(species==0?1.:-1.)*source.outward_z_moment_n_m[face][species];}
      for(unsigned port=0;port<2;++port){Vec3 grad;need(services.readout.weight_gradient(services.readout.context,{0.,0.,.5*config.gap_m},port,&grad));add_readout(port,-eC*(after-before)*grad.z);}
      ++source_fold_calls;
    }
    for(std::size_t i=0;i<plus.size();++i){pending_plus[i]=pending_minus[i]=pending_plus_age[i]=pending_minus_age[i]=0.;ion_E_time[i]={0.,0.,0.};}ion_last_time=until;ion_history_time=0.;ion_history_samples=0;
  }
  double allowed_tail_step(){
    double proposed=ion_dt;if(now<5e-9||tail_max_dt<=ion_dt)return proposed;
    proposed=std::min(tail_max_dt,1e-9);double advective=0.,diffusive=0.;
    for(std::size_t id=0;id<plus.size();++id){const auto x=id%geometry.nx,y=(id/geometry.nx)%geometry.ny,z=id/(geometry.nx*geometry.ny);const double h[3]={geometry.x_faces_m[x+1]-geometry.x_faces_m[x],geometry.y_faces_m[y+1]-geometry.y_faces_m[y],geometry.z_faces_m[z+1]-geometry.z_faces_m[z]};const auto& p=properties[id];const double mu=std::max(p.coefficients.mu_plus_m2_V_s,p.coefficients.mu_minus_m2_V_s),D=std::max(p.coefficients.DT_plus_m2_s,p.coefficients.DT_minus_m2_s);const double E[3]={p.E_V_m.x,p.E_V_m.y,p.E_V_m.z};for(unsigned a=0;a<3;++a){advective=std::max(advective,mu*std::abs(E[a])*proposed/h[a]);diffusive=std::max(diffusive,std::sqrt(2.*D*proposed)/h[a]);}}
    if(advective>1.||diffusive>.25)return ion_dt;return proposed;
  }
  Status run(double deadline,StepReceipt& receipt){const auto start=std::chrono::steady_clock::now();const auto startCPU=std::clock();const double begin=now;profile_electron=profile_field=profile_ion_inclusive=profile_ion_coeff=profile_sources=profile_assembly=profile_output_ledger=0.;if(sticky!=Status::ok)return sticky;if(!std::isfinite(deadline)||deadline<now)return Status::invalid_layout;
    try{while(now<deadline&&phase!=Phase::finished){if(numeric_wall+std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>max_wall)throw Status::resource_stop;const double mass=electrons->live_number(),ion_mass=sum(plus)+sum(minus);const bool pending=std::isfinite(primaries->next_time_s());if(!pending&&mass==0.&&ion_mass<=config.residual_mass_relative_bound*std::max(1.,primary_p+primary_e+2.*ionization)){final_unresolved_bounds();phase=Phase::finished;break;}
        double h=mass>0.?field_dt:ion_dt;if(mass==0.&&ion_mass==0.&&pending)h=primaries->next_time_s()-now;double horizon=std::min(deadline,now+h);horizon=std::min(horizon,primaries->next_time_s());if(!(horizon>now))throw Status::partial_unresolved;const double dt=horizon-now;
        operation="ion_transport";move_ions(dt);p1electron::PopulationStep population;operation="electron_population";{WallScope timer(profile_electron);need(electrons->advance(horizon,epoch,population));}{WallScope timer(profile_sources);for(const auto& arrival:population.collected)collect_electron(arrival);for(const auto& source:population.ion_sources){add_ion(source.position_m,source.ionization_n,source.attachment_n);source_ion_age_delay_bound_n_s+=(source.ionization_n+source.attachment_n)*(horizon-source.time_s);}ionization+=population.ionization_n;attachment+=population.attachment_n;resampling_error+=population.resampling_number_residual;max_boundary_roundoff=std::max(max_boundary_roundoff,population.max_boundary_roundoff_m);max_current_integral_defect=std::max(max_current_integral_defect,population.max_current_quadrature_defect_n_m);weighted_collisions+=population.weighted_accepted_collisions;integer_flights+=population.integer_flight_steps;weighted_flights+=population.weighted_flight_steps;tail_flights+=population.tail_flight_steps;last_electron_fate_s=std::max(last_electron_fate_s,population.last_electron_fate_time_s);candidates+=population.candidates;collisions+=population.accepted_collisions;nulls+=population.null_collisions;
        for(unsigned port=0;port<2;++port){Vec3 grad;need(services.readout.weight_gradient(services.readout.context,{0.,0.,.5*config.gap_m},port,&grad));add_readout(port,eC*(population.weighted_displacement_n_m.x*grad.x+population.weighted_displacement_n_m.y*grad.y+population.weighted_displacement_n_m.z*grad.z));}
        }now=horizon;operation="primary_admit";admit_due();const bool retired=retire_electron_tail();if(electrons->live_number()==0.&&pending_primary_electrons==0&&electron_finish_s<0.)electron_finish_s=last_electron_fate_s;operation="field_solve";refresh_field();operation="charge_ledger";check_charge();++steps;phase=electrons->live_number()>0.?electrons->phase():Phase::controlled_tail;operation="compact_output";output_frontier(retired);
      }
      if(phase==Phase::finished&&now>last_output){operation="compact_output_final";output_frontier(true);}
    }catch(Status status){sticky=status;phase=Phase::typed_stop;last_error=operation+": typed_status_"+std::to_string(unsigned(status))+"\n"+electrons->failure_detail();}catch(const std::exception& error){sticky=Status::partial_unresolved;phase=Phase::typed_stop;last_error=operation+": "+error.what();}catch(...){sticky=Status::partial_unresolved;phase=Phase::typed_stop;last_error=operation+": unknown_exception";}
    return fill_receipt(begin,start,startCPU,receipt);
  }
  Status fill_receipt(double begin,std::chrono::steady_clock::time_point start,std::clock_t startCPU,StepReceipt& receipt){
    const double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();numeric_wall+=wall;receipt.status=sticky;receipt.phase=phase;receipt.start_time_s=begin;receipt.end_time_s=now;receipt.wall_s=wall;receipt.process_cpu_s=double(std::clock()-startCPU)/CLOCKS_PER_SEC;receipt.collisions=collisions;receipt.null_collisions=nulls;receipt.steps=steps;receipt.field_epoch=epoch;receipt.ledger=ledger;
    const double ion_exclusive=multirate?profile_ion_inclusive:(profile_ion_inclusive-profile_ion_coeff);
    const double profile_sum=profile_electron+profile_field+ion_exclusive+profile_ion_coeff+profile_sources+profile_assembly+profile_output_ledger;
    double max_face_output_error=0.,max_readout_output_error=0.;
    for(unsigned f=0;f<6;++f)for(unsigned species=0;species<3;++species)max_face_output_error=std::max(max_face_output_error,std::abs(face_emitted_audit[f][species].value-(species==1?eC:-eC)*last_successful_output_outward[f][species]));
    for(unsigned port=0;port<2;++port)max_readout_output_error=std::max(max_readout_output_error,std::abs(readout_emitted_audit[port].value+integrated_readout_C[port]-readout_produced_audit[port].value));
    std::ostringstream d;d<<std::setprecision(17)<<"{\"schema\":\"P1_ACTUAL_ENGINE_DETAIL_V01\",\"mode\":\""<<(rz?"RZ":"XYZ")<<"\",\"status\":"<<unsigned(sticky)<<",\"operation\":\""<<operation<<"\",\"max_analytic_boundary_roundoff_m\":"<<max_boundary_roundoff<<",\"configured_integer_limit\":"<<config.integer_limit<<",\"peak_live_representatives\":"<<electrons->peak_alive()<<",\"electron_finish_s\":"<<electron_finish_s<<",\"compact_samples_emitted\":"<<compact->sample_count()<<",\"compact_sample_capacity\":"<<compact->sample_capacity()<<",\"compact_requested_samples\":"<<config.max_samples<<",\"compact_forced_frames\":"<<forced_compact_frames<<",\"compact_cadence_boundary_frame_time_s\":["<<cadence_boundary_frame_time_s[0]<<","<<cadence_boundary_frame_time_s[1]<<","<<cadence_boundary_frame_time_s[2]<<"],\"compact_boundary_policy\":\"first_completed_physical_frontier_at_or_after_threshold;no_internal_step_split_for_output\",\"max_face_output_conservation_error_C\":"<<max_face_output_error<<",\"max_readout_output_conservation_error_C\":"<<max_readout_output_error<<",\"electron_tail_retired_n\":"<<electron_tail_retired_n<<",\"electron_tail_retired_time_s\":"<<electron_tail_retired_time_s<<",\"electron_tail_retired_original_scale_n\":"<<electron_tail_retired_scale<<",\"electron_tail_retired_physical_charge_C\":"<<(-eC*electron_tail_retired_n)<<",\"electron_finish_reason\":\""<<(electron_tail_retired_n>0.?"R06_CONTROLLED_RETIREMENT_PHYSICAL_UNRESOLVED":(electron_finish_s>=0.?"NATURAL_LAST_FATE":"NOT_OBSERVED"))<<"\""<<",\"max_charge_relative_residual_observed\":"<<max_charge_relative_residual_observed<<",\"resampling_number_residual_n\":"<<resampling_error<<",\"ess_resamples\":"<<electrons->ess_resamples()<<",\"ess_checks\":"<<electrons->ess_checks()<<",\"initial_switch_resamples\":"<<electrons->initial_switch_resamples()<<",\"late_inject_resamples\":"<<electrons->late_inject_resamples()<<",\"resample_calls_total\":"<<electrons->resample_calls()<<",\"min_ess_observed\":"<<electrons->min_ess_observed()<<",\"min_ess_scope\":\"postnewhorizon_weightedmean_pre_tail_before_periodic_resample;zero_when_no_observations\",\"max_single_particle_weight\":"<<electrons->max_single_particle_weight()<<",\"max_electron_energy_eV\":"<<electrons->max_electron_energy_eV()<<",\"max_accepted_electron_energy_eV\":"<<electrons->max_accepted_electron_energy_eV()<<",\"nonfinite_energy_observations\":"<<electrons->nonfinite_energy_observations()<<",\"energy_observation_scope\":\"maxfinite_proposed_endpoints_including_refinements_and_accepted_states;accepted_max_separate;nonfinite_in_leaf_bits\",\"resample_rng_draws\":"<<electrons->resample_rng_draws()<<",\"last_resample_grid\":["<<electrons->last_resample_grid()[0]<<","<<electrons->last_resample_grid()[1]<<","<<electrons->last_resample_grid()[2]<<"],\"last_occupied_cells\":"<<electrons->last_occupied_cells()<<",\"final_horizon_clock_projections\":"<<electrons->final_horizon_clock_projections()<<",\"max_final_clock_projection_s\":"<<electrons->max_final_clock_projection_s()<<",\"minimum_post_resample_ess\":"<<electrons->minimum_post_resample_ess()<<",\"max_snapshot_weight_fraction\":"<<electrons->max_snapshot_weight_fraction()<<",\"integer_prefix_proof\":"<<(electrons->prefix_proof().empty()?"null":electrons->prefix_proof())<<",\"integer_flight_steps\":"<<integer_flights<<",\"weighted_mean_flight_steps\":"<<(weighted_flights-tail_flights)<<",\"weighted_tail_flight_steps\":"<<tail_flights<<",\"weighted_accepted_collisions\":"<<weighted_collisions<<",\"max_weighted_current_integral_defect_n_m\":"<<max_current_integral_defect<<",\"profile_exclusive_wall_s\":{\"electron_s\":"<<profile_electron<<",\"field_solve_s\":"<<profile_field<<",\"ion_fv_s\":"<<ion_exclusive<<",\"ion_coefficient_sampling_s\":"<<profile_ion_coeff<<",\"source_readout_s\":"<<profile_sources<<",\"field_charge_assembly_s\":"<<profile_assembly<<",\"output_ledger_s\":"<<profile_output_ledger<<",\"misc_controller_s\":"<<(wall-profile_sum)<<",\"total_advance_scope_s\":"<<wall<<",\"raw_ion_inclusive_s\":"<<profile_ion_inclusive<<",\"ion_exclusive_definition\":\"multirate: raw_ion_inclusive has external coefficient bucket; nonmultirate: subtract nested coefficients; ion bucket includes flux/moment/patch/readout, cold/writer excluded\"},\"workspace_actual_operand_check_enabled\":"<<workspace_check_enabled<<",\"workspace_actual_operand_bit_equal\":"<<workspace_checked<<",\"workspace_gold_dt_s\":"<<workspace_gold_dt<<",\"workspace_gold_plus_n\":"<<workspace_gold_plus<<",\"workspace_gold_minus_n\":"<<workspace_gold_minus<<",\"workspace_gold_field_epoch\":"<<workspace_gold_epoch<<",\"workspace_gold_wall_s_included\":"<<workspace_gold_wall_s<<",\"cache_actual_operand_E_norm_bit_equal\":"<<cache_gold_done<<",\"cache_gold_field_epoch\":"<<cache_gold_epoch<<",\"cache_gold_points\":"<<cache_gold_points<<",\"cache_gold_wall_s_included\":"<<cache_gold_wall_s<<",\"baseline_constant_gold_bit_equal\":"<<baseline_constant_gold_done<<",\"baseline_constant_gold_points\":"<<(baseline_constant_gold_done?plus.size():0)<<",\"cached_ion_point_observations\":"<<cached_ion_observations<<",\"numeric_wall_s\":"<<numeric_wall<<",\"source_ion_age_delay_bound_number_s\":"<<source_ion_age_delay_bound_n_s<<",\"ion_multirate\":{\"enabled\":"<<multirate<<",\"electron_phase_target_dt_s\":"<<ion_electron_dt<<",\"ion_state_time_s\":"<<ion_last_time<<",\"pending_plus_n\":"<<sum(pending_plus)<<",\"pending_minus_n\":"<<sum(pending_minus)<<",\"max_actual_fv_interval_s\":"<<max_ion_lag<<",\"source_max_out_fraction\":"<<max_source_out_fraction<<",\"sync_calls\":"<<ion_sync_calls<<",\"max_interval_samples\":"<<max_interval_samples<<",\"max_interval_field_epoch_span\":"<<max_interval_epoch_span<<",\"fv_calls\":"<<ion_fv_calls<<",\"source_fold_calls\":"<<source_fold_calls<<",\"tail_large_steps\":"<<tail_large_steps<<",\"coefficient_model\":\"R09 live current-epoch coefficients; no interval averaging\",\"source_model\":\"R09 direct completed-fine-step injection; no deferred source queue or coarse fold; birth-frontier projection bound separate\"},\"ion_field_exposure\":{\"exact_upper_X_Td\":505.9631767513777,\"field_observations_n\":"<<field_observations<<",\"max_local_X_Td_observed\":"<<max_X_seen<<",\"ion_number_time_total_s\":"<<telemetry.ion_number_time_s.value<<",\"ion_number_time_above_boundary_s\":"<<telemetry.ion_number_time_above_s.value<<",\"recombined_pairs_total\":"<<telemetry.recombined_pairs.value<<",\"recombined_pairs_above_boundary\":"<<telemetry.recombined_pairs_above.value<<",\"actual_counter_source\":\"ENGINE_INTEGRATION\",\"charge_time_quadrature\":\"accepted FV trapezoid with exact staged source birth-age correction; producer field-frontier delay separately\"},\"engine_complete\":\"INTEGRATION_PENDING_RUNTIME_VERIFICATION\"}";detail=d.str();if(refine_live){std::ostringstream extra;extra<<std::setprecision(17)<<",\"ion_transport_timing_mode\":\"REFINE02_LIVE_1PS_ELECTRON_1NS_TAIL\",\"deferred_source_queue_delay_s\":0,\"fine_frontier_birth_projection_bound_number_s\":"<<source_ion_age_delay_bound_n_s<<",\"full_tensor_steps\":"<<full_tensor_steps<<",\"full_wall_coefficient_observations\":"<<full_wall_observations<<",\"full_tensor_last_stage\":\""<<full_last_stage<<"\",\"full_tensor_last_status\":"<<full_last_status<<",\"full_zero_front_reconstructions\":"<<full_zero_front_reconstructions<<",\"full_ratio_cap_reconstructions\":"<<full_ratio_cap_reconstructions<<",\"full_max_Picard_iterations\":"<<full_max_Picard_iterations<<",\"full_residual_observations\":"<<full_residual_observations<<",\"full_max_true_NL_residual\":"<<full_max_true_NL<<",\"full_drift_s\":"<<full_drift_s<<",\"full_diffusion_s\":"<<full_diffusion_s<<",\"full_reaction_s\":"<<full_reaction_s<<",\"full_electron_fv_steps\":"<<full_electron_fv_steps<<",\"full_tail_fv_steps\":"<<full_tail_fv_steps<<",\"max_actual_electron_fv_dt_s\":"<<full_max_electron_dt_s<<",\"max_actual_tail_fv_dt_s\":"<<full_max_tail_dt_s<<",\"direct_source_birth_events\":"<<full_source_birth_events<<",\"max_birth_fine_frontier_projection_lag_s\":"<<full_max_birth_frontier_lag_s
      <<",\"full_max_relative_number_residual\":"<<full_max_number_residual
      <<",\"electron_ion_substep\":1"
      <<",\"electron_fine_field_solves\":"<<electron_fine_field_solves
      <<",\"electron_ion_forced_flushes\":0,\"electron_ion_outstanding_dt_s\":0"
      <<",\"ion_subset_steps\":"<<ion_subset_steps
      <<",\"ion_subset_fallbacks\":"<<ion_subset_fallbacks
      <<",\"ion_subset_cells\":"<<ion_subset_cells
      <<",\"active_box_mean_cell_fraction\":"<<(ion_support_observations?ion_support_fraction_sum/ion_support_observations:0.)
      <<",\"ion_coeff_mean_sampled_cell_fraction\":"<<(ion_coeff_sampling_attempts?ion_coeff_sampled_fraction_sum/ion_coeff_sampling_attempts:0.)
      <<",\"local_coeff_hit_rate\":"<<(full_tensor_steps?double(ion_subset_steps)/full_tensor_steps:0.)
      <<",\"max_dust_clipped_fraction\":"<<max_dust_clipped_fraction
      <<",\"max_dust_compensation_roundoff_fraction\":"<<max_dust_compensation_roundoff_fraction
      <<",\"max_dust_relative_z_moment\":"<<max_dust_relative_z_moment
      <<",\"prepared_wall_field_samples\":"<<full_wall_field_samples
      <<",\"limiter_diagnostic_enabled\":"<<(diagnose_limiter_enabled?"true":"false");
      detail.insert(detail.size()-1,extra.str());}{p1v02::LimiterMeasure aggregate;aggregate.add(v02_impact[0]);aggregate.add(v02_impact[1]);std::ostringstream v02;v02<<std::setprecision(17)<<",\"v02_higher_order_transport\":"<<v02_higher_order<<",\"v02_tail_regrowth_returns\":"<<electrons->tail_regrowth_returns()<<",\"v02_advection_substeps\":"<<v02_adv_substeps<<",\"v02_max_FE_outgoing_fraction\":"<<v02_adv_max_fe_fraction<<",\"v02_accepted_limiter_impact\":"<<p1v02::impact_json(aggregate)<<",\"v02_typed_stop\":"<<p1v02::stop_json()<<",\"v02_electron_field_suppression\":{\"accepted_flight_observations\":"<<electrons->accepted_field_observations()<<",\"min_parallel_field_over_applied\":"<<(electrons->accepted_field_observations()?p1v02::ratio_json(electrons->min_accepted_parallel_field_ratio(),1.):"null")<<",\"electron_exposure_n_s\":"<<electrons->accepted_electron_exposure_n_s()<<",\"below_half_bias_exposure_n_s\":"<<electrons->below_half_bias_exposure_n_s()<<",\"below_half_bias_exposure_fraction\":"<<p1v02::ratio_json(electrons->below_half_bias_exposure_n_s(),electrons->accepted_electron_exposure_n_s())<<",\"scope\":\"accepted_original_flight_start_Ez;weighted_real_flight_exposure;not_ion_cell_peak_or_gain_only_saturation_proof\"}";detail.insert(detail.size()-1,v02.str());}receipt.typed_detail_json={detail.data(),detail.size()};return sticky;
  }
  Status run_multirate(double deadline,StepReceipt& receipt){
    const auto start=std::chrono::steady_clock::now();const auto startCPU=std::clock();const double begin=now;
    profile_electron=profile_field=profile_ion_inclusive=profile_ion_coeff=profile_sources=profile_assembly=profile_output_ledger=0.;
    if(sticky!=Status::ok)return sticky;if(!std::isfinite(deadline)||deadline<now)return Status::invalid_layout;
    try{
      while(now<deadline&&phase!=Phase::finished){
        operation="numeric_wall_guard";if(numeric_wall+std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>max_wall)throw Status::resource_stop;
        const double mass=electrons->live_number(),ion_mass=total_plus()+total_minus();const bool pending=std::isfinite(primaries->next_time_s());
        if(!pending&&mass==0.&&ion_mass<=config.residual_mass_relative_bound*std::max(1.,primary_p+primary_e+2.*ionization)){
          if(sum(pending_plus)+sum(pending_minus)!=0.||ion_last_time!=now)throw Status::not_ready;
          final_unresolved_bounds();phase=Phase::finished;break;
        }
        operation="ion_current_epoch_coefficients";{WallScope timer(profile_ion_coeff);coefficients();}
        const bool electron_phase=mass>0.||pending_primary_electrons>0;
        double proposed;
        if(electron_phase){while(double(fine_field_tick)*field_dt<=now)++fine_field_tick;proposed=double(fine_field_tick)*field_dt;}
        else{const double tail=allowed_tail_step();if(tail>ion_dt)++tail_large_steps;proposed=now+tail;}
        proposed=std::min(proposed,deadline);proposed=std::min(proposed,primaries->next_time_s());if(!(proposed>now))throw Status::partial_unresolved;
        std::vector<double> before_plus(plus.size()),before_minus(minus.size());for(std::size_t i=0;i<plus.size();++i){before_plus[i]=live_plus(i);before_minus[i]=live_minus(i);step_source_plus[i]=step_source_minus[i]=step_source_plus_age[i]=step_source_minus_age[i]=0.;}
        p1electron::PopulationStep population;operation="electron_population";{WallScope timer(profile_electron);need(electrons->advance(proposed,epoch,population));}
        bool exact_finish=false;double horizon=proposed;
        if(mass>0.&&electrons->live_number()==0.&&pending_primary_electrons==0){const double fate=std::max(last_electron_fate_s,population.last_electron_fate_time_s);if(fate<now||fate>proposed)throw Status::invalid_layout;horizon=fate;need(electrons->align_empty_frontier(fate));exact_finish=true;}
        const double dt=horizon-now;if(!(dt>0.))throw Status::partial_unresolved;
        {WallScope timer(profile_sources);accumulate_ion_history(dt);now=horizon;
          for(const auto& arrival:population.collected)collect_electron(arrival);
          for(const auto& source:population.ion_sources){queue_ion(source.position_m,source.ionization_n,source.attachment_n,source.time_s);source_ion_age_delay_bound_n_s+=(source.ionization_n+source.attachment_n)*(now-source.time_s);}
          ionization+=population.ionization_n;attachment+=population.attachment_n;resampling_error+=population.resampling_number_residual;max_boundary_roundoff=std::max(max_boundary_roundoff,population.max_boundary_roundoff_m);max_current_integral_defect=std::max(max_current_integral_defect,population.max_current_quadrature_defect_n_m);weighted_collisions+=population.weighted_accepted_collisions;integer_flights+=population.integer_flight_steps;weighted_flights+=population.weighted_flight_steps;tail_flights+=population.tail_flight_steps;last_electron_fate_s=std::max(last_electron_fate_s,population.last_electron_fate_time_s);candidates+=population.candidates;collisions+=population.accepted_collisions;nulls+=population.null_collisions;
          for(unsigned port=0;port<2;++port){Vec3 grad;need(services.readout.weight_gradient(services.readout.context,{0.,0.,.5*config.gap_m},port,&grad));add_readout(port,eC*(population.weighted_displacement_n_m.x*grad.x+population.weighted_displacement_n_m.y*grad.y+population.weighted_displacement_n_m.z*grad.z));}
          admit_due();
        }
        if(exact_finish)electron_finish_s=last_electron_fate_s;
        const bool retired=retire_electron_tail();
        const double boundary=double(fine_field_tick)*field_dt;const bool field_tick=now==boundary;
        const std::uint64_t ion_ticks=std::uint64_t(std::llround(ion_electron_dt/field_dt));
        const bool scheduled=field_tick&&ion_ticks>0&&fine_field_tick%ion_ticks==0;
        operation="ion_age_aware_synchronization";if(!electron_phase||scheduled||exact_finish||retired||now==deadline)synchronize_ions(now);
        {WallScope timer(profile_sources);for(std::size_t i=0;i<plus.size();++i){const double trapezoid=(.5*(before_plus[i]+before_minus[i])+.5*(live_plus(i)+live_minus(i)))*dt;const double birth_correction=(step_source_plus_age[i]+step_source_minus_age[i])-.5*(step_source_plus[i]+step_source_minus[i])*dt;need(telemetry.add_actual_integral(properties[i].X_Td,trapezoid+birth_correction,0.));}}
        if(field_tick)++fine_field_tick;
        operation="field_solve";refresh_field();operation="charge_ledger";check_charge();++steps;phase=electrons->live_number()>0.?electrons->phase():Phase::controlled_tail;
        operation="compact_output";output_frontier(exact_finish||retired||now==deadline);
      }
      if(phase==Phase::finished&&now>last_output){operation="compact_output_final";output_frontier(true);}
    }catch(Status status){sticky=status;phase=Phase::typed_stop;last_error=operation+": typed_status_"+std::to_string(unsigned(status))+"\n"+electrons->failure_detail();}
    catch(const std::exception& error){sticky=Status::partial_unresolved;phase=Phase::typed_stop;last_error=operation+": "+error.what();}
    catch(...){sticky=Status::partial_unresolved;phase=Phase::typed_stop;last_error=operation+": unknown_exception";}
    return fill_receipt(begin,start,startCPU,receipt);
  }

};
Status engine_create(const Config* config,const PrimaryBatch* batch,const Services* services,Engine** output)noexcept{
  if(output)*output=nullptr;if(!config||!batch||!services||!output)return Status::invalid_layout;p1v02::clear_stop();bounded_error_only=false;last_error.clear();
  try{std::unique_ptr<Engine> e(new Engine(*config,*batch,*services));*output=e.release();return Status::ok;}
  catch(Status status){p1v02::stop(status,p1v02::StopReason::unknown,last_error.c_str(),0,"p1::Status","");bounded_error_only=true;return status;}
  catch(...){p1v02::capture_exception(Status::invalid_layout,"engine_create/exception");bounded_error_only=true;return Status::invalid_layout;}
}
Status engine_advance(Engine* e,double deadline,StepReceipt* receipt)noexcept{
  if(!e||!receipt)return Status::invalid_layout;p1v02::clear_stop();bounded_error_only=false;
  try{return e->refine_live?e->run_live_refine(deadline,*receipt):(e->multirate?e->run_multirate(deadline,*receipt):e->run(deadline,*receipt));}
  catch(...){const Status status=e->sticky==Status::ok?Status::resource_stop:e->sticky;p1v02::capture_exception(status,"engine_advance/report_or_control_exception");
    e->sticky=status;e->phase=Phase::typed_stop;last_error.clear();bounded_error_only=true;*receipt=StepReceipt{};receipt->status=status;receipt->phase=Phase::typed_stop;receipt->start_time_s=receipt->end_time_s=e->now;receipt->steps=e->steps;receipt->field_epoch=e->epoch;receipt->ledger=e->ledger;
    const char* minimal=p1v02::fallback_document();receipt->typed_detail_json={minimal,std::strlen(minimal)};return status;}
}
Status engine_compact_view(const Engine* e,CompactView* out)noexcept{if(!e||!out)return Status::invalid_layout;if(e->sticky!=Status::ok||e->phase!=Phase::finished)return Status::not_ready;auto view=e->compact->view();static const char schema[]="P1_COMPACT_SPECIES_AXIS_BIN_V01";view.schema={schema,sizeof(schema)-1};view.case_id={e->case_id.data(),e->case_id.size()};view.primary_sha256={e->primary_sha.data(),e->primary_sha.size()};view.ledger=e->ledger;view.manifest_json={e->manifest.data(),e->manifest.size()};*out=view;return Status::ok;}
Status engine_ion_centres_v1(const Engine* e,const Vec3** points,std::uint64_t* count,Text* sha)noexcept{if(!e||!points||!count||!sha)return Status::invalid_layout;*points=e->fixed_ion_centres.data();*count=e->fixed_ion_centres.size();*sha={e->ion_points_sha.data(),e->ion_points_sha.size()};return Status::ok;}
Status engine_bind_ion_centre_sampler_v1(Engine* e,const IonCentreSamplerV1* sampler)noexcept{
  if(!e||!sampler||sampler->version!=1||!sampler->context||!sampler->sample||sampler->count!=e->fixed_ion_centres.size())return Status::invalid_layout;
  if(e->rz)return Status::unsupported_field;if(e->steps!=0||e->numeric_wall!=0.||e->sticky!=Status::ok)return Status::not_ready;
  try{if(text(sampler->point_bits_sha256)!=e->ion_points_sha||text(sampler->geometry_identity)!=text(e->field_grid.identity_json))return Status::invalid_layout;e->ion_sampler=*sampler;return Status::ok;}catch(...){return Status::invalid_layout;}
}
Status engine_bind_live_ion_operands(Engine* e,const LiveIonOperands* live) noexcept {
  if(!e||!live||!live->context||!live->sample||!live->field_bounds||
     !std::isfinite(live->mobility_upper)||!(live->mobility_upper>0.)||
     !std::isfinite(live->diffusivity_upper)||!(live->diffusivity_upper>0.)||
     !e->ion_sampler.sample||e->ion_sampler.context!=live->context)
    return Status::invalid_layout;
  if(e->steps||e->sticky!=Status::ok)return Status::not_ready;
  e->live_ion=*live;
  return Status::ok;
}
void engine_destroy(Engine* engine)noexcept{delete engine;}
} // namespace p1

extern "C" const char* p1_engine_last_error_v01()noexcept{return p1::bounded_error_only?p1v02::stop_json(true):p1::last_error.c_str();}
