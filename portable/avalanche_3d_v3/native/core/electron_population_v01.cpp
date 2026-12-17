#include "electron_population_v01.hpp"
#include "tail_ess_policy_v02.hpp"
#include "numeric_stop_v02.hpp"
#include "failure_trace_v01.hpp"
#include "r06_compact_policy_v01.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include "portable_sha256.hpp"
#include <cstring>
#include <iomanip>
#include <stdexcept>
#include <set>
namespace p1electron {
namespace {
std::uint64_t splitmix(std::uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
std::uint64_t stream(std::uint64_t seed,std::uint64_t id){return splitmix(seed^splitmix(id));}
double size(Vec3 p){return std::hypot(std::hypot(p.x,p.y),p.z);}
}
p1::Status weight_statistics(const std::vector<State>& states,WeightStatistics& out)noexcept{
  WeightStatistics value;
  for(const auto& s:states){
    if(s.weight<0.)return p1::Status::negative_population;
    if(!std::isfinite(s.weight)||!std::isfinite(s.position_m.x)||!std::isfinite(s.position_m.y)||!std::isfinite(s.position_m.z)||!std::isfinite(s.time_s)||!std::isfinite(s.velocity_m_s.x)||!std::isfinite(s.velocity_m_s.y)||!std::isfinite(s.velocity_m_s.z))return p1::Status::nonfinite;
    const double energy=energy_eV(s);if(!std::isfinite(energy))return p1::Status::nonfinite;
    value.maximum_energy_eV=std::max(value.maximum_energy_eV,energy);value.maximum_weight=std::max(value.maximum_weight,s.weight);value.sum_w+=s.weight;if(s.weight>0.)++value.positive_particles;
  }
  if(!std::isfinite(value.sum_w))return p1::Status::nonfinite;
  if(value.maximum_weight>0.){double scaled_sum=0.,scaled_square=0.;for(const auto& s:states){const double u=s.weight/value.maximum_weight;scaled_sum+=u;scaled_square+=u*u;}
    if(!(scaled_square>0.)||!std::isfinite(scaled_sum)||!std::isfinite(scaled_square))return p1::Status::nonfinite;value.ess=(scaled_sum/scaled_square)*scaled_sum;if(!std::isfinite(value.ess)||value.ess<=0.)return p1::Status::nonfinite;}
  out=value;return p1::Status::ok;
}
p1::Status adaptive_local_cells(const std::vector<State>& states,const PopulationConfig& c,std::vector<LocalParticle>& out,std::array<std::size_t,3>& published_grid,std::size_t& published_occupied)noexcept{
  try{
    WeightStatistics stats;auto status=weight_statistics(states,stats);if(status!=p1::Status::ok)return status;
    const double lo[3]={c.axisymmetric_RZ?0.:c.lower_m.x,c.axisymmetric_RZ?0.:c.lower_m.y,c.lower_m.z};
    const double hi[3]={c.axisymmetric_RZ?c.radial_limit_m:c.upper_m.x,c.axisymmetric_RZ?1.:c.upper_m.y,c.upper_m.z};
    for(unsigned a=0;a<3;++a)if(!std::isfinite(lo[a])||!std::isfinite(hi[a])||!(hi[a]>lo[a]))return p1::Status::invalid_layout;
    if(!c.representatives)return p1::Status::invalid_layout;
    std::array<std::size_t,3> grid=c.axisymmetric_RZ?resample_RZ_fine:resample_XYZ_fine;
    for(;;){
      std::vector<double> edge[3];for(unsigned a=0;a<3;++a){edge[a].resize(grid[a]+1);for(std::size_t j=0;j<=grid[a];++j)edge[a][j]=lo[a]+(hi[a]-lo[a])*double(j)/double(grid[a]);edge[a].front()=lo[a];edge[a].back()=hi[a];}
      std::vector<LocalParticle> live;live.reserve(stats.positive_particles);std::set<std::uint64_t> occupied;
      for(const auto& s:states){if(s.weight==0.)continue;const double xyz[3]={c.axisymmetric_RZ?std::hypot(s.position_m.x,s.position_m.y):s.position_m.x,c.axisymmetric_RZ?.5:s.position_m.y,s.position_m.z};std::size_t index[3];
        for(unsigned a=0;a<3;++a){if(!std::isfinite(xyz[a])||xyz[a]<lo[a]||xyz[a]>hi[a])return p1::Status::outside_domain;index[a]=xyz[a]==hi[a]?grid[a]-1:std::size_t(std::upper_bound(edge[a].begin(),edge[a].end(),xyz[a])-edge[a].begin()-1);if(index[a]>=grid[a])return p1::Status::outside_domain;}
        const auto cell=(index[2]*grid[1]+index[1])*grid[0]+index[0];live.push_back({s,cell});occupied.insert(cell);
      }
      if(occupied.size()<=c.representatives){out.swap(live);published_grid=grid;published_occupied=occupied.size();return p1::Status::ok;}
      auto next=grid;const auto& floor=c.axisymmetric_RZ?resample_RZ_floor:resample_XYZ_floor;for(unsigned a=0;a<3;++a)next[a]=std::max(floor[a],grid[a]/2);
      if(next==grid)return p1v02::stop(p1::Status::resource_stop,p1v02::StopReason::population_cap,"population/occupied_cell_limit");grid=next;
    }
  }catch(...){return p1v02::capture_exception(p1::Status::resource_stop,__func__);}
}
void Population::observe_accepted(const State& state)noexcept{
  if(std::isfinite(state.weight)&&state.weight>=0.)max_single_particle_weight_=std::max(max_single_particle_weight_,state.weight);
  const double E=energy_eV(state);if(std::isfinite(E)){max_accepted_electron_energy_eV_=std::max(max_accepted_electron_energy_eV_,E);max_electron_energy_eV_=std::max(max_electron_energy_eV_,E);}else ++nonfinite_energy_observations_;
}
bool canonicalize_final_horizon_time(double begin,double horizon,double requested_dt,Flight& flight,bool real_collision)noexcept{
  if(!std::isfinite(begin)||!std::isfinite(horizon)||!std::isfinite(requested_dt)||!(horizon>begin))return false;
  const double remaining=horizon-begin;
  // Exact provenance plus the one-adjacent-ULP witness, not a tolerance.
  // Never project a real collision or face event, even a horizon tie.
  if(real_collision||flight.outward_face>=0||requested_dt!=remaining||flight.duration_s!=remaining||flight.end.time_s!=begin+remaining)return false;
  if(flight.end.time_s!=horizon&&flight.end.time_s!=std::nextafter(horizon,-std::numeric_limits<double>::infinity())&&flight.end.time_s!=std::nextafter(horizon,std::numeric_limits<double>::infinity()))return false;
  const bool changed=flight.end.time_s!=horizon;flight.end.time_s=horizon;return changed;
}
Population::Population(PopulationConfig c,const p1core::CollisionModel& model,p1::FieldServices field,p1::TransportSeeds seeds)
 :config_(c),model_(model),field_(field),seeds_(seeds),prefix_rng_(seeds.collision),resample_rng_(seeds.resample){
  if(c.representatives<2||c.representatives>65536||(c.integer_limit<1024||c.integer_limit>UINT32_MAX)||!field.sample||!seeds.namespace_seed||!seeds.collision||!seeds.mean||!seeds.resample||!seeds.tail)throw std::invalid_argument("POPULATION_CONFIG_OR_UNBOUND_SEED");
  const auto& t=model_.tables();
  auto build=[&](bool logarithmic,std::vector<double>& cdf,std::vector<double>& factors){const std::size_t rows=logarithmic?t.n_log:t.n_linear;const auto& original=logarithmic?t.cdf_log:t.cdf_linear;cdf.resize(rows*t.channels.size());factors.resize(rows);
    for(std::size_t i=0;i<rows;++i){double previous=0.,sum=0.;for(std::size_t j=0;j<t.channels.size();++j){double p=original[i*t.channels.size()+j]-previous;previous=original[i*t.channels.size()+j];const auto& ch=t.channels[j];const auto type=ch.cs_type%7;
      if(type==k31::ionisation){const double y=ch.fluorescence_yield>k31::small?ch.fluorescence_yield:0.;const double K=1.+(1.-y)*double(ch.n_auger1)+y*(double(ch.n_auger2)+double(ch.n_fluorescence));sum+=p*(1.+K);}
      else if(type!=k31::attachment&&type!=k31::virtual_collision)sum+=p;cdf[i*t.channels.size()+j]=sum;}factors[i]=sum;}
  };build(false,spine_cdf_linear_,spine_factor_linear_);build(true,spine_cdf_log_,spine_factor_log_);
}
p1::Status Population::fail_trace(p1::Status status,const char* stage,std::size_t index,double horizon,double dt,const char* exception)noexcept{
 p1v02::stop(status,p1v02::StopReason::unknown,stage);
 try{const auto& p=particles_.at(index);std::ostringstream out;out<<"{\"stage\":\""<<stage<<"\",\"status\":"<<unsigned(status)<<",\"phase\":"<<unsigned(phase_)<<",\"field_epoch\":"<<diagnostic_field_epoch_<<",\"particle_index\":"<<index<<",\"particle_id\":"<<p.state.identity<<",\"alive_count\":"<<alive_count_<<",\"rng_prefix_draws\":"<<prefix_rng_.draws<<",\"rng_particle_draws\":"<<p.rng.draws<<",\"rate_details\":\"original_callee_capture_only_no_reevaluation\""<<",\"exception\":\""<<p1trace::escaped(exception)<<"\",\"scalars\":"<<p1trace::values({{"accepted_frontier_s",current_time_s_},{"clock_s",p.state.time_s},{"horizon_s",horizon},{"dt_s",dt},{"x_m",p.state.position_m.x},{"y_m",p.state.position_m.y},{"z_m",p.state.position_m.z},{"vx_m_s",p.state.velocity_m_s.x},{"vy_m_s",p.state.velocity_m_s.y},{"vz_m_s",p.state.velocity_m_s.z},{"weight",p.state.weight},{"hazard",p.hazard},{"global_physical_per_ns",model_.global_physical()},{"global_spine_per_ns",model_.global_spine()}})<<",\"math_failure\":"<<(p1trace::math_failure.empty()?"null":p1trace::math_failure)<<"}";failure_detail_=out.str();}catch(...){failure_detail_.clear();}return status;
}
std::uint64_t Population::new_identity(){if(next_identity_==UINT64_MAX)throw std::runtime_error("electron identity overflow");return ++next_identity_;}
k31::Input Population::native_input(const State& s)const{
  k31::Input in;if(to_native(s,in)!=p1::Status::ok)throw std::runtime_error("unsupported zero/nonfinite collision velocity");
  if(config_.axisymmetric_RZ){const double r=std::hypot(s.position_m.x,s.position_m.y);double ex=1.,ey=0.;if(r>0.){ex=s.position_m.x/r;ey=s.position_m.y/r;}else{const double transverse=std::hypot(s.velocity_m_s.x,s.velocity_m_s.y);if(transverse>0.){ex=s.velocity_m_s.x/transverse;ey=s.velocity_m_s.y/transverse;}}
    const double v=size(s.velocity_m_s);in.kx=(ex*s.velocity_m_s.x+ey*s.velocity_m_s.y)/v;in.ky=s.velocity_m_s.z/v;in.kz=-(-ey*s.velocity_m_s.x+ex*s.velocity_m_s.y)/v;}
  return in;
}
void Population::native_velocity(State& s,const k31::Input& native)const{
  State temp;const auto status=from_native(s.position_m,s.time_s,s.weight,native,temp);if(status!=p1::Status::ok)throw std::runtime_error("invalid native outgoing velocity");
  if(!config_.axisymmetric_RZ){s.velocity_m_s=temp.velocity_m_s;return;}
  const double r=std::hypot(s.position_m.x,s.position_m.y);double ex=1.,ey=0.;if(r>0.){ex=s.position_m.x/r;ey=s.position_m.y/r;}else{const double transverse=std::hypot(s.velocity_m_s.x,s.velocity_m_s.y);if(transverse>0.){ex=s.velocity_m_s.x/transverse;ey=s.velocity_m_s.y/transverse;}}
  // native basis is (radial,axial,-azimuthal), preserving archived RZ law.
  const double vr=temp.velocity_m_s.x,vz=temp.velocity_m_s.y,vphi=-temp.velocity_m_s.z;s.velocity_m_s={ex*vr-ey*vphi,ey*vr+ex*vphi,vz};
}
p1::Status Population::inject(const p1::PrimaryBirth& b)noexcept{
  if(b.species!=p1::Species::electron||b.time_s!=current_time_s_)return p1::Status::invalid_primary;
  try{const auto id=new_identity();Particle p(stream(phase_==p1::Phase::integer_prefix?seeds_.namespace_seed:seeds_.mean,id));p.state.position_m=b.position_m;p.state.time_s=b.time_s;p.state.weight=b.particle_weight;p.state.identity=id;
    if(b.energy_eV==0.&&b.direction.x==0.&&b.direction.y==0.&&b.direction.z==0.)p.state.velocity_m_s={0.,0.,0.};
    else{State temp;const auto status=from_native(b.position_m,b.time_s,b.particle_weight,{b.energy_eV,b.direction.x,b.direction.y,b.direction.z},temp);if(status!=p1::Status::ok)return status;p.state.velocity_m_s=temp.velocity_m_s;}
    observe_accepted(p.state);particles_.push_back(std::move(p));++alive_count_;peak_alive_=std::max(peak_alive_,alive_count_);
    if(phase_!=p1::Phase::integer_prefix||alive_count_>=config_.integer_limit){const auto cause=phase_==p1::Phase::integer_prefix?ResampleCause::initial_switch:ResampleCause::late_inject;phase_=p1::Phase::weighted_mean;PopulationStep receipt;const auto status=compact_resample(receipt,cause,current_time_s_);if(status!=p1::Status::ok)return status;pending_resampling_residual_+=receipt.resampling_number_residual;}
    return p1::Status::ok;
  }catch(...){return p1v02::capture_exception(p1::Status::resource_stop,__func__);}
}
p1::Status Population::plan(std::size_t index,double horizon,std::uint64_t epoch,Plan& out)noexcept{
  auto& p=particles_[index];const double remaining=horizon-p.state.time_s;if(remaining<0.)return p1::Status::invalid_layout;
  try{
    auto& rng=phase_==p1::Phase::integer_prefix?prefix_rng_:p.rng;if(p.hazard==0.)p.hazard=-std::log(rng());
    const double global=phase_==p1::Phase::integer_prefix?model_.global_physical():model_.global_spine();double bound=global*1e9;
    // Until the whole-flight cell envelope is certified by the coupled field
    // caller, use the proven global bound. Local band metadata is retained;
    // no claim of <25% null fraction is made by this conservative path.
    const double candidate=p.hazard/bound;double dt=std::min(remaining,candidate);Plan result;result.particle=index;result.bound_per_s=bound;
    for(unsigned refinement=0;refinement<24;++refinement){
      auto status=velocity_verlet(p.state,field_,config_.lower_m,config_.upper_m,dt,epoch,result.flight);if(status!=p1::Status::ok)return fail_trace(status,"plan/velocity_verlet",index,horizon,dt);
      result.ordering_time_s=result.flight.end.time_s;
      canonicalize_final_horizon_time(p.state.time_s,horizon,dt,result.flight,result.flight.outward_face<0&&result.flight.duration_s==candidate);
      result.clock_projection_s=result.flight.end.time_s-result.ordering_time_s;
      if(config_.axisymmetric_RZ&&std::hypot(result.flight.end.position_m.x,result.flight.end.position_m.y)>config_.radial_limit_m)return p1::Status::outside_domain;
      const double energy=energy_eV(result.flight.end);if(std::isfinite(energy))max_electron_energy_eV_=std::max(max_electron_energy_eV_,energy);else ++nonfinite_energy_observations_;
      if(energy>=model_.tables().max_energy){p1trace::math_failure="{\"stage\":\"plan/max_energy\",\"operands\":"+p1trace::values({{"energy_eV",energy},{"max_energy_eV",model_.tables().max_energy},{"proposal_x_m",result.flight.end.position_m.x},{"proposal_y_m",result.flight.end.position_m.y},{"proposal_z_m",result.flight.end.position_m.z},{"weight",p.state.weight},{"dt_s",dt},{"actual_flight_duration_s",result.flight.duration_s},{"raw_ordering_time_s",result.ordering_time_s},{"canonical_end_time_s",result.flight.end.time_s},{"clock_projection_s",result.clock_projection_s},{"energy_defect_eV",result.flight.energy_residual_eV},{"position_defect_m",result.flight.position_defect_m},{"energy_tolerance_eV",config_.energy_tolerance_eV},{"position_tolerance_m",config_.position_tolerance_m}})+"}";return fail_trace(p1::Status::unsupported_energy,"plan/max_energy",index,horizon,dt);}
      status=p1::Status::ok;
      if(phase_!=p1::Phase::integer_prefix)status=flight_reward(model_,p.state,result.flight,result.reward);
      if(status!=p1::Status::ok)return fail_trace(status,"plan/flight_reward",index,horizon,dt);
      const bool energy_ok=std::abs(result.flight.energy_residual_eV)<=config_.energy_tolerance_eV*(1.+energy);
      const bool position_ok=result.flight.position_defect_m<=config_.position_tolerance_m;
      const bool reward_ok=phase_==p1::Phase::integer_prefix||result.reward.coefficient_defect<=config_.reward_relative_tolerance;
      if(energy_ok&&position_ok&&reward_ok){if(result.flight.end.time_s==p.state.time_s&&result.flight.outward_face<0&&result.flight.duration_s>0.)return p1::Status::partial_unresolved;result.collision=result.flight.outward_face<0&&result.flight.duration_s==candidate;out=result;return p1::Status::ok;}
      dt*=.5;if(!(dt>0.))return p1::Status::partial_unresolved;
    }
    return p1::Status::partial_unresolved;
  }catch(const std::exception& e){p1v02::capture_exception(p1::Status::nonfinite,"plan/exception");return fail_trace(p1::Status::nonfinite,"plan/exception",index,horizon,0.,e.what());}catch(...){p1v02::capture_exception(p1::Status::nonfinite,"plan/unknown_exception");return fail_trace(p1::Status::nonfinite,"plan/unknown_exception",index,horizon,0.);}
}
void Population::commit_flight(std::size_t index,const Plan& plan,PopulationStep& result){
  auto& p=particles_[index];const double old_weight=p.state.weight;
  if(config_.applied_field_magnitude_V_m>0.&&plan.flight.duration_s>0.){
    const double ratio=-plan.flight.original_start_field_V_m.z/config_.applied_field_magnitude_V_m;
    const double exposure=phase_==p1::Phase::integer_prefix?old_weight*plan.flight.duration_s:plan.reward.value.exposure_n_s;
    if(accepted_field_observations_==0||ratio<min_accepted_parallel_field_ratio_)min_accepted_parallel_field_ratio_=ratio;
    ++accepted_field_observations_;accepted_electron_exposure_n_s_+=exposure;if(ratio<.5)below_half_bias_exposure_n_s_+=exposure;
  }
  if(plan.clock_projection_s!=0.){++final_horizon_clock_projections_;max_final_clock_projection_s_=std::max(max_final_clock_projection_s_,std::abs(plan.clock_projection_s));}
  if(phase_==p1::Phase::integer_prefix)++result.integer_flight_steps;else{++result.weighted_flight_steps;if(phase_==p1::Phase::controlled_tail)++result.tail_flight_steps;}
  const auto old_position=p.state.position_m;
  if(phase_==p1::Phase::integer_prefix){result.weighted_displacement_n_m.x+=old_weight*(plan.flight.end.position_m.x-old_position.x);result.weighted_displacement_n_m.y+=old_weight*(plan.flight.end.position_m.y-old_position.y);result.weighted_displacement_n_m.z+=old_weight*(plan.flight.end.position_m.z-old_position.z);}
  else{result.weighted_displacement_n_m.x+=plan.reward.weighted_displacement_n_m.x;result.weighted_displacement_n_m.y+=plan.reward.weighted_displacement_n_m.y;result.weighted_displacement_n_m.z+=plan.reward.weighted_displacement_n_m.z;result.max_current_quadrature_defect_n_m=std::max(result.max_current_quadrature_defect_n_m,plan.reward.current_quadrature_defect_n_m);}
  p.state=plan.flight.end;
  if(phase_!=p1::Phase::integer_prefix){p.state.weight=plan.reward.value.weight;for(const auto& source:plan.reward.source)if(source.ionization_n>0.||source.attachment_n>0.)result.ion_sources.push_back(source);result.ionization_n+=plan.reward.value.ionization_n;result.attachment_n+=plan.reward.value.attachment_n;}
  else p.state.weight=old_weight;
  const double hazard=p.hazard-plan.bound_per_s*plan.flight.duration_s;
  if(plan.collision)p.hazard=0.;else if(hazard>=0.)p.hazard=hazard;else if(hazard>=-32.*std::numeric_limits<double>::epsilon()*std::max(p.hazard,1.)){result.hazard_roundoff-=hazard;p.hazard=0.;}else throw std::runtime_error("negative residual Poisson hazard");
  result.max_boundary_roundoff_m=std::max(result.max_boundary_roundoff_m,std::abs(plan.flight.boundary_roundoff_m));
  result.max_energy_defect_eV=std::max(result.max_energy_defect_eV,std::abs(plan.flight.energy_residual_eV));++result.internal_flight_steps;
  observe_accepted(p.state);
  if(plan.flight.outward_face>=0){result.collected.push_back({p.state.time_s,p.state.position_m,std::uint32_t(plan.flight.outward_face),p.state.weight});p.alive=false;--alive_count_;result.last_electron_fate_time_s=std::max(result.last_electron_fate_time_s,p.state.time_s);}
}
p1::Status Population::collide(std::size_t index,PopulationStep& result)noexcept{
  k31::Input observed_input;bool have_input=false,have_rates=false;p1core::CollisionRates observed_rates;
  try{
    auto& p=particles_[index];auto& rng=phase_==p1::Phase::integer_prefix?prefix_rng_:p.rng;auto in=native_input(p.state);observed_input=in;have_input=true;p1core::CollisionRates rates;const auto status=model_.evaluate(in.E,rates);observed_rates=rates;have_rates=status==p1::Status::ok;if(status!=p1::Status::ok){p1trace::math_failure="{\"stage\":\"collide/evaluate\",\"operands\":"+p1trace::values({{"energy_eV",in.E},{"max_energy_eV",model_.tables().max_energy},{"weight",p.state.weight},{"actual_rate_ready",double(have_rates)}})+"}";return fail_trace(status,"collide/evaluate",index,p.state.time_s,0.);}
    const double rate=phase_==p1::Phase::integer_prefix?rates.total_per_ns:rates.spine_per_ns;const double bound=phase_==p1::Phase::integer_prefix?model_.global_physical():model_.global_spine();++result.candidates;
    if(rng()*bound>=rate){++result.null_collisions;return p1::Status::ok;}++result.accepted_collisions;
    if(phase_==p1::Phase::integer_prefix){
      auto outcome=k31::collide(model_.tables(),in,rng);const auto snapshot=p.state;
      if(outcome.mother_alive)native_velocity(p.state,outcome.mother);else{p.alive=false;--alive_count_;result.last_electron_fate_time_s=std::max(result.last_electron_fate_time_s,p.state.time_s);}
      const double birth=double(outcome.positive_charge_e)*snapshot.weight,attachment=double(outcome.negative_charge_e)*snapshot.weight;
      if(birth>0.||attachment>0.)result.ion_sources.push_back({snapshot.time_s,snapshot.position_m,birth,attachment});result.ionization_n+=birth;result.attachment_n+=attachment;
      for(const auto& child:outcome.children){const auto id=new_identity();Particle q(stream(seeds_.namespace_seed,id));q.state=snapshot;q.state.identity=id;native_velocity(q.state,child);observe_accepted(q.state);particles_.push_back(std::move(q));++alive_count_;peak_alive_=std::max(peak_alive_,alive_count_);}
    }else{
      ++result.weighted_accepted_collisions;const auto& t=model_.tables();const auto row=rates.channel_row;const auto& cdf=row.logarithmic?spine_cdf_log_:spine_cdf_linear_;const auto& factor=row.logarithmic?spine_factor_log_:spine_factor_linear_;
      const auto begin=cdf.begin()+row.index*t.channels.size();const auto end=begin+t.channels.size();auto chosen=std::upper_bound(begin,end,rng()*factor[row.index]);if(chosen==end)return p1::Status::invalid_majorant;const auto channel=std::size_t(chosen-begin);const auto& ch=t.channels[channel];
      k31::Outcome outcome;
      if(ch.cs_type%7==k31::ionisation){const auto maximum=2+std::max(ch.n_auger1,ch.n_auger2+ch.n_fluorescence);
        for(;;){outcome=k31::collide_level(t,in,channel,rng);const std::size_t count=1+outcome.children.size();if(!outcome.mother_alive||count<2||count>maximum)return p1::Status::invalid_layout;if(rng()*double(maximum)<double(count))break;++result.joint_rejections;}
        const std::size_t pick=std::size_t(rng()*double(1+outcome.children.size()));native_velocity(p.state,pick?outcome.children.at(pick-1):outcome.mother);
      }else{outcome=k31::collide_level(t,in,channel,rng);if(!outcome.mother_alive||!outcome.children.empty())return p1::Status::invalid_layout;native_velocity(p.state,outcome.mother);}
    }
    if(particles_[index].alive)observe_accepted(particles_[index].state);return p1::Status::ok;
  }catch(const std::exception& e){p1v02::capture_exception(p1::Status::nonfinite,"collide/exception");if(have_input)p1trace::fail("collide/original_input",{{"E_eV",observed_input.E},{"kx",observed_input.kx},{"ky",observed_input.ky},{"kz",observed_input.kz},{"original_rate_ready",double(have_rates)},{"channel_row",double(observed_rates.channel_row.index)},{"total_per_ns",observed_rates.total_per_ns},{"spine_per_ns",observed_rates.spine_per_ns}});return fail_trace(p1::Status::nonfinite,"collide/exception",index,particles_[index].state.time_s,0.,e.what());}catch(...){p1v02::capture_exception(p1::Status::nonfinite,"collide/unknown_exception");return fail_trace(p1::Status::nonfinite,"collide/unknown_exception",index,particles_[index].state.time_s,0.);}
}
p1::Status Population::synchronize(double time,std::uint64_t epoch,PopulationStep& result)noexcept{
  for(std::size_t i=0;i<particles_.size();++i)if(particles_[i].alive){while(particles_[i].state.time_s<time){Plan value;const auto status=plan(i,time,epoch,value);if(status!=p1::Status::ok)return status;if(value.collision||value.flight.outward_face>=0)return p1::Status::invalid_layout;commit_flight(i,value,result);}}
  return p1::Status::ok;
}
p1::Status Population::compact_resample(PopulationStep& result,ResampleCause cause,double target_clock)noexcept{
  try{
    std::vector<State> states;states.reserve(alive_count_);for(const auto& p:particles_)if(p.alive)states.push_back(p.state);
    std::vector<LocalParticle> live;std::array<std::size_t,3> grid;std::size_t occupied=0;auto status=adaptive_local_cells(states,config_,live,grid,occupied);if(status!=p1::Status::ok)return status;
    if(live.empty()){particles_.clear();alive_count_=0;last_resample_grid_=grid;last_occupied_cells_=0;++resample_calls_;return p1::Status::ok;}
    if(!std::isfinite(target_clock)||target_clock<0.)return p1::Status::invalid_layout;for(const auto& q:live)if(q.state.time_s!=target_clock)return p1::Status::invalid_layout;
    auto private_rng=resample_rng_;std::uint64_t private_identity=next_identity_;
    std::vector<LocalParticle> sampled;ResampleReceipt receipt;status=resample_local(live,config_.representatives,private_rng,sampled,receipt);if(status!=p1::Status::ok)return status;
    if(sampled.size()!=config_.representatives||receipt.occupied_cells!=occupied)return p1::Status::charge_budget_stop;
    std::vector<Particle> next;next.reserve(sampled.size());for(const auto& sample:sampled){if(private_identity==UINT64_MAX)return p1v02::stop(p1::Status::resource_stop,p1v02::StopReason::population_cap,"population/identity_limit");const auto id=++private_identity;Particle p(stream(seeds_.mean,id));p.state=sample.state;p.state.identity=id;p.hazard=0.;next.push_back(std::move(p));}
    std::vector<State> post_states;post_states.reserve(next.size());for(const auto& p:next)post_states.push_back(p.state);WeightStatistics post;status=weight_statistics(post_states,post);if(status!=p1::Status::ok)return status;
    const double residual=result.resampling_number_residual+(receipt.mass_after-receipt.mass_before);if(!std::isfinite(residual))return p1::Status::nonfinite;
    // Publish stream/identity/population together only after successful full
    // construction. Failed sampling or allocation leaves those three intact.
    particles_.swap(next);resample_rng_=std::move(private_rng);next_identity_=private_identity;alive_count_=particles_.size();peak_alive_=std::max(peak_alive_,alive_count_);result.resampling_number_residual=residual;
    last_resample_grid_=grid;last_occupied_cells_=occupied;++resample_calls_;
    if(post_resample_observations_==0||post.ess<minimum_post_resample_ess_)minimum_post_resample_ess_=post.ess;++post_resample_observations_;if(post.sum_w>0.)max_snapshot_weight_fraction_=std::max(max_snapshot_weight_fraction_,post.maximum_weight/post.sum_w);
    if(cause==ResampleCause::periodic_ess)++ess_resamples_;else if(cause==ResampleCause::initial_switch)++initial_switch_resamples_;else ++late_inject_resamples_;
    for(const auto& p:particles_)observe_accepted(p.state);return p1::Status::ok;
  }catch(...){return p1v02::capture_exception(p1::Status::resource_stop,__func__);}
}
void Population::capture_prefix_proof(std::uint64_t epoch,const PopulationStep& result){
  SHA256_CTX hash;SHA256_Init(&hash);
  auto integer=[&](std::uint64_t value){unsigned char bytes[8];for(unsigned i=0;i<8;++i)bytes[i]=static_cast<unsigned char>(value>>(i*8));SHA256_Update(&hash,bytes,8);};
  auto real=[&](double value){std::uint64_t bits;std::memcpy(&bits,&value,8);integer(bits);};
  integer(epoch);integer(prefix_rng_.draws);integer(alive_count_);
  double frontier=0.;for(const auto& p:particles_)if(p.alive){integer(p.state.identity);for(double v:{p.state.time_s,p.state.position_m.x,p.state.position_m.y,p.state.position_m.z,p.state.velocity_m_s.x,p.state.velocity_m_s.y,p.state.velocity_m_s.z,p.state.weight,p.hazard})real(v);frontier=p.state.time_s;}
  integer(result.ion_sources.size());for(const auto& source:result.ion_sources)for(double v:{source.time_s,source.position_m.x,source.position_m.y,source.position_m.z,source.ionization_n,source.attachment_n})real(v);
  integer(result.collected.size());for(const auto& f:result.collected){integer(f.face);for(double v:{f.time_s,f.position_m.x,f.position_m.y,f.position_m.z,f.electron_n})real(v);}
  unsigned char digest[32];SHA256_Final(digest,&hash);std::ostringstream hex;for(auto byte:digest)hex<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(byte);
  std::ostringstream record;record<<std::setprecision(17)<<"{\"kind\":\"COMMON_INTEGER_PREFIX_OBSERVATION_NOT_RESTART_CHECKPOINT\",\"clock_s\":"<<frontier<<",\"field_epoch\":"<<epoch<<",\"alive\":"<<alive_count_<<",\"prefix_rng_draws\":"<<prefix_rng_.draws<<",\"state_sources_sha256\":\""<<hex.str()<<"\"}";prefix_proof_=record.str();prefix_seen_=true;
}
p1::Status Population::advance(double horizon,std::uint64_t epoch,PopulationStep& out)noexcept{
  if(!std::isfinite(horizon)||horizon<current_time_s_||!epoch)return p1::Status::invalid_layout;
  // Repeated same-clock calls never move particles, change phase/hazards,
  // consume any stream or pay the pending injection residual twice.
  if(horizon==current_time_s_){out=PopulationStep{};return p1::Status::ok;}
  try{
    diagnostic_field_epoch_=epoch;p1trace::math_failure.clear();failure_detail_.clear();
    PopulationStep result;result.resampling_number_residual=pending_resampling_residual_;pending_resampling_residual_=0.;std::priority_queue<Plan,std::vector<Plan>,Later> queue;
    auto rebuild=[&](){queue=decltype(queue)();for(std::size_t i=0;i<particles_.size();++i)if(particles_[i].alive&&particles_[i].state.time_s<horizon){Plan next;const auto status=plan(i,horizon,epoch,next);if(status!=p1::Status::ok)return status;queue.push(next);}return p1::Status::ok;};
    auto status=rebuild();if(status!=p1::Status::ok)return status;
    while(!queue.empty()){
      auto next=queue.top();queue.pop();const auto i=next.particle;if(!particles_[i].alive)continue;const auto prior_size=particles_.size();commit_flight(i,next,result);
      if(next.collision&&particles_[i].alive){status=collide(i,result);if(status!=p1::Status::ok)return status;}
      if(result.candidates>config_.max_candidates_per_frontier||result.internal_flight_steps>config_.max_candidates_per_frontier)return p1v02::stop(p1::Status::resource_stop,p1v02::StopReason::population_cap,"electron_population/frontier_candidates",result.candidates);
      if(phase_==p1::Phase::integer_prefix){
        if(!prefix_seen_&&alive_count_>=1024){status=synchronize(next.flight.end.time_s,epoch,result);if(status!=p1::Status::ok)return status;capture_prefix_proof(epoch,result);if(config_.integer_limit>1024){status=rebuild();if(status!=p1::Status::ok)return status;continue;}}
        if(alive_count_>=config_.integer_limit){status=synchronize(next.flight.end.time_s,epoch,result);if(status!=p1::Status::ok)return status;phase_=p1::Phase::weighted_mean;status=compact_resample(result,ResampleCause::initial_switch,next.flight.end.time_s);if(status!=p1::Status::ok)return status;status=rebuild();if(status!=p1::Status::ok)return status;continue;}
      }
      for(std::size_t j=prior_size;j<particles_.size();++j)if(particles_[j].alive&&particles_[j].state.time_s<horizon){Plan child;status=plan(j,horizon,epoch,child);if(status!=p1::Status::ok)return status;queue.push(child);}
      if(particles_[i].alive&&particles_[i].state.time_s<horizon){Plan again;status=plan(i,horizon,epoch,again);if(status!=p1::Status::ok)return status;queue.push(again);}
    }
    current_time_s_=horizon;
    if(p1v02::tail_regrowth(config_.protect_tail_regrowth,phase_,live_number(),config_.tail_mass_trigger_n)){
      phase_=p1::Phase::weighted_mean;++tail_regrowth_returns_;
      // Keep accepted particle streams/hazards. Only an actual ESS resample
      // may replace them using the existing private-copy commit protocol.
    }
    if(phase_==p1::Phase::weighted_mean&&alive_count_>0){
      std::vector<State> live;live.reserve(alive_count_);for(const auto& p:particles_)if(p.alive){if(p.state.time_s!=horizon)return p1::Status::invalid_layout;live.push_back(p.state);}
      WeightStatistics stats;status=weight_statistics(live,stats);if(status!=p1::Status::ok)return status;
      if(ess_checks_==0||stats.ess<min_ess_observed_)min_ess_observed_=stats.ess;++ess_checks_;
      max_single_particle_weight_=std::max(max_single_particle_weight_,stats.maximum_weight);
      if(stats.sum_w>0.)max_snapshot_weight_fraction_=std::max(max_snapshot_weight_fraction_,stats.maximum_weight/stats.sum_w);
      if(stats.ess<ess_resample_fraction*double(config_.representatives)){status=compact_resample(result,ResampleCause::periodic_ess,horizon);if(status!=p1::Status::ok)return status;}
    }
    if(phase_==p1::Phase::weighted_mean&&live_number()<config_.tail_mass_trigger_n){phase_=p1::Phase::controlled_tail;for(auto& p:particles_)if(p.alive){p.rng=p1core::OpenRandom(stream(seeds_.tail,p.state.identity));p.hazard=0.;}}
    // No 2ns calendar switch and no conversion of weighted mass into a huge
    // integer list. Controlled tail retains weighted transport and its bounds.
    particles_.erase(std::remove_if(particles_.begin(),particles_.end(),[](const Particle& p){return !p.alive;}),particles_.end());
    out=std::move(result);return p1::Status::ok;
  }catch(...){return p1v02::capture_exception(p1::Status::resource_stop,__func__);}
}
std::vector<State> Population::states()const{std::vector<State> out;for(const auto& p:particles_)if(p.alive)out.push_back(p.state);return out;}
double Population::live_number()const noexcept{double sum=0.;for(const auto& p:particles_)if(p.alive)sum+=p.state.weight;return sum;}
} // namespace p1electron

namespace p1electron {
p1::Status Population::align_empty_frontier(double t)noexcept{
  if(alive_count_!=0||!std::isfinite(t)||t<0.||t>current_time_s_)return p1::Status::invalid_layout;
  current_time_s_=t;return p1::Status::ok;
}
p1::Status Population::advance_empty_frontier(double t)noexcept{
  if(alive_count_!=0||!std::isfinite(t)||!(t>current_time_s_))return p1::Status::invalid_layout;
  current_time_s_=t;return p1::Status::ok;
}
}

namespace p1electron {
p1::Status Population::controlled_retire(double clock,double scale,std::uint64_t pending,double& retired_n)noexcept{
  if(!std::isfinite(clock)||clock!=current_time_s_)return p1::Status::invalid_layout;
  const double mass=live_number();bool allowed=false;const auto status=p1r06::retirement_allowed(mass,pending,scale,allowed);if(status!=p1::Status::ok)return status;if(!allowed)return p1::Status::not_ready;
  for(const auto& p:particles_)if(p.alive&&(!std::isfinite(p.state.weight)||p.state.weight<0.||p.state.time_s!=clock))return p1::Status::invalid_layout;
  // Representation retirement under R06, never an attachment/collection.
  // Caller retains exact signed physical charge and the declared bound.
  // No random stream is consumed and no kinematic coordinate is moved.
  particles_.clear();alive_count_=0;phase_=p1::Phase::controlled_tail;retired_n=mass;return p1::Status::ok;
}
}
