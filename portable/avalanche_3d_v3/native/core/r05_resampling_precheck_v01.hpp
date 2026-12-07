#pragma once
#include "electron_population_v01.hpp"
#include "portable_json.hpp"
#include <map>
#include <limits>
#include <stdexcept>
#include <cstring>

namespace p1r05check {
inline void require(bool ok,const char* s){if(!ok)throw std::runtime_error(s);}
inline void real(json_object* o,const char*k,double v){require(std::isfinite(v),"PREFLIGHT_NONFINITE_REPORT");json_object_object_add(o,k,json_object_new_double(v));}
inline void integer(json_object*o,const char*k,std::uint64_t v){json_object_object_add(o,k,json_object_new_int64(v));}
inline bool same_states(const std::vector<p1electron::State>&a,const std::vector<p1electron::State>&b){
  if(a.size()!=b.size())return false;for(std::size_t i=0;i<a.size();++i){const auto&x=a[i];const auto&y=b[i];const double vx[]={x.position_m.x,x.position_m.y,x.position_m.z,x.velocity_m_s.x,x.velocity_m_s.y,x.velocity_m_s.z,x.time_s,x.weight},vy[]={y.position_m.x,y.position_m.y,y.position_m.z,y.velocity_m_s.x,y.velocity_m_s.y,y.velocity_m_s.z,y.time_s,y.weight};if(x.identity!=y.identity||std::memcmp(vx,vy,sizeof(vx)))return false;}return true;
}
inline json_object* run(const std::string& collision){
  using namespace p1electron;auto report=json_object_new_object();
  json_object_object_add(report,"scope",json_object_new_string("Synthetic cold arithmetic/API fixtures only; zero flight/collision/field/Heed. FixtureRNG draws explicitly counted, no scientific realization."));
  {volatile double vb=1.23125033235533e-13,vh=4.3411096684169025e-13;double begin=vb,horizon=vh,remaining=horizon-begin;Flight f;f.duration_s=remaining;f.end.time_s=begin+remaining;f.end.position_m={1.,2.,3.};f.end.velocity_m_s={4.,5.,6.};f.outward_face=-1;const double old_time=f.end.time_s;require(old_time!=horizon,"ROOT_CLOCK_COUNTEREXAMPLE");require(canonicalize_final_horizon_time(begin,horizon,remaining,f)&&f.end.time_s==horizon&&f.duration_s==remaining&&f.end.position_m.x==1.&&f.end.position_m.y==2.&&f.end.position_m.z==3.&&f.end.velocity_m_s.z==6.&&f.outward_face==-1,"ONLY_DECLARED_FINAL_TIME_PROJECTED");Flight earlier=f;earlier.duration_s=std::nextafter(remaining,0.);earlier.end.time_s=begin+earlier.duration_s;const double saved=earlier.end.time_s;require(!canonicalize_final_horizon_time(begin,horizon,earlier.duration_s,earlier)&&earlier.end.time_s==saved,"SHORTER_EVENT_NOT_PROJECTED");Flight event=f;event.end.time_s=old_time;event.outward_face=5;require(!canonicalize_final_horizon_time(begin,horizon,remaining,event)&&event.end.time_s==old_time,"FACE_EVENT_NOT_PROJECTED");event.outward_face=-1;require(!canonicalize_final_horizon_time(begin,horizon,remaining,event,true)&&event.end.time_s==old_time,"COLLISION_EVENT_NOT_PROJECTED");real(report,"root_example_original_delta_s",old_time-horizon);integer(report,"clock_metadata_only_projection",1);}
  WeightStatistics sentinel;sentinel.sum_w=17.;sentinel.ess=19.;WeightStatistics stats=sentinel;
  require(weight_statistics({},stats)==p1::Status::ok&&stats.sum_w==0.&&stats.ess==0.,"EMPTY_ESS_RULE");
  State q;q.weight=0.;require(weight_statistics({q},stats)==p1::Status::ok&&stats.positive_particles==0&&stats.ess==0.,"ZERO_ESS_RULE");
  {p1core::OpenRandom zrng(13),before_rng=zrng;std::vector<LocalParticle> empty;ResampleReceipt receipt;require(resample_local({},1024,zrng,empty,receipt)==p1::Status::ok&&empty.empty()&&zrng.draws==before_rng.draws&&zrng.engine==before_rng.engine&&receipt.mass_before==0.,"EMPTY_RESAMPLE_NO_RNG");}
  q.weight=std::numeric_limits<double>::quiet_NaN();stats=sentinel;require(weight_statistics({q},stats)==p1::Status::nonfinite&&stats.sum_w==17.&&stats.ess==19.,"NONFINITE_ESS_PUBLISH_GUARD");
  q.weight=-1.;stats=sentinel;require(weight_statistics({q},stats)==p1::Status::negative_population&&stats.sum_w==17.,"NEGATIVE_ESS_GUARD");
  q.weight=std::numeric_limits<double>::max();stats=sentinel;require(weight_statistics({q,q},stats)==p1::Status::nonfinite&&stats.sum_w==17.,"SUM_WEIGHT_OVERFLOW_GUARD");
  std::vector<State> tiny(3);tiny[0].weight=1e-310;tiny[1].weight=2e-310;tiny[2].weight=3e-310;require(weight_statistics(tiny,stats)==p1::Status::ok&&stats.sum_w>0.&&stats.positive_particles==3&&std::abs(stats.ess-18./7.)<64.*std::numeric_limits<double>::epsilon(),"SUBNORMAL_WEIGHT_ESS_NOT_DROPPED");real(report,"subnormal_ess",stats.ess);
  auto grids=json_object_new_array();std::uint64_t fixture_draws=0;
  for(unsigned mode=0;mode<2;++mode){PopulationConfig config;config.lower_m={-200e-6,-200e-6,0.};config.upper_m={200e-6,200e-6,150e-6};config.axisymmetric_RZ=mode;config.radial_limit_m=250e-6;config.representatives=1024;std::vector<State> states;
    if(mode){for(unsigned z=0;z<64;++z)for(unsigned i=0;i<64;++i){State s;s.position_m={(i+.5)*250e-6/64.,0.,(z+.5)*150e-6/64.};s.weight=1.+double((z+i)%7)/8.;states.push_back(s);}}
    else{for(unsigned z=0;z<48;++z)for(unsigned y=0;y<32;++y)for(unsigned x=0;x<32;++x){State s;s.position_m={-200e-6+(x+.5)*400e-6/32.,-200e-6+(y+.5)*400e-6/32.,(z+.5)*150e-6/48.};s.weight=1.+double((x+y+z)%7)/8.;states.push_back(s);}}
    std::vector<LocalParticle> cells;std::array<std::size_t,3> grid;std::size_t occupied=0;require(adaptive_local_cells(states,config,cells,grid,occupied)==p1::Status::ok&&occupied<=1024&&cells.size()==states.size(),"ADAPTIVE_OCCUPIED_GUARANTEE");
    p1core::OpenRandom rng(137),clone(137);std::vector<LocalParticle>a,b;ResampleReceipt ra,rb;require(resample_local(cells,1024,rng,a,ra)==p1::Status::ok&&resample_local(cells,1024,clone,b,rb)==p1::Status::ok,"LOCAL_CONSERVATIVE_SYSTEMATIC_RULE");
    require(a.size()==1024&&b.size()==a.size()&&rng.draws==occupied&&clone.draws==rng.draws&&clone.engine==rng.engine,"LOCAL_RNG_COMMIT_DETERMINISM");
    std::map<std::uint64_t,double> before,after;for(const auto&v:cells)before[v.cell]+=v.state.weight;for(std::size_t i=0;i<a.size();++i){after[a[i].cell]+=a[i].state.weight;require(a[i].cell==b[i].cell&&a[i].state.weight==b[i].state.weight&&a[i].state.position_m.x==b[i].state.position_m.x&&a[i].state.position_m.y==b[i].state.position_m.y&&a[i].state.position_m.z==b[i].state.position_m.z,"SYSTEMATIC_FIXED_SEED_REPRODUCIBLE");}
    require(before.size()==after.size()&&ra.mass_before==rb.mass_before&&ra.mass_after==rb.mass_after,"NO_OCCUPIED_CELL_LOST");double worst=0.;for(auto kv:before){worst=std::max(worst,std::abs(after[kv.first]-kv.second)/kv.second);}require(worst<=64.*std::numeric_limits<double>::epsilon(),"EACH_CELL_MASS_CONSERVATION");
    auto row=json_object_new_object();json_object_object_add(row,"geometry",json_object_new_string(mode?"RZ_r_z":"XYZ"));integer(row,"input_particles",states.size());integer(row,"occupied",occupied);integer(row,"nx_or_nr",grid[0]);integer(row,"ny_dummy1_for_RZ",grid[1]);integer(row,"nz",grid[2]);real(row,"max_cell_relative_mass_residual",worst);integer(row,"fixture_rng_draws_each_clone",rng.draws);fixture_draws+=rng.draws+clone.draws;json_object_array_add(grids,row);
    auto prior_rng=rng;auto bad=cells;bad[0].state.weight=std::numeric_limits<double>::quiet_NaN();std::vector<LocalParticle> out=a;ResampleReceipt unchanged;unchanged.mass_before=17.;require(resample_local(bad,1024,rng,out,unchanged)!=p1::Status::ok&&rng.draws==prior_rng.draws&&rng.engine==prior_rng.engine&&unchanged.mass_before==17.&&out.size()==a.size()&&out[0].state.weight==a[0].state.weight,"FAILED_RESAMPLE_NO_STREAM_OR_OUTPUT_COMMIT");
  }
  json_object_object_add(report,"adaptive_locality_and_mass",grids);
  PopulationConfig c;c.representatives=2048;c.lower_m={-200e-6,-200e-6,0.};c.upper_m={200e-6,200e-6,150e-6};
  std::uint64_t field_calls=0;p1::FieldServices field;field.context=&field_calls;field.sample=[](void*v,p1::Vec3,std::uint64_t,p1::FieldSample*){++*static_cast<std::uint64_t*>(v);return p1::Status::not_ready;};
  p1core::CollisionModel model(collision);Population population(c,model,field,{11,22,33,44,55});p1::PrimaryBirth birth;birth.species=p1::Species::electron;birth.position_m={0.,0.,75e-6};birth.direction={0.,0.,1.};birth.energy_eV=.1;birth.particle_weight=1.;
  for(unsigned i=0;i<1024;++i)require(population.inject(birth)==p1::Status::ok,"SYNTHETIC_PREFIX_SWITCH");
  require(population.peak_alive()==2048&&population.phase()==p1::Phase::weighted_mean&&population.initial_switch_resamples()==1&&population.ess_resamples()==0,"M2048_PEAK_AND_CAUSES");
  integer(report,"synthetic_target_M",2048);integer(report,"synthetic_peak_after_initial_switch",population.peak_alive());
  auto prior=population.states();auto phase=population.phase();auto draws=population.resample_rng_draws();auto resamples=population.resample_calls();PopulationStep step;step.ionization_n=17.;require(population.advance(0.,1,step)==p1::Status::ok&&step.ionization_n==0.&&step.collected.empty()&&step.ion_sources.empty()&&same_states(prior,population.states())&&phase==population.phase()&&draws==population.resample_rng_draws()&&resamples==population.resample_calls(),"DUPLICATE_HORIZON_NO_MOTION_PHASE_OR_RNG");
  step.ionization_n=17.;require(population.advance(std::numeric_limits<double>::quiet_NaN(),1,step)==p1::Status::invalid_layout&&step.ionization_n==17.&&same_states(prior,population.states())&&draws==population.resample_rng_draws(),"NONFINITE_HORIZON_NO_COMMIT");
  require(population.inject(birth)==p1::Status::ok&&population.late_inject_resamples()==1&&population.ess_resamples()==0,"LATE_INJECTION_DISTINCT_CAUSE");require(field_calls==0,"SEMANTIC_FIXTURE_NO_FIELD_CALL");
  integer(report,"synthetic_peak_after_late_injection",population.peak_alive());integer(report,"synthetic_initial_switch_count",population.initial_switch_resamples());integer(report,"synthetic_late_injection_count",population.late_inject_resamples());integer(report,"synthetic_periodic_ESS_count",population.ess_resamples());integer(report,"synthetic_field_calls",field_calls);integer(report,"fixture_rng_draws_total_observed",fixture_draws+population.resample_rng_draws());json_object_object_add(report,"status",json_object_new_string("PASS_COLD_RESAMPLING_SEMANTICS_NOT_AVALANCHE_QUALIFICATION"));return report;
}
} // namespace p1r05check
