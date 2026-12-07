#include "electron_math_v01.hpp"
#include "failure_trace_v01.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace p1electron {
namespace {
bool finite(Vec3 p){return std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z);}
Vec3 add(Vec3 a,Vec3 b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
Vec3 mul(Vec3 a,double s){return {a.x*s,a.y*s,a.z*s};}
double dot(Vec3 a,Vec3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
bool inside(Vec3 p,Vec3 lo,Vec3 hi){return p.x>=lo.x&&p.x<=hi.x&&p.y>=lo.y&&p.y<=hi.y&&p.z>=lo.z&&p.z<=hi.z;}
State at(const State& s,Vec3 a,double dt){State out=s;out.position_m=add(s.position_m,add(mul(s.velocity_m_s,dt),mul(a,.5*dt*dt)));out.velocity_m_s=add(s.velocity_m_s,mul(a,dt));out.time_s=s.time_s+dt;return out;}
// Stable quadratic roots for position + v*t + 0.5*a*t*t = face.
void face_root(double p,double v,double a,double face,bool low,double requested,double& first,bool& found){
  const double c=p-face,b=v,A=.5*a;
  auto accept=[&](double t){
    if(!std::isfinite(t)||t<0.||t>requested)return;
    const double velocity=v+a*t;
    const bool outward=low?(velocity<0.||(velocity==0.&&a<0.)):(velocity>0.||(velocity==0.&&a>0.));
    if((t>0.||outward)&&(!found||t<first)){first=t;found=true;}
  };
  if(A==0.){if(b!=0.)accept(-c/b);else if(c==0.)accept(0.);return;}
  const double discriminant=b*b-4.*A*c;
  if(discriminant<0.||!std::isfinite(discriminant))return;
  const double root=std::sqrt(discriminant),q=-.5*(b+std::copysign(root,b));
  if(q==0.)accept(-b/(2.*A));else{accept(q/A);accept(c/q);}
}
}
double energy_eV(const State& s)noexcept{return dot(s.velocity_m_s,s.velocity_m_s)/speed_squared_per_eV;}
Status from_native(Vec3 position,double time,double weight,const k31::Input& in,State& out)noexcept{
  if(!finite(position)||!std::isfinite(time)||time<0.||!std::isfinite(weight)||weight<=0.)return Status::invalid_primary;
  try{k31::validate_input(in);const double speed=std::sqrt(speed_squared_per_eV*in.E);State s;s.position_m=position;s.velocity_m_s={speed*in.kx,speed*in.ky,speed*in.kz};s.time_s=time;s.weight=weight;out=s;return Status::ok;}catch(...){return Status::invalid_primary;}
}
Status to_native(const State& s,k31::Input& out)noexcept{
  const double norm=std::hypot(std::hypot(s.velocity_m_s.x,s.velocity_m_s.y),s.velocity_m_s.z),E=energy_eV(s);
  if(!(norm>0.)||!std::isfinite(norm)||!(E>0.)||!std::isfinite(E))return Status::unsupported_energy;
  out={E,s.velocity_m_s.x/norm,s.velocity_m_s.y/norm,s.velocity_m_s.z/norm};return Status::ok;
}
Status uniform_flight(const State& s,Vec3 E,Vec3 lo,Vec3 hi,double dt,std::uint64_t epoch,Flight& out)noexcept{
  if(!finite(s.position_m)||!finite(s.velocity_m_s)||!finite(E)||!finite(lo)||!finite(hi)||!std::isfinite(dt)||dt<0.||!std::isfinite(s.time_s)||!std::isfinite(s.weight)||s.weight<=0.)return Status::invalid_layout;
  if(!inside(s.position_m,lo,hi)||!(lo.x<hi.x&&lo.y<hi.y&&lo.z<hi.z))return Status::outside_domain;
  const Vec3 a=mul(E,-.5*speed_squared_per_eV);if(!finite(a))return p1trace::fail("uniform_flight/acceleration",{{"Ex",E.x},{"Ey",E.y},{"Ez",E.z},{"ax",a.x},{"ay",a.y},{"az",a.z}});
  double first=dt;int hit=-1;
  const double p[3]={s.position_m.x,s.position_m.y,s.position_m.z},v[3]={s.velocity_m_s.x,s.velocity_m_s.y,s.velocity_m_s.z},acc[3]={a.x,a.y,a.z},lower[3]={lo.x,lo.y,lo.z},upper[3]={hi.x,hi.y,hi.z};
  for(int axis=0;axis<3;++axis)for(int side=0;side<2;++side){bool found=false;double t=dt;face_root(p[axis],v[axis],acc[axis],side?upper[axis]:lower[axis],!side,dt,t,found);if(found&&(hit<0||t<first)){first=t;hit=2*axis+side;}}
  Flight value;value.duration_s=first;value.end=at(s,a,first);value.midpoint=at(s,a,first*.5);value.outward_face=hit;value.field_epoch=epoch;
  if(hit>=0){double* coordinate=hit/2==0?&value.end.position_m.x:(hit/2==1?&value.end.position_m.y:&value.end.position_m.z);const double face=hit%2?upper[hit/2]:lower[hit/2];value.boundary_roundoff_m=*coordinate-face;*coordinate=face;}
  value.work_eV=-dot(E,add(mul(s.velocity_m_s,first),mul(a,.5*first*first)));
  value.energy_residual_eV=energy_eV(value.end)-energy_eV(s)-value.work_eV;
  if(!finite(value.end.position_m)||!finite(value.end.velocity_m_s)||!std::isfinite(value.energy_residual_eV)||!std::isfinite(value.end.time_s))return p1trace::fail("uniform_flight/output",{{"x",value.end.position_m.x},{"y",value.end.position_m.y},{"z",value.end.position_m.z},{"vx",value.end.velocity_m_s.x},{"vy",value.end.velocity_m_s.y},{"vz",value.end.velocity_m_s.z},{"time",value.end.time_s},{"energy_residual",value.energy_residual_eV},{"dt",first}});
  // A failed event enumeration cannot publish a point outside the box.
  if(!inside(value.end.position_m,lo,hi))return Status::outside_domain;
  out=value;return Status::ok;
}
Status velocity_verlet(const State& s,const p1::FieldServices& field,Vec3 lo,Vec3 hi,double dt,std::uint64_t epoch,Flight& out)noexcept{
  if(!field.sample)return Status::unbound_service;
  if(!epoch)return Status::not_ready;
  p1::FieldSample start,middle,end;
  auto status=field.sample(field.context,s.position_m,epoch,&start);
  if(status!=Status::ok){if(status==Status::nonfinite)p1trace::fail("velocity_verlet/field_start",{{"x",s.position_m.x},{"y",s.position_m.y},{"z",s.position_m.z},{"epoch",double(epoch)}});return status;}
  if(start.field_epoch!=epoch)return Status::unsupported_field;
  Flight value;status=uniform_flight(s,start.electric_V_m,lo,hi,dt,epoch,value);if(status!=Status::ok)return status;value.original_start_field_V_m=start.electric_V_m;
  status=field.sample(field.context,value.midpoint.position_m,epoch,&middle);if(status!=Status::ok){if(status==Status::nonfinite)p1trace::fail("velocity_verlet/field_midpoint",{{"x",value.midpoint.position_m.x},{"y",value.midpoint.position_m.y},{"z",value.midpoint.position_m.z},{"epoch",double(epoch)}});return status;}
  status=field.sample(field.context,value.end.position_m,epoch,&end);if(status!=Status::ok){if(status==Status::nonfinite)p1trace::fail("velocity_verlet/field_end",{{"x",value.end.position_m.x},{"y",value.end.position_m.y},{"z",value.end.position_m.z},{"epoch",double(epoch)}});return status;}
  if(middle.field_epoch!=epoch||end.field_epoch!=epoch||!finite(middle.electric_V_m)||!finite(end.electric_V_m))return Status::unsupported_field;
  const double h=value.duration_s;const auto a0=mul(start.electric_V_m,-.5*speed_squared_per_eV),am=mul(middle.electric_V_m,-.5*speed_squared_per_eV),a1=mul(end.electric_V_m,-.5*speed_squared_per_eV);
  value.midpoint.velocity_m_s=add(s.velocity_m_s,mul(add(a0,am),h*.25));
  value.end.velocity_m_s=add(s.velocity_m_s,mul(add(a0,a1),h*.5));
  const auto da=add(a1,mul(a0,-1.));value.velocity_defect_m_s=std::hypot(std::hypot(da.x,da.y),da.z)*h*.5;
  value.position_defect_m=value.velocity_defect_m_s*h/6.;
  value.work_eV=-h/6.*(dot(start.electric_V_m,s.velocity_m_s)+4.*dot(middle.electric_V_m,value.midpoint.velocity_m_s)+dot(end.electric_V_m,value.end.velocity_m_s));
  value.energy_residual_eV=energy_eV(value.end)-energy_eV(s)-value.work_eV;
  if(!finite(value.end.velocity_m_s)||!std::isfinite(value.energy_residual_eV)||!std::isfinite(value.position_defect_m))return p1trace::fail("velocity_verlet/output",{{"vx",value.end.velocity_m_s.x},{"vy",value.end.velocity_m_s.y},{"vz",value.end.velocity_m_s.z},{"energy_residual",value.energy_residual_eV},{"position_defect",value.position_defect_m},{"dt",h}});
  out=value;return Status::ok;
}
Status constant_reward(double w,double beta,double alpha,double dt,Reward& out)noexcept{
  for(double v:{w,beta,alpha,dt})if(!std::isfinite(v)||v<0.)return Status::invalid_layout;
  const double potential=beta-alpha,x=potential*dt,factor=std::exp(x);
  const double exposure=potential==0.?w*dt:w*std::expm1(x)/potential;
  Reward value{w*factor,beta*exposure,alpha*exposure,exposure,0.};
  if(w>0.&&value.weight==0.)return Status::partial_unresolved; // Explicit underflow, not an unaccounted death.
  value.signed_number_residual=(value.weight-w)-(value.ionization_n-value.attachment_n);
  for(double v:{value.weight,value.ionization_n,value.attachment_n,value.exposure_n_s,value.signed_number_residual})if(!std::isfinite(v))return p1trace::fail("constant_reward/nonfinite",{{"w",w},{"beta",beta},{"alpha",alpha},{"dt",dt},{"potential",potential},{"x",x},{"factor",factor},{"exposure",exposure}});
  out=value;return Status::ok;
}
Status allocate_source_counts(double total,const double raw[3],double sum_raw,double out[3])noexcept{
  if(!std::isfinite(total)||total<0.||!std::isfinite(sum_raw)||sum_raw<0.||!raw||!out)return p1trace::fail("source_partition/invalid_total",{{"total",total},{"sum",sum_raw}});
  std::size_t pivot=0;for(std::size_t j=0;j<3;++j){if(!std::isfinite(raw[j])||raw[j]<0.)return p1trace::fail("source_partition/invalid_raw",{{"node",double(j)},{"raw",raw[j]}});if(raw[j]>raw[pivot])pivot=j;}
  double candidate[3]{};
  if(total>0.){
    if(!(sum_raw>0.)||!(raw[pivot]>0.))return p1trace::fail("source_partition/inconsistent_positive_total",{{"total",total},{"sum",sum_raw}});
    double allocated=0.;
    for(std::size_t j=0;j<3;++j)if(j!=pivot){candidate[j]=raw[j]==0.?0.:total*(raw[j]/sum_raw);allocated+=candidate[j];}
    // Largest nonzero weight has at least a third of the exact mass. Put
    // the conservative residual here, never on a zero-weight endpoint.
    candidate[pivot]=total-allocated;
    for(std::size_t j=0;j<3;++j)if(!std::isfinite(candidate[j])||candidate[j]<0.)return p1trace::fail("source_partition/genuine_invalid_result",{{"total",total},{"allocated",allocated},{"node",double(j)},{"value",candidate[j]}});
  }
  for(std::size_t j=0;j<3;++j)out[j]=candidate[j];return Status::ok;
}
Status flight_reward(const p1core::CollisionModel& model,const State& begin,const Flight& flight,RewardQuadrature& out)noexcept{
  p1core::CollisionRates rate[3];double energies[3];const State states[3]={begin,flight.midpoint,flight.end};
  for(int j=0;j<3;++j){energies[j]=energy_eV(states[j]);auto status=model.evaluate(energies[j],rate[j]);if(status!=Status::ok){if(status==Status::nonfinite)p1trace::fail("flight_reward/rate_evaluate",{{"node",double(j)},{"energy",energies[j]}});return status;}}
  const double beta=(rate[0].beta_per_ns+4.*rate[1].beta_per_ns+rate[2].beta_per_ns)*(1e9/6.);
  const double alpha=(rate[0].alpha_per_ns+4.*rate[1].alpha_per_ns+rate[2].alpha_per_ns)*(1e9/6.);
  RewardQuadrature value;auto status=constant_reward(begin.weight,beta,alpha,flight.duration_s,value.value);if(status!=Status::ok)return status;
  value.coefficient_defect=flight.duration_s*(std::abs(beta-rate[1].beta_per_ns*1e9)+std::abs(alpha-rate[1].alpha_per_ns*1e9));
  // Exponentially evolving node weights retain the temporal/spatial birth
  // centroid. Normalize nonnegative Simpson weights to the analytic frozen-
  // coefficient total; the explicit quadrature defect controls subdivision.
  const double potential=beta-alpha,h=flight.duration_s,x=potential*h;
  double psi;
  if(std::abs(x)<.01){psi=.5+x*(1./3.+x*(1./8.+x*(1./30.+x*(1./144.+x*(1./840.+x/5760.)))));}
  else psi=(x+(x-1.)*std::expm1(x))/(x*x);
  const double first_moment_over_h=begin.weight*h*psi;
  const auto dv=add(flight.end.velocity_m_s,mul(begin.velocity_m_s,-1.));
  value.weighted_displacement_n_m=add(mul(begin.velocity_m_s,value.value.exposure_n_s),mul(dv,first_moment_over_h));
  const double midpoint_weight=begin.weight*std::exp(x*.5);
  const auto simpson=mul(add(add(mul(begin.velocity_m_s,begin.weight),mul(flight.midpoint.velocity_m_s,4.*midpoint_weight)),mul(flight.end.velocity_m_s,value.value.weight)),h/6.);
  const auto difference=add(value.weighted_displacement_n_m,mul(simpson,-1.));value.current_quadrature_defect_n_m=std::hypot(std::hypot(difference.x,difference.y),difference.z);
  if(!finite(value.weighted_displacement_n_m)||!std::isfinite(value.current_quadrature_defect_n_m))return p1trace::fail("flight_reward/current_integral",{{"x",x},{"psi",psi},{"moment1_over_h",first_moment_over_h},{"displacement_x",value.weighted_displacement_n_m.x},{"displacement_y",value.weighted_displacement_n_m.y},{"displacement_z",value.weighted_displacement_n_m.z},{"defect",value.current_quadrature_defect_n_m}});
  const double v[3]={(rate[0].beta_per_ns-rate[0].alpha_per_ns)*1e9,(rate[1].beta_per_ns-rate[1].alpha_per_ns)*1e9,(rate[2].beta_per_ns-rate[2].alpha_per_ns)*1e9};
  const double wm=begin.weight*std::exp(flight.duration_s*(5.*v[0]+8.*v[1]-v[2])/24.);
  const double weights[3]={begin.weight,4.*wm,value.value.weight};
  double rawB[3],rawA[3],sumB=0.,sumA=0.;
  for(int j=0;j<3;++j){rawB[j]=weights[j]*rate[j].beta_per_ns;rawA[j]=weights[j]*rate[j].alpha_per_ns;sumB+=rawB[j];sumA+=rawA[j];}
  if(!std::isfinite(sumB)||!std::isfinite(sumA))return p1trace::fail("flight_reward/source_sum",{{"sumB",sumB},{"sumA",sumA},{"w0",begin.weight},{"wm",wm},{"w1",value.value.weight},{"dt",h}});
  const double quadB=sumB*(flight.duration_s*1e9/6.),quadA=sumA*(flight.duration_s*1e9/6.);
  value.coefficient_defect+=(std::abs(quadB-value.value.ionization_n)+std::abs(quadA-value.value.attachment_n))/std::max(begin.weight,value.value.weight);
  double birth_nodes[3],attachment_nodes[3];
  auto allocation=allocate_source_counts(value.value.ionization_n,rawB,sumB,birth_nodes);if(allocation!=Status::ok)return allocation;
  allocation=allocate_source_counts(value.value.attachment_n,rawA,sumA,attachment_nodes);if(allocation!=Status::ok)return allocation;
  for(int j=0;j<3;++j){auto& source=value.source[j];source.time_s=states[j].time_s;source.position_m=states[j].position_m;source.ionization_n=birth_nodes[j];source.attachment_n=attachment_nodes[j];}

  out=value;return Status::ok;
}
PrimaryTimeline::PrimaryTimeline(const p1::PrimaryBatch& batch,Vec3 lo,Vec3 hi){
  if(batch.version!=p1::abi_version||(batch.count&&!batch.births)||!finite(lo)||!finite(hi))throw std::runtime_error("PRIMARY_LAYOUT");
  births_.reserve(batch.count);double previous=-1.;
  for(std::uint64_t i=0;i<batch.count;++i){const auto& b=batch.births[i];
    if(!finite(b.position_m)||!inside(b.position_m,lo,hi)||!finite(b.direction)||!std::isfinite(b.time_s)||b.time_s<previous||b.time_s<0.||!std::isfinite(b.energy_eV)||b.energy_eV<0.||!std::isfinite(b.particle_weight)||b.particle_weight<=0.||(b.species!=p1::Species::electron&&b.species!=p1::Species::positive_effective))throw std::runtime_error("PRIMARY_TYPED_UNSUPPORTED");
    previous=b.time_s;births_.push_back(b);
  }
}
double PrimaryTimeline::next_time_s()const noexcept{return next_==births_.size()?std::numeric_limits<double>::infinity():births_[next_].time_s;}
Status PrimaryTimeline::prepare_due(double t,Slice& out)const noexcept{
  if(!std::isfinite(t)||t<0.)return Status::invalid_primary;
  auto end=next_;while(end<births_.size()&&births_[end].time_s<=t)++end;
  out={end==next_?nullptr:births_.data()+next_,next_,end-next_,generation_};return Status::ok;
}
Status PrimaryTimeline::commit_due(const Slice& slice)noexcept{
  if(slice.generation!=generation_||slice.begin!=next_||slice.count>births_.size()-next_||(slice.count&&slice.data!=births_.data()+next_))return Status::invalid_primary;
  next_+=slice.count;++generation_;return Status::ok;
}
Status resample_local(const std::vector<LocalParticle>& in,std::size_t target,p1core::OpenRandom& rng,std::vector<LocalParticle>& out,ResampleReceipt& receipt)noexcept{
  if(!target)return Status::invalid_layout;
  try{
    p1core::OpenRandom private_rng=rng;
    std::map<std::uint64_t,std::vector<std::size_t>> groups;std::map<std::uint64_t,double> mass;
    ResampleReceipt value;
    for(std::size_t i=0;i<in.size();++i){const double w=in[i].state.weight;if(!std::isfinite(w)||w<=0.)return Status::negative_population;groups[in[i].cell].push_back(i);mass[in[i].cell]+=w;value.mass_before+=w;}
    value.occupied_cells=groups.size();if(groups.empty()){std::vector<LocalParticle>().swap(out);receipt=value;return Status::ok;}
    if(groups.size()>target||!std::isfinite(value.mass_before))return Status::resource_stop;
    // One representative per occupied cell, distribute the rest by largest
    // mass quota (stable cell-id ties). No cell is silently discarded.
    const std::size_t remaining=target-groups.size();std::map<std::uint64_t,std::size_t> counts;std::vector<std::pair<double,std::uint64_t>> fractions;std::size_t used=groups.size();
    for(const auto& g:groups){const double exact=double(remaining)*(mass[g.first]/value.mass_before);const std::size_t n=std::size_t(exact);counts[g.first]=1+n;used+=n;fractions.push_back({exact-double(n),g.first});}
    std::stable_sort(fractions.begin(),fractions.end(),[](const auto& a,const auto& b){return a.first>b.first;});
    if(used>target||target-used>fractions.size())return p1trace::fail("resample_local/quota",{{"target",double(target)},{"used",double(used)},{"fractions_size",double(fractions.size())},{"total_mass",value.mass_before}});
    for(std::size_t i=0;i<target-used;++i)++counts[fractions[i].second];
    std::vector<LocalParticle> candidate;candidate.reserve(target);
    for(const auto& g:groups){const double total=mass[g.first];const auto count=counts[g.first];const double equal=total/double(count),offset=private_rng()/double(count);std::size_t cursor=0;double cumulative=in[g.second[0]].state.weight,assigned=0.;
      for(std::size_t j=0;j<count;++j){const double threshold=(offset+double(j)/double(count))*total;while(cursor+1<g.second.size()&&threshold>=cumulative)cumulative+=in[g.second[++cursor]].state.weight;
        LocalParticle p=in[g.second[cursor]];p.state.weight=j+1==count?total-assigned:equal;if(!(p.state.weight>0.))return Status::negative_population;assigned+=p.state.weight;candidate.push_back(p);}
      value.max_cell_relative_residual=std::max(value.max_cell_relative_residual,std::abs(assigned-total)/total);value.mass_after+=assigned;
    }
    out.swap(candidate);rng=std::move(private_rng);receipt=value;return Status::ok;
  }catch(...){return Status::resource_stop;}
}
} // namespace p1electron
