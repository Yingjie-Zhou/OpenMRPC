#include "p1_numeric_core_v01.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace p1core {
namespace {
void require(bool b,const char* message){if(!b)throw std::runtime_error(message);}
bool nonnegative(double x){return std::isfinite(x)&&x>=0.;}
double outward_round(double x){return std::nextafter(x*(1.+64.*std::numeric_limits<double>::epsilon()),std::numeric_limits<double>::infinity());}
std::vector<std::string> csv_split(std::string line){
  if(!line.empty()&&line.back()=='\r')line.pop_back();
  std::vector<std::string> out;std::istringstream in(line);std::string s;
  while(std::getline(in,s,','))out.push_back(s);return out;
}
double number(const std::string& s){std::size_t n=0;double x=std::stod(s,&n);require(n==s.size()&&std::isfinite(x),"invalid CSV number");return x;}
double bernoulli(double x){
  if(x==0.)return 1.;
  if(x>50.){const double e=std::exp(-x);return x*e/(1.-e);}
  if(x< -50.)return -x/(1.-std::exp(x));
  return x/std::expm1(x);
}
}
double OpenRandom::operator()(){
  if(draws==UINT64_MAX)throw std::runtime_error("RNG counter overflow");
  ++draws;return std::ldexp(double(engine()>>12)+.5,-52);
}
CollisionModel::Factors CollisionModel::factors(bool logarithmic,std::size_t row)const{
  Factors f;const auto& cdf=logarithmic?tables_.cdf_log:tables_.cdf_linear;double previous=0.;
  for(std::size_t j=0;j<tables_.channels.size();++j){
    const auto& c=tables_.channels[j];const double p=cdf.at(row*tables_.channels.size()+j)-previous;
    previous=cdf.at(row*tables_.channels.size()+j);const auto type=c.cs_type%7;
    if(type==k31::ionisation){
      const double y=c.fluorescence_yield>k31::small?c.fluorescence_yield:0.;
      const double children=1.+(1.-y)*double(c.n_auger1)+y*(double(c.n_auger2)+double(c.n_fluorescence));
      require(std::isfinite(children)&&children>=1.,"invalid mean collision multiplicity");
      f.birth+=p*children;f.spine+=p*(1.+children);
    }else if(type==k31::attachment)f.attachment+=p;
    else if(type!=k31::virtual_collision)f.spine+=p;
  }
  return f;
}
CollisionModel::CollisionModel(const std::string& directory):tables_(k31::load_artifact(directory)){
  linear_.reserve(tables_.n_linear);log_.reserve(tables_.n_log);
  double max_total=tables_.cf_null,max_spine_factor=0.;
  for(std::size_t i=0;i<tables_.n_linear;++i){linear_.push_back(factors(false,i));max_total=std::max(max_total,tables_.total_linear[i]);max_spine_factor=std::max(max_spine_factor,linear_.back().spine);}
  for(std::size_t i=0;i<tables_.n_log;++i){log_.push_back(factors(true,i));max_total=std::max(max_total,std::exp(tables_.total_log[i]));max_spine_factor=std::max(max_spine_factor,log_.back().spine);}
  global_physical_=outward_round(max_total);global_spine_=outward_round(max_total*max_spine_factor);
  const double cuts[4]={0.,15.,100.,500.};
  for(std::size_t b=0;b<3;++b){
    auto& bound=bands_[b];bound.lower_eV=cuts[b];bound.upper_eV=std::min(cuts[b+1],tables_.max_energy);
    double rate=0.,factor=0.;
    // Include the neighbouring rows at both edges: native total-rate and
    // channel-log expressions differ by rounding at table boundaries.
    for(std::size_t i=0;i<tables_.n_linear;++i){
      const double lo=double(i?i-1:0)/tables_.e_step_inv,hi=double(i+2)/tables_.e_step_inv;
      if(lo<=bound.upper_eV&&hi>=bound.lower_eV){rate=std::max(rate,tables_.total_linear[i]);factor=std::max(factor,linear_[i].spine);}
    }
    for(std::size_t i=0;i<tables_.n_log;++i){
      const double lo=tables_.e_high*std::exp(double(i?i-1:0)*tables_.ln_step);
      const double hi=tables_.e_high*std::exp(double(i+2)*tables_.ln_step);
      if(lo<=bound.upper_eV&&hi>=bound.lower_eV){
        rate=std::max(rate,std::exp(tables_.total_log[i]));
        rate=std::max(rate,i?std::exp(tables_.total_log[i-1]):tables_.total_linear.back());
        factor=std::max(factor,log_[i].spine);
      }
    }
    bound.physical_per_ns=outward_round(rate);bound.spine_per_ns=outward_round(rate*factor);
  }
}
Status CollisionModel::evaluate(double E,CollisionRates& out)const noexcept{
  if(!std::isfinite(E))return Status::nonfinite;
  if(E<0.||E>=tables_.max_energy)return Status::unsupported_energy;
  try{
    const double probe=E==0.?std::numeric_limits<double>::denorm_min():E;
    const auto row=k31::row_at(tables_,probe);const auto& f=(row.logarithmic?log_:linear_).at(row.index);
    const double rate=k31::total_rate(tables_,probe);
    CollisionRates value{row,rate,rate*f.birth,rate*f.attachment,rate*f.spine};
    if(rate>global_physical_||value.spine_per_ns>global_spine_)return Status::invalid_majorant;
    out=value;return Status::ok;
  }catch(...){return Status::unsupported_energy;}
}
Status CollisionModel::bounded(double E,std::size_t b,CollisionRates& out)const noexcept{
  if(b>=bands_.size()||!(E>=bands_[b].lower_eV&&E<bands_[b].upper_eV))return Status::invalid_majorant;
  CollisionRates value;auto status=evaluate(E,value);if(status!=Status::ok)return status;
  if(value.total_per_ns>bands_[b].physical_per_ns||value.spine_per_ns>bands_[b].spine_per_ns)return Status::invalid_majorant;
  out=value;return Status::ok;
}
IonProperties::IonProperties(const std::string& path){
  std::ifstream in(path);require(bool(in),"CSV not readable");std::string line;require(bool(std::getline(in,line)),"CSV empty");
  if(line.size()>=3&&line.compare(0,3,"\xef\xbb\xbf")==0)line.erase(0,3);
  auto header=csv_split(line);std::map<std::string,std::size_t> columns;
  for(std::size_t j=0;j<header.size();++j)require(columns.emplace(header[j],j).second,"CSV duplicate column");
  while(std::getline(in,line)){
    if(line.empty())continue;const auto v=csv_split(line);require(v.size()==header.size(),"CSV field count");
    auto get=[&](const char* key){return number(v.at(columns.at(key)));};
    const std::string scenario=v.at(columns.at("scenario"));
    require(scenario=="WORKING"||scenario=="FIELD_CURVATURE"||scenario=="SPECIES"||scenario=="ANGULAR_SAME_DRIFT","unknown CSV scenario");
    const double Td=get("X_Td");p1::IonCoefficients c{get("mu_plus_cm2_V_s")*1e-4,get("mu_minus_cm2_V_s")*1e-4,get("DL_plus_cm2_s")*1e-4,get("DT_plus_cm2_s")*1e-4,get("DL_minus_cm2_s")*1e-4,get("DT_minus_cm2_s")*1e-4,get("alpha_working_m3_s")};
    for(double x:{Td,c.mu_plus_m2_V_s,c.mu_minus_m2_V_s,c.DL_plus_m2_s,c.DT_plus_m2_s,c.DL_minus_m2_s,c.DT_minus_m2_s,c.alpha_m3_s})require(nonnegative(x),"negative ion coefficient");
    auto& rows=rows_[scenario];require(rows.empty()||Td>rows.back().Td,"unordered CSV curve");rows.push_back({Td,c});
  }
  require(rows_.size()==4,"CSV must contain four actual scenarios");
  for(const auto& kv:rows_)require(kv.second.size()==13,"CSV must contain 13 actual knots per scenario");
}
std::pair<double,double> IonProperties::domain(const std::string& name)const{const auto& r=rows_.at(name);return {r.front().Td,r.back().Td};}
std::pair<double,double> IonProperties::transport_envelope(const std::string& scenario) const {
  // Piecewise-linear interpolation stays between its frozen endpoint values.
  // Require a complete domain from zero before skipping unused cells.
  const auto& r=rows_.at(scenario);
  if(r.front().Td!=0.)return {};
  double mu=0., diff=0.;
  for(const auto& row:r) {
    const auto& c=row.value;
    if(std::min({c.DL_plus_m2_s,c.DT_plus_m2_s,c.DL_minus_m2_s,c.DT_minus_m2_s})<=0.)
      return {};
    mu=std::max({mu,c.mu_plus_m2_V_s,c.mu_minus_m2_V_s});
    diff=std::max({diff,c.DL_plus_m2_s,c.DT_plus_m2_s,c.DL_minus_m2_s,c.DT_minus_m2_s});
  }
  return {mu,diff};
}
Status IonProperties::evaluate(const std::string& scenario,double Td,p1::IonCoefficients& out,bool no_rec_bound)const noexcept{
  if(!std::isfinite(Td))return Status::nonfinite;
  if(Td<0.)return Status::outside_domain;
  if(scenario=="BASELINE_V04"){out={1e-4,1e-4,.02526e-4,.02526e-4,.02526e-4,.02526e-4,0.};return Status::ok;}
  const bool no_rec=scenario=="NO_REC_WORKING_MU";
  if(no_rec&&!no_rec_bound)return Status::unsupported_scenario;
  const auto it=rows_.find(no_rec?"WORKING":scenario);if(it==rows_.end())return Status::unsupported_scenario;
  const auto& rows=it->second;if(Td<rows.front().Td||Td>rows.back().Td)return Status::outside_domain;
  auto next=std::lower_bound(rows.begin(),rows.end(),Td,[](const Row& r,double x){return r.Td<x;});
  p1::IonCoefficients c;
  if(next->Td==Td)c=next->value;
  else{
    const auto& lo=*(next-1);const auto& hi=*next;const double u=(Td-lo.Td)/(hi.Td-lo.Td);
    auto lerp=[&](double a,double b){return a+u*(b-a);};
    c={lerp(lo.value.mu_plus_m2_V_s,hi.value.mu_plus_m2_V_s),lerp(lo.value.mu_minus_m2_V_s,hi.value.mu_minus_m2_V_s),lerp(lo.value.DL_plus_m2_s,hi.value.DL_plus_m2_s),lerp(lo.value.DT_plus_m2_s,hi.value.DT_plus_m2_s),lerp(lo.value.DL_minus_m2_s,hi.value.DL_minus_m2_s),lerp(lo.value.DT_minus_m2_s,hi.value.DT_minus_m2_s),lerp(lo.value.alpha_m3_s,hi.value.alpha_m3_s)};
  }
  if(no_rec)c.alpha_m3_s=0.;out=c;return Status::ok;
}
Status recombine_counts(double positive,double negative,double volume,double alpha,double dt,PairStep& out)noexcept{
  if(!nonnegative(positive)||!nonnegative(negative))return Status::negative_population;
  if(!std::isfinite(volume)||!(volume>0.)||!nonnegative(alpha)||!nonnegative(dt))return Status::invalid_layout;
  const double s=std::min(positive,negative),large=std::max(positive,negative),d=large-s;
  PairStep v{positive,negative,0.,0.};
  if(s==0.||alpha==0.||dt==0.){out=v;return Status::ok;}
  const double x=(alpha/volume)*dt;if(!std::isfinite(x))return Status::nonfinite;
  const double u=x*d;
  const double phi=d==0.?x:(std::isinf(u)?1./d:(u==0.?x:x*(-std::expm1(-u)/u)));
  const double denom=1.+s*phi;
  const double small_new=std::isfinite(denom)?(s/denom)*std::exp(-u):std::exp(-u)/(1./s+phi);
  if(!nonnegative(small_new)||small_new>s)return Status::nonfinite;
  const double removed=s-small_new;
  // Reconstruct from the invariant difference, avoiding cancellation when
  // both original counts are large but their survivors are small.
  // The same analytical pair debit is recorded for both species; any
  // representational charge residual remains explicit below.
  const double large_new=d+small_new;
  if(positive<=negative){v.positive_n=small_new;v.negative_n=large_new;}else{v.positive_n=large_new;v.negative_n=small_new;}
  v.removed_pairs_n=removed;v.signed_number_residual=(v.positive_n-v.negative_n)-(positive-negative);
  out=v;return Status::ok;
}
Status sg_line(const std::vector<double>& N,double h,double v,double D,double dt,LineStep& out)noexcept{
  if(N.empty()||!std::isfinite(h)||h<=0.||!std::isfinite(v)||!nonnegative(D)||!nonnegative(dt))return Status::invalid_layout;
  for(double x:N)if(!nonnegative(x))return Status::negative_population;
  try{
    double right,left,bleft,bright;
    if(D==0.){right=std::max(v,0.)/h;left=std::max(-v,0.)/h;bleft=left;bright=right;}
    else{double pe=v*h/D;right=D/(h*h)*bernoulli(-pe);left=D/(h*h)*bernoulli(pe);bleft=2.*D/(h*h)*bernoulli(pe/2.);bright=2.*D/(h*h)*bernoulli(-pe/2.);}
    for(double x:{right,left,bleft,bright})if(!nonnegative(x))return Status::nonfinite;
    const auto n=N.size();std::vector<double> diagonal(n),rhs=N,upper(n),lower(n);
    for(std::size_t i=0;i<n;++i){
      diagonal[i]=1.+dt*((i?left:bleft)+(i+1<n?right:bright));
      lower[i]=i?-dt*right:0.;upper[i]=i+1<n?-dt*left:0.;
      if(!std::isfinite(diagonal[i])||!std::isfinite(lower[i])||!std::isfinite(upper[i]))return Status::nonfinite;
    }
    for(std::size_t i=1;i<n;++i){if(!(diagonal[i-1]>0.))return Status::invalid_layout;const double m=lower[i]/diagonal[i-1];diagonal[i]-=m*upper[i-1];rhs[i]-=m*rhs[i-1];}
    if(!(diagonal.back()>0.))return Status::invalid_layout;
    LineStep value;value.counts.resize(n);value.counts.back()=rhs.back()/diagonal.back();
    for(std::size_t j=n-1;j>0;--j){const auto i=j-1;value.counts[i]=(rhs[i]-upper[i]*value.counts[i+1])/diagonal[i];}
    for(double x:value.counts)if(!nonnegative(x))return Status::negative_population;
    value.outward_low_n=(dt*bleft)*value.counts.front();value.outward_high_n=(dt*bright)*value.counts.back();
    double before=0.,after=value.outward_low_n+value.outward_high_n;for(double x:N)before+=x;for(double x:value.counts)after+=x;
    value.number_residual=after-before;if(!std::isfinite(value.number_residual))return Status::nonfinite;
    out=std::move(value);return Status::ok;
  }catch(...){return Status::resource_stop;}
}
Status diffusion_tensor(p1::Vec3 E,double DL,double DT,DiffusionTensor& out)noexcept{
  if(!nonnegative(DL)||!nonnegative(DT)||!std::isfinite(E.x)||!std::isfinite(E.y)||!std::isfinite(E.z))return Status::invalid_layout;
  const double norm=ion_norm(E);
  if(!std::isfinite(norm))return Status::nonfinite; // Preserve out on derived overflow.
  if(norm==0.){if(DL!=DT)return Status::unsupported_field;out={DT,DT,DT,0.,0.,0.};return Status::ok;}
  const double x=E.x/norm,y=E.y/norm,z=E.z/norm,d=DL-DT;
  out={DT+d*x*x,DT+d*y*y,DT+d*z*z,d*x*y,d*x*z,d*y*z};return Status::ok;
}
CompactStorage::CompactStorage(const std::vector<double>& axis,std::size_t readouts,std::size_t max_samples,std::uint64_t limit):ny_(axis.size()),nr_(readouts),max_samples_(max_samples),limit_(limit),axis_(axis){
  require(ny_>0&&max_samples_>0&&ny_<100000&&nr_<100000&&max_samples_<1000000,"compact dimensions");
  for(std::size_t i=0;i<ny_;++i)require(std::isfinite(axis_[i])&&(!i||axis_[i]>axis_[i-1]),"compact axis");
  const std::uint64_t words=ny_+std::uint64_t(max_samples_)*(1+3*ny_+6+12+nr_);
  require(limit_<5000000&&words<limit_/8&&8*words+16384<limit_,"compact payload plus 16KiB metadata bound");
  times_.reserve(max_samples_);gas_.reserve(max_samples_*ny_*3);face_.reserve(max_samples_*6);lateral_.reserve(max_samples_*12);current_.reserve(max_samples_*nr_);
}
std::uint64_t CompactStorage::bytes()const noexcept{return 8*(times_.size()+axis_.size()+gas_.size()+face_.size()+lateral_.size()+current_.size());}
Status CompactStorage::append(double t,const double* gas,const double* face,const double* lateral,const double* current)noexcept{
  if(!std::isfinite(t)||t<0.||(!times_.empty()&&t<=times_.back())||!gas||!face||!lateral||(nr_&&!current))return Status::invalid_layout;
  if(times_.size()>=max_samples_||bytes()+8*(1+3*ny_+6+12+nr_)>=limit_)return Status::output_bound;
  for(std::size_t i=0;i<ny_*3;++i)if(!std::isfinite(gas[i])||(i%3==1?gas[i]<0.:gas[i]>0.))return Status::invalid_layout;
  for(std::size_t i=0;i<6;++i)if(!std::isfinite(face[i])||(i%3==1?face[i]<0.:face[i]>0.))return Status::invalid_layout;
  for(std::size_t i=0;i<12;++i)if(!std::isfinite(lateral[i])||(i%3==1?lateral[i]<0.:lateral[i]>0.))return Status::invalid_layout;
  for(std::size_t i=0;i<nr_;++i)if(!std::isfinite(current[i]))return Status::nonfinite;
  // All capacity is reserved at construction; scalar inserts cannot allocate.
  times_.push_back(t);gas_.insert(gas_.end(),gas,gas+3*ny_);face_.insert(face_.end(),face,face+6);lateral_.insert(lateral_.end(),lateral,lateral+12);if(nr_)current_.insert(current_.end(),current,current+nr_);
  return Status::ok;
}
p1::CompactView CompactStorage::view()const noexcept{
  p1::CompactView v;v.sample_count=times_.size();v.axis_nodes=ny_;v.readouts=nr_;v.storage_bytes=bytes();v.times_s=times_.data();v.axis_local_z_m=axis_.data();v.Qgas_species_C=gas_.data();v.face_delta_C=face_.data();v.lateral_escape_delta_C=lateral_.data();v.induced_current_A=current_.data();return v;
}
} // namespace p1core
