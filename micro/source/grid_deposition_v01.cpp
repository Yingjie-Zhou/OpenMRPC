#include "grid_deposition_v01.hpp"
#include <cmath>
#include <limits>
#include <string>
#include <utility>
namespace p1deposit {
namespace {
void compensated_add(double value,double& sum,double& correction){const double y=value-correction,t=sum+y;correction=(t-sum)-y;sum=t;}
}
p1::Status ions_to_nodes(const p1::GridView& g,const std::vector<double>& p,const std::vector<double>& m,NodalSpecies& out,Receipt& receipt)noexcept{
  const bool annular=g.identity_json.data&&std::string(g.identity_json.data,g.identity_json.size).find("axisymmetric_RZ_annular")!=std::string::npos&&g.ny==1;
  if(g.version!=p1::abi_version||(g.lattice!=p1::Lattice::nodes&&!(g.lattice==p1::Lattice::explicit_coordinates&&annular))||g.nx==0||g.ny==0||g.nz<2||!g.z_m||!g.x_m||!g.y_m||!g.volume_m3)return p1::Status::invalid_layout;
  if(g.nx>1000000/g.ny||g.nz>4000000/(g.nx*g.ny))return p1::Status::output_bound;
  const std::size_t nxy=g.nx*g.ny,nodes=nxy*g.nz,cells=nxy*(g.nz-1);
  if(p.size()!=cells||m.size()!=cells||out.electron_C.size()!=nodes||out.positive_C.size()!=nodes||out.negative_C.size()!=nodes)return p1::Status::invalid_layout;
  for(std::size_t k=0;k<g.nz;++k)if(!std::isfinite(g.z_m[k])||(k&&g.z_m[k]<=g.z_m[k-1]))return p1::Status::invalid_layout;
  for(std::size_t i=0;i<cells;++i)if(!std::isfinite(p[i])||!std::isfinite(m[i])||p[i]<0.||m[i]<0.)return p1::Status::negative_population;
  try{
    NodalSpecies candidate(nodes);candidate.electron_C=out.electron_C;Receipt value;double cp=0.,cm=0.;
    for(std::size_t k=0;k+1<g.nz;++k)for(std::size_t j=0;j<nxy;++j){
      const std::size_t cell=k*nxy+j,lo=k*nxy+j,hi=(k+1)*nxy+j;
      const double qp=(elementary_C*.5)*p[cell],qm=-(elementary_C*.5)*m[cell];
      candidate.positive_C[lo]+=qp;candidate.positive_C[hi]+=qp;candidate.negative_C[lo]+=qm;candidate.negative_C[hi]+=qm;
      compensated_add(p[cell],value.original_positive_n,cp);compensated_add(m[cell],value.original_negative_n,cm);
    }
    cp=cm=0.;for(std::size_t i=0;i<nodes;++i){
      if(!std::isfinite(candidate.positive_C[i])||!std::isfinite(candidate.negative_C[i]))return p1::Status::nonfinite;
      compensated_add(candidate.positive_C[i],value.deposited_positive_C,cp);compensated_add(candidate.negative_C[i],value.deposited_negative_C,cm);
    }
    out=std::move(candidate);receipt=value;return p1::Status::ok;
  }catch(...){return p1::Status::resource_stop;}
}
p1::Status electron_to_nodes(const p1::FieldServices& field,p1::Vec3 position,std::uint64_t epoch,double weight,NodalSpecies& state)noexcept{
  if(!field.stencil||!std::isfinite(weight)||weight<0.)return p1::Status::invalid_layout;
  p1::Stencil s;const auto status=field.stencil(field.context,position,epoch,&s);if(status!=p1::Status::ok)return status;
  if(s.field_epoch!=epoch||s.count==0||s.count>8)return p1::Status::invalid_layout;
  double sum=0.;for(std::size_t i=0;i<s.count;++i){if(s.index[i]>=state.electron_C.size()||!std::isfinite(s.weight[i])||s.weight[i]<0.)return p1::Status::invalid_layout;sum+=s.weight[i];}
  if(std::abs(sum-1.)>32.*std::numeric_limits<double>::epsilon())return p1::Status::invalid_layout;
  // Compute each distinct updated node privately; repeated stencil indices
  // at Neumann/endpoint planes are legal and still sum to one.
  std::uint64_t indices[8]{};double values[8]{};std::size_t distinct=0;
  for(std::size_t i=0;i<s.count;++i){std::size_t j=0;while(j<distinct&&indices[j]!=s.index[i])++j;if(j==distinct){indices[j]=s.index[i];values[j]=state.electron_C[s.index[i]];++distinct;}values[j]-=elementary_C*weight*s.weight[i];if(!std::isfinite(values[j]))return p1::Status::nonfinite;}
  for(std::size_t j=0;j<distinct;++j)state.electron_C[indices[j]]=values[j];return p1::Status::ok;
}
p1::Status net_charge(const NodalSpecies& q,std::vector<double>& out)noexcept{
  if(q.electron_C.size()!=q.positive_C.size()||q.electron_C.size()!=q.negative_C.size())return p1::Status::invalid_layout;
  try{std::vector<double> candidate(q.electron_C.size());for(std::size_t i=0;i<candidate.size();++i){if(!std::isfinite(q.electron_C[i])||!std::isfinite(q.positive_C[i])||!std::isfinite(q.negative_C[i])||q.electron_C[i]>0.||q.positive_C[i]<0.||q.negative_C[i]>0.)return p1::Status::invalid_layout;candidate[i]=(q.electron_C[i]+q.positive_C[i])+q.negative_C[i];if(!std::isfinite(candidate[i]))return p1::Status::nonfinite;}out.swap(candidate);return p1::Status::ok;}catch(...){return p1::Status::resource_stop;}
}
} // namespace p1deposit
