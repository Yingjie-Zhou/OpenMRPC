#include "ion_fv_transport_v01.hpp"
#include <algorithm>
#include <cmath>
#include <utility>
namespace p1ion {
namespace {
bool nonnegative(double x){return std::isfinite(x)&&x>=0.;}
double B(double x){if(x==0.)return 1.;if(x>50.){const double e=std::exp(-x);return x*e/(1.-e);}if(x< -50.)return -x/(1.-std::exp(x));return x/std::expm1(x);}
p1::Status conductance(const FaceTransport& f,double& forward,double& backward){
  if(!nonnegative(f.area_m2)||!std::isfinite(f.velocity_m_s)||!nonnegative(f.diffusion_m2_s))return p1::Status::invalid_layout;
  if(f.area_m2==0.){forward=backward=0.;return p1::Status::ok;}
  if(!std::isfinite(f.distance_m)||f.distance_m<=0.)return p1::Status::invalid_layout;
  if(f.diffusion_m2_s==0.){forward=f.area_m2*std::max(f.velocity_m_s,0.);backward=f.area_m2*std::max(-f.velocity_m_s,0.);}
  else{const double pe=f.velocity_m_s*f.distance_m/f.diffusion_m2_s,c=f.area_m2*f.diffusion_m2_s/f.distance_m;forward=c*B(-pe);backward=c*B(pe);}
  return nonnegative(forward)&&nonnegative(backward)?p1::Status::ok:p1::Status::nonfinite;
}
}
p1::Status implicit_sg_line(const std::vector<double>& N,const std::vector<double>& volume,const std::vector<FaceTransport>& faces,double dt,FVLineResult& out)noexcept{
  const auto n=N.size();if(!n||volume.size()!=n||faces.size()!=n+1||!nonnegative(dt))return p1::Status::invalid_layout;
  try{
    std::vector<double> forward(n+1),backward(n+1),diag(n),lower(n),upper(n),rhs=N;
    for(std::size_t i=0;i<=n;++i){auto status=conductance(faces[i],forward[i],backward[i]);if(status!=p1::Status::ok)return status;}
    for(std::size_t i=0;i<n;++i){if(!nonnegative(N[i]))return p1::Status::negative_population;if(!std::isfinite(volume[i])||volume[i]<=0.)return p1::Status::invalid_layout;}
    for(std::size_t i=0;i<n;++i){diag[i]=1.+dt*(backward[i]+forward[i+1])/volume[i];lower[i]=i?-dt*forward[i]/volume[i-1]:0.;upper[i]=i+1<n?-dt*backward[i+1]/volume[i+1]:0.;if(!std::isfinite(diag[i])||!std::isfinite(lower[i])||!std::isfinite(upper[i]))return p1::Status::nonfinite;}
    for(std::size_t i=1;i<n;++i){if(!(diag[i-1]>0.))return p1::Status::invalid_layout;const double ratio=lower[i]/diag[i-1];diag[i]-=ratio*upper[i-1];rhs[i]-=ratio*rhs[i-1];}
    if(!(diag.back()>0.))return p1::Status::invalid_layout;
    FVLineResult value;value.counts.resize(n);value.counts.back()=rhs.back()/diag.back();for(std::size_t j=n-1;j>0;--j)value.counts[j-1]=(rhs[j-1]-upper[j-1]*value.counts[j])/diag[j-1];
    for(double x:value.counts)if(!nonnegative(x))return p1::Status::negative_population;
    value.outward_low_n=dt*backward[0]*value.counts.front()/volume[0];value.outward_high_n=dt*forward[n]*value.counts.back()/volume[n-1];
    double before=0.,after=value.outward_low_n+value.outward_high_n;for(double x:N)before+=x;for(double x:value.counts)after+=x;value.relative_number_residual=(after-before)/std::max(before,1.);
    if(!std::isfinite(value.relative_number_residual))return p1::Status::nonfinite;out=std::move(value);return p1::Status::ok;
  }catch(...){return p1::Status::resource_stop;}
}
// LineWorkspace declaration is shared in the header; arithmetic unchanged.
thread_local std::uint64_t actual_zero_line_skips=0,actual_zero_species_pass_skips=0;
// Sufficient arithmetic certificate only. Unknown/extreme layouts use the
// original solver; this is not a relaxed physical admission guard.
bool certified_zero_line(const std::vector<double>& N,const std::vector<double>& volume,const std::vector<FaceTransport>& faces,double dt){
  if(std::signbit(dt))return false;
  for(double v:N)if(v!=0.||std::signbit(v))return false;
  for(double v:volume)if(!std::isfinite(v)||v<1e-30||v>1.)return false;
  std::vector<double> bound(faces.size());
  for(std::size_t i=0;i<faces.size();++i){const auto& f=faces[i];
    if(!nonnegative(f.area_m2)||!std::isfinite(f.velocity_m_s)||!nonnegative(f.diffusion_m2_s))return false;
    if(f.area_m2==0.){bound[i]=0.;continue;}
    if(f.area_m2<1e-30||f.area_m2>1.||!std::isfinite(f.distance_m)||f.distance_m<1e-12||f.distance_m>1.||std::abs(f.velocity_m_s)>1e10||(f.diffusion_m2_s!=0.&&(f.diffusion_m2_s<1e-20||f.diffusion_m2_s>1.)))return false;
    // B(x)<=1+|x|. The factor2 covers rounding with a large strict margin;
    // all intermediate nonzero input ranges above are normal and finite.
    bound[i]=2.*f.area_m2*(std::abs(f.velocity_m_s)+f.diffusion_m2_s/f.distance_m);
    if(!std::isfinite(bound[i]))return false;
  }
  for(std::size_t i=0;i<N.size();++i){
    double upper=dt*(bound[i]+bound[i+1])/volume[i];
    if(i)upper+=dt*bound[i]/volume[i-1];if(i+1<N.size())upper+=dt*bound[i+1]/volume[i+1];
    if(!std::isfinite(upper)||upper>=.5)return false;
  }
  // Original matrix has diagonal>=1, total bounded offdiagonal<.5, finite
  // pivots separated from zero. Its +0 rhs/solution/flux are all exactly+0.
  return true;
}
bool certified_zero_species(const Geometry& g,const std::vector<CellProperties>& prop,const std::vector<double>& N,unsigned species,double dt){
  if(g.axisymmetric_RZ)return false;
  for(double v:N)if(v!=0.||std::signbit(v))return false;
  double min_volume=1.;for(double v:g.volume_m3){if(!std::isfinite(v)||v<1e-30||v>1.)return false;min_volume=std::min(min_volume,v);}
  double low[3],high[3];
  for(unsigned axis=0;axis<3;++axis){const auto& e=axis==0?g.x_faces_m:(axis==1?g.y_faces_m:g.z_faces_m);low[axis]=1.;high[axis]=0.;
    for(std::size_t i=1;i<e.size();++i){double h=e[i]-e[i-1];if(!std::isfinite(e[i-1])||!std::isfinite(e[i])||h<2e-12||h>1.)return false;low[axis]=std::min(low[axis],h);high[axis]=std::max(high[axis],h);}}
  double max_velocity[3]{},max_D=0.;
  for(const auto& p:prop){const auto& c=p.coefficients;double mu=species?c.mu_minus_m2_V_s:c.mu_plus_m2_V_s,D=species?c.DT_minus_m2_s:c.DT_plus_m2_s;
    if((species?c.DL_minus_m2_s:c.DL_plus_m2_s)!=D||!nonnegative(mu)||!nonnegative(D))return false;max_D=std::max(max_D,D);double E[3]={p.E_V_m.x,p.E_V_m.y,p.E_V_m.z};
    for(unsigned a=0;a<3;++a){double v=mu*E[a];if(!std::isfinite(v))return false;max_velocity[a]=std::max(max_velocity[a],std::abs(v));}}
  for(unsigned a=0;a<3;++a){FaceTransport face{high[(a+1)%3]*high[(a+2)%3],.5*low[a],max_velocity[a],max_D};
    if(!certified_zero_line({0.,0.},{min_volume,min_volume},{face,face,face},dt*(a==2?1.:.5)))return false;}
  return true;
}
p1::Status implicit_sg_line_workspace(const std::vector<double>& N,const std::vector<double>& volume,const std::vector<FaceTransport>& faces,double dt,LineWorkspace& scratch,FVLineResult& out)noexcept{
  const auto n=N.size();if(!n||volume.size()!=n||faces.size()!=n+1||!nonnegative(dt))return p1::Status::invalid_layout;
  try{
    if(certified_zero_line(N,volume,faces,dt)){++actual_zero_line_skips;out.counts=N;out.outward_low_n=0.;out.outward_high_n=0.;out.relative_number_residual=0.;return p1::Status::ok;}
    scratch.forward.resize(n+1);scratch.backward.resize(n+1);scratch.diag.resize(n);scratch.lower.resize(n);scratch.upper.resize(n);scratch.rhs=N;scratch.solution.resize(n);
    auto& forward=scratch.forward;auto& backward=scratch.backward;auto& diag=scratch.diag;auto& lower=scratch.lower;auto& upper=scratch.upper;auto& rhs=scratch.rhs;
    for(std::size_t i=0;i<=n;++i){auto status=conductance(faces[i],forward[i],backward[i]);if(status!=p1::Status::ok)return status;}
    for(std::size_t i=0;i<n;++i){if(!nonnegative(N[i]))return p1::Status::negative_population;if(!std::isfinite(volume[i])||volume[i]<=0.)return p1::Status::invalid_layout;}
    for(std::size_t i=0;i<n;++i){diag[i]=1.+dt*(backward[i]+forward[i+1])/volume[i];lower[i]=i?-dt*forward[i]/volume[i-1]:0.;upper[i]=i+1<n?-dt*backward[i+1]/volume[i+1]:0.;if(!std::isfinite(diag[i])||!std::isfinite(lower[i])||!std::isfinite(upper[i]))return p1::Status::nonfinite;}
    for(std::size_t i=1;i<n;++i){if(!(diag[i-1]>0.))return p1::Status::invalid_layout;const double ratio=lower[i]/diag[i-1];diag[i]-=ratio*upper[i-1];rhs[i]-=ratio*rhs[i-1];}
    if(!(diag.back()>0.))return p1::Status::invalid_layout;
    FVLineResult value;auto& values=scratch.solution;values.back()=rhs.back()/diag.back();for(std::size_t j=n-1;j>0;--j)values[j-1]=(rhs[j-1]-upper[j-1]*values[j])/diag[j-1];
    for(double x:values)if(!nonnegative(x))return p1::Status::negative_population;
    value.outward_low_n=dt*backward[0]*values.front()/volume[0];value.outward_high_n=dt*forward[n]*values.back()/volume[n-1];
    double before=0.,after=value.outward_low_n+value.outward_high_n;for(double x:N)before+=x;for(double x:values)after+=x;value.relative_number_residual=(after-before)/std::max(before,1.);
    if(!std::isfinite(value.relative_number_residual))return p1::Status::nonfinite;out.counts.assign(values.begin(),values.end());out.outward_low_n=value.outward_low_n;out.outward_high_n=value.outward_high_n;out.relative_number_residual=value.relative_number_residual;return p1::Status::ok;
  }catch(...){return p1::Status::resource_stop;}
}
p1::Status transport_step(const Geometry& g,const std::vector<CellProperties>& prop,const std::vector<double>& plus,const std::vector<double>& minus,double dt,TransportResult& out)noexcept{
  const std::size_t n=g.nx*g.ny*g.nz;
  if(!g.nx||!g.ny||!g.nz||n!=plus.size()||n!=minus.size()||n!=prop.size()||n!=g.volume_m3.size()||g.x_faces_m.size()!=g.nx+1||g.y_faces_m.size()!=g.ny+1||g.z_faces_m.size()!=g.nz+1||!nonnegative(dt))return p1::Status::invalid_layout;
  if(g.axisymmetric_RZ&&(g.ny!=1||g.x_centres_m.size()!=g.nx))return p1::Status::invalid_layout;
  try{
    std::vector<p1core::DiffusionTensor> dp(n),dm(n);
    for(std::size_t i=0;i<n;++i){
      auto tensor=[&](double DL,double DT,p1core::DiffusionTensor& output){
        const auto& cell=prop[i];const auto E=cell.E_V_m;
        if(cell.norm_prevalidated&&DL==DT){
          // Preserve the original input-layout status before the fast path.
          if(!std::isfinite(E.x)||!std::isfinite(E.y)||!std::isfinite(E.z)||!nonnegative(DL)||!nonnegative(DT))return p1::Status::invalid_layout;
          // Unknown cached metadata or extreme finite operands take the
          // original hypot/derived-overflow guard. In the bounded branch,
          // |E_i|<=1e300 proves the original norm is finite, without clamping
          // E or changing field sampling, X, or the telemetry calculation.
          if(!std::isfinite(cell.validated_norm_V_m)||cell.validated_norm_V_m<0.||std::abs(E.x)>1e300||std::abs(E.y)>1e300||std::abs(E.z)>1e300)return p1core::diffusion_tensor(E,DL,DT,output);
          output={DT,DT,DT,0.,0.,0.};return p1::Status::ok;
        }
        return p1core::diffusion_tensor(E,DL,DT,output);
      };
      auto status=tensor(prop[i].coefficients.DL_plus_m2_s,prop[i].coefficients.DT_plus_m2_s,dp[i]);if(status!=p1::Status::ok)return status;
      status=tensor(prop[i].coefficients.DL_minus_m2_s,prop[i].coefficients.DT_minus_m2_s,dm[i]);if(status!=p1::Status::ok)return status;
      if(dp[i].xy!=0.||dp[i].xz!=0.||dp[i].yz!=0.||dm[i].xy!=0.||dm[i].xz!=0.||dm[i].yz!=0.)return p1::Status::unsupported_field;
      if(!nonnegative(plus[i])||!nonnegative(minus[i]))return p1::Status::negative_population;
    }
    TransportResult result;result.positive_n=plus;result.negative_n=minus;for(unsigned s=0;s<2;++s){result.bottom_n[s].assign(g.nx*g.ny,0.);result.top_n[s].assign(g.nx*g.ny,0.);}
    const bool skip_species[2]={certified_zero_species(g,prop,plus,0,dt),certified_zero_species(g,prop,minus,1,dt)};
    auto at=[&](std::size_t x,std::size_t y,std::size_t z){return (z*g.ny+y)*g.nx+x;};
    // Frozen properties; positive implicit split operators. This version is
    // first order in time, with symmetric sweep ordering, not a CN claim.
    for(unsigned pass=0;pass<5;++pass){const unsigned axis=pass==0||pass==4?0:(pass==1||pass==3?1:2);if(g.axisymmetric_RZ&&axis==1)continue;const double step=dt*(axis==2?1.:.5);
      const auto& edges=axis==0?g.x_faces_m:(axis==1?g.y_faces_m:g.z_faces_m);const std::size_t length=axis==0?g.nx:(axis==1?g.ny:g.nz),outer1=axis==0?g.ny:g.nx,outer2=axis==2?g.ny:g.nz;
      std::vector<std::size_t> ids(length);std::vector<double> counts(length),volumes(length),velocity(length),D(length);std::vector<FaceTransport> faces(length+1);LineWorkspace workspace;FVLineResult solved;
      for(unsigned species=0;species<2;++species){if(skip_species[species]){++actual_zero_species_pass_skips;continue;}for(std::size_t b=0;b<outer2;++b)for(std::size_t a=0;a<outer1;++a){
        auto& state=species==0?result.positive_n:result.negative_n;
        for(std::size_t j=0;j<length;++j){const std::size_t id=axis==0?at(j,a,b):(axis==1?at(a,j,b):at(a,b,j));ids[j]=id;counts[j]=state[id];volumes[j]=g.volume_m3[id];const auto& cell=prop[id];const auto& tensor=species==0?dp[id]:dm[id];const double e=axis==0?cell.E_V_m.x:(axis==1?cell.E_V_m.y:cell.E_V_m.z);const double mu=species==0?cell.coefficients.mu_plus_m2_V_s:cell.coefficients.mu_minus_m2_V_s;velocity[j]=(species==0?1.:-1.)*mu*e;D[j]=axis==0?tensor.xx:(axis==1?tensor.yy:tensor.zz);}
        for(std::size_t j=0;j<=length;++j){const std::size_t left=j?j-1:0,right=j<length?j:length-1;const double dist=g.axisymmetric_RZ&&axis==0?(j==0?g.x_centres_m[0]-edges[0]:(j==length?edges[length]-g.x_centres_m[length-1]:g.x_centres_m[j]-g.x_centres_m[j-1])):(j==0?.5*(edges[1]-edges[0]):(j==length?.5*(edges[length]-edges[length-1]):.5*(edges[j+1]-edges[j-1])));double area;
          if(g.axisymmetric_RZ){if(axis==0)area=2.*std::acos(-1.)*edges[j]*(g.z_faces_m[b+1]-g.z_faces_m[b]);else area=std::acos(-1.)*(g.x_faces_m[a+1]*g.x_faces_m[a+1]-g.x_faces_m[a]*g.x_faces_m[a]);}
          else if(axis==0)area=(g.y_faces_m[a+1]-g.y_faces_m[a])*(g.z_faces_m[b+1]-g.z_faces_m[b]);
          else if(axis==1)area=(g.x_faces_m[a+1]-g.x_faces_m[a])*(g.z_faces_m[b+1]-g.z_faces_m[b]);
          else area=(g.x_faces_m[a+1]-g.x_faces_m[a])*(g.y_faces_m[b+1]-g.y_faces_m[b]);
          faces[j]={area,dist,.5*(velocity[left]+velocity[right]),.5*(D[left]+D[right])};
        }
        const auto status=implicit_sg_line_workspace(counts,volumes,faces,step,workspace,solved);if(status!=p1::Status::ok)return status;
        if(std::abs(solved.relative_number_residual)>1e-8)return p1::Status::charge_budget_stop;
        for(std::size_t j=0;j<length;++j)state[ids[j]]=solved.counts[j];result.outward_n[2*axis][species]+=solved.outward_low_n;result.outward_n[2*axis+1][species]+=solved.outward_high_n;
        if(axis==2){result.bottom_n[species][b*g.nx+a]+=solved.outward_low_n;result.top_n[species][b*g.nx+a]+=solved.outward_high_n;}
        const double zlow=axis==2?g.z_faces_m.front():.5*(g.z_faces_m[b]+g.z_faces_m[b+1]);
        const double zhigh=axis==2?g.z_faces_m.back():zlow;
        result.outward_z_moment_n_m[2*axis][species]+=solved.outward_low_n*zlow;result.outward_z_moment_n_m[2*axis+1][species]+=solved.outward_high_n*zhigh;
      }}
    }
    for(std::size_t i=0;i<n;++i){p1core::PairStep pair;const auto status=p1core::recombine_counts(result.positive_n[i],result.negative_n[i],g.volume_m3[i],prop[i].coefficients.alpha_m3_s,dt,pair);if(status!=p1::Status::ok)return status;result.positive_n[i]=pair.positive_n;result.negative_n[i]=pair.negative_n;result.recombined_pairs_n+=pair.removed_pairs_n;
      const auto telemetry_status=result.telemetry.add_accepted(prop[i].X_Td,plus[i],minus[i],pair.positive_n,pair.negative_n,dt,pair.removed_pairs_n);if(telemetry_status!=p1::Status::ok)return telemetry_status;
    }
    double before=0.,after=0.,scale=1.;for(std::size_t i=0;i<n;++i){before+=plus[i]-minus[i];after+=result.positive_n[i]-result.negative_n[i];scale+=plus[i]+minus[i];}for(auto& face:result.outward_n)after+=face[0]-face[1];result.relative_signed_number_residual=(after-before)/scale;
    if(!std::isfinite(result.relative_signed_number_residual)||std::abs(result.relative_signed_number_residual)>1e-8)return p1::Status::charge_budget_stop;
    out=std::move(result);return p1::Status::ok;
  }catch(...){return p1::Status::resource_stop;}
}
} // namespace p1ion

extern "C" void p1_zero_skip_actual_counts_v1(std::uint64_t* lines,std::uint64_t* species){if(lines)*lines=p1ion::actual_zero_line_skips;if(species)*species=p1ion::actual_zero_species_pass_skips;}

namespace p1ion {
p1::Status fold_pending_sources(const Geometry& g,const std::vector<CellProperties>& prop,
                                const std::vector<double>& plus,const std::vector<double>& minus,
                                const std::vector<double>& plus_age,const std::vector<double>& minus_age,
                                TransportResult& out,double* maximum_fraction)noexcept{
  const auto n=g.nx*g.ny*g.nz;if(g.axisymmetric_RZ||!maximum_fraction||prop.size()!=n||plus.size()!=n||minus.size()!=n||plus_age.size()!=n||minus_age.size()!=n)return p1::Status::invalid_layout;
  try{
    TransportResult result;result.positive_n=plus;result.negative_n=minus;for(unsigned s=0;s<2;++s){result.bottom_n[s].assign(g.nx*g.ny,0.);result.top_n[s].assign(g.nx*g.ny,0.);}double max_fraction=0.;
    const auto nx=g.nx,ny=g.ny,nz=g.nz;
    for(unsigned species=0;species<2;++species){const auto& source=species==0?plus:minus;const auto& age=species==0?plus_age:minus_age;auto& target=species==0?result.positive_n:result.negative_n;
      for(std::size_t id=0;id<n;++id){if(!nonnegative(source[id])||!nonnegative(age[id]))return p1::Status::negative_population;if(source[id]==0.){if(age[id]!=0.)return p1::Status::invalid_layout;continue;}
        const std::size_t xyz[3]={id%nx,(id/nx)%ny,id/(nx*ny)},dims[3]={nx,ny,nz},stride[3]={1,nx,nx*ny};
        double flux[6]{};std::size_t neighbour[6]{};bool exterior[6]{};double total_out=0.;
        for(unsigned axis=0;axis<3;++axis){const auto& edges=axis==0?g.x_faces_m:(axis==1?g.y_faces_m:g.z_faces_m);const auto j=xyz[axis];
          for(unsigned side=0;side<2;++side){const unsigned face=2*axis+side;const bool outside=side?(j+1==dims[axis]):j==0;exterior[face]=outside;const auto other=outside?id:(side?id+stride[axis]:id-stride[axis]);neighbour[face]=other;
            const auto& a=prop[id];const auto& b=prop[other];const auto& ca=a.coefficients;const auto& cb=b.coefficients;
            if(ca.DL_plus_m2_s!=ca.DT_plus_m2_s||ca.DL_minus_m2_s!=ca.DT_minus_m2_s||cb.DL_plus_m2_s!=cb.DT_plus_m2_s||cb.DL_minus_m2_s!=cb.DT_minus_m2_s)return p1::Status::unsupported_field;
            auto component=[&](p1::Vec3 E){return axis==0?E.x:(axis==1?E.y:E.z);};
            const double va=(species==0?1.:-1.)*(species==0?ca.mu_plus_m2_V_s:ca.mu_minus_m2_V_s)*component(a.E_V_m);
            const double vb=(species==0?1.:-1.)*(species==0?cb.mu_plus_m2_V_s:cb.mu_minus_m2_V_s)*component(b.E_V_m);
            const double D=.5*((species==0?ca.DT_plus_m2_s:ca.DT_minus_m2_s)+(species==0?cb.DT_plus_m2_s:cb.DT_minus_m2_s));
            const double distance=outside?.5*(edges[j+1]-edges[j]):(side?.5*(edges[j+2]-edges[j]):.5*(edges[j+1]-edges[j-1]));
            double area;if(axis==0)area=(g.y_faces_m[xyz[1]+1]-g.y_faces_m[xyz[1]])*(g.z_faces_m[xyz[2]+1]-g.z_faces_m[xyz[2]]);else if(axis==1)area=(g.x_faces_m[xyz[0]+1]-g.x_faces_m[xyz[0]])*(g.z_faces_m[xyz[2]+1]-g.z_faces_m[xyz[2]]);else area=(g.x_faces_m[xyz[0]+1]-g.x_faces_m[xyz[0]])*(g.y_faces_m[xyz[1]+1]-g.y_faces_m[xyz[1]]);
            double forward,backward;const auto status=conductance({area,distance,.5*(va+vb),D},forward,backward);if(status!=p1::Status::ok)return status;
            flux[face]=(side?forward:backward)/g.volume_m3[id]*age[id];if(!nonnegative(flux[face]))return p1::Status::nonfinite;total_out+=flux[face];
          }
        }
        const double fraction=total_out/source[id];if(!std::isfinite(fraction)||fraction>1.)return p1::Status::partial_unresolved;max_fraction=std::max(max_fraction,fraction);
        target[id]-=total_out;if(target[id]<0.)return p1::Status::negative_population;
        for(unsigned face=0;face<6;++face){if(exterior[face]){result.outward_n[face][species]+=flux[face];const double z=face==4?g.z_faces_m.front():(face==5?g.z_faces_m.back():.5*(g.z_faces_m[xyz[2]]+g.z_faces_m[xyz[2]+1]));result.outward_z_moment_n_m[face][species]+=flux[face]*z;if(face==4)result.bottom_n[species][xyz[1]*nx+xyz[0]]+=flux[face];if(face==5)result.top_n[species][xyz[1]*nx+xyz[0]]+=flux[face];}else target[neighbour[face]]+=flux[face];}
      }
    }
    *maximum_fraction=max_fraction;out=std::move(result);return p1::Status::ok;
  }catch(...){return p1::Status::resource_stop;}
}
}
