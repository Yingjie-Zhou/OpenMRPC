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
p1::Status implicit_sg_line_gold(const std::vector<double>& N,const std::vector<double>& volume,const std::vector<FaceTransport>& faces,double dt,FVLineResult& out)noexcept{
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
p1::Status transport_step_gold(const Geometry& g,const std::vector<CellProperties>& prop,const std::vector<double>& plus,const std::vector<double>& minus,double dt,TransportResult& out)noexcept{
  const std::size_t n=g.nx*g.ny*g.nz;
  if(!g.nx||!g.ny||!g.nz||n!=plus.size()||n!=minus.size()||n!=prop.size()||n!=g.volume_m3.size()||g.x_faces_m.size()!=g.nx+1||g.y_faces_m.size()!=g.ny+1||g.z_faces_m.size()!=g.nz+1||!nonnegative(dt))return p1::Status::invalid_layout;
  if(g.axisymmetric_RZ&&(g.ny!=1||g.x_centres_m.size()!=g.nx))return p1::Status::invalid_layout;
  try{
    std::vector<p1core::DiffusionTensor> dp(n),dm(n);
    for(std::size_t i=0;i<n;++i){
      auto status=p1core::diffusion_tensor(prop[i].E_V_m,prop[i].coefficients.DL_plus_m2_s,prop[i].coefficients.DT_plus_m2_s,dp[i]);if(status!=p1::Status::ok)return status;
      status=p1core::diffusion_tensor(prop[i].E_V_m,prop[i].coefficients.DL_minus_m2_s,prop[i].coefficients.DT_minus_m2_s,dm[i]);if(status!=p1::Status::ok)return status;
      if(dp[i].xy!=0.||dp[i].xz!=0.||dp[i].yz!=0.||dm[i].xy!=0.||dm[i].xz!=0.||dm[i].yz!=0.)return p1::Status::unsupported_field;
      if(!nonnegative(plus[i])||!nonnegative(minus[i]))return p1::Status::negative_population;
    }
    TransportResult result;result.positive_n=plus;result.negative_n=minus;for(unsigned s=0;s<2;++s){result.bottom_n[s].assign(g.nx*g.ny,0.);result.top_n[s].assign(g.nx*g.ny,0.);}
    auto at=[&](std::size_t x,std::size_t y,std::size_t z){return (z*g.ny+y)*g.nx+x;};
    // Frozen properties; positive implicit split operators. This version is
    // first order in time, with symmetric sweep ordering, not a CN claim.
    for(unsigned pass=0;pass<5;++pass){const unsigned axis=pass==0||pass==4?0:(pass==1||pass==3?1:2);if(g.axisymmetric_RZ&&axis==1)continue;const double step=dt*(axis==2?1.:.5);
      const auto& edges=axis==0?g.x_faces_m:(axis==1?g.y_faces_m:g.z_faces_m);const std::size_t length=axis==0?g.nx:(axis==1?g.ny:g.nz),outer1=axis==0?g.ny:g.nx,outer2=axis==2?g.ny:g.nz;
      for(unsigned species=0;species<2;++species)for(std::size_t b=0;b<outer2;++b)for(std::size_t a=0;a<outer1;++a){
        std::vector<std::size_t> ids(length);std::vector<double> counts(length),volumes(length),velocity(length),D(length);std::vector<FaceTransport> faces(length+1);
        auto& state=species==0?result.positive_n:result.negative_n;
        for(std::size_t j=0;j<length;++j){const std::size_t id=axis==0?at(j,a,b):(axis==1?at(a,j,b):at(a,b,j));ids[j]=id;counts[j]=state[id];volumes[j]=g.volume_m3[id];const auto& cell=prop[id];const auto& tensor=species==0?dp[id]:dm[id];const double e=axis==0?cell.E_V_m.x:(axis==1?cell.E_V_m.y:cell.E_V_m.z);const double mu=species==0?cell.coefficients.mu_plus_m2_V_s:cell.coefficients.mu_minus_m2_V_s;velocity[j]=(species==0?1.:-1.)*mu*e;D[j]=axis==0?tensor.xx:(axis==1?tensor.yy:tensor.zz);}
        for(std::size_t j=0;j<=length;++j){const std::size_t left=j?j-1:0,right=j<length?j:length-1;const double dist=g.axisymmetric_RZ&&axis==0?(j==0?g.x_centres_m[0]-edges[0]:(j==length?edges[length]-g.x_centres_m[length-1]:g.x_centres_m[j]-g.x_centres_m[j-1])):(j==0?.5*(edges[1]-edges[0]):(j==length?.5*(edges[length]-edges[length-1]):.5*(edges[j+1]-edges[j-1])));double area;
          if(g.axisymmetric_RZ){if(axis==0)area=2.*std::acos(-1.)*edges[j]*(g.z_faces_m[b+1]-g.z_faces_m[b]);else area=std::acos(-1.)*(g.x_faces_m[a+1]*g.x_faces_m[a+1]-g.x_faces_m[a]*g.x_faces_m[a]);}
          else if(axis==0)area=(g.y_faces_m[a+1]-g.y_faces_m[a])*(g.z_faces_m[b+1]-g.z_faces_m[b]);
          else if(axis==1)area=(g.x_faces_m[a+1]-g.x_faces_m[a])*(g.z_faces_m[b+1]-g.z_faces_m[b]);
          else area=(g.x_faces_m[a+1]-g.x_faces_m[a])*(g.y_faces_m[b+1]-g.y_faces_m[b]);
          faces[j]={area,dist,.5*(velocity[left]+velocity[right]),.5*(D[left]+D[right])};
        }
        FVLineResult solved;const auto status=implicit_sg_line_gold(counts,volumes,faces,step,solved);if(status!=p1::Status::ok)return status;
        if(std::abs(solved.relative_number_residual)>1e-8)return p1::Status::charge_budget_stop;
        for(std::size_t j=0;j<length;++j)state[ids[j]]=solved.counts[j];result.outward_n[2*axis][species]+=solved.outward_low_n;result.outward_n[2*axis+1][species]+=solved.outward_high_n;
        if(axis==2){result.bottom_n[species][b*g.nx+a]+=solved.outward_low_n;result.top_n[species][b*g.nx+a]+=solved.outward_high_n;}
        const double zlow=axis==2?g.z_faces_m.front():.5*(g.z_faces_m[b]+g.z_faces_m[b+1]);
        const double zhigh=axis==2?g.z_faces_m.back():zlow;
        result.outward_z_moment_n_m[2*axis][species]+=solved.outward_low_n*zlow;result.outward_z_moment_n_m[2*axis+1][species]+=solved.outward_high_n*zhigh;
      }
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
