#pragma once
#include "p1_engine_abi_draft_v03.hpp"
#include "axis_bracket_v02.hpp"
#include "periodic_fft_fftw.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace p1field {
constexpr double eps0=8.8541878128e-12;
constexpr double pi=3.1415926535897932384626433832795;
using Complex=std::complex<double>;
inline double admittance(double k,double thickness,double eps) {
  if(k==0.)return eps/thickness;
  double x=k*thickness;
  if(x<1.e-4){double s=x*x;return (eps/thickness)*(1.+s/3.-s*s/45.+2.*s*s*s/945.);}
  return eps*k/std::tanh(x);
}
inline double norm(p1::Vec3 v){return std::hypot(std::hypot(v.x,v.y),v.z);}
inline double positive_bound(double value){return std::nextafter(value*(1.+64.*std::numeric_limits<double>::epsilon()),std::numeric_limits<double>::infinity());}
struct Diagnostics {
  double total_gas_C=0.,total_surface_C=0.,total_abs_source_C=0.;
  double gas_gauss_error_C=0.,metal_gauss_error_C=0.,node_gauss_l1_error_C=0.;
  double normalized_node_gauss_error=0.,bottom_induced_C=0.,top_induced_C=0.;
  double maximum_node_field_V_m=0.;
  p1::Vec3 positive_component_upper{},negative_component_upper{};
};

class Field3D {
  struct UpdatedFields {
    std::vector<double> delta,ex,ey,ez,phi,norm,residual;
    explicit UpdatedFields(std::size_t n,bool want_norm=false):delta(n),ex(n),ey(n),ez(n),phi(n),norm(want_norm?n:0),residual(n) {}
  };
  std::unique_ptr<PeriodicFft> periodic_fft_;
  std::unique_ptr<UpdatedFields> periodic_pending_;
  std::vector<double> node_norm_;
  struct ModeFactors {
    std::vector<double> inverse_pivots,upper,bottom,top;
  };
  ModeFactors mode_factors_;

  void prepare_periodic_modes() {
    const std::size_t mx=nx/2+1,modes=ny*mx;
    auto& f=mode_factors_;
    f.inverse_pivots.resize(nznode*modes);f.upper.resize(nznode*modes);
    f.bottom.resize(modes);f.top.resize(modes);
    const double off=-eps0/hz;
    for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<mx;++i){
      const double a=pi*double(i)/double(nx),b=pi*double(j)/double(ny);
      const double lambda=4.*std::sin(a)*std::sin(a)/(hx*hx)+4.*std::sin(b)*std::sin(b)/(hy*hy);
      const double kappa=std::sqrt(lambda);
      const std::size_t m=j*mx+i;
      f.bottom[m]=metal_bottom?0.:admittance(kappa,Gb,eb);f.top[m]=metal_top?0.:admittance(kappa,Gt,et);
      for(std::size_t k=0;k<nznode;++k){
        const double weight=(k==0||k==nz)?.5:1.;
        if((k==0&&metal_bottom)||(k==nz&&metal_top)){
          f.inverse_pivots[k*modes+m]=0.;f.upper[k*modes+m]=0.;
          continue;  // Exact prescribed endpoint, eliminated from the FV system.
        }
        double diag;
        if(!metal_bottom&&!metal_top&&k>0&&k<nz){
          // The released dielectric interior rounded this lateral product
          // before addition. Do not contract it with the diagonal term.
          volatile double lateral=eps0*lambda*hz;
          diag=2.*eps0/hz+lateral;
        }else{
          diag=eps0*(k==0||k==nz?1.:2.)/hz+eps0*lambda*hz*weight;
        }
        if(k==0)diag+=f.bottom[m];
        if(k==nz)diag+=f.top[m];
        if(k)diag-=off*f.upper[(k-1)*modes+m];
        if(!(diag>0.)||!std::isfinite(diag))throw std::runtime_error("P1_FIELD_NONPOSITIVE_TRI_PIVOT");
        f.inverse_pivots[k*modes+m]=1./diag;
        f.upper[k*modes+m]=k<nz?off/diag:0.;
      }
    }
  }

  void solve_periodic_modes(const Complex* rhs,Complex* potential,Complex* dz)const {
    const std::size_t modes=ny*(nx/2+1);
    const auto& f=mode_factors_;
    const double off=-eps0/hz;
    const Complex* sb=rhs+nznode*modes;
    const Complex* st=sb+modes;
    const double inv_eps0=1./eps0, inv_2hz=1./(2.*hz);
    // The unchanged Thomas recurrence now streams one contiguous plane at a
    // time. Independent lateral modes retain their original vertical order.
    for(std::size_t m=0;m<modes;++m)potential[m]=(rhs[m]+sb[m])*f.inverse_pivots[m];
    for(std::size_t k=1;k<nz;++k){
      const std::size_t plane=k*modes,prev=plane-modes;
      for(std::size_t m=0;m<modes;++m)potential[plane+m]=(rhs[plane+m]-off*potential[prev+m])*f.inverse_pivots[plane+m];
    }
    const std::size_t last=nz*modes;
    for(std::size_t m=0;m<modes;++m)
      potential[last+m]=((rhs[last+m]+st[m])-off*potential[last-modes+m])*f.inverse_pivots[last+m];
    for(std::size_t k=nz;k-->0;){
      const std::size_t plane=k*modes;
      for(std::size_t m=0;m<modes;++m)
        potential[plane+m]=potential[plane+m]-f.upper[plane+m]*potential[plane+modes+m];
    }
    for(std::size_t m=0;m<modes;++m){
      dz[m]=(sb[m]-f.bottom[m]*potential[m])*inv_eps0;
      dz[last+m]=(f.top[m]*potential[last+m]-st[m])*inv_eps0;
    }
    // Recover boundary electric flux from the first or last gas half-cell.
    // Charge collected by ideal metal is separate from this gas equation.
    if(metal_bottom)for(std::size_t m=0;m<modes;++m)
      dz[m]=(off*potential[modes+m]-rhs[m])*inv_eps0;
    if(metal_top)for(std::size_t m=0;m<modes;++m)
      dz[last+m]=(-off*potential[last-modes+m]+rhs[last+m])*inv_eps0;
    for(std::size_t k=1;k<nz;++k){
      const std::size_t plane=k*modes;
      for(std::size_t m=0;m<modes;++m)
        dz[plane+m]=-(potential[plane+modes+m]-potential[plane-modes+m])*inv_2hz;
    }
  }

 public:
  virtual ~Field3D()=default;
  std::size_t nx,ny,nz,nznode,nxy,nnode;
  p1::Vec3 lower,upper;
  double hx,hy,hz,area,Gb,Gt,eb,et,V;
  p1::TransverseFieldBoundary boundary;
  const bool metal_bottom,metal_top;
  std::vector<double> x,y,z,volume,phi,delta,ex,ey,ez;
  Diagnostics diagnostics{};
  std::uint64_t epoch=0,source_epoch=0;
  std::string identity;
  bool corrected_axial_bracket=false;
  Field3D(std::size_t ax,std::size_t ay,std::size_t az,p1::Vec3 lo,p1::Vec3 hi,
          double gap_voltage=0.,p1::TransverseFieldBoundary bc=p1::TransverseFieldBoundary::periodic_fft,
          double glass_bottom=570e-6,double glass_top=570e-6,double er_bottom=5.5,double er_top=5.5,
          PeriodicBackend transform=selected_periodic_backend)
      :nx(ax),ny(ay),nz(az),nznode(az+1),nxy(ax*ay),nnode(ax*ay*(az+1)),lower(lo),upper(hi),
       hx((hi.x-lo.x)/ax),hy((hi.y-lo.y)/ay),hz((hi.z-lo.z)/az),area(hx*hy),
       Gb(glass_bottom),Gt(glass_top),eb(eps0*er_bottom),et(eps0*er_top),V(gap_voltage),boundary(bc),
       metal_bottom(Gb==0.),metal_top(Gt==0.) {
    if(nx<4||ny<4||nz<4||nx>256||ny>256||nz>512||nnode>4*1024*1024||
       !std::isfinite(hx+hy+hz+Gb+Gt+eb+et+V)||hx<=0||hy<=0||hz<=0||area<=0||!std::isfinite(area)||Gb<0||Gt<0||eb<=0||et<=0)
      throw std::invalid_argument("P1_FIELD_GEOMETRY");
    if(boundary!=p1::TransverseFieldBoundary::periodic_fft&&boundary!=p1::TransverseFieldBoundary::zero_normal_dct)
      throw std::invalid_argument("P1_FIELD_BOUNDARY_MODEL");
    if((metal_bottom||metal_top)&&boundary!=p1::TransverseFieldBoundary::periodic_fft)
      throw std::invalid_argument("metal Dirichlet is supported by the periodic 3D FFT solver");
    if(boundary==p1::TransverseFieldBoundary::periodic_fft){
      periodic_fft_.reset(new PeriodicFft(nx,ny,nznode,transform));
      periodic_pending_.reset(new UpdatedFields(nnode,true));
      node_norm_.resize(nnode);
      prepare_periodic_modes();
    }
    x.resize(nx);y.resize(ny);z.resize(nznode);volume.resize(nnode);
    for(std::size_t i=0;i<nx;++i)x[i]=lower.x+(double(i)+.5)*hx;
    for(std::size_t j=0;j<ny;++j)y[j]=lower.y+(double(j)+.5)*hy;
    for(std::size_t k=0;k<nznode;++k){z[k]=lower.z+double(k)*hz;
      for(std::size_t i=0;i<nxy;++i)volume[k*nxy+i]=area*hz*((k==0||k==nz)?.5:1.);}
    z.front()=lower.z;z.back()=upper.z;
    phi.assign(nnode,0.);delta=phi;ex=phi;ey=phi;ez=phi;
    identity="{\"schema\":\"P1_F_FV_FOURIER_ROBIN_NODAL_V01\",\"units\":\"m,s,V,V/m,C\",\"xy\":\"cell_centres\",\"z\":\"Nz_cells+1_end_nodes_half_CV\",\"laplace_symbol\":\"FV_lambda_h\",\"glass\":\"eps_kappa_h_coth_kappa_hG_zero_eps_over_G\",\"bias\":\"gas_drop_minus_V_over_d\"}";
  }
  std::size_t at(std::size_t i,std::size_t j,std::size_t k)const{return (k*ny+j)*nx+i;}
  p1::GridView grid()const {
    p1::GridView g;g.lattice=p1::Lattice::nodes;g.nx=nx;g.ny=ny;g.nz=nznode;
    g.x_m=x.data();g.y_m=y.data();g.z_m=z.data();g.volume_m3=volume.data();g.lower_m=lower;g.upper_m=upper;
    g.field_boundary=boundary;g.identity_json={identity.data(),identity.size()};return g;
  }
  std::string periodic_plan_text() const {
    return periodic_fft_?periodic_fft_->plan_text():std::string();
  }
  void cosine(const std::vector<double>& in,std::vector<double>& out,int type,double factor)const {
    out.resize(in.size());pocketfft::shape_t shape{in.size()/nxy,ny,nx};pocketfft::shape_t axes{1,2};
    pocketfft::stride_t strides{std::ptrdiff_t(nxy*8),std::ptrdiff_t(nx*8),8};
    pocketfft::dct(shape,strides,strides,axes,type,in.data(),out.data(),factor,false,1);
  }
  template<class T> void solve_modes(const T* rhs,std::size_t mx,T* potential,T* dz)const {
    std::size_t modes=ny*mx;
    std::vector<double> c(nznode);std::vector<T> b(nznode);
    const double off=-eps0/hz;
    for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<mx;++i){
      double a=boundary==p1::TransverseFieldBoundary::periodic_fft?pi*double(i)/double(nx):pi*double(i)/(2.*double(nx));
      double bangle=boundary==p1::TransverseFieldBoundary::periodic_fft?pi*double(j)/double(ny):pi*double(j)/(2.*double(ny));
      double lambda=4.*std::sin(a)*std::sin(a)/(hx*hx)+4.*std::sin(bangle)*std::sin(bangle)/(hy*hy);
      double kappa=std::sqrt(lambda),yb=admittance(kappa,Gb,eb),yt=admittance(kappa,Gt,et);std::size_t m=j*mx+i;
      T sb=rhs[nznode*modes+m],st=rhs[(nznode+1)*modes+m];
      for(std::size_t k=0;k<nznode;++k){
        double weight=(k==0||k==nz)?.5:1.;double diag=eps0*(k==0||k==nz?1.:2.)/hz+eps0*lambda*hz*weight;
        if(k==0)diag+=yb;if(k==nz)diag+=yt;
        T value=rhs[k*modes+m];if(k==0)value+=sb;if(k==nz)value+=st;
        if(k){diag-=off*c[k-1];value-=off*b[k-1];}
        if(!(diag>0.)||!std::isfinite(diag))throw std::runtime_error("P1_FIELD_NONPOSITIVE_TRI_PIVOT");
        c[k]=(k<nz?off/diag:0.);b[k]=value/diag;
      }
      potential[nz*modes+m]=b[nz];
      for(std::size_t k=nz;k-->0;)potential[k*modes+m]=b[k]-c[k]*potential[(k+1)*modes+m];
      dz[m]=(sb-yb*potential[m])/eps0;
      dz[nz*modes+m]=(yt*potential[nz*modes+m]-st)/eps0;
      for(std::size_t k=1;k<nz;++k)dz[k*modes+m]=-(potential[(k+1)*modes+m]-potential[(k-1)*modes+m])/(2.*hz);
    }
  }
  p1::Status update(const double* charge,std::uint64_t count,const double* bottom,const double* top,std::uint64_t faces,
                    std::uint64_t generation,std::uint64_t* result_epoch) {
    if(!charge||!bottom||!top||!result_epoch||count!=nnode||faces!=nxy)return p1::Status::invalid_layout;
    if(epoch&&generation<source_epoch)return p1::Status::not_ready;
    const bool periodic=periodic_fft_!=nullptr;
    std::vector<double> dct_rhs(periodic?0:(nznode+2)*nxy);
    double* rhs=periodic?periodic_fft_->charge():dct_rhs.data();
    UpdatedFields fallback(periodic?0:nnode);
    auto& staged=periodic?*periodic_pending_:fallback;
    auto& ndelta=staged.delta;auto& nex=staged.ex;auto& ney=staged.ey;auto& nez=staged.ez;auto& nphi=staged.phi;
    Diagnostics d;
    for(std::size_t n=0;n<nnode;++n){if(!std::isfinite(charge[n]))return p1::Status::nonfinite;
      rhs[n]=charge[n]/area;d.total_gas_C+=charge[n];d.total_abs_source_C+=std::abs(charge[n]);}
    for(std::size_t n=0;n<nxy;++n){if(!std::isfinite(bottom[n])||!std::isfinite(top[n]))return p1::Status::nonfinite;
      rhs[nznode*nxy+n]=bottom[n]/area;rhs[(nznode+1)*nxy+n]=top[n]/area;
      d.total_surface_C+=bottom[n]+top[n];d.total_abs_source_C+=std::abs(bottom[n])+std::abs(top[n]);}
    if(periodic){
      auto& fft=*periodic_fft_;
      solve_periodic_modes(fft.forward(),fft.potential(),fft.axial_gradient());
      fft.backward(ndelta.data(),nez.data());
    } else {
      std::vector<double> transformed,potential(nnode),dz(nnode);
      cosine(dct_rhs,transformed,2,1.);
      solve_modes(transformed.data(),nx,potential.data(),dz.data());
      cosine(potential,ndelta,3,1./(4.*double(nxy)));cosine(dz,nez,3,1./(4.*double(nxy)));
    }
    // Keep pointwise arithmetic independent of the sequential Gauss sums.
    // Interior rows are contiguous, with the two transverse edges explicit.
    auto& residual=staged.residual;
    for(std::size_t k=0;k<nznode;++k)for(std::size_t j=0;j<ny;++j){
      const auto row=at(0,j,k),yp_row=at(0,j+1<ny?j+1:(periodic?0:j),k);
      const auto ym_row=at(0,j?j-1:(periodic?ny-1:0),k);
      const auto apply=[&](std::size_t i,std::size_t ip,std::size_t im) {
        const auto n=row+i;
        const double v=ndelta[n],xp=ndelta[row+ip],xm=ndelta[row+im];
        const double yp=ndelta[yp_row+i],ym=ndelta[ym_row+i];
        nex[n]=-(xp-xm)/(2.*hx);ney[n]=-(yp-ym)/(2.*hy);
        const double lateral=eps0*volume[n]*((2.*v-xp-xm)/(hx*hx)+(2.*v-yp-ym)/(hy*hy));
        const double low=k?(-eps0*(v-ndelta[n-nxy])/hz):eps0*nez[n];
        const double high=k<nz?(-eps0*(ndelta[n+nxy]-v)/hz):eps0*nez[n];
        residual[n]=lateral+area*(high-low)-charge[n];
        nphi[n]=v+V*(z[k]-lower.z)/(upper.z-lower.z);
      };
      apply(0,1,periodic?nx-1:0);
      for(std::size_t i=1;i+1<nx;++i)apply(i,i+1,i-1);
      apply(nx-1,periodic?0:nx-1,nx-2);
    }
    // The stored absolute potential includes the prescribed DC gas bias.
    if(metal_bottom)std::fill(nphi.begin(),nphi.begin()+nxy,0.);
    if(metal_top)std::fill(nphi.end()-nxy,nphi.end(),V);
    double gas_flux=0.,glass_flux=0.;
    for(std::size_t n=0;n<nxy;++n){
      gas_flux-=eps0*nez[n]*area;
      const double outward=-eps0*nez[n]*area+bottom[n];
      glass_flux+=outward;d.bottom_induced_C-=outward;
    }
    for(std::size_t n=0;n<nxy;++n){
      const double field=nez[nz*nxy+n];
      gas_flux+=eps0*field*area;
      const double outward=eps0*field*area+top[n];
      glass_flux+=outward;d.top_induced_C-=outward;
    }
    const double axial_bias=V/(upper.z-lower.z);
    for(std::size_t n=0;n<nnode;++n){
      d.node_gauss_l1_error_C+=std::abs(residual[n]);
      nez[n]-=axial_bias;
      if(!std::isfinite(nphi[n])||!std::isfinite(nex[n])||!std::isfinite(ney[n])||!std::isfinite(nez[n]))return p1::Status::nonfinite;
      // These additions stay in binary64 for ordinary electric fields.
      // Preserve the scaled norm on overflow/underflow outside that range.
      const double square=nex[n]*nex[n]+ney[n]*ney[n]+nez[n]*nez[n];
      const double node_norm=(square>=1.e-300&&std::isfinite(square))
        ?std::sqrt(square):norm({nex[n],ney[n],nez[n]});
      if(periodic)staged.norm[n]=node_norm;
      d.maximum_node_field_V_m=std::max(d.maximum_node_field_V_m,node_norm);
      d.positive_component_upper.x=std::max(d.positive_component_upper.x,nex[n]);
      d.positive_component_upper.y=std::max(d.positive_component_upper.y,ney[n]);
      d.positive_component_upper.z=std::max(d.positive_component_upper.z,nez[n]);
      d.negative_component_upper.x=std::max(d.negative_component_upper.x,-nex[n]);
      d.negative_component_upper.y=std::max(d.negative_component_upper.y,-ney[n]);
      d.negative_component_upper.z=std::max(d.negative_component_upper.z,-nez[n]);
    }
    d.gas_gauss_error_C=gas_flux-d.total_gas_C;d.metal_gauss_error_C=glass_flux-d.total_gas_C-d.total_surface_C;
    d.normalized_node_gauss_error=d.node_gauss_l1_error_C/std::max(d.total_abs_source_C,1.602176634e-19);
    if(!std::isfinite(d.total_gas_C)||!std::isfinite(d.total_surface_C)||!std::isfinite(d.total_abs_source_C)||
       !std::isfinite(d.normalized_node_gauss_error)||!std::isfinite(d.maximum_node_field_V_m))return p1::Status::nonfinite;
    if(d.normalized_node_gauss_error>1.e-8)return p1::Status::charge_budget_stop;
    phi.swap(nphi);delta.swap(ndelta);ex.swap(nex);ey.swap(ney);ez.swap(nez);
    if(periodic)node_norm_.swap(staged.norm);
    diagnostics=d;source_epoch=generation;++epoch;*result_epoch=epoch;return p1::Status::ok;
  }
  p1::Status stencil(p1::Vec3 p,std::uint64_t requested,p1::Stencil* output)const {
    if(!output)return p1::Status::invalid_layout;if(requested!=epoch)return p1::Status::not_ready;
    if(!std::isfinite(p.x+p.y+p.z))return p1::Status::nonfinite;
    if(p.x<lower.x||p.x>upper.x||p.y<lower.y||p.y>upper.y||p.z<lower.z||p.z>upper.z)return p1::Status::outside_domain;
    double tx=(p.x-lower.x)/hx-.5,ty=(p.y-lower.y)/hy-.5,tz=(p.z-lower.z)/hz;
    long ix=long(std::floor(tx)),iy=long(std::floor(ty));std::size_t iz=std::min(nz-1,std::size_t(std::floor(tz)));
    double fx=tx-double(ix),fy=ty-double(iy),fz=(p.z-z[iz])/(z[iz+1]-z[iz]);
    if(corrected_axial_bracket){auto status=p1v02::bracket(z.data(),z.size(),p.z,iz,fz);if(status!=p1::Status::ok)return status;}
    p1::Stencil result;result.count=8;result.field_epoch=epoch;
    for(unsigned k=0;k<2;++k)for(unsigned j=0;j<2;++j)for(unsigned i=0;i<2;++i){long a=ix+i,b=iy+j;
      if(boundary==p1::TransverseFieldBoundary::periodic_fft){a=(a%long(nx)+long(nx))%long(nx);b=(b%long(ny)+long(ny))%long(ny);}
      else{a=std::max(0L,std::min(long(nx)-1,a));b=std::max(0L,std::min(long(ny)-1,b));}
      unsigned n=(k*2+j)*2+i;result.index[n]=at(std::size_t(a),std::size_t(b),iz+k);
      result.weight[n]=(i?fx:1.-fx)*(j?fy:1.-fy)*(k?fz:1.-fz);
    }
    *output=result;return p1::Status::ok;
  }
  p1::Status sample_prepared(const p1::Stencil* s,std::uint64_t requested,p1::FieldSample* out)const {
    if(!out||!s||s->count!=8)return p1::Status::invalid_layout;
    if(!epoch||requested!=epoch)return p1::Status::not_ready;
    // Index and weight data depend only on the frozen geometry. The Stencil's
    // recorded epoch can predate this solve; the output is always current.
    p1::FieldSample result;double bound=0.;
    for(unsigned a=0;a<8;++a){
      const auto i=s->index[a];const double w=s->weight[a];
      if(i>=nnode||!std::isfinite(w))return p1::Status::invalid_layout;
      result.electric_V_m.x+=w*ex[i];result.electric_V_m.y+=w*ey[i];result.electric_V_m.z+=w*ez[i];
      result.potential_V+=w*phi[i];
      bound=std::max(bound,node_norm_.empty()?norm({ex[i],ey[i],ez[i]}):node_norm_[i]);
    }
    result.proven_norm_bound_V_m=positive_bound(bound);result.norm_bound_valid=norm(result.electric_V_m)<=result.proven_norm_bound_V_m;
    if(!result.norm_bound_valid)return p1::Status::nonfinite;result.field_epoch=epoch;*out=result;return p1::Status::ok;
  }
  p1::Status sample(p1::Vec3 p,std::uint64_t requested,p1::FieldSample* out)const {
    if(!out)return p1::Status::invalid_layout;if(!epoch)return p1::Status::not_ready;p1::Stencil s;auto status=stencil(p,requested,&s);if(status!=p1::Status::ok)return status;
    return sample_prepared(&s,requested,out);
  }
  virtual p1::FieldServices services(){p1::FieldServices s;s.context=this;
    s.grid=[](void* v,p1::GridView* out){if(!v||!out)return p1::Status::invalid_layout;*out=static_cast<Field3D*>(v)->grid();return p1::Status::ok;};
    s.solve=[](void* v,const double* q,std::uint64_t n,const double* b,const double* t,std::uint64_t nf,std::uint64_t generation,std::uint64_t* e){
      if(!v)return p1::Status::invalid_layout;try{return static_cast<Field3D*>(v)->update(q,n,b,t,nf,generation,e);}catch(...){return p1::Status::partial_unresolved;}};
    s.sample=[](void* v,p1::Vec3 p,std::uint64_t e,p1::FieldSample* out){return v?static_cast<Field3D*>(v)->sample(p,e,out):p1::Status::invalid_layout;};
    s.stencil=[](void* v,p1::Vec3 p,std::uint64_t e,p1::Stencil* out){return v?static_cast<Field3D*>(v)->stencil(p,e,out):p1::Status::invalid_layout;};
    if(periodic_fft_)s.sample_prepared=[](void* v,const p1::Stencil* p,std::uint64_t e,p1::FieldSample* out){
      return v?static_cast<Field3D*>(v)->sample_prepared(p,e,out):p1::Status::invalid_layout;};
    return s;
  }
};
} // namespace p1field
