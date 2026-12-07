#pragma once
#include "fv_field3d_v01.hpp"
#include "numeric_stop_v02.hpp"
namespace p1field {
// Open x/y INFINITE lattice Green convolution; not a periodic Poisson solve
// on a larger box. The padding prevents circular aliasing of a finite-source
// convolution, while each kernel entry is an infinite-lattice Green value.
// Grounded outer metal planes and the original dielectric/gas dimensions are
// retained. Glass z discretization is an explicit convergence parameter.
class OpenLatticeFieldV02 : public Field3D {
  std::size_t glass_cells_,px_=0,py_=0,nv_=0,gas0_=0,quadrature_=0;
  std::vector<double>zz_,mass_,diag_,off_,lambda_,vectors_;
  std::vector<Complex>kernel_fft_;
  bool ready_=false;
  double glass_grade_=6.;
  static std::size_t power2(std::size_t n){std::size_t p=1;while(p<n)p*=2;return p;}
  void forward(const std::vector<double>&v,std::vector<Complex>&out,std::size_t planes)const{
    out.resize(planes*py_*(px_/2+1));pocketfft::shape_t shape{planes,py_,px_},axes{1,2};
    pocketfft::stride_t si{std::ptrdiff_t(py_*px_*8),std::ptrdiff_t(px_*8),8},so{std::ptrdiff_t(py_*(px_/2+1)*16),std::ptrdiff_t((px_/2+1)*16),16};
    pocketfft::r2c(shape,si,so,axes,true,v.data(),out.data(),1.,1);
  }
  void backward(const std::vector<Complex>&v,std::vector<double>&out,std::size_t planes)const{
    out.resize(planes*py_*px_);pocketfft::shape_t shape{planes,py_,px_},axes{1,2};
    pocketfft::stride_t si{std::ptrdiff_t(py_*(px_/2+1)*16),std::ptrdiff_t((px_/2+1)*16),16},so{std::ptrdiff_t(py_*px_*8),std::ptrdiff_t(px_*8),8};
    pocketfft::c2r(shape,si,so,axes,false,v.data(),out.data(),1./double(px_*py_),1);
  }
  void vertical(){
    // Electrode endpoints are known zero and are not unknowns. Piecewise
    // constant epsilon gives symmetric vertical conductances and positive M.
    std::vector<double>nodes,epsilon;
    auto graded=[&](double t){return glass_grade_==0.?t:std::sinh(glass_grade_*t)/std::sinh(glass_grade_);};
    for(std::size_t j=0;j<=glass_cells_;++j)nodes.push_back(lower.z-Gb*graded(1.-double(j)/double(glass_cells_)));
    for(std::size_t j=1;j<=nz;++j)nodes.push_back(z[j]);
    for(std::size_t j=1;j<=glass_cells_;++j)nodes.push_back(upper.z+Gt*graded(double(j)/double(glass_cells_)));
    nodes[glass_cells_]=lower.z;nodes[glass_cells_+nz]=upper.z;
    for(std::size_t j=0;j+1<nodes.size();++j)epsilon.push_back(j<glass_cells_?eb:(j<glass_cells_+nz?eps0:et));
    nv_=nodes.size()-2;gas0_=glass_cells_-1;zz_.assign(nodes.begin()+1,nodes.end()-1);mass_.resize(nv_);diag_.resize(nv_);off_.resize(nv_-1);
    for(std::size_t k=0;k<nv_;++k){const std::size_t j=k+1;const double hl=nodes[j]-nodes[j-1],hr=nodes[j+1]-nodes[j];if(!(hl>0.)||!(hr>0.))throw std::runtime_error("OPEN_VERTICAL_GEOMETRY");
      mass_[k]=.5*(epsilon[j-1]*hl+epsilon[j]*hr);diag_[k]=epsilon[j-1]/hl+epsilon[j]/hr;if(k+1<nv_)off_[k]=-epsilon[j]/hr;
    }
    // Cyclic symmetric Jacobi, binary64 only. The actual full Gauss residual
    // is checked after every solve over the declared observation column;
    // an eigensolver stopping rule is not PASS or all-space flux closure.
    std::vector<double>A(nv_*nv_,0.);vectors_.assign(nv_*nv_,0.);
    for(std::size_t i=0;i<nv_;++i){A[i*nv_+i]=diag_[i]/mass_[i];vectors_[i*nv_+i]=1.;if(i+1<nv_)A[i*nv_+i+1]=A[(i+1)*nv_+i]=off_[i]/std::sqrt(mass_[i]*mass_[i+1]);}
    bool converged=false;for(unsigned sweep=0;sweep<100;++sweep){double largest=0.,scale=0.;for(std::size_t i=0;i<nv_;++i)scale=std::max(scale,std::abs(A[i*nv_+i]));
      for(std::size_t i=0;i<nv_;++i)for(std::size_t j=i+1;j<nv_;++j){const double a=A[i*nv_+j];largest=std::max(largest,std::abs(a));if(a==0.||std::abs(a)<=2.*std::numeric_limits<double>::epsilon()*std::sqrt(std::abs(A[i*nv_+i]*A[j*nv_+j])))continue;
        const double tau=(A[j*nv_+j]-A[i*nv_+i])/(2.*a),t=std::copysign(1./(std::abs(tau)+std::hypot(1.,tau)),tau),c=1./std::hypot(1.,t),s=t*c;
        const double ai=A[i*nv_+i],aj=A[j*nv_+j];A[i*nv_+i]=ai-t*a;A[j*nv_+j]=aj+t*a;A[i*nv_+j]=A[j*nv_+i]=0.;
        for(std::size_t k=0;k<nv_;++k)if(k!=i&&k!=j){const double u=A[k*nv_+i],v=A[k*nv_+j];A[k*nv_+i]=A[i*nv_+k]=c*u-s*v;A[k*nv_+j]=A[j*nv_+k]=s*u+c*v;}
        for(std::size_t k=0;k<nv_;++k){const double u=vectors_[k*nv_+i],v=vectors_[k*nv_+j];vectors_[k*nv_+i]=c*u-s*v;vectors_[k*nv_+j]=s*u+c*v;}
      }if(largest<=8.*std::numeric_limits<double>::epsilon()*scale){converged=true;break;}
    }if(!converged)throw std::runtime_error("OPEN_VERTICAL_EIGEN_ITERATION");
    lambda_.resize(nv_);for(std::size_t i=0;i<nv_;++i){lambda_[i]=A[i*nv_+i];if(!(lambda_[i]>0.)||!std::isfinite(lambda_[i]))throw std::runtime_error("OPEN_VERTICAL_EIGEN_NONPOSITIVE");}
  }
  void kernels(){
    if(ready_)return;vertical();px_=power2(2*(nx+1));py_=power2(2*(ny+1));
    const double ax=1./(hx*hx),ay=1./(hy*hy),smallest=*std::min_element(lambda_.begin(),lambda_.end()),eta0=std::acosh(1.+smallest/(2.*ay));
    quadrature_=power2(std::size_t(std::ceil(64./eta0)));if(quadrature_>65536)throw std::runtime_error("OPEN_GREEN_QUADRATURE_BOUND");
    const std::size_t modes=py_*(px_/2+1);kernel_fft_.resize(nv_*modes);
    std::vector<Complex>integrand(quadrature_),coefficient(quadrature_);std::vector<double>green(px_*py_,0.);std::vector<Complex>transformed;
    for(std::size_t m=0;m<nv_;++m){std::fill(green.begin(),green.end(),0.);
      for(std::size_t dy=0;dy<=ny;++dy){for(std::size_t j=0;j<quadrature_;++j){const double theta=2.*pi*double(j)/double(quadrature_),eta=std::acosh(1.+(lambda_[m]+2.*ax*(1.-std::cos(theta)))/(2.*ay));integrand[j]=std::exp(-eta*double(dy))/(2.*ay*std::sinh(eta));}
        pocketfft::shape_t sh{quadrature_},axes{0};pocketfft::stride_t stride{16};pocketfft::c2c(sh,stride,stride,axes,false,integrand.data(),coefficient.data(),1./double(quadrature_),1);
        for(std::size_t dx=0;dx<=nx;++dx){const double value=coefficient[dx].real();if(!std::isfinite(value))throw std::runtime_error("OPEN_GREEN_NONFINITE");
          green[dy*px_+dx]=value;if(dx)green[dy*px_+px_-dx]=value;if(dy){green[(py_-dy)*px_+dx]=value;if(dx)green[(py_-dy)*px_+px_-dx]=value;}}
      }forward(green,transformed,1);std::copy(transformed.begin(),transformed.end(),kernel_fft_.begin()+m*modes);
    }ready_=true;
  }
 public:
  double full_material_column_gauss_error_C=0.,normalized_full_material_column_gauss_error=0.;
  std::size_t material_z_unknowns()const noexcept{return nv_;}
  OpenLatticeFieldV02(std::size_t ax,std::size_t ay,std::size_t az,p1::Vec3 lo,p1::Vec3 hi,double voltage,
      bool fix_axial,std::size_t glass_cells=24,double glass_bottom=570e-6,double glass_top=570e-6,double er_bottom=5.5,double er_top=5.5,double glass_grade=6.)
    :Field3D(ax,ay,az,lo,hi,voltage,p1::TransverseFieldBoundary::zero_normal_dct,glass_bottom,glass_top,er_bottom,er_top),glass_cells_(glass_cells),glass_grade_(glass_grade){
    if(glass_cells_<4||glass_cells_>128||!std::isfinite(glass_grade_)||glass_grade_<0.||glass_grade_>8.)throw std::invalid_argument("OPEN_GLASS_GRID_BOUND");
    boundary=p1::TransverseFieldBoundary::open_infinite_lattice;corrected_axial_bracket=fix_axial;
    identity="{\"schema\":\"P1_OPEN_INFINITE_XY_LATTICE_LAYERED_FV_V02\",\"xy\":\"infinite_lattice_Green_linear_convolution_not_periodic_poisson\",\"lateral_material\":\"absorbing_no_periodic_wrap\",\"glass_cells_each\":"+std::to_string(glass_cells_)+",\"glass_grade_sinh\":"+std::to_string(glass_grade_)+",\"z_glass_discretization_requires_convergence\":true,\"k0_deleted\":false}";
  }
  p1::Status update_open(const double*charge,std::uint64_t count,const double*bottom,const double*top,std::uint64_t faces,std::uint64_t generation,std::uint64_t*out){
    if(!charge||!bottom||!top||!out||count!=nnode||faces!=nxy)return p1::Status::invalid_layout;if(epoch&&generation<source_epoch)return p1::Status::not_ready;kernels();
    const std::size_t padded=px_*py_,modes=py_*(px_/2+1),halo=(nx+2)*(ny+2);std::vector<double>rhs(nv_*padded,0.),source(nv_*nxy,0.);
    Diagnostics d;for(std::size_t k=0;k<nznode;++k)for(std::size_t q=0;q<nxy;++q){const double a=charge[k*nxy+q];if(!std::isfinite(a))return p1::Status::nonfinite;source[(gas0_+k)*nxy+q]+=a;d.total_gas_C+=a;d.total_abs_source_C+=std::abs(a);}
    for(std::size_t q=0;q<nxy;++q){if(!std::isfinite(bottom[q])||!std::isfinite(top[q]))return p1::Status::nonfinite;source[gas0_*nxy+q]+=bottom[q];source[(gas0_+nz)*nxy+q]+=top[q];d.total_surface_C+=bottom[q]+top[q];d.total_abs_source_C+=std::abs(bottom[q])+std::abs(top[q]);}
    for(std::size_t k=gas0_;k<=gas0_+nz;++k)for(std::size_t m=0;m<nv_;++m){const double a=vectors_[k*nv_+m]/(std::sqrt(mass_[k])*area);for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i)rhs[m*padded+j*px_+i]+=a*source[k*nxy+j*nx+i];}
    std::vector<Complex>spectral;forward(rhs,spectral,nv_);for(std::size_t q=0;q<spectral.size();++q)spectral[q]*=kernel_fft_[q];std::vector<double>modal;backward(spectral,modal,nv_);
    std::vector<double>potential(nv_*halo,0.);for(std::size_t k=0;k<nv_;++k)for(std::size_t m=0;m<nv_;++m){const double a=vectors_[k*nv_+m]/std::sqrt(mass_[k]);
      for(std::size_t j=0;j<ny+2;++j)for(std::size_t i=0;i<nx+2;++i){const std::size_t x=i==0?px_-1:i-1,y=j==0?py_-1:j-1;potential[k*halo+j*(nx+2)+i]+=a*modal[m*padded+y*px_+x];}}
    auto ph=[&](std::size_t k,long i,long j){return potential[k*halo+std::size_t(j+1)*(nx+2)+std::size_t(i+1)];};
    std::vector<double>ndelta(nnode),nphi(nnode),nex(nnode),ney(nnode),nez(nnode);double error=0.,column_error=0.;
    // This covers ALL gas/interface/glass unknowns in physical nx*ny columns,
    // with exact infinite-lattice halo values at lateral control faces.
    // It is not an integral over the entire infinite electrode plane.
    for(std::size_t v=0;v<nv_;++v)for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){const double c=ph(v,i,j);
      double applied=diag_[v]*c+mass_[v]*((2.*c-ph(v,long(i)-1,j)-ph(v,long(i)+1,j))/(hx*hx)+(2.*c-ph(v,i,long(j)-1)-ph(v,i,long(j)+1))/(hy*hy));
      if(v)applied+=off_[v-1]*ph(v-1,i,j);if(v+1<nv_)applied+=off_[v]*ph(v+1,i,j);
      column_error+=std::abs(area*applied-source[v*nxy+j*nx+i]);
    }
    for(std::size_t k=0;k<nznode;++k)for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){const auto v=gas0_+k,q=at(i,j,k);const double c=ph(v,i,j),left=ph(v,long(i)-1,j),right=ph(v,long(i)+1,j),low=ph(v,i,long(j)-1),high=ph(v,i,long(j)+1);
      double applied=diag_[v]*c+mass_[v]*((2.*c-left-right)/(hx*hx)+(2.*c-low-high)/(hy*hy));if(v)applied+=off_[v-1]*ph(v-1,i,j);if(v+1<nv_)applied+=off_[v]*ph(v+1,i,j);
      error+=std::abs(area*applied-source[v*nxy+j*nx+i]);ndelta[q]=c;nphi[q]=c+V*(z[k]-lower.z)/(upper.z-lower.z);nex[q]=-(right-left)/(2.*hx);ney[q]=-(high-low)/(2.*hy);
      if(k==0)nez[q]=-(-3.*c+4.*ph(v+1,i,j)-ph(v+2,i,j))/(2.*hz);
      else if(k==nz)nez[q]=-(3.*c-4.*ph(v-1,i,j)+ph(v-2,i,j))/(2.*hz);
      else nez[q]=-(ph(v+1,i,j)-ph(v-1,i,j))/(2.*hz);
      nez[q]-=V/(upper.z-lower.z);d.maximum_node_field_V_m=std::max(d.maximum_node_field_V_m,norm({nex[q],ney[q],nez[q]}));
      if(!std::isfinite(nphi[q])||!std::isfinite(nex[q])||!std::isfinite(ney[q])||!std::isfinite(nez[q]))return p1::Status::nonfinite;
    }
    d.node_gauss_l1_error_C=error;d.normalized_node_gauss_error=error/std::max(d.total_abs_source_C,1.602176634e-19);
    const double column_relative=column_error/std::max(d.total_abs_source_C,1.602176634e-19);
    if(!std::isfinite(d.normalized_node_gauss_error)||d.normalized_node_gauss_error>1e-8||!std::isfinite(column_relative)||column_relative>1e-8)return p1::Status::charge_budget_stop;
    phi.swap(nphi);delta.swap(ndelta);ex.swap(nex);ey.swap(ney);ez.swap(nez);diagnostics=d;full_material_column_gauss_error_C=column_error;normalized_full_material_column_gauss_error=column_relative;source_epoch=generation;++epoch;*out=epoch;return p1::Status::ok;
  }
  p1::FieldServices services()override{p1::FieldServices s;s.context=this;
    s.grid=[](void*v,p1::GridView*out){if(!v||!out)return p1::Status::invalid_layout;*out=static_cast<OpenLatticeFieldV02*>(v)->grid();return p1::Status::ok;};
    s.solve=[](void*v,const double*q,std::uint64_t n,const double*b,const double*t,std::uint64_t nf,std::uint64_t generation,std::uint64_t*out){if(!v)return p1::Status::invalid_layout;try{return static_cast<OpenLatticeFieldV02*>(v)->update_open(q,n,b,t,nf,generation,out);}catch(...){return p1v02::capture_exception(p1::Status::partial_unresolved,"open_field/construction_or_solve_exception");}};
    s.sample=[](void*v,p1::Vec3 p,std::uint64_t e,p1::FieldSample*out){return v?static_cast<OpenLatticeFieldV02*>(v)->sample(p,e,out):p1::Status::invalid_layout;};
    s.stencil=[](void*v,p1::Vec3 p,std::uint64_t e,p1::Stencil*out){return v?static_cast<OpenLatticeFieldV02*>(v)->stencil(p,e,out):p1::Status::invalid_layout;};return s;
  }
};
} // namespace p1field
