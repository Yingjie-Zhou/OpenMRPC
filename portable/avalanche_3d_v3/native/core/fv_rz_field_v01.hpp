#pragma once
#include "fv_field3d_v01.hpp"
namespace p1field {
struct SymmetricEigen {
  std::size_t n;std::vector<double> value,vector;
  explicit SymmetricEigen(std::vector<double>a,std::size_t size):n(size),value(size),vector(size*size,0.){
    for(std::size_t i=0;i<n;++i)vector[i*n+i]=1.;
    double scale=0.;for(auto v:a)scale=std::max(scale,std::abs(v));
    for(std::size_t iteration=0;iteration<100*n*n;++iteration){
      std::size_t p=0,q=1;double off=0.;
      for(std::size_t i=0;i<n;++i)for(std::size_t j=i+1;j<n;++j)if(std::abs(a[i*n+j])>off){off=std::abs(a[i*n+j]);p=i;q=j;}
      if(off<=4.*std::numeric_limits<double>::epsilon()*scale){for(std::size_t i=0;i<n;++i)value[i]=a[i*n+i];return;}
      double entry=a[p*n+q],tau=(a[q*n+q]-a[p*n+p])/(2.*entry);
      double t=(tau>=0.?1.:-1.)/(std::abs(tau)+std::hypot(1.,tau)),c=1./std::sqrt(1.+t*t),s=t*c;
      a[p*n+p]-=t*entry;a[q*n+q]+=t*entry;a[p*n+q]=a[q*n+p]=0.;
      for(std::size_t i=0;i<n;++i){
        if(i!=p&&i!=q){double x=a[i*n+p],y=a[i*n+q];a[i*n+p]=a[p*n+i]=c*x-s*y;a[i*n+q]=a[q*n+i]=s*x+c*y;}
        double x=vector[i*n+p],y=vector[i*n+q];vector[i*n+p]=c*x-s*y;vector[i*n+q]=s*x+c*y;
      }
    }
    throw std::runtime_error("RZ_EIGEN_NOT_CONVERGED");
  }
};

class FieldRZ {
 public:
  std::size_t nr,nz,nznode;double R,d,hz,Gb,Gt,eb,et,V;
  std::vector<double> edge,r,area,z,volume,basis,lambda,radialK,phi,ez,er_face;
  Diagnostics diagnostics{};std::uint64_t epoch=0,source_epoch=0;std::array<double,1>dummy_y{{0.}};
  std::string identity="{\"schema\":\"P1_F_AXISYMMETRIC_RZ_FV_V01\",\"geometry\":\"axisymmetric_RZ_annular\",\"x_axis\":\"r_centroid_m\",\"y_axis\":\"dummy_zero_not_Cartesian_width\",\"z_axis\":\"end_nodes_half_CV\",\"volume\":\"pi_rhi2_minus_rlo2_times_zweight\",\"outer_radial\":\"zero_normal_flux\",\"solver\":\"weighted_radial_eigen_not_cartesian_DCT\",\"axis\":\"zero_face_area_regular_flux_not_density_edit\"}";
  FieldRZ(std::size_t radial=48,std::size_t axial=120,double first_width=2.5e-6,double radius=250e-6,double gap=150e-6,
          double voltage=0.,double Gbottom=570e-6,double Gtop=570e-6):nr(radial),nz(axial),nznode(axial+1),R(radius),d(gap),hz(gap/axial),Gb(Gbottom),Gt(Gtop),eb(5.5*eps0),et(5.5*eps0),V(voltage){
    if(nr<4||nr>128||nz<4||nz>512||first_width<=0||first_width*nr>=R||!std::isfinite(R+d+V))throw std::invalid_argument("RZ_GEOMETRY");
    double low=1.,high=2.;
    for(unsigned step=0;step<100;++step){double q=.5*(low+high),sum=0.,width=first_width;for(std::size_t i=0;i<nr;++i){sum+=width;width*=q;}if(sum<R)low=q;else high=q;}
    double ratio=.5*(low+high),width=first_width;edge.assign(nr+1,0.);r.resize(nr);area.resize(nr);z.resize(nznode);volume.resize(nr*nznode);
    for(std::size_t i=0;i<nr;++i){edge[i+1]=edge[i]+width;width*=ratio;}edge.back()=R;
    for(std::size_t i=0;i<nr;++i){double lo=edge[i],hi=edge[i+1];area[i]=pi*(hi*hi-lo*lo);r[i]=(2./3.)*(hi*hi*hi-lo*lo*lo)/(hi*hi-lo*lo);}
    for(std::size_t k=0;k<nznode;++k){z[k]=double(k)*hz;for(std::size_t i=0;i<nr;++i)volume[k*nr+i]=area[i]*hz*((k==0||k==nz)?.5:1.);}z.back()=d;
    radialK.assign(nr*nr,0.);
    for(std::size_t i=0;i+1<nr;++i){double g=2.*pi*edge[i+1]/(r[i+1]-r[i]);radialK[i*nr+i]+=g;radialK[(i+1)*nr+i+1]+=g;radialK[i*nr+i+1]-=g;radialK[(i+1)*nr+i]-=g;}
    // Exact known constant mode is retained; no charge neutralization. The
    // nonconstant subspace is diagonalized with annular-volume weighting.
    std::vector<double>M(nr*nr),H(nr*nr,0.),v(nr);double sumA=0;for(auto a:area)sumA+=a;
    for(std::size_t i=0;i<nr;++i){v[i]=(i==0?1.:0.)-std::sqrt(area[i]/sumA);for(std::size_t j=0;j<nr;++j)M[i*nr+j]=radialK[i*nr+j]/std::sqrt(area[i]*area[j]);}
    double vn=0.;for(auto a:v)vn+=a*a;vn=std::sqrt(vn);for(auto& a:v)a/=vn;
    for(std::size_t i=0;i<nr;++i)for(std::size_t j=0;j<nr;++j)H[i*nr+j]=(i==j?1.:0.)-2.*v[i]*v[j];
    std::size_t m=nr-1;std::vector<double>B(m*m,0.);
    for(std::size_t i=0;i<m;++i)for(std::size_t j=0;j<m;++j)for(std::size_t a=0;a<nr;++a)for(std::size_t b=0;b<nr;++b)
      B[i*m+j]+=H[a*nr+i+1]*M[a*nr+b]*H[b*nr+j+1];
    SymmetricEigen eigen(B,m);std::vector<std::size_t>order(m);for(std::size_t i=0;i<m;++i)order[i]=i;
    std::sort(order.begin(),order.end(),[&](std::size_t a,std::size_t b){return eigen.value[a]<eigen.value[b];});basis.assign(nr*nr,0.);lambda.assign(nr,0.);
    for(std::size_t i=0;i<nr;++i)basis[i*nr]=std::sqrt(area[i]/sumA);
    for(std::size_t j=1;j<nr;++j){lambda[j]=eigen.value[order[j-1]];if(!(lambda[j]>0))throw std::runtime_error("RZ_NONPOSITIVE_NONCONSTANT_MODE");
      for(std::size_t i=0;i<nr;++i)for(std::size_t a=0;a<m;++a)basis[i*nr+j]+=H[i*nr+a+1]*eigen.vector[a*m+order[j-1]];}
    phi.assign(nr*nznode,0.);ez=phi;er_face.assign((nr+1)*nznode,0.);
  }
  std::size_t at(std::size_t i,std::size_t k)const{return k*nr+i;}
  p1::Status update(const double* q,std::size_t count,const double* bottom,const double* top,std::size_t faces,std::uint64_t* output_epoch){
    if(!q||!bottom||!top||!output_epoch||count!=nr*nznode||faces!=nr)return p1::Status::invalid_layout;
    std::vector<double>rhs((nznode+2)*nr,0.),spectral(nr*nznode),dz(nr*nznode),nphi(nr*nznode,0.),nez(nr*nznode,0.),er((nr+1)*nznode,0.);Diagnostics diag;
    for(std::size_t k=0;k<nznode+2;++k)for(std::size_t i=0;i<nr;++i){double value=k<nznode?q[at(i,k)]:(k==nznode?bottom[i]:top[i]);if(!std::isfinite(value))return p1::Status::nonfinite;
      if(k<nznode)diag.total_gas_C+=value;else diag.total_surface_C+=value;diag.total_abs_source_C+=std::abs(value);
      for(std::size_t m=0;m<nr;++m)rhs[k*nr+m]+=basis[i*nr+m]*value/std::sqrt(area[i]);}
    std::vector<double>c(nznode),b(nznode);double off=-eps0/hz;
    for(std::size_t m=0;m<nr;++m){double yb=admittance(std::sqrt(lambda[m]),Gb,eb),yt=admittance(std::sqrt(lambda[m]),Gt,et),sb=rhs[nznode*nr+m],st=rhs[(nznode+1)*nr+m];
      for(std::size_t k=0;k<nznode;++k){double a=eps0*(k==0||k==nz?1.:2.)/hz+eps0*lambda[m]*hz*((k==0||k==nz)?.5:1.);if(k==0)a+=yb;if(k==nz)a+=yt;
        double value=rhs[k*nr+m]+(k==0?sb:0.)+(k==nz?st:0.);if(k){a-=off*c[k-1];value-=off*b[k-1];}if(!(a>0)||!std::isfinite(a))return p1::Status::nonfinite;c[k]=k<nz?off/a:0.;b[k]=value/a;}
      spectral[nz*nr+m]=b[nz];for(std::size_t k=nz;k-->0;)spectral[k*nr+m]=b[k]-c[k]*spectral[(k+1)*nr+m];
      dz[m]=(sb-yb*spectral[m])/eps0;dz[nz*nr+m]=(yt*spectral[nz*nr+m]-st)/eps0;
      for(std::size_t k=1;k<nz;++k)dz[k*nr+m]=-(spectral[(k+1)*nr+m]-spectral[(k-1)*nr+m])/(2.*hz);
    }
    for(std::size_t k=0;k<nznode;++k)for(std::size_t i=0;i<nr;++i)for(std::size_t m=0;m<nr;++m){nphi[at(i,k)]+=basis[i*nr+m]*spectral[k*nr+m]/std::sqrt(area[i]);nez[at(i,k)]+=basis[i*nr+m]*dz[k*nr+m]/std::sqrt(area[i]);}
    double gasflux=0.,glassflux=0.;
    for(std::size_t k=0;k<nznode;++k){for(std::size_t i=1;i<nr;++i)er[k*(nr+1)+i]=-(nphi[at(i,k)]-nphi[at(i-1,k)])/(r[i]-r[i-1]);
      for(std::size_t i=0;i<nr;++i){double low=k?-eps0*(nphi[at(i,k)]-nphi[at(i,k-1)])/hz:eps0*nez[at(i,k)];double high=k<nz?-eps0*(nphi[at(i,k+1)]-nphi[at(i,k)])/hz:eps0*nez[at(i,k)];
        double radial=eps0*hz*((k==0||k==nz)?.5:1.)*2.*pi*(edge[i+1]*er[k*(nr+1)+i+1]-edge[i]*er[k*(nr+1)+i]);
        diag.node_gauss_l1_error_C+=std::abs(radial+area[i]*(high-low)-q[at(i,k)]);
        if(k==0){gasflux-=eps0*nez[at(i,k)]*area[i];double value=-eps0*nez[at(i,k)]*area[i]+bottom[i];glassflux+=value;diag.bottom_induced_C-=value;}
        if(k==nz){gasflux+=eps0*nez[at(i,k)]*area[i];double value=eps0*nez[at(i,k)]*area[i]+top[i];glassflux+=value;diag.top_induced_C-=value;}
      }}
    diag.gas_gauss_error_C=gasflux-diag.total_gas_C;diag.metal_gauss_error_C=glassflux-diag.total_gas_C-diag.total_surface_C;
    diag.normalized_node_gauss_error=diag.node_gauss_l1_error_C/std::max(diag.total_abs_source_C,1.602176634e-19);
    if(!std::isfinite(diag.normalized_node_gauss_error)||diag.normalized_node_gauss_error>1e-8)return p1::Status::charge_budget_stop;
    for(std::size_t k=0;k<nznode;++k)for(std::size_t i=0;i<nr;++i){nphi[at(i,k)]+=V*z[k]/d;nez[at(i,k)]-=V/d;if(!std::isfinite(nphi[at(i,k)]+nez[at(i,k)]))return p1::Status::nonfinite;}
    phi.swap(nphi);ez.swap(nez);er_face.swap(er);diagnostics=diag;++epoch;*output_epoch=epoch;return p1::Status::ok;
  }
  p1::GridView grid()const {
    p1::GridView g;g.lattice=p1::Lattice::explicit_coordinates;g.nx=nr;g.ny=1;g.nz=nznode;
    g.x_m=r.data();g.y_m=dummy_y.data();g.z_m=z.data();g.volume_m3=volume.data();g.lower_m={0.,0.,0.};g.upper_m={R,0.,d};
    // This enum identifies the zero-normal physical boundary family. The
    // mandatory geometry/solver identity distinguishes radial eigen from DCT.
    g.field_boundary=p1::TransverseFieldBoundary::zero_normal_dct;g.identity_json={identity.data(),identity.size()};return g;
  }
  p1::Status stencil(p1::Vec3 p,std::uint64_t requested,p1::Stencil* out)const {
    if(!out)return p1::Status::invalid_layout;if(requested!=epoch)return p1::Status::not_ready;
    double radius=std::hypot(p.x,p.y);if(!std::isfinite(radius+p.z))return p1::Status::nonfinite;
    if(radius>R||p.z<0||p.z>d)return p1::Status::outside_domain;
    std::size_t i,j;double fr;
    if(radius<=r.front()){i=j=0;fr=0.;}else if(radius>=r.back()){i=j=nr-1;fr=0.;}
    else{j=std::size_t(std::upper_bound(r.begin(),r.end(),radius)-r.begin());i=j-1;fr=(radius-r[i])/(r[j]-r[i]);}
    std::size_t k=std::min(nz-1,std::size_t(std::floor(p.z/hz)));double fz=(p.z-z[k])/(z[k+1]-z[k]);
    p1::Stencil s;s.count=4;s.field_epoch=epoch;s.index[0]=at(i,k);s.index[1]=at(j,k);s.index[2]=at(i,k+1);s.index[3]=at(j,k+1);
    s.weight[0]=(1.-fr)*(1.-fz);s.weight[1]=fr*(1.-fz);s.weight[2]=(1.-fr)*fz;s.weight[3]=fr*fz;*out=s;return p1::Status::ok;
  }
  p1::Status sample(p1::Vec3 p,std::uint64_t requested,p1::FieldSample* out)const {
    if(!out)return p1::Status::invalid_layout;if(!epoch)return p1::Status::not_ready;p1::Stencil s;auto code=stencil(p,requested,&s);if(code!=p1::Status::ok)return code;
    p1::FieldSample value;double maxEz=0.,axial=0.;for(unsigned n=0;n<4;++n){value.potential_V+=s.weight[n]*phi[s.index[n]];axial+=s.weight[n]*ez[s.index[n]];maxEz=std::max(maxEz,std::abs(ez[s.index[n]]));}
    double radius=std::hypot(p.x,p.y);auto hi=std::upper_bound(edge.begin(),edge.end(),radius);std::size_t i=std::min(nr-1,std::size_t(hi-edge.begin()-1));
    std::size_t k=std::min(nz-1,std::size_t(std::floor(p.z/hz)));double fr=(radius-edge[i])/(edge[i+1]-edge[i]),fz=(p.z-z[k])/(z[k+1]-z[k]);
    double radial=0.,maxEr=0.;for(unsigned a=0;a<2;++a)for(unsigned b=0;b<2;++b){double v=er_face[(k+b)*(nr+1)+i+a];radial+=(a?fr:1.-fr)*(b?fz:1.-fz)*v;maxEr=std::max(maxEr,std::abs(v));}
    value.electric_V_m={radius>0?radial*p.x/radius:0.,radius>0?radial*p.y/radius:0.,axial};
    value.proven_norm_bound_V_m=positive_bound(std::hypot(maxEr,maxEz));value.norm_bound_valid=norm(value.electric_V_m)<=value.proven_norm_bound_V_m;
    if(!value.norm_bound_valid)return p1::Status::nonfinite;value.field_epoch=epoch;*out=value;return p1::Status::ok;
  }
  p1::FieldServices services(){p1::FieldServices s;s.context=this;
    s.grid=[](void*v,p1::GridView*out){if(!v||!out)return p1::Status::invalid_layout;*out=static_cast<FieldRZ*>(v)->grid();return p1::Status::ok;};
    s.solve=[](void*v,const double*q,std::uint64_t n,const double*b,const double*t,std::uint64_t nf,std::uint64_t gen,std::uint64_t*out){if(!v)return p1::Status::invalid_layout;auto& f=*static_cast<FieldRZ*>(v);if(f.epoch&&gen<f.source_epoch)return p1::Status::not_ready;
      try{auto code=f.update(q,n,b,t,nf,out);if(code==p1::Status::ok)f.source_epoch=gen;return code;}catch(...){return p1::Status::partial_unresolved;}};
    s.sample=[](void*v,p1::Vec3 p,std::uint64_t e,p1::FieldSample*out){return v?static_cast<FieldRZ*>(v)->sample(p,e,out):p1::Status::invalid_layout;};
    s.stencil=[](void*v,p1::Vec3 p,std::uint64_t e,p1::Stencil*out){return v?static_cast<FieldRZ*>(v)->stencil(p,e,out):p1::Status::invalid_layout;};return s;
  }
};
} // namespace p1field
