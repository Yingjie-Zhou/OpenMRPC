#pragma once
#include "fv_field3d_v01.hpp"
#include "ion_field_cache_v01.hpp"
#include <array>
#include <cfenv>
#include <cstring>
#include <iomanip>
#include <limits>
#include "portable_sha256.hpp"
#include <sstream>
#include <stdexcept>
#include <xmmintrin.h>

namespace p1field {
// Source-only candidate. Serial solve/sample ownership is required.
// It caches geometry, not E. It does not implement FieldServices::sample
// and returns neither potential nor a spatial/temporal field-norm bound.
class IonCentreCacheXYZV1 {
  const Field3D* field_;
  std::size_t nx_,ny_,nz_,nnode_;
  p1::TransverseFieldBoundary boundary_;
  std::array<double,15> geometry_;
  std::vector<double> x_,y_,z_;
  std::vector<p1::Stencil> stencils_;
  std::vector<p1::Vec3> private_E_;
  std::vector<double> private_norm_,private_vertex_norm_;
  std::string provider_identity_,identity_,points_sha256_;

  static bool same(double a,double b) noexcept {
    return std::memcmp(&a,&b,sizeof(double))==0;
  }
  static bool nearest_normal() noexcept {
    return std::fegetround()==FE_TONEAREST &&
      (_mm_getcsr()&((3u<<13)|(1u<<15)|(1u<<6)))==0;
  }
  static std::array<double,15> geometry(const Field3D& f) noexcept {
    return {{f.hx,f.hy,f.hz,f.lower.x,f.lower.y,f.lower.z,
             f.upper.x,f.upper.y,f.upper.z,f.Gb,f.Gt,f.eb,f.et,f.V,f.area}};
  }
  static bool axis_same(const std::vector<double>& a,
                        const std::vector<double>& b) noexcept {
    return a.size()==b.size() &&
      (a.empty()||std::memcmp(a.data(),b.data(),a.size()*sizeof(double))==0);
  }
  bool geometry_current() const noexcept {
    const auto& f=*field_;
    if(f.nx!=nx_||f.ny!=ny_||f.nz!=nz_||f.nznode!=nz_+1||
       f.nxy!=nx_*ny_||f.nnode!=nnode_||f.boundary!=boundary_||
       f.identity!=provider_identity_||!axis_same(f.x,x_)||
       !axis_same(f.y,y_)||!axis_same(f.z,z_))return false;
    const auto g=geometry(f);
    for(std::size_t j=0;j<g.size();++j)if(!same(g[j],geometry_[j]))return false;
    return f.ex.size()==nnode_&&f.ey.size()==nnode_&&f.ez.size()==nnode_;
  }
  static bool overlap(const void* a,std::size_t na,
                       const void* b,std::size_t nb) noexcept {
    const auto x=reinterpret_cast<std::uintptr_t>(a);
    const auto y=reinterpret_cast<std::uintptr_t>(b);
    const auto hi=std::numeric_limits<std::uintptr_t>::max();
    if(na>hi-x||nb>hi-y)return true;
    return na&&nb&&x<y+nb&&y<x+na;
  }
  static void hash_double(SHA256_CTX& h,double value) noexcept {
    std::uint64_t bits;std::memcpy(&bits,&value,8);
    unsigned char le[8];
    for(unsigned j=0;j<8;++j)le[j]=static_cast<unsigned char>(bits>>(8*j));
    SHA256_Update(&h,le,8);
  }
  p1::Status sample(std::uint64_t expected_field,std::uint64_t expected_source,
                    p1::Vec3* E,double* norms,std::uint64_t count,
                    p1::IonCentreCacheReceiptV1* receipt) noexcept {
    if(!E||!norms||!receipt||count!=stencils_.size())return p1::Status::invalid_layout;
    if(!nearest_normal())return p1::Status::unsupported_field;
    if(!geometry_current())return p1::Status::invalid_layout;
    const auto& f=*field_;
    if(!expected_field||!expected_source||f.epoch!=expected_field||
       f.source_epoch!=expected_source)return p1::Status::not_ready;
    const std::size_t ne=stencils_.size()*sizeof(p1::Vec3);
    const std::size_t nn=stencils_.size()*sizeof(double);
    if(overlap(E,ne,norms,nn)||overlap(E,ne,receipt,sizeof(*receipt))||
       overlap(norms,nn,receipt,sizeof(*receipt)))return p1::Status::invalid_layout;
    for(const auto* values:{&f.ex,&f.ey,&f.ez}){
      const auto nbytes=values->size()*sizeof(double);
      if(overlap(E,ne,values->data(),nbytes)||
         overlap(norms,nn,values->data(),nbytes)||
         overlap(receipt,sizeof(*receipt),values->data(),nbytes))return p1::Status::invalid_layout;
    }
    // Keep the original norm-bound rejection, including subnormal/extreme
    // inputs. Its vertex norms are evaluated once per current batch rather
    // than eight times per point. No numerical values survive an epoch.
    for(std::size_t i=0;i<nnode_;++i){
      if(!std::isfinite(f.ex[i])||!std::isfinite(f.ey[i])||
         !std::isfinite(f.ez[i]))return p1::Status::nonfinite;
      private_vertex_norm_[i]=std::hypot(std::hypot(f.ex[i],f.ey[i]),f.ez[i]);
    }
    double maximum=0.;
    for(std::size_t point=0;point<stencils_.size();++point){
      const auto& s=stencils_[point];p1::Vec3 value{};double bound=0.;
      // Preserve the original n-order, duplicate indices, signed zero and
      // tiny weights. No two-node shortcut at nominal cell centres.
      for(unsigned n=0;n<s.count;++n){
        const auto i=s.index[n];const double w=s.weight[n];
        value.x+=w*f.ex[i];value.y+=w*f.ey[i];value.z+=w*f.ez[i];
        bound=std::max(bound,private_vertex_norm_[i]);
      }
      const double magnitude=std::hypot(std::hypot(value.x,value.y),value.z);
      if(!std::isfinite(value.x)||!std::isfinite(value.y)||
         !std::isfinite(value.z)||!std::isfinite(magnitude)||
         !(magnitude<=positive_bound(bound)))return p1::Status::nonfinite;
      private_E_[point]=value;private_norm_[point]=magnitude;
      maximum=std::max(maximum,magnitude);
    }
    if(f.epoch!=expected_field||f.source_epoch!=expected_source)return p1::Status::not_ready;
    // Nothing in caller buffers is published before all points succeed.
    std::copy(private_E_.begin(),private_E_.end(),E);
    std::copy(private_norm_.begin(),private_norm_.end(),norms);
    p1::IonCentreCacheReceiptV1 accepted;
    accepted.field_epoch=expected_field;accepted.source_epoch=expected_source;
    accepted.points=count;accepted.max_X_independent_norm_V_m=maximum;
    *receipt=accepted;return p1::Status::ok;
  }
 public:
  IonCentreCacheXYZV1(const Field3D& field,const p1::Vec3* points,std::uint64_t count)
    :field_(&field),nx_(field.nx),ny_(field.ny),nz_(field.nz),nnode_(field.nnode),
     boundary_(field.boundary),geometry_(geometry(field)),x_(field.x),y_(field.y),
     z_(field.z),provider_identity_(field.identity) {
    static_assert(sizeof(double)==8&&std::numeric_limits<double>::is_iec559,
                  "IEEE binary64 required");
    if(!nearest_normal()||!points||!nx_||!ny_||!nz_||
       count!=nx_*ny_*nz_||nnode_!=nx_*ny_*(nz_+1)||count>4*1024*1024||
       x_.size()!=nx_||y_.size()!=ny_||z_.size()!=nz_+1)
      throw std::invalid_argument("ION_CENTRE_CACHE_XYZ_GEOMETRY_OR_FENV");
    stencils_.resize(count);private_E_.resize(count);private_norm_.resize(count);
    private_vertex_norm_.resize(nnode_);
    SHA256_CTX digest;SHA256_Init(&digest);
    for(std::size_t id=0;id<count;++id){
      const auto i=id%nx_,j=(id/nx_)%ny_,k=id/(nx_*ny_);
      const p1::Vec3 expected{x_[i],y_[j],.5*(z_[k]+z_[k+1])};
      const auto point=points[id];
      if(!same(point.x,expected.x)||!same(point.y,expected.y)||!same(point.z,expected.z))
        throw std::invalid_argument("ION_CENTRE_CACHE_POINT_BITS");
      auto& s=stencils_[id];
      if(field.stencil(point,field.epoch,&s)!=p1::Status::ok||!s.count||s.count>8)
        throw std::invalid_argument("ION_CENTRE_CACHE_PREPARE_STENCIL");
      double sum=0.;
      for(unsigned n=0;n<s.count;++n){
        if(s.index[n]>=nnode_||!std::isfinite(s.weight[n])||s.weight[n]<0.)
          throw std::invalid_argument("ION_CENTRE_CACHE_STENCIL_VALUE");
        sum+=s.weight[n];
      }
      if(std::abs(sum-1.)>32.*std::numeric_limits<double>::epsilon())
        throw std::invalid_argument("ION_CENTRE_CACHE_PARTITION");
      hash_double(digest,point.x);hash_double(digest,point.y);hash_double(digest,point.z);
    }
    unsigned char bytes[32];SHA256_Final(bytes,&digest);std::ostringstream hex;
    for(auto b:bytes)hex<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(b);
    points_sha256_=hex.str();
    std::ostringstream identity;
    identity<<"{\"schema\":\"P1_F_XYZ_ION_CENTRE_GEOMETRY_CACHE_V01\","
            <<"\"provider_instance_runtime_only\":\"0x"<<std::hex
            <<reinterpret_cast<std::uintptr_t>(&field)<<std::dec<<"\","
            <<"\"nx\":"<<nx_<<",\"ny\":"<<ny_<<",\"ion_nz\":"<<nz_
            <<",\"provider_geometry\":"<<provider_identity_<<"}";
    identity_=identity.str();
  }
  IonCentreCacheXYZV1(const IonCentreCacheXYZV1&)=delete;
  IonCentreCacheXYZV1& operator=(const IonCentreCacheXYZV1&)=delete;
  IonCentreCacheXYZV1(IonCentreCacheXYZV1&&)=delete;
  IonCentreCacheXYZV1& operator=(IonCentreCacheXYZV1&&)=delete;
  p1::IonCentreSamplerV1 services() noexcept {
    p1::IonCentreSamplerV1 s;s.context=this;s.count=stencils_.size();
    // The C binder compares this byte-for-byte to GridView.identity_json.
    s.geometry_identity={provider_identity_.data(),provider_identity_.size()};
    s.point_bits_sha256={points_sha256_.data(),points_sha256_.size()};
    s.sample=[](void* context,std::uint64_t epoch,std::uint64_t source,
                p1::Vec3* E,double* norms,std::uint64_t count,
                p1::IonCentreCacheReceiptV1* receipt)->p1::Status{
      if(!context)return p1::Status::invalid_layout;
      return static_cast<IonCentreCacheXYZV1*>(context)->sample(epoch,source,E,norms,count,receipt);
    };return s;
  }
  p1::LiveIonOperands live_operands(double mobility,double diffusivity) noexcept {
    p1::LiveIonOperands out;
    out.context=this;
    out.mobility_upper=mobility;
    out.diffusivity_upper=diffusivity;
    out.sample=[](void* context,std::size_t i,std::uint64_t epoch,p1::Vec3* E,double* n){
      const auto& self=*static_cast<IonCentreCacheXYZV1*>(context);
      if(i>=self.stencils_.size()||!E||!n)return p1::Status::invalid_layout;
      p1::FieldSample sample;
      const auto s=self.field_->sample_prepared(&self.stencils_[i],epoch,&sample);
      if(s!=p1::Status::ok)return s;
      *E=sample.electric_V_m;
      *n=sample.proven_norm_bound_V_m;
      return p1::Status::ok;
    };
    out.field_bounds=[](void* context,std::uint64_t field_epoch,std::uint64_t source_epoch,p1::Vec3* bound){
      const auto& f=*static_cast<IonCentreCacheXYZV1*>(context)->field_;
      if(f.epoch!=field_epoch||f.source_epoch!=source_epoch)return p1::Status::not_ready;
      const auto p=f.diagnostics.positive_component_upper;
      const auto n=f.diagnostics.negative_component_upper;
      *bound={positive_bound(p.x+n.x),positive_bound(p.y+n.y),positive_bound(p.z+n.z)};
      return p1::Status::ok;
    };
    return out;
  }
  p1::Text diagnostic_identity() const noexcept {
    return {identity_.data(),identity_.size()};
  }
};
} // namespace p1field
