#pragma once

#ifndef P1_V2B_FFT_BACKEND
#define P1_V2B_FFT_BACKEND 2
#endif
#if P1_V2B_FFT_BACKEND != 2
#include <fftw3.h>
#endif

#define POCKETFFT_NO_MULTITHREADING
#define POCKETFFT_CACHE_SIZE 8
#include "pocketfft_double_v01.h"

#include <algorithm>
#include <cstdlib>
#include <limits>
#include <complex>
#include <cstddef>
#include <memory>
#include <mutex>
#include <new>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace p1field {

enum class PeriodicBackend { estimate, measure, pocket };

constexpr auto selected_periodic_backend=static_cast<PeriodicBackend>(P1_V2B_FFT_BACKEND);
static_assert(P1_V2B_FFT_BACKEND>=0&&P1_V2B_FFT_BACKEND<=2,"Unknown periodic FFT backend");

// FFTW new-array alignment and std::complex<double> object lifetime are both
// satisfied by constructing complex objects in FFTW's aligned allocation.
template<class T> struct FftwAllocator {
  using value_type=T;
  FftwAllocator() noexcept=default;
  template<class U> FftwAllocator(const FftwAllocator<U>&) noexcept {}
  T* allocate(std::size_t n) {
    if(n>std::numeric_limits<std::size_t>::max()/sizeof(T)) throw std::bad_alloc();
#if P1_V2B_FFT_BACKEND != 2
    if(auto* p=fftw_malloc(n*sizeof(T))) return static_cast<T*>(p);
#else
    void* p=nullptr;
    if(posix_memalign(&p,64,n*sizeof(T))==0) return static_cast<T*>(p);
#endif
    throw std::bad_alloc();
  }
  void deallocate(T* p,std::size_t) noexcept {
#if P1_V2B_FFT_BACKEND != 2
    fftw_free(p);
#else
    std::free(p);
#endif
  }
};
template<class T,class U> bool operator==(const FftwAllocator<T>&,const FftwAllocator<U>&) { return true; }
template<class T,class U> bool operator!=(const FftwAllocator<T>&,const FftwAllocator<U>&) { return false; }

class PeriodicFft {
#if P1_V2B_FFT_BACKEND != 2
  static std::mutex& planner_mutex() { static std::mutex mutex; return mutex; }
  struct DeletePlan {
    void operator()(fftw_plan plan) const {
      const std::lock_guard<std::mutex> lock(planner_mutex());
      fftw_destroy_plan(plan);
    }
  };
  using Plan=std::unique_ptr<std::remove_pointer<fftw_plan>::type,DeletePlan>;
#endif
  using C=std::complex<double>;
  PeriodicBackend backend_;
  std::size_t planes_,nxy_,spectral_plane_;
  pocketfft::shape_t forward_shape_, inverse_shape_;
  pocketfft::shape_t axes_{1,2};
  pocketfft::stride_t real_stride_, spectral_stride_;
  std::vector<double,FftwAllocator<double>> real_;
  std::vector<C,FftwAllocator<C>> charge_modes_,field_modes_;
#if P1_V2B_FFT_BACKEND != 2
  Plan forward_,inverse_;
  static fftw_complex* native(C* values) { return reinterpret_cast<fftw_complex*>(values); }
#endif
 public:
  PeriodicFft(std::size_t nx,std::size_t ny,std::size_t planes,PeriodicBackend backend=selected_periodic_backend)
    :backend_(backend),planes_(planes),nxy_(nx*ny),spectral_plane_(ny*(nx/2+1)),
     forward_shape_{planes+2,ny,nx},inverse_shape_{planes,ny,nx},
     real_stride_{std::ptrdiff_t(nxy_*sizeof(double)),std::ptrdiff_t(nx*sizeof(double)),sizeof(double)},
     spectral_stride_{std::ptrdiff_t(spectral_plane_*sizeof(C)),std::ptrdiff_t((nx/2+1)*sizeof(C)),sizeof(C)},
     real_(2*planes_*nxy_),charge_modes_((planes_+2)*spectral_plane_),field_modes_(2*planes_*spectral_plane_) {
    if(backend_==PeriodicBackend::pocket)return;
#if P1_V2B_FFT_BACKEND != 2
    const unsigned planning=backend_==PeriodicBackend::measure?FFTW_MEASURE:FFTW_ESTIMATE;
    const int shape[]={static_cast<int>(ny),static_cast<int>(nx)};
    const int cells=static_cast<int>(nxy_), modes=static_cast<int>(spectral_plane_);
    const std::lock_guard<std::mutex> lock(planner_mutex());
    forward_.reset(fftw_plan_many_dft_r2c(2,shape,static_cast<int>(planes_+2),
       real_.data(),nullptr,1,cells,native(charge_modes_.data()),nullptr,1,modes,planning));
    inverse_.reset(fftw_plan_many_dft_c2r(2,shape,static_cast<int>(2*planes_),
       native(field_modes_.data()),nullptr,1,modes,real_.data(),nullptr,1,cells,planning));
    if(!forward_||!inverse_) throw std::runtime_error("P1_FFTW_PERIODIC_PLAN");
#else
    throw std::invalid_argument("FFTW was not included in this PocketFFT build");
#endif
  }
  double* charge() noexcept { return real_.data(); }
  const C* forward() {
    if(backend_==PeriodicBackend::pocket)
      pocketfft::r2c(forward_shape_,real_stride_,spectral_stride_,axes_,true,real_.data(),charge_modes_.data(),1.,1);
#if P1_V2B_FFT_BACKEND != 2
    else
      fftw_execute(forward_.get());
#endif
    return charge_modes_.data();
  }
  C* potential() noexcept { return field_modes_.data(); }
  C* axial_gradient() noexcept { return field_modes_.data()+planes_*spectral_plane_; }
  void backward(double* potential,double* gradient) {
    const double scale=1./double(nxy_);
    if(backend_==PeriodicBackend::pocket) {
      pocketfft::c2r(inverse_shape_,spectral_stride_,real_stride_,axes_,false,field_modes_.data(),potential,scale,1);
      pocketfft::c2r(inverse_shape_,spectral_stride_,real_stride_,axes_,false,axial_gradient(),gradient,scale,1);
      return;
    }
#if P1_V2B_FFT_BACKEND != 2
    fftw_execute(inverse_.get());
    const auto count=planes_*nxy_;
    for(std::size_t n=0;n<count;++n) {
      potential[n]=real_[n]*scale;
      gradient[n]=real_[count+n]*scale;
    }
#endif
  }
  std::string plan_text() const {
    if(backend_==PeriodicBackend::pocket)return "PocketFFT cached plans, one thread";
#if P1_V2B_FFT_BACKEND != 2
    using Text=std::unique_ptr<char,decltype(&fftw_free)>;
    const std::lock_guard<std::mutex> lock(planner_mutex());
    const Text a(fftw_sprint_plan(forward_.get()),fftw_free);
    const Text b(fftw_sprint_plan(inverse_.get()),fftw_free);
    if(!a||!b) throw std::bad_alloc();
    return std::string(a.get())+"\n"+b.get();
#else
    throw std::runtime_error("FFTW plan unavailable");
#endif
  }
};
} // namespace p1field
