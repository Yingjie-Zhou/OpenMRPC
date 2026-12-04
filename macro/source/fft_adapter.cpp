#include "fft_adapter.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#if defined(P2C_USE_FFTW3) || defined(P2C_USE_FFTW3F)
#include <fftw3.h>
#include <mutex>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
constexpr double pi = 3.141592653589793238462643383279502884;

bool is_power_of_two(std::size_t n) noexcept {
    return n && (n & (n - 1)) == 0;
}

std::size_t validated(std::size_t n) {
    if (!is_power_of_two(n) || n > (std::size_t{1} << 21))
        throw std::invalid_argument("DCT length must be a bounded power of two");
    return n;
}

unsigned validated_threads(unsigned threads) {
    if (threads < 1 || threads > 16)
        throw std::invalid_argument("DCT threads outside [1,16]");
    return threads;
}

std::size_t grid_stride(std::size_t nx, std::size_t nz) {
    if (nx > 1024 || nz > 1024)
        throw std::invalid_argument("prepared DCT grid exceeds 1024 in one direction");
    return std::max(nx,nz);
}
}

namespace p2c {
CosineTransform::CosineTransform(std::size_t n)
    : n_(validated(n)), reversed_(2 * n_), twiddle_(n_), phase_(n_) {
    for (std::size_t k = 1; k < reversed_.size(); ++k)
        reversed_[k] = (reversed_[k / 2] >> 1) + (k % 2) * n_;
    for (std::size_t k = 0; k < n_; ++k) {
        const double w = -pi * double(k) / double(n_);
        twiddle_[k] = {std::cos(w), std::sin(w)};
        phase_[k] = {std::cos(-w / 2), std::sin(-w / 2)};
    }
}

void CosineTransform::fourier(std::complex<double>* data, std::size_t size,
                              bool inverse) const noexcept {
    const unsigned offset = size == n_ ? 1 : 0;
    for (std::size_t k = 0; k < size; ++k) {
        const auto reversed = reversed_[k] >> offset;
        if (k < reversed) std::swap(data[k], data[reversed]);
    }
    for (std::size_t span = 2; span <= size; span *= 2) {
        const std::size_t half = span / 2, stride = 2 * n_ / span;
        for (std::size_t base = 0; base < size; base += span) {
            for (std::size_t k = 0; k < half; ++k) {
                const auto w = twiddle_[k * stride];
                const auto a = data[base + k];
                const auto b = data[base + k + half] * (inverse ? std::conj(w) : w);
                data[base + k] = a + b;
                data[base + k + half] = a - b;
            }
        }
    }
    if (inverse)
        for (std::size_t i = 0; i < size; ++i) data[i] /= double(size);
}

void CosineTransform::forward(double* values) const {
    if (!values) throw std::invalid_argument("null DCT array");
    std::vector<std::complex<double>> data(2 * n_);
    for (std::size_t k = 0; k < n_; ++k)
        data[k] = data[2 * n_ - 1 - k] = values[k];
    fourier(data.data(), data.size(), false);
    const double scale = std::sqrt(2.0 / double(n_)) / 2.0;
    values[0] = data[0].real() / (2.0 * std::sqrt(double(n_)));
    for (std::size_t k = 1; k < n_; ++k)
        values[k] = scale * (data[k] * std::conj(phase_[k])).real();
}

void CosineTransform::inverse(double* values) const {
    if (!values) throw std::invalid_argument("null DCT array");
    std::vector<std::complex<double>> data(2 * n_);
    data[0] = 2.0 * std::sqrt(double(n_)) * values[0];
    const double scale = std::sqrt(2.0 * double(n_));
    for (std::size_t k = 1; k < n_; ++k) {
        data[k] = phase_[k] * (scale * values[k]);
        data[2 * n_ - k] = std::conj(data[k]);
    }
    fourier(data.data(), data.size(), true);
    for (std::size_t k = 0; k < n_; ++k) values[k] = data[k].real();
}

void CosineTransform::packed(double* values, std::complex<double>* data,
                             bool inverse) const noexcept {
    // Real even/odd permutation gives the DCT-II with an N-point FFT.
    // The frozen wrappers above retain the original 2N-point operation order.
    if (n_ == 1) return;
    const double root = std::sqrt(double(n_));
    const double scale = std::sqrt(2.0 / double(n_));
    if (!inverse) {
        for (std::size_t k = 0; k < n_ / 2; ++k) {
            data[k] = values[2 * k];
            data[n_ - 1 - k] = values[2 * k + 1];
        }
        fourier(data, n_, false);
        values[0] = data[0].real() / root;
        for (std::size_t k = 1; k < n_; ++k)
            values[k] = scale * (data[k] * std::conj(phase_[k])).real();
        return;
    }
    data[0] = root * values[0];
    for (std::size_t k = 1; k < n_; ++k)
        data[k] = phase_[k] * std::complex<double>(values[k] / scale, -values[n_ - k] / scale);
    fourier(data, n_, true);
    for (std::size_t k = 0; k < n_ / 2; ++k) {
        values[2 * k] = data[k].real();
        values[2 * k + 1] = data[n_ - 1 - k].real();
    }
}

#if defined(P2C_USE_FFTW3)
namespace {
std::mutex& fftw_planner_mutex() {
    static std::mutex mutex;
    return mutex;
}

struct PlanDeleter {
    void operator()(fftw_plan plan) const {
        std::lock_guard<std::mutex> lock(fftw_planner_mutex());
        fftw_destroy_plan(plan);
    }
};
using Plan = std::unique_ptr<fftw_plan_s, PlanDeleter>;

Plan make_real_plan(std::size_t n, double* data, fftw_r2r_kind kind) {
    std::lock_guard<std::mutex> lock(fftw_planner_mutex());
    // ESTIMATE keeps the selected arithmetic independent of planning timings.
    // Limit the preinstalled library to scalar codelets for this strict FP64 build.
    auto plan = fftw_plan_r2r_1d(static_cast<int>(n), data, data, kind,
                                FFTW_ESTIMATE | FFTW_NO_SIMD);
    if (!plan) throw std::runtime_error("FFTW real transform plan failed");
    return Plan(plan);
}

struct RealAxis {
    std::size_t n;
    double dc_scale, ac_scale;
    Plan forward, inverse;

    RealAxis(std::size_t length, double* data)
        : n(length), dc_scale(0.5 / std::sqrt(double(n))),
          ac_scale(0.5 * std::sqrt(2.0 / double(n))),
          forward(make_real_plan(n, data, FFTW_REDFT10)),
          inverse(make_real_plan(n, data, FFTW_REDFT01)) {}

    void apply(double* values, bool backwards) const {
        if (n == 1) return;
        if (backwards) {
            values[0] *= 2.0 * dc_scale;
            for (std::size_t k = 1; k < n; ++k) values[k] *= ac_scale;
            fftw_execute_r2r(inverse.get(), values, values);
        } else {
            fftw_execute_r2r(forward.get(), values, values);
            values[0] *= dc_scale;
            for (std::size_t k = 1; k < n; ++k) values[k] *= ac_scale;
        }
    }
};

double* allocate_real(std::size_t count) {
    auto* data = fftw_alloc_real(count);
    if (!data) throw std::bad_alloc();
    return data;
}
}

struct CosineGrid::RealPlans {
    std::unique_ptr<double, decltype(&fftw_free)> buffer;
    RealAxis x;
    std::unique_ptr<RealAxis> z_axis;

    RealPlans(std::size_t nx, std::size_t nz, std::size_t size)
        : buffer(allocate_real(size), fftw_free), x(nx, buffer.get()),
          z_axis(nz == nx ? nullptr : new RealAxis(nz, buffer.get())) {}

    const RealAxis& z() const { return z_axis ? *z_axis : x; }
};

CosineGrid::CosineGrid(std::size_t nx, std::size_t nz, unsigned threads)
    : nx_(validated(nx)), nz_(validated(nz)), threads_(validated_threads(threads)),
      // Every column and thread starts at the planning buffer's FFTW alignment class.
      stride_(std::max<std::size_t>(8, grid_stride(nx, nz))),
      real_(new RealPlans(nx_, nz_, threads_ * stride_ * column_tile_)) {}
#else
CosineGrid::CosineGrid(std::size_t nx, std::size_t nz, unsigned threads)
    : along_x_(nx), along_z_(nz), threads_(validated_threads(threads)),
      stride_(grid_stride(nx,nz)), columns_(threads_ * stride_ * column_tile_), scratch_(threads_ * stride_) {}
#endif

CosineGrid::~CosineGrid() = default;

void CosineGrid::apply(double* values, bool inverse) {
    apply_many(&values,1,inverse);
}

void CosineGrid::apply_many(double* const* planes, std::size_t count, bool inverse) {
    if (!count) return;
    if (!planes || std::any_of(planes,planes+count,[](const double* p){return !p;}))
        throw std::invalid_argument("null prepared DCT array");
#if defined(P2C_USE_FFTW3)
    const auto nx = nx_, nz = nz_;
#else
    const auto nx = along_x_.size(), nz = along_z_.size();
#endif
#ifdef _OPENMP
    #pragma omp parallel num_threads(threads_) if(threads_ > 1)
#endif
    {
#ifdef _OPENMP
        const auto tid = omp_get_thread_num();
#else
        constexpr unsigned tid = 0;
#endif
#if defined(P2C_USE_FFTW3)
        auto* columns = real_->buffer.get() + tid * stride_ * column_tile_;
#else
        auto* scratch = scratch_.data() + tid * stride_;
        auto* columns = columns_.data() + tid * stride_ * column_tile_;
#endif
#ifdef _OPENMP
        #pragma omp for collapse(2) schedule(static)
#endif
        for (std::size_t p = 0; p < count; ++p)
            for (std::size_t x = 0; x < nx; ++x) {
                auto* row = planes[p] + x * nz;
#if defined(P2C_USE_FFTW3)
                std::copy_n(row, nz, columns);
                real_->z().apply(columns, inverse);
                std::copy_n(columns, nz, row);
#else
                along_z_.packed(row, scratch, inverse);
#endif
            }
#ifdef _OPENMP
        #pragma omp for collapse(2) schedule(static)
#endif
        for (std::size_t p = 0; p < count; ++p)
            for (std::size_t z = 0; z < nz; z += column_tile_) {
                const auto block = std::min(column_tile_,nz-z);
                auto* plane = planes[p]+z;
                for (std::size_t i = 0; i < nx; ++i)
                    for (std::size_t j = 0; j < block; ++j)
                        columns[j * stride_ + i] = plane[i * nz + j];
                for (std::size_t j = 0; j < block; ++j) {
                    auto* column = columns + j * stride_;
#if defined(P2C_USE_FFTW3)
                    real_->x.apply(column, inverse);
#else
                    along_x_.packed(column, scratch, inverse);
#endif
                }
                for (std::size_t i = 0; i < nx; ++i)
                    for (std::size_t j = 0; j < block; ++j)
                        plane[i * nz + j] = columns[j * stride_ + i];
            }
    }
}

#if defined(P2C_USE_FFTW3F)
namespace {

std::mutex& float_planner_mutex() {
    static std::mutex mutex;
    return mutex;
}

struct FloatPlanDeleter {
    void operator()(fftwf_plan plan) const {
        std::lock_guard<std::mutex> lock(float_planner_mutex());
        fftwf_destroy_plan(plan);
    }
};
using FloatPlan = std::unique_ptr<fftwf_plan_s, FloatPlanDeleter>;

FloatPlan make_float_plan(std::size_t n, float* time, fftwf_complex* frequency, bool inverse) {
    if (n == 1) return {};
    std::lock_guard<std::mutex> lock(float_planner_mutex());
    const auto size=static_cast<int>(n);
    // The pinned CEE run of MEASURE and ESTIMATE picked identical AVX2
    // kernels for both 512-point directions. ESTIMATE avoids timed choices.
    fftwf_plan plan=inverse ? fftwf_plan_dft_c2r_1d(size,frequency,time,FFTW_ESTIMATE)
                            : fftwf_plan_dft_r2c_1d(size,time,frequency,FFTW_ESTIMATE);
    if (!plan) throw std::runtime_error("FFTW FP32 real transform plan failed");
    return FloatPlan(plan);
}

struct Rotation {
    float cos_f, sin_f, cos_i, sin_i;
};

struct FloatAxis {
    std::size_t n;
    float symmetric_scale;
    std::vector<Rotation> phase;
    FloatPlan forward, inverse;

    FloatAxis(std::size_t length, float* time, fftwf_complex* frequency)
        : n(length), symmetric_scale(float(1./std::sqrt(double(n)))), phase(n/2),
          forward(make_float_plan(n,time,frequency,false)),
          inverse(make_float_plan(n,time,frequency,true)) {
        const double scale=std::sqrt(2./double(n));
        const double pi=std::acos(-1.);
        for (std::size_t k=1; k<n/2; ++k) {
            const double angle=(pi*.5/double(n))*double(k);
            const double c=std::cos(angle)*scale, s=std::sin(angle)*scale;
            phase[k]={float(c),float(s),float(.5*c),float(.5*s)};
        }
    }

    void apply(float* __restrict__ values, bool backwards, float* __restrict__ time,
               fftwf_complex* __restrict__ frequency) const noexcept {
        if (n == 1) return;
        const auto h=n/2;
        if (backwards) {
            frequency[0][0]=symmetric_scale*values[0];
            frequency[0][1]=0.f;
            frequency[h][0]=symmetric_scale*values[h];
            frequency[h][1]=0.f;
            for (std::size_t k=1; k<h; ++k) {
                const float a=values[k], b=values[n-k];
                const auto rot=phase[k];
                frequency[k][0]=a*rot.cos_i+b*rot.sin_i;
                frequency[k][1]=a*rot.sin_i-b*rot.cos_i;
            }
            fftwf_execute_dft_c2r(inverse.get(),frequency,time);
            for (std::size_t j=0; j<h; ++j) {
                values[2*j]=time[j];
                values[2*j+1]=time[n-1-j];
            }
        } else {
            // Makhoul's real-even permutation uses a single length-N FFT.
            for (std::size_t j=0; j<h; ++j) {
                time[j]=values[2*j];
                time[n-1-j]=values[2*j+1];
            }
            fftwf_execute_dft_r2c(forward.get(),time,frequency);
            values[0]=symmetric_scale*frequency[0][0];
            values[h]=symmetric_scale*frequency[h][0];
            for (std::size_t k=1; k<h; ++k) {
                const float a=frequency[k][0], b=frequency[k][1];
                const auto rot=phase[k];
                values[k]=a*rot.cos_f+b*rot.sin_f;
                values[n-k]=a*rot.sin_f-b*rot.cos_f;
            }
        }
    }

    std::string describe(const FloatPlan& plan) const {
        if (!plan) return "identity";
        const auto text=std::unique_ptr<char,decltype(&fftwf_free)>(fftwf_sprint_plan(plan.get()),fftwf_free);
        if (!text) throw std::bad_alloc();
        return text.get();
    }
};
}

struct FloatCosineGrid::RealPlans {
    FloatAxis x;
    std::unique_ptr<FloatAxis> other;
    RealPlans(std::size_t nx,std::size_t nz,float* time,fftwf_complex* frequency)
        : x(nx,time,frequency), other(nx==nz ? nullptr : new FloatAxis(nz,time,frequency)) {}
    const FloatAxis& z() const { return other ? *other : x; }
};

std::string FloatCosineGrid::describe_plans() const {
    const auto& x=plans_->x;
    const auto& z=plans_->z();
    return "x forward "+x.describe(x.forward)+"\nx inverse "+x.describe(x.inverse)+
           "\nz forward "+z.describe(z.forward)+"\nz inverse "+z.describe(z.inverse);
}
#endif


FloatCosineGrid::FloatCosineGrid(std::size_t nx,std::size_t nz,unsigned threads)
    : nx_(validated(nx)), nz_(validated(nz)), stride_(std::max<std::size_t>(16,grid_stride(nx,nz))),
      threads_(validated_threads(threads)), columns_(threads_*stride_*column_tile_),
#if defined(P2C_USE_FFTW3F)
      fft_work_(threads_*(2*stride_+16)),
      plans_(new RealPlans(nx_,nz_,fft_work_.data(),
                          reinterpret_cast<fftwf_complex*>(fft_work_.data()+stride_))) {}
#else
      along_x_(nx_), along_z_(nz_), buffer_(threads_*stride_), scratch_(threads_*stride_) {}
#endif

FloatCosineGrid::~FloatCosineGrid()=default;

void FloatCosineGrid::apply_many(float* const* planes,std::size_t count,bool inverse) {
    if (!count) return;
    if (!planes || std::any_of(planes,planes+count,[](const float* p){ return !p; }))
        throw std::invalid_argument("null prepared FP32 DCT plane");
#ifdef _OPENMP
    #pragma omp parallel num_threads(threads_) if(threads_>1)
#endif
    {
#ifdef _OPENMP
        const auto tid=omp_get_thread_num();
#else
        constexpr unsigned tid=0;
#endif
        auto* columns=columns_.data()+tid*stride_*column_tile_;
#if defined(P2C_USE_FFTW3F)
        auto* time=fft_work_.data()+tid*(2*stride_+16);
        auto* frequency=reinterpret_cast<fftwf_complex*>(time+stride_);
#else
        auto* buffer=buffer_.data()+tid*stride_;
        auto* scratch=scratch_.data()+tid*stride_;
        const auto transform=[&](float* data,std::size_t n,const CosineTransform& axis) {
            std::copy_n(data,n,buffer);
            axis.packed(buffer,scratch,inverse);
            std::copy_n(buffer,n,data);
        };
#endif
#ifdef _OPENMP
        #pragma omp for collapse(2) schedule(static)
#endif
        for (std::size_t p=0; p<count; ++p)
            for (std::size_t x=0; x<nx_; ++x) {
                auto* row=planes[p]+x*nz_;
#if defined(P2C_USE_FFTW3F)
                plans_->z().apply(row,inverse,time,frequency);
#else
                transform(row,nz_,along_z_);
#endif
            }
#ifdef _OPENMP
        #pragma omp for collapse(2) schedule(static)
#endif
        for (std::size_t p=0; p<count; ++p)
            for (std::size_t z=0; z<nz_; z+=column_tile_) {
                const auto block=std::min(column_tile_,nz_-z);
                auto* plane=planes[p]+z;
                for (std::size_t x=0; x<nx_; ++x)
                    for (std::size_t j=0; j<block; ++j)
                        columns[j*stride_+x]=plane[x*nz_+j];
                for (std::size_t j=0; j<block; ++j) {
                    auto* column=columns+j*stride_;
#if defined(P2C_USE_FFTW3F)
                    plans_->x.apply(column,inverse,time,frequency);
#else
                    transform(column,nx_,along_x_);
#endif
                }
                for (std::size_t x=0; x<nx_; ++x)
                    for (std::size_t j=0; j<block; ++j)
                        plane[x*nz_+j]=columns[j*stride_+x];
            }
    }
}

void cosine_2d(double* values, std::size_t nx, std::size_t nz, bool inverse) {
    if (!values || (nx && nz > std::numeric_limits<std::size_t>::max() / nx))
        throw std::invalid_argument("invalid DCT array");
    const CosineTransform along_x(nx), along_z(nz);
    std::vector<double> col(nx);
    for (std::size_t x = 0; x < nx; ++x) {
        double* row = values + x * nz;
        if (inverse) along_z.inverse(row);
        else along_z.forward(row);
    }
    for (std::size_t z = 0; z < nz; ++z) {
        for (std::size_t x = 0; x < nx; ++x) col[x] = values[x * nz + z];
        if (inverse) along_x.inverse(col.data());
        else along_x.forward(col.data());
        for (std::size_t x = 0; x < nx; ++x) values[x * nz + z] = col[x];
    }
}
}

extern "C" int p2c_dct(double* values, std::size_t n, int inverse) {
    try {
        const p2c::CosineTransform transform(n);
        if (inverse) transform.inverse(values);
        else transform.forward(values);
        return 0;
    } catch (...) {
        return 1;
    }
}

extern "C" int p2c_dct2(double* values, std::size_t nx, std::size_t nz, int inverse) {
    try {
        p2c::cosine_2d(values, nx, nz, inverse != 0);
        return 0;
    } catch (...) {
        return 1;
    }
}

