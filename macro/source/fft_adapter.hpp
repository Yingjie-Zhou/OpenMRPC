#pragma once

#include <complex>
#include <cstddef>
#include <memory>
#include <new>
#include <string>
#include <vector>

namespace p2c {

// Orthonormal DCT-II/DCT-III, sampled on the cell centers. Each length is a power of two.
// Two-dimensional arrays are row-major [x][z].
class CosineTransform {
public:
    explicit CosineTransform(std::size_t n);
    std::size_t size() const noexcept { return n_; }
    void forward(double* values) const;
    void inverse(double* values) const;
private:
    std::size_t n_;
    std::vector<std::size_t> reversed_;
    std::vector<std::complex<double>> twiddle_, phase_;
    friend class CosineGrid;
    friend class FloatCosineGrid;
    void packed(double* values, std::complex<double>* scratch, bool inverse) const noexcept;
    void fourier(std::complex<double>* data, std::size_t size, bool inverse) const noexcept;
};

// Prepared, single-caller transform. Immutable plans are shared by threads.
// Each plane has independent horizontal and vertical transforms.
class CosineGrid {
public:
    CosineGrid(std::size_t nx, std::size_t nz, unsigned threads);
    ~CosineGrid();
    void apply(double* values, bool inverse);
    void apply_many(double* const* planes, std::size_t count, bool inverse);
private:
#if defined(P2C_USE_FFTW3)
    struct RealPlans;
    std::size_t nx_, nz_;
#else
    CosineTransform along_x_, along_z_;
#endif
    unsigned threads_;
    std::size_t stride_;
    static constexpr std::size_t column_tile_ = 8;
#if defined(P2C_USE_FFTW3)
    std::unique_ptr<RealPlans> real_;
#else
    std::vector<double> columns_;
    std::vector<std::complex<double>> scratch_;
#endif
};

// Shared alignment for the transient FP32 planes and FFTW scratch.
template <class T> struct Aligned64 {
    using value_type = T;
    Aligned64() noexcept = default;
    template <class U> Aligned64(const Aligned64<U>&) noexcept {}
    T* allocate(std::size_t n) {
        if (n > std::size_t(-1) / sizeof(T)) throw std::bad_array_new_length();
        return static_cast<T*>(::operator new(n * sizeof(T), std::align_val_t{64}));
    }
    void deallocate(T* p, std::size_t) noexcept { ::operator delete(p, std::align_val_t{64}); }
};

template <class T,class U>
bool operator==(const Aligned64<T>&, const Aligned64<U>&) noexcept { return true; }
template <class T,class U>
bool operator!=(const Aligned64<T>&, const Aligned64<U>&) noexcept { return false; }
using FloatPlane = std::vector<float, Aligned64<float>>;

// Epoch grids use this independent FP32 path. The existing double-precision
// transforms remain available for diagnostic calls and installations without FFTW.
class FloatCosineGrid {
public:
    FloatCosineGrid(std::size_t nx, std::size_t nz, unsigned threads);
    ~FloatCosineGrid();
    void apply_many(float* const* planes, std::size_t count, bool inverse);
#if defined(P2C_USE_FFTW3F)
    std::string describe_plans() const;
#endif
private:
    std::size_t nx_, nz_, stride_;
    unsigned threads_;
    static constexpr std::size_t column_tile_ = 16;
    FloatPlane columns_;
#if defined(P2C_USE_FFTW3F)
    struct RealPlans;
    FloatPlane fft_work_;
    std::unique_ptr<RealPlans> plans_;
#else
    CosineTransform along_x_, along_z_;
    std::vector<double> buffer_;
    std::vector<std::complex<double>> scratch_;
#endif
};

void cosine_2d(double* values, std::size_t nx, std::size_t nz, bool inverse);

}

extern "C" {
// Returns 1 for invalid pointers or unsupported lengths.
int p2c_dct(double* values, std::size_t n, int inverse);
int p2c_dct2(double* values, std::size_t nx, std::size_t nz, int inverse);
}

