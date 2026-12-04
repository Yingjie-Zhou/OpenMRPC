#include "epoch_grid.h"
#include "local_response.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
constexpr double pi = 3.141592653589793238462643383279502884;
constexpr double max_sigma = .24e-3;
constexpr double max_variance = max_sigma * max_sigma;
struct Stencil {
    std::array<unsigned, 4> at;
    std::array<double, 4> weight;
};

unsigned reflect(int i, unsigned n) noexcept {
    const auto period = 2 * int(n);
    i %= period;
    if (i < 0) i += period;
    return unsigned(i < int(n) ? i : period - i - 1);
}

Stencil stencil(double x, double length, unsigned n) noexcept {
    const double shifted = x * n / length - .5;
    const auto base = int(std::floor(shifted));
    const double t = shifted - base, v = 1. - t;
    Stencil result{};
    for (int d = 0; d < 4; ++d)
        result.at[d] = reflect(base - 1 + d, n);
    // The even extension reflects cell centers about the boundary face.
    // Collecting the reflected weights preserves partition of unity at edges.
    result.weight[0] = v * v * v / 6.;
    result.weight[1] = (4. + t * t * (3. * t - 6.)) / 6.;
    result.weight[2] = (4. + v * v * (3. * v - 6.)) / 6.;
    result.weight[3] = 1. - ((result.weight[0] + result.weight[1]) + result.weight[2]);
    return result;
}

double spline_frequency(unsigned i, unsigned n) noexcept {
    if (i == 0) return 1.;
    const double a = .5 * pi * double(i) / double(n);
    const double s = std::sin(a) / a;
    return (s * s) * (s * s);
}

unsigned width_count(unsigned count) {
    if (count != 2 && count != 3)
        throw std::invalid_argument("epoch width channels must be 2 or 3");
    return count;
}

std::size_t grid_extent(unsigned nx, unsigned nz) {
    if (!nx || !nz || nx > 1024 || nz > 1024)
        throw std::invalid_argument("invalid epoch grid extent");
    return std::size_t(nx) * nz;
}
}

namespace p2c {

EpochGrid::EpochGrid(unsigned nx, unsigned nz, double lx, double lz,
                     double low_start, double low_end, double probe_sigma, unsigned threads,
                     unsigned width_channels)
    : nx_(nx), nz_(nz), threads_(threads), channels_(width_count(width_channels)),
      lx_(lx), lz_(lz), modes_(grid_extent(nx,nz)), transform_(nx,nz,threads),
      grid_(channels_ * faces_ * modes_), modal_scale_(channels_ * modes_),
      probe_scale_(modes_), gap_grid_(gaps_ * modes_) {
    const bool unfiltered = low_end == 0. && low_start == 0.;
    if (!(std::isfinite(lx_) && std::isfinite(lz_) && lx_ > 0. && lz_ > 0. &&
          std::isfinite(low_start) && std::isfinite(low_end) &&
          (unfiltered || (low_start >= 0. && low_end > low_start)) &&
          std::isfinite(probe_sigma) && probe_sigma >= 0.))
        throw std::invalid_argument("invalid epoch grid geometry");
    const auto norm = std::sqrt(double(modes_));
    for (unsigned ix = 0; ix < nx_; ++ix) {
        const double kx = pi * ix / lx_;
        const auto sx = spline_frequency(ix, nx_);
        for (unsigned iz = 0; iz < nz_; ++iz) {
            const double kz = pi * iz / lz_;
            const double k = std::hypot(kx, kz);
            const double kw = unfiltered ? 1. : p2c_local_low_weight(k, low_start, low_end);
            const auto m = std::size_t(ix) * nz_ + iz;
            const double spline = sx * spline_frequency(iz, nz_);
            const double s = norm * kw / (lx_ * lz_ * spline);
            for (unsigned b = 0; b < channels_; ++b)
                modal_scale_[std::size_t(b) * modes_ + m] =
                    s * std::exp(-.5 * k * k * max_variance * b / (channels_ - 1));
            probe_scale_[m] = m ? (norm / spline) * std::exp(-.5 * (k * probe_sigma) * (k * probe_sigma)) : 0.;
        }
    }
}

void EpochGrid::clear() noexcept {
    // This path only sees active planes if an epoch was abandoned before
    // assembly. At ordinary epoch boundaries the planes are already clean.
    for (unsigned ch=0; ch<channels_*faces_; ++ch)
        if (active_[ch] && !reflected_[ch]) std::fill_n(plane(ch),modes_,0.f);
    active_.fill(false);
    reflected_.fill(false);
}

void EpochGrid::validate_position(double x, double z) const {
    if (!(x >= 0. && x <= lx_ && z >= 0. && z <= lz_))
        throw std::invalid_argument("position outside epoch grid");
}

void EpochGrid::deposit(double x, double z, unsigned lower_face,
                        double q_low, double q_high, double sigma) {
    validate_position(x, z);
    if (lower_face >= faces_-1 || !std::isfinite(q_low) || !std::isfinite(q_high) ||
        !(sigma >= 0. && sigma <= max_sigma))
        throw std::invalid_argument("invalid epoch grid charge or width");
    if (q_low == 0. && q_high == 0.) return;
    const auto sx = stencil(x, lx_, nx_), sz = stencil(z, lz_, nz_);
    // Lagrange interpolation in source variance across three separable
    // Gaussian channels. Channel weights partition unity at k=0.
    const double v = 2. * sigma * sigma / max_variance;
    const double first = (v - 1.) * (v - 2.) / 2.;
    const double middle = v * (2. - v);
    const double linear = sigma * sigma / max_variance;
    const std::array<double, max_channels_> gaussian = channels_ == 3
        ? std::array<double,max_channels_>{first,middle,1. - first - middle}
        : std::array<double,max_channels_>{1. - linear,linear,0.};
    const std::array<double, 2> q{q_low, q_high};
    std::array<std::size_t, 16> index{};
    std::array<double, 16> weight{};
    for (unsigned i = 0; i < 4; ++i) {
        for (unsigned j = 0; j < 4; ++j) {
            index[4*i+j] = std::size_t(sx.at[i]) * nz_ + sz.at[j];
            weight[4*i+j] = sx.weight[i] * sz.weight[j];
        }
    }
    const auto add = [&](unsigned ch,double value) {
        if (value == 0.) return;
        materialize(ch);
        if (ch + 1 < active_.size()) materialize(ch+1);
        auto* dst = plane(ch);
        active_[ch] = true;
        for (unsigned i = 0; i < 16; ++i) dst[index[i]] += value * weight[i];
    };
    for (unsigned b = 0; b < channels_; ++b) {
        const auto lo = b * faces_ + lower_face;
        const auto hi = lo + 1;
        const double left = gaussian[b] * q[0], right = gaussian[b] * q[1];
        // Only alias a genuine opposite pair from an untouched plane or
        // extend the same pair. Independent face history is never refolded.
        if ((lower_face & 1) && q_low == -q_high && left != 0. && left == -right &&
            (reflected_[hi] || (!active_[lo] && !active_[hi]))) {
            auto* dst = plane(lo);
            active_[lo] = active_[hi] = reflected_[hi] = true;
            for (unsigned i = 0; i < 16; ++i) dst[index[i]] += left * weight[i];
        } else {
            add(lo,left);
            add(hi,right);
        }
    }
}

float* EpochGrid::plane(unsigned ch) {
    return grid_.data() + std::size_t(ch) * modes_;
}

void EpochGrid::materialize(unsigned ch) {
    if (!reflected_[ch]) return;
    const auto* source = plane(ch-1);
    auto* dest = plane(ch);
    // Sequential opposite sums initialized at +0 retain +0 on both faces.
    for (std::size_t m = 0; m < modes_; ++m)
        dest[m] = source[m] == 0.f ? 0.f : -source[m];
    reflected_[ch] = false;
}

void EpochGrid::assemble(double* force, double dt) {
    if (!force || !(dt > 0. && std::isfinite(dt)))
        throw std::invalid_argument("invalid epoch force output or interval");
    std::array<float*,max_channels_ * faces_> transforms{};
    transformed_ = folded_ = 0;
    for (unsigned ch = 0; ch < channels_ * faces_; ++ch) {
        if (reflected_[ch]) ++folded_;
        else if (active_[ch]) transforms[transformed_++] = plane(ch);
    }
    transform_.apply_many(transforms.data(),transformed_,false);
    const double inv_dt = 1. / dt;
    // DC is provided exclusively by the coordinator's exact charge ledger.
    std::fill_n(force,faces_,0.);
    const auto count=transformed_;
    constexpr std::size_t clear_block=8192;
#ifdef _OPENMP
    #pragma omp parallel num_threads(threads_) if(threads_ > 1 && modes_ >= 1024)
#endif
    {
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (std::size_t m=1; m<modes_; ++m) {
            std::array<double,faces_> out{};
            if (modal_scale_[m] != 0.f) {
                for (unsigned b=0; b<channels_; ++b) {
                    const double scale=inv_dt*modal_scale_[std::size_t(b)*modes_+m];
                    for (unsigned f=0; f<faces_; ++f) {
                        const auto ch=b*faces_+f;
                        if (active_[ch]) {
                            const double value=reflected_[ch] ? -plane(ch-1)[m] : plane(ch)[m];
                            out[f]+=scale*value;
                        }
                    }
                }
            }
            std::copy(out.begin(),out.end(),force+m*faces_);
        }
#ifdef _OPENMP
        #pragma omp for collapse(2) schedule(static)
#endif
        for (std::size_t p=0; p<count; ++p)
            for (std::size_t base=0; base<modes_; base+=clear_block)
                std::fill_n(transforms[p]+base,std::min(clear_block,modes_-base),0.f);
    }
    active_.fill(false);
    reflected_.fill(false);
}

void EpochGrid::refresh(const double* state) {
    if (!state) throw std::invalid_argument("null epoch modal state");
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(threads_) if(threads_ > 1 && modes_ >= 1024)
#endif
    for (std::size_t m = 0; m < modes_; ++m) {
        for (unsigned g = 0; g < gaps_; ++g) {
            const double* u = state + m * faces_;
            gap_grid_[std::size_t(g) * modes_ + m] =
                m ? (u[2+2*g] - u[1+2*g]) * probe_scale_[m] : 0.;
        }
    }
    std::array<float*,gaps_> planes{};
    for (unsigned g = 0; g < gaps_; ++g) planes[g]=gap_grid_.data()+std::size_t(g)*modes_;
    transform_.apply_many(planes.data(),planes.size(),true);
}

void EpochGrid::sample(double x, double z, double* six) const {
    validate_position(x, z);
    if (!six) throw std::invalid_argument("null epoch gap output");
    const auto sx = stencil(x, lx_, nx_), sz = stencil(z, lz_, nz_);
    for (unsigned g = 0; g < gaps_; ++g) {
        const float* plane = gap_grid_.data() + std::size_t(g) * modes_;
        double sample = 0.;
        for (unsigned i = 0; i < 4; ++i) {
            const auto* row = plane + std::size_t(sx.at[i]) * nz_;
            double sub = 0.;
            for (unsigned j = 0; j < 4; ++j) sub += sz.weight[j] * row[sz.at[j]];
            sample += sx.weight[i] * sub;
        }
        six[g] = sample;
    }
}

} // namespace p2c
