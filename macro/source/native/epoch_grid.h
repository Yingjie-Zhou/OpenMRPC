#pragma once

#include "../fft_adapter.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace p2c {

// Single coordinator caller. All modal arrays are [ix*nz+iz][14].
class EpochGrid {
public:
    EpochGrid(unsigned nx, unsigned nz, double lx, double lz, double low_start,
              double low_end, double probe_sigma, unsigned threads, unsigned width_channels = 3);

    void clear() noexcept;
    // q_low and q_high are already donor-weighted integrated coulombs.
    // lower_face is usually 1+2*gap. The source sigma is in meters.
    void deposit(double x, double z, unsigned lower_face, double q_low,
                 double q_high, double sigma);
    // Replaces the positive-mode force values and clears the active planes.
    // The first 14 values stay zero until the exact FP64 ledger writes DC.
    void assemble(double* force, double dt);
    // Committed six gap differences exclude the DC state. The coordinator
    // adds the continuously evolved DC potential to the sampled result.
    void refresh(const double* mode_major_state);
    void sample(double x, double z, double* six) const;
    // Both counters refer to the most recent force assembly.
    std::size_t last_transformed_planes() const noexcept { return transformed_; }
    std::size_t last_folded_planes() const noexcept { return folded_; }

private:
    static constexpr unsigned max_channels_ = 3;
    static constexpr unsigned faces_ = 14;
    static constexpr unsigned gaps_ = 6;
    unsigned nx_, nz_, threads_, channels_;
    double lx_, lz_;
    std::size_t modes_;
    FloatCosineGrid transform_;
    std::array<bool, max_channels_ * faces_> active_{}, reflected_{};
    std::size_t transformed_ = 0, folded_ = 0;
    FloatPlane grid_, modal_scale_, probe_scale_, gap_grid_;

    void validate_position(double x, double z) const;
    float* plane(unsigned channel);
    void materialize(unsigned channel);
};

} // namespace p2c
