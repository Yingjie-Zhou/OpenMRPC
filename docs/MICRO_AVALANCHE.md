# Micro-Scale Manual: 3D Self-Consistent Avalanche & Ion Transport (`micro/`)

**微观三维自洽雪崩与离子输运模块使用手册（封版引擎：`avalanche_3d_v2` / `v2c`）**

---

## 1. Physics & Numerical Algorithms / 物理模型与数值方法

`micro/` solves a single 3D MRPC gas-gap avalanche from primary ionization through electron multiplication, self-consistent 3D space-charge electric-field distortion, electron extinction, and full positive/negative ion drift & neutralization:

- **3D Coupled Electron Population + Space-Charge Field**:
  - `electron_population_v01.cpp`, `electron_math_v01.cpp`, `grid_deposition_v01.cpp`
  - Self-consistent 3D Poisson field solver (`fv_field3d_v01.hpp`, `fv_rz_field_v01.hpp`, `open_lattice_field_v02.hpp`) with exact image/boundary treatment.
- **Accelerated Finite-Volume Ion Transport (`v2c` / `MIC01+04+05+06+07+r1`)**:
  - Locked electron-ion substep **`N = 1`** (explicitly excluding unstable/biased `N = 10, 20` and `MIC02/03`);
  - Second-order **MUSCL** monotone slope-limited finite-volume advection (`structured_advection.hpp`, `positive_advection_v02.hpp`, `p3_compact_monotone_fv_v01.hpp`);
  - **Strang splitting** (`ion_strang_v02.hpp`) + **positive midpoint** integration (`positive_midpoint_v02.hpp`, `structured_midpoint.hpp`) + adaptive tail step ramp;
  - Built-in header-only **`PocketFFT`** (`pocketfft_double_v01.h`, enabled via `-DP1_V2B_FFT_BACKEND=2`);
  - Zero-dust threshold `1e-22 * total / n` preserving charge conservation without denormal slowdowns.

---

## 2. Source Inventory / 源码文件说明

| File(s) in `micro/source/` | Role |
| :--- | :--- |
| `sgrp_fast_cli_v01.cpp` | Standalone CLI entry point and JSON case runner |
| `sgrp_fast_engine_v01.cpp`, `r09_engine_full_tensor_methods.inc` | Core 3D coupled avalanche + ion transport driver |
| `electron_population_v01.{hpp,cpp}`, `electron_math_v01.{hpp,cpp}` | Electron multiplication, attachment, drift & diffusion |
| `grid_deposition_v01.{hpp,cpp}` | Particle-to-grid charge deposition |
| `ion_fv_transport_v01.{hpp,cpp}`, `ion_fv_transport_gold_v01.cpp`, `xyz_full_tensor_transport_v01.{hpp,cpp}` | Finite-volume ion transport & full-tensor verification path |
| `pocketfft_double_v01.h` | Self-contained double-precision PocketFFT header |
| `p1_numeric_core_v03.cpp`, `p1_engine_abi_draft_v03.hpp` | Core numerics and ABI definitions |
| `build_avalanche_3d_v2.py` | CEE reproducible build & ISA disassembly audit script |

---

## 3. Building & Running / 编译与运行

### A. Portable Standalone Linux Build (Any x86-64 Workstation / HPC)

Install standard dependencies (`g++` ≥ 8, `libfftw3-dev`, `libjson-c-dev`, `libssl-dev`), then compile:

```bash
cd micro/source
mkdir -p ../bin

# AVX2 + FMA (recommended for modern x86-64 CPUs)
g++ -std=c++17 -O3 -msse2 -mfpmath=sse -mavx2 -mfma -ffp-contract=fast \
    -fno-fast-math -pthread -DP1_V2B_FFT_BACKEND=2 -I. \
    p1_numeric_core_v03.cpp electron_math_v01.cpp electron_population_v01.cpp \
    grid_deposition_v01.cpp ion_policy_ruling01_v01.cpp ion_fv_transport_v01.cpp \
    ion_fv_transport_gold_v01.cpp xyz_full_tensor_transport_v01.cpp \
    sgrp_fast_engine_v01.cpp sgrp_fast_cli_v01.cpp \
    -lfftw3 -ljson-c -lcrypto -o ../bin/avalanche_3d_v2
```

- **AVX-512 CPUs** (Skylake-X / Cascade Lake / Ice Lake+): add `-mavx512f -mavx512dq -mavx512bw -mavx512vl` alongside `-mavx2 -mfma -ffp-contract=fast`.
- **SSE2-only fallback**: omit `-mavx2 -mfma` and replace `-ffp-contract=fast` with `-ffp-contract=off`.
- **Numerical hygiene**: keep `-fno-fast-math -msse2 -mfpmath=sse` to guarantee zero x87 instructions and IEEE-754 deterministic stability.

Run the compiled binary:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_DYNAMIC=FALSE
./micro/bin/avalanche_3d_v2 --help
```

### B. CEE Cluster Sealed-Release Verification Mode

On the CEE cluster with the sealed ELF binary present under `bin/avalanche_3d_v2`:

```bash
/usr/bin/python3 -E -S -B micro/launch.py info
/usr/bin/python3 -E -S -B micro/launch.py verify
/usr/bin/python3 -E -S -B micro/launch.py run --output /path/to/empty_case_dir [NATIVE_OPTIONS]
```

---

## 4. Audited Performance & Accuracy Benchmarks / 独立审计基准

Archived verbatim in [`micro/benchmarks/AVALANCHE_3D_V2C_COMPARISON.csv`](../micro/benchmarks/AVALANCHE_3D_V2C_COMPARISON.csv) and [`micro/benchmarks/BUILD_AND_ISA_V2C.json`](../micro/benchmarks/BUILD_AND_ISA_V2C.json) (Work F independent audit `PASS`):

- **Binary & ISA Audit (`v2c` AVX-512)**: `190,400` decoded instructions, `4,163` FMA, `14,910` EVEX, **`0` x87**, **`0` unknown**, **`0` long-double symbols**.
- **5 Heavy Operating-Point Speedup & Accuracy**:
  - Speedup: **`12.12×`** vs. `v02` baseline / **`9.01×`** vs. reference `44c30914`
  - Maximum induced charge deviation: **`max |ΔQ| = 0.033%`**
  - Maximum radial profile deviation: **`max |ΔR| = 0.077%`**
  - Timing deviation: **`≤ 66 ps`** across full heavy-tail regimes
  - Extrapolated full `6,192`-event 3D microscopic library runtime: **`~263` core-hours** (down from >3,000 core-hours).
