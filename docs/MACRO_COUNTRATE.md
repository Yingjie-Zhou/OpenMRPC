# Macro-Scale Manual: Large-Area High-Count-Rate Field Collapse & Recovery (`macro/`)

**宏观大面积高计数率电场压降与恢复模块使用手册（封版引擎：`p2c_large_v3` / `S2b`）**

---

## 1. Physics & Architecture / 物理模型与架构

`macro/` simulates tens of millions of consecutive MIP hits (`80,000,000` MIPs over `2.0 s` beam-on + `20 s` beam-off recovery) across a **`200 × 200 mm`** 6-gap MRPC detector with spatially resolved resistive glass electrodes and high-resistance graphite layers:

- **Physical Fidelity**:
  - Covers **5 decades of glass bulk resistivity** (`10⁵–10¹⁰ Ω·m`) plus explicit `1 MΩ/□` graphite lateral sheet resistance;
  - Solves coupled multi-layer 2D RC/modal relaxation using **Makhoul half-size DCT/FFTW3f** (`source/fft_adapter.cpp`) with epoch-batched pending-event scheduling (`native/epoch_pending.cpp`, `native/epoch_grid.cpp`);
  - Supports uniform illumination as well as strongly non-uniform beam profiles (e.g., `JAM2` diagonal flux gradient, localized spot beams, and beam-on → beam-off recovery).
- **`S2b` High-Performance Optimizations (`p2c_large_v3` vs `v2`)**:
  - `CompactMode` + FP32 deposition / L1 `mix_stamp_range` stamping (`native/local_response.cpp`);
  - Single-precision `FFTW3f` Makhoul spectral relaxation (`-DP2C_USE_FFTW3F=1`);
  - Backward-compatible dual-version segment tail reader (`0x31` / `0x32` checkpoints in `runtime/checkpoint.py`);
  - Single-donor `signals_v2` readout evaluator (`runtime/signals_v2.py`) across 5 readout geometries (`strip_1mm`, `strip_7mm`, `pad`, `R1`, `R2`).

---

## 2. Source & Runtime Inventory / 源码与运行时目录

| Path in `macro/` | Role |
| :--- | :--- |
| `source/native/engine.{h,cpp}` | Top-level C++17 `p2c_engine_*` C ABI implementation |
| `source/native/epoch_grid.{h,cpp}`, `epoch_pending.{h,cpp}`, `epoch_data.inc`, `epoch_methods.inc` | Epoch-batched spatiotemporal event queue & 2D grid updates |
| `source/native/prepared_layered.{h,cpp}`, `layered_solver.{h,cpp}` | Multi-layer glass + graphite spectral relaxation solver |
| `source/native/local_response.{h,cpp}` | Local charge stamping (`CompactMode` / FP32 L1 stamp) & field query |
| `source/native/records.{h,cpp}` | Binary checkpoint & event record serialization |
| `source/fft_adapter.{hpp,cpp}` | `FFTW3f` Makhoul transform adapter |
| `source/build_p2c_large_v3.py` | CEE reproducible DSO build & ISA audit script |
| `runtime/engine.py`, `production.py`, `execution.py` | Python orchestration, `ctypes.PyDLL` loader & Slurm execution |
| `runtime/cases.json` | Canonical physics benchmark cases (`R1_v3`, `U6D_v3`, `G8S_v3`, `G10S_v3`) |
| `runtime/checkpoint.py`, `records.py`, `telemetry.py` | Atomic 9-step commit checkpoints (`< 4,000,000 B` chunks) & telemetry |
| `runtime/signals_v2.py` | Downstream 6-gap signal & timing resolution evaluation |

---

## 3. Building & C ABI Interface / 编译与 C ABI 接口

### A. Portable Standalone Linux Build

Requires `g++` (C++17 + OpenMP) and `libfftw3f-dev` (single-precision FFTW3):

```bash
cd macro/source
mkdir -p ../bin

# AVX2 + FMA build (replace -mavx2 -mfma -ffp-contract=fast with -ffp-contract=off for SSE2,
# or add -mavx512f -mavx512dq -mavx512vl -mavx512bw on AVX-512 CPUs)
g++ -std=c++17 -O3 -mavx2 -mfma -ffp-contract=fast -msse2 -mfpmath=sse \
    -fno-fast-math -fopenmp -fPIC -shared -DP2C_EPOCH_BATCHED -DP2C_USE_FFTW3F=1 \
    -Wall -Wextra -Werror -I. \
    native/engine.cpp native/epoch_pending.cpp native/epoch_grid.cpp \
    native/prepared_layered.cpp native/local_response.cpp native/records.cpp \
    fft_adapter.cpp -lfftw3f -o ../bin/libp2c_large_v3_s2b.so
```

### B. Exported 15-Symbol C ABI

Always load the DSO via **`ctypes.PyDLL`** (not `ctypes.CDLL`) to keep CPython GIL callbacks safe:

```python
import ctypes as ct
lib = ct.PyDLL("macro/bin/libp2c_large_v3_s2b.so")
```

Exported symbols:
- Lifecycle & errors: `p2c_engine_create_epoch`, `p2c_engine_destroy`, `p2c_engine_error`
- Time stepping & recovery: `p2c_engine_event`, `p2c_engine_advance`, `p2c_engine_recover_to`
- Checkpointing: `p2c_engine_save`, `p2c_engine_restore`
- Observables & diagnostics: `p2c_engine_measure`, `p2c_engine_contact_count`, `p2c_engine_charges`, `p2c_engine_query`, `p2c_engine_strip_profile`, `p2c_engine_face_charges`, `p2c_engine_reservoir_info`

### C. CEE Cluster Sealed-Release Invocation

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
/usr/bin/python3 -E -S -B macro/launch.py info
/usr/bin/python3 -E -S -B macro/launch.py verify
# Production run requires a signed run-control JSON bound to release_manifest.json:
/usr/bin/python3 -E -S -B macro/launch.py run --control /path/to/run_control.json --control-sha256 <sha256>
```

---

## 4. Audited Performance & Flagship Physics Findings / 独立审计基准与核心物理结论

Full verification logs live in [`macro/benchmarks/`](../macro/benchmarks/).

### `p2c_large_v3` (`S2b`) vs `p2c_large_v2` Equivalence (`4 × 80M` MIPs, Work F PASS)
- **Wall-clock speedup**: **`2.112×`** (saved `158.86` core-hours across the 4-case 80M benchmark)
- **Memory & storage savings**: Peak RSS **`-36.8%`**, checkpoint size **`-45.8%`**
- **Numerical equivalence across all 5 readout geometries**: efficiency difference **`≤ 0.020 pp`**, timing resolution difference **`≤ 0.143 ps`**
- **ISA audit**: `81,919` decoded instructions, `1,110` FMA, **`0` x87 / `0` unknown / `0` gather**

### Flagship `10 × 80M` MIPs (`8.00 × 10⁸` MIPs, `0` OOD) Physics Baseline
- **5-Decade Steady-State Field Collapse** (`10¹⁰ → 10⁶ Ω·m`): `-264.88 / -88.07 / -12.88 / -1.55 / -0.36 V`
- **Optimal Resistivity Sweet Spot at `10⁸ Ω·m`**:
  - `strip_1mm`: **`91.05%`** efficiency, **`26.71 ps`** timing resolution;
  - `JAM2` diagonal gradient (`4.84×` flux ratio): stays nearly flat (`91.47% → 90.34%`), whereas `10¹⁰ Ω·m` collapses sharply (`71.01% → 52.75%`, corner `47.65%`).
- **Graphite-Layer Dominance Crossover**: At `10⁶ Ω·m` low-resistivity glass, the `1 MΩ/□` graphite layer accounts for **`61.8%`** of the total voltage drop.
- **20 s Beam-Off Recovery**: Floating internal glass plates retain a permanent unipolar residual bias (`0.403 V` at `10⁸ Ω·m`) after ion collection finishes.
- **20 mm Equivalence Cross-Check**: `R1 / R2` timing resolutions (`49.25 / 49.64 ps`) agree closely with local P2-L (`49.27 ps`).
