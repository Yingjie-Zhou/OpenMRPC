# OpenMRPC

**A First-Principles Multi-Scale Simulation Suite for Multi-Gap Resistive Plate Chambers (MRPC)**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Language](https://img.shields.io/badge/C%2B%2B17%20%7C%20Python%203-00599C.svg)](#repository-structure)
[![AI Ready](https://img.shields.io/badge/AI--Agent%20Ready-AI__MANUAL.md-8A2BE2.svg)](AI_MANUAL.md)
[![Docs](https://img.shields.io/badge/Docs-English%20%7C%20%E4%B8%AD%E6%96%87-brightgreen.svg)](README_CN.md)

**[English](README.md) | [简体中文](README_CN.md) | [Zero-Context AI Manual](AI_MANUAL.md)**

> **OpenMRPC** is a clean, modular, first-principles multi-scale simulation framework for high-rate and multi-stack MRPC/RPC timing detectors (developed and benchmarked against the CEE-iTOF 6-gap and 4-stack 24-gap MRPC prototypes). It spans **three coupled physical scales**—from 3D self-consistent avalanche & ion transport, through large-area 2D resistive-plate count-rate field collapse & recovery, to 45-conductor electromagnetic transmission-line readout and experimentally anchored nonlinear NINO front-end electronics.
>
> **New in v2.0 ([`portable/`](portable/) & [`AI_MANUAL.md`](AI_MANUAL.md))**:
> - **Zero-Context AI-Agent-Ready Generic Linux Suite (`mrpcsim_portable_v1`, Rev.4)**: Self-contained `105`-file portable bundle combining **`avalanche_3d_v3`** (arbitrary gap/glass thickness, asymmetric resistive plates & single/double-sided `metal_dirichlet` electrodes, 2D `V × θ` grid sweep with cross-voltage TrackHeed primary reuse, atomic `K`-event checkpointing + `--resume`, header-only PocketFFT with **zero external C++ libraries**) and **`signals_v3_4stack`** (`v3_2` 5-module generic detector config + `0.15/0.57 mm` hardware alignment + `0°–30°` oblique source contract + `2.09×` zero-physical-risk optimization + `20 ns` Bromwich valid window). Verified across 3 Linux toolchains (`GCC 7.5 AVX2`, `GCC 8.5 AVX-512`, `Clang 17 SSE2`, `Python 3.6–3.12`) and 3 rounds of blind zero-context AI deployment testing!
>
> *(For the earlier Garfield++/ROOT single-avalanche toolkit, see the separate legacy repository [`Yingjie-Zhou/MRPCSim`](https://github.com/Yingjie-Zhou/MRPCSim).)*

---

## Key Capabilities & Multi-Scale Architecture

```mermaid
flowchart LR
    A["1. Micro-Scale (micro/)<br/>avalanche_3d_v2 (C++17)<br/>3D Self-Consistent Avalanche,<br/>Space-Charge & Ion Transport<br/>12.1x speedup (PocketFFT)"]
    B["2. Macro-Scale (macro/)<br/>p2c_large_v3 (C++17 + Python)<br/>200x200 mm High-Rate 2D Field<br/>Collapse & Recovery (80M MIPs)<br/>2.11x speedup (AVX2/512 + FFTW3f)"]
    C["3. Readout-Scale (readout/)<br/>signals_v3_4stack_v3_1 (Python)<br/>45-Conductor 4-Stack EM/Riegler/MTL,<br/>Causal Cu Skin, 3D Tracks &<br/>Nonlinear Lu-NINO + Adaptive Slewing"]
    A -- "Microscopic charge &<br/>waveform library" --> B
    B -- "Local electric field E(x,y,t)<br/>& space-charge history" --> C
    A -- "Induced current waveforms" --> C
```

| Scale & Directory | Sealed / Verified Engine ID | Primary Physics & Numerics | Audited Benchmark Highlight | Detailed Manual |
| :--- | :--- | :--- | :--- | :--- |
| **[`portable/`](portable/)** *(v2.0 Recommended)* | `mrpcsim_portable_v1` (`avalanche_3d_v3` + `signals_v3_4stack` v3.2/v3.3) | Generic x86-64 Linux self-contained suite with **zero external C++ deps** (header-only PocketFFT), arbitrary gap/asymmetric/metal-Dirichlet 3D avalanche (`V × θ` grid, `K`-checkpoint/`--resume`), 5-module generic MRPC/RPC config, `0°–30°` oblique source contract, `2.09×` zero-risk wave engine & AI-agent JSON CLI | End-to-end `quickstart` **`29–51 s`** across `GCC 7.5/8.5` & `Clang 17` (`Python 3.6–3.12`); `0.15/0.57 mm` dual-board `200 Ω` **`42.20 / 43.40 ps`** vs lab **`42.10 / 43.05 ps`**; `0°–30°` `7×1,000` oblique library + 3-arm readout benchmark | [AI_MANUAL.md](AI_MANUAL.md) / [portable/AI_MANUAL.md](portable/AI_MANUAL.md) |
| **[`micro/`](micro/)** *(v1.0 Snapshot)* | `avalanche_3d_v2` (`v2c`) | 3D coupled electron avalanche + space-charge Poisson + finite-volume MUSCL/Strang/Midpoint ion transport (`N=1`), header-only `PocketFFT` | **`12.12×`** vs `v02` / **`9.01×`** vs reference (`max \|ΔQ\| = 0.033%`, `\|ΔR\| = 0.077%`) | [docs/MICRO_AVALANCHE.md](docs/MICRO_AVALANCHE.md) |
| **[`macro/`](macro/)** | `p2c_large_v3` (`S2b`) | Large-area `200×200 mm` resistive-glass + `1 MΩ/□` graphite-layer 2D RC/modal field collapse (`10⁵–10¹⁰ Ω·m`), beam-on transient & 20 s recovery, `FFTW3f` Makhoul | **`2.112×`** vs `v2` on `4×80M` MIPs (`-36.8%` RSS, `-45.8%` checkpoint, diff `≤ 0.020 pp / ≤ 0.143 ps`); identifies **`10⁸ Ω·m`** optimal sweet spot (`91.05% / 26.71 ps`) | [docs/MACRO_COUNTRATE.md](docs/MACRO_COUNTRATE.md) |
| **[`readout/`](readout/)** *(v1.0 Snapshot)* | `signals_v3_4stack_v3_1` | 4-Stack 24-gap 5-PCB **45-conductor** edge-aligned Galerkin EM + Riegler graphite shielding + causal `35 µm` Cu skin impedance + 3D inclined tracks (`θ ≤ 30°`) + Lu-thesis nonlinear NINO (`Z_in(V; R_ext)`, `L_pin/C_pad`, log TOT, uncensored digital width) + `max_tot` & adaptive CDF slewing | Zero-free-parameter match to lab TDR **`30.8 Ω`**, **`1.581×10⁸ m/s`**, **`200 Ω`** global optimum (`33.06 ps`), **`R_ext 28→50 Ω` `2.53×`** degradation (`33.06→83.78 ps`), and **`max_tot` > `earliest`** (`33.06 vs 34.03 ps`) | [docs/READOUT_4STACK_NINO.md](docs/READOUT_4STACK_NINO.md) |

---

## Visual Highlights

| Oblique `0°–30°` Single-Gap 3D Avalanche (`7×1,000`, `1900 V`) | `0°–30°` 4-Stack 24-Gap Three-Arm Readout Benchmark (`v3.3`) |
| :---: | :---: |
| ![Oblique Single Gap 0-30](docs/figures/fig_oblique_single_gap_1900v_0to30deg.png) | ![Oblique 4-Stack Benchmark](docs/figures/fig_oblique_signals_v3_0to30deg_benchmark.png) |
| **Hardware-Aligned `v3.2` vs Real Lab 4-Resistor Benchmark** | **Macro-Scale 5-Decade Scaling (`10⁵–10¹⁰ Ω·m`)** |
| ![Phase 1E Lab Benchmark](docs/figures/fig_phase1e_sim_vs_lab_4r_benchmark.png) | ![5-Decade Scaling](docs/figures/fig_macro_5decade_scaling.png) |
| **`200×200 mm` `JAM2` 2D Field Maps** | **4-Stack 24-Gap 10 ps Reflection Waveforms** |
| ![JAM2 2D Maps](docs/figures/fig_macro_jam2_2d_maps.png) | ![4-Stack Waveforms](docs/figures/fig_readout_4stack_waveforms.png) |

---

## Repository Structure

```text
OpenMRPC/
├── README.md                          # This file (English)
├── README_CN.md                       # 简体中文完整说明
├── AI_MANUAL.md                       # Zero-context AI agent entrypoint
├── LICENSE                            # MIT License
├── portable/                          # v2.0 Self-contained Linux & AI-ready suite (105 files, SHA-pinned)
│   ├── AI_MANUAL.md                   # Complete AI operations manual
│   ├── AGENT_MANIFEST.json            # Machine-readable CLI & exit-code manifest
│   ├── BUNDLE_MANIFEST.json           # 104-file SHA256 integrity manifest
│   ├── launch.py                      # Unified CLI: doctor | deploy | quickstart | verify | schema | presets
│   ├── avalanche_3d_v3/               # Configurable 3D avalanche suite (arbitrary gap/asymmetric/metal/V×θ)
│   └── signals_v3_4stack/             # Generic 5-module MRPC/RPC config + oblique + 2.09x zero-risk engine
├── docs/
│   ├── ARCHITECTURE.md                # Multi-scale coupling, units, ABI & data contracts
│   ├── MICRO_AVALANCHE.md             # micro/ build, CLI & algorithm manual
│   ├── MACRO_COUNTRATE.md             # macro/ build, C ABI, cases.json & physics manual
│   ├── READOUT_4STACK_NINO.md         # readout/ EM/MTL, Lu-NINO front-end & tuner manual
│   ├── BENCHMARKS_AND_BOUNDARIES.md   # Full audited benchmarks & scientific honesty boundaries
│   └── figures/                       # Publication-grade benchmark figures
├── micro/                             # Sealed avalanche_3d_v2 (v2c) C++17 source & benchmarks
│   ├── launch.py
│   ├── release_manifest.json
│   ├── source/                        # C++17 solver, PocketFFT header, build_avalanche_3d_v2.py
│   └── benchmarks/                    # Audited speedup/accuracy CSV & JSON
├── macro/                             # Sealed p2c_large_v3 (S2b) C++17 + Python runtime & benchmarks
│   ├── launch.py
│   ├── release_manifest.json
│   ├── runtime/                       # Python orchestrator, cases.json, checkpoint, signals_v2
│   ├── source/                        # C++17 S2b engine, FFTW3f Makhoul adapter, build_p2c_large_v3.py
│   └── benchmarks/                    # 4x80M equivalence & Work F audit artifacts
└── readout/                           # Sealed signals_v3_4stack_v3_1 Python EM/MTL + Lu-NINO suite
    ├── launch.py
    ├── electronics_lu_nino.py         # Nonlinear Z_in(V; R_ext), causal L/C, log TOT (uncensored)
    ├── electronics_lp2.py             # Exact causal 2-pole unipolar NINO shaper
    ├── tune_v3.py                     # max_tot strip selection + adaptive CDF slewing + 2D residual decomp
    ├── test_electronics_lu_nino.py    # Self-contained unit tests
    ├── legacy_v2/                     # Full Stage-1 45-conductor EM/Riegler/MTL + copper + 3D tracks
    └── benchmarks/                    # Audited G1-G5 CSV, v3-to-v3.1 comparison & Work F audit
```

> **Clean Source Policy**: Compiled ELF/DSO binaries (`bin/*`, `*.so`) and multi-hundred-MB raw `.npz` waveform libraries are intentionally excluded from git to keep the repository lightweight (~5 MB). Build instructions and data formats are documented below and in `docs/`.

---

## Quick Start

### 0. Recommended v2.0 One-Command Generic Linux Deploy & End-to-End Quickstart (`portable/`)

Works on any standard `x86_64` Linux machine (`g++ >= 7` or `clang++ >= 7`, `Python >= 3.6.8`) with **zero external C++ libraries** (header-only PocketFFT bundled):

```bash
cd portable
python3 -B launch.py doctor --json
python3 -B launch.py deploy --create-venv /tmp/openmrpc_venv --build-dir /tmp/openmrpc_build --json
/tmp/openmrpc_venv/bin/python -B launch.py quickstart \
    --build-dir /tmp/openmrpc_build --output /tmp/openmrpc_runs/quickstart --json
/tmp/openmrpc_venv/bin/python -B launch.py verify \
    --build-dir /tmp/openmrpc_build --quickstart-output /tmp/openmrpc_runs/quickstart --json
```

See [`AI_MANUAL.md`](AI_MANUAL.md) and [`portable/AI_MANUAL.md`](portable/AI_MANUAL.md) for custom `avalanche_3d_v3` (`V × θ` grids, asymmetric plates, `metal_dirichlet` electrodes) and `signals_v3_4stack` workflows.

### Prerequisites (Legacy `micro/` & `macro/` Standalone Builds)
- **OS**: Linux (x86-64 recommended for `micro/` and `macro/`; `readout/` is pure Python and runs on Linux, macOS, and Windows).
- **C++ Toolchain** (for `micro/` and `macro/`): `g++` with C++17 + OpenMP support, `libfftw3` (`double` for `micro/`) & `libfftw3f` (`float` for `macro/`), `libjson-c`, `libcrypto` (OpenSSL).
- **Python**: Python `3.6.8+` with `numpy >= 1.19` and `scipy`.

### 1. Build & Run Micro-Scale 3D Avalanche (`micro/`)

Portable standalone Linux build (using header-only `PocketFFT`, AVX2+FMA; replace `-mavx2 -mfma -ffp-contract=fast` with `-ffp-contract=off` for SSE2-only CPUs or add `-mavx512f -mavx512dq -mavx512bw -mavx512vl` on AVX-512 CPUs):

```bash
cd micro/source
mkdir -p ../bin
g++ -std=c++17 -O3 -msse2 -mfpmath=sse -mavx2 -mfma -ffp-contract=fast \
    -fno-fast-math -pthread -DP1_V2B_FFT_BACKEND=2 -I. \
    p1_numeric_core_v03.cpp electron_math_v01.cpp electron_population_v01.cpp \
    grid_deposition_v01.cpp ion_policy_ruling01_v01.cpp ion_fv_transport_v01.cpp \
    ion_fv_transport_gold_v01.cpp xyz_full_tensor_transport_v01.cpp \
    sgrp_fast_engine_v01.cpp sgrp_fast_cli_v01.cpp \
    -lfftw3 -ljson-c -lcrypto -o ../bin/avalanche_3d_v2

../bin/avalanche_3d_v2 --help
```

See [docs/MICRO_AVALANCHE.md](docs/MICRO_AVALANCHE.md) for full physics options and CEE reproducible manifest verification.

### 2. Build Macro-Scale Count-Rate Native Library (`macro/`)

Portable standalone Linux build of the `S2b` shared library (`libp2c_large_v3_s2b.so`):

```bash
cd macro/source
mkdir -p ../bin
g++ -std=c++17 -O3 -mavx2 -mfma -ffp-contract=fast -msse2 -mfpmath=sse \
    -fno-fast-math -fopenmp -fPIC -shared -DP2C_EPOCH_BATCHED -DP2C_USE_FFTW3F=1 \
    -Wall -Wextra -Werror -I. \
    native/engine.cpp native/epoch_pending.cpp native/epoch_grid.cpp \
    native/prepared_layered.cpp native/local_response.cpp native/records.cpp \
    fft_adapter.cpp -lfftw3f -o ../bin/libp2c_large_v3_s2b.so
```

> **Important ABI Note**: Always load `libp2c_large_v3_s2b.so` with `ctypes.PyDLL` (not `CDLL`) when using Python callbacks, and pin single-threaded BLAS/OpenMP (`OMP_NUM_THREADS=1`) for deterministic per-core Slurm scaling. See [docs/MACRO_COUNTRATE.md](docs/MACRO_COUNTRATE.md) for the complete C ABI, `cases.json` format, and 80M-MIP production workflow.

### 3. Run Readout-Scale 4-Stack EM/MTL & Lu-NINO Front-End (`readout/`)

**Pure Python (`numpy` + `scipy`) — no C++ compilation required!**

```bash
# Run the Lu-NINO front-end & adaptive-slewing unit check directly via Python API:
python3 -c "
import sys, numpy as np
sys.path.insert(0, 'readout')
import electronics_lu_nino as lu, tune_v3

# 1. Lu Fig. 3.23 amplitude-dependent differential Z_in(V; R_ext)
print('Z_in_diff(20..200 mV, Rext=28 Ohm):', lu.zin_diff_ohm([20, 80, 200], 28.0))
print('Z_in_diff(20..200 mV, Rext=50 Ohm):', lu.zin_diff_ohm([20, 80, 200], 50.0))

# 2. Lu Fig. 6.4 threshold calibration & Fig. 6.14 log TOT
print('Q_th(130 mV DAC) [fC]:', lu.q_th_fC(130.0))
print('TOT_single(200, 400, 1200 fC) [ns]:', lu.base_tot_ns([200, 400, 1200]))

# 3. Verify max_tot strip selection & adaptive CDF-rank slewing
print('tune_v3 selftest:', tune_v3.selftest(np))
"

# CLI usage on 25-ps cached 9-strip waveforms (.npz shards):
python3 readout/launch.py tune-v3 /path/to/r_200/*.npz \
    --rext-ohm 28.0 --amp-scale 20.0 \
    --l-pin-nh 0.0 --c-pad-pf 0.0 \
    --threshold-ua 22.0 --noise-ua 4.5 --tau-ns 0.75 --jitter-ps 6.5 \
    --strip-select max_tot --tot-mode lu_saturation \
    --json-out summary_r200.json
```

See [docs/READOUT_4STACK_NINO.md](docs/READOUT_4STACK_NINO.md) for the complete Stage-1 45-conductor EM/Riegler/MTL solver, Stage-2 Lu-NINO parameters, and `v2` backward-compatibility usage.

---

## Audited Benchmark Summary

### Readout (`signals_v3_4stack_v3_1`, `zx = 3,403` narrow-telescope inclined cosmic tracks, 2-fold time-block CV)

| Group | Configuration (`amp_scale=20, th=22 µA, ns=4.5 µA, τ=0.75 ns, jitter=6.5 ps`) | Efficiency | Mean Cluster | `corr_core σ_t` (ps) | Key Physical Validation |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **G1** | `R_ext = 28 Ω`, `R_match = 43 / 100 / 200 / ∞ Ω` (`L=0, C=0`) | `91.7 / 95.3 / 96.7 / 97.9%` | `1.17–1.38` | `36.07 / 33.23 /` **`33.06`** `/ 34.11` | **`200 Ω` global optimum**; 100% dual-hit TOT retained |
| **G2** | `R_match = 200 Ω`, `R_ext = 20 / 28 / 35 / 50 Ω` | `98.7 → 83.0%` | `1.46 → 1.11` | `26.22 / 33.06 / 41.70 /` **`83.78`** | Reproduces lab **`R_ext 28→50 Ω` `2.53×`** degradation with zero free parameters |
| **G3** | `R_ext = 28 Ω`, `L_pin = 15 nH, C_pad = 3 pF` (`43/100/200/∞ Ω`) | `91.6–98.3%` | `1.17–1.41` | `44.61 / 41.70 /` **`39.78`** `/ 42.45` | **`200 Ω` remains global minimum** under interconnect parasitics |
| **G4** | `R_match = 200 Ω, R_ext = 28 Ω`: **`max_tot`** vs `earliest` | `96.65%` | `1.29` | **`33.06`** vs `34.03` | **`max_tot` outperforms `earliest` by `-0.97 ps`** on identical `3,289` hits |

### Scientific Honesty & Explicit Boundaries

All sealed manifests and benchmark outputs explicitly preserve strict scientific qualification boundaries (see [docs/BENCHMARKS_AND_BOUNDARIES.md](docs/BENCHMARKS_AND_BOUNDARIES.md)):
- `complete_four_canonical_body_reconstruction_qualified = false`
- `physical_universal_accuracy_qualified = false`
- `science_complete = false`
- `r43_lab_anomaly_fully_explained = false`: While the suite accurately reproduces `100 / 200 / 1000 / ∞ Ω` timing, 3D cluster multiplicity, `2.5 ns` multi-reflection TOT structure, `12.5 ns` slewing step, and `R_ext = 28 → 50 Ω` `~2.5×` degradation, smooth passive/nonlinear-`Z_in(V)` front-ends plus `L_pin/C_pad` yield only `+3–6 ps` at `R_match = 43 Ω` vs `200 Ω`—not the full `+21–25 ps` lab degradation observed at `5700–5750 V` (which is **never** hidden behind ad-hoc fudge factors).

---

## Documentation Index

- [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) — Three-scale physics coupling, units, coordinate frames & invariants
- [docs/MICRO_AVALANCHE.md](docs/MICRO_AVALANCHE.md) — `micro/` 3D self-consistent avalanche solver manual
- [docs/MACRO_COUNTRATE.md](docs/MACRO_COUNTRATE.md) — `macro/` large-area high-rate field-collapse solver manual
- [docs/READOUT_4STACK_NINO.md](docs/READOUT_4STACK_NINO.md) — `readout/` 4-Stack EM/MTL & Lu-NINO electronics manual
- [docs/BENCHMARKS_AND_BOUNDARIES.md](docs/BENCHMARKS_AND_BOUNDARIES.md) — Audited benchmarks, lab comparisons & limitations

---

## Citation & References

If you use **OpenMRPC** in academic work, please cite this repository and acknowledge the underlying detector/electronics measurements:
- Yingjie Zhou et al., *OpenMRPC: A First-Principles Multi-Scale Simulation Suite for Multi-Gap Resistive Plate Chambers* (2026), `https://github.com/Yingjie-Zhou/OpenMRPC`.
- W. Riegler, *Extended theorems for signal induction in particle detectors* / resistive-layer signal shielding formalism.
- F. Anghinolfi et al., *NINO: an ultra-fast and low-power front-end amplifier/discriminator ASIC designed for the multigap resistive plate chamber*, Nucl. Instrum. Meth. A **533** (2004) 183–187.
- Jiaming Lu (鲁佳鸣), *Prototype Readout Electronics Study for the Time-of-Flight Detector in CEE* (PhD Thesis, USTC) — source of the digitized NINO $Z_{\text{in}}(V; R_{\text{ext}})$, threshold calibration, intrinsic jitter, and single-pulse logarithmic TOT curves.
