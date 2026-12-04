# Multi-Scale Architecture & Engineering Contracts / 多尺度架构与工程约定

## 1. Physical Baseline & Units / 物理基准口径与单位

All three scales in **OpenMRPC** share a unified physical convention anchored to CEE-iTOF MRPC prototypes:

| Quantity | Canonical Value / Convention | Notes |
| :--- | :--- | :--- |
| **Gas Mixture** | `90% R134a / 5% SF6 / 5% iC4H10` | `293.15 K`, `760 Torr` |
| **6-Gap Count-Rate Benchmark (`micro/` & `macro/`)** | `6` gas gaps, symmetric dual-side readout, `20×20 mm` (local) & `200×200 mm` (large-area), `100 kHz/cm²` | Bulk neutralization (not surface-only collection); ion collection completion ≠ electrode recovery completion |
| **4-Stack Readout Benchmark (`readout/`)** | `4 × 6 = 24` gas gaps, `28` float-glass plates (`0.55 mm`, $\varepsilon_r = 5.5$), `8` graphite layers (`1–10 MΩ/□`), `5` PCBs (outer `4.0 mm` thickened, inner `1.2 mm`), `9` strips (`7 mm` width / `3 mm` gap / `10 mm` pitch / `420 mm` length / `98 mm` glass width) | Vertical-pin differential fused readout (`PCB 0,2,4 → +`, `PCB 1,3 → -`), narrow cosmic trigger telescope (`z ∈ [50, 370] mm`, `x ∈ [5.5, 92.5] mm`) |
| **Resistivity Units** | `1e12 Ω·cm = 1e10 Ω·m` | Macro scans cover 5 decades: `10⁵, 10⁶, 10⁷, 10⁸, 10⁹, 10¹⁰ Ω·m` |
| **Graphite Surface Resistance** | `1 MΩ/□` (nominal) | Becomes the dominant lateral RC drop (`61.8%`) when glass drops to `10⁶ Ω·m` |
| **Out-of-Domain Queries** | **Explicitly rejected** | Never silently return zero, mirror, or clamp to minimum |

---

## 2. Scale-to-Scale Coupling / 三尺度耦合接口

1. **Micro → Macro (`micro/` → `macro/`)**:
   - `avalanche_3d_v2` computes full 3D self-consistent electron avalanches with space-charge Poisson fields and positive/negative ion transport over the gas gap, producing induced current waveforms $I_{\text{ind}}(t)$, total deposited gap charge $Q_{\text{gap}}$, and spatial charge profiles across a grid of operating electric fields $E_{\text{gap}}$.
   - Macro-scale runs consume a precomputed microscopic avalanche library (`6,192`-record 3D library + `WORLD369.tsv` indexing in production) and look up/deposit charge according to the local instantaneous gap field $E(x, y, t)$.
2. **Macro → Readout (`macro/` → `readout/`)**:
   - `p2c_large_v3` tracks the 2D spatiotemporal voltage drop $\Delta V(x, y, t)$ across every resistive glass plate and high-resistance graphite layer under uniform or spatially graded high-rate beams (e.g., `200×200 mm` `JAM2` diagonal gradient, `80M` MIPs, plus `20 s` beam-off recovery).
   - Local gap fields and single-donor avalanche draws feed directly into signal induction (`signals_v2` in `macro/runtime/signals_v2.py` for 6-gap large-area geometries, or `readout/` for 4-stack 24-gap multi-conductor readout).
3. **Micro → Readout (`micro/` → `readout/`)**:
   - `readout/legacy_v2/` injects microscopic avalanche waveforms into a **45-conductor** (9 strips × 5 PCBs) coupled multi-conductor transmission line (MTL) with edge-aligned variational Galerkin Schur boundaries, Riegler frequency-dependent graphite shielding, causal `35 µm` copper skin-effect impedance, and 3D inclined cosmic tracks ($\theta \le 30^\circ$).
   - `readout/electronics_lu_nino.py` and `readout/tune_v3.py` then apply the experimentally anchored nonlinear NINO front-end (`Z_in(V; R_ext)`, causal bilinear `L_pin/C_pad`, log TOT without artificial window censoring) and perform `max_tot` strip selection + adaptive-bin CDF slewing calibration.

---

## 3. Core Engineering Invariants / 核心工程不变量

- **Deterministic Single-Thread HPC Scaling**:
  All production runs enforce `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`, `OMP_DYNAMIC=FALSE`, and `--no-requeue` on homogeneous compute nodes.
- **Strict `ctypes.PyDLL` ABI Binding**:
  Whenever Python invokes native C++ shared libraries (`macro/bin/libp2c_large_v3_s2b.so`), `ctypes.PyDLL` (NOT `CDLL`) is required to maintain CPython GIL callback safety.
- **Causality & Passivity Gates**:
  - Copper skin-effect impedance (`readout/legacy_v2/copper.py`): verified causal via contour integration (`< 1e-15` pre-trigger leakage).
  - Interconnect `L_pin / C_pad` filter (`readout/electronics_lu_nino.py`): exact bilinear transposed direct-form II IIR recursion (zero circular FFT wraparound; verified zero pre-trigger energy `< 1e-12` and unity DC gain `< 1e-10`).
  - Two-pole NINO shaper (`readout/electronics_lp2.py`): exact held-bin triangular recurrence (zero circular convolution).
- **Independent Read-Only Audit Separation (Work F)**:
  Every sealed engine release (`micro/`, `macro/`, `readout/`) passed an independent read-only audit that imports **zero** production solver modules; author-side manifests always leave `independent_audit_receipt = null`.
- **Standalone vs. CEE Cluster Modes**:
  - The sealed `launch.py` and `build_*.py` scripts inside `micro/`, `macro/`, and `readout/` preserve exact CEE cluster SHA256 provenance pins (Python `3.6.8 -E -S -B`, `/public/software/...`).
  - On any external Linux/macOS/Windows workstation, use the portable `g++` commands and direct Python API imports documented in each module manual.
