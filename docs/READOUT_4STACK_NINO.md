# Readout-Scale Manual: 4-Stack 45-Conductor EM/MTL & Lu-NINO Front-End (`readout/`)

**读出尺度使用手册：4-Stack 24 气隙 45 导体电磁传输线与鲁佳鸣论文实测 NINO 前端（封版：`signals_v3_4stack_v3_1`）**

---

## 1. Two-Stage Physical Pipeline / 两阶段物理管线

`readout/` is **100% pure Python (`numpy` + `scipy`)** and implements a two-stage first-principles readout model for the **4-Stack (4 × 6 = 24 gas gaps, 5-PCB thickened) CEE-iTOF MRPC**:

### Stage 1: 45-Conductor EM + Riegler Shielding + Causal Copper Skin + 3D Tracks (`readout/legacy_v2/`)
- **Detector Geometry (`em4.py`, `mtl4.py`)**:
  - `9` readout strips (`7 mm` width, `3 mm` gap, `10 mm` pitch, `420 mm` length) × `5` PCBs = **`45` coupled conductors**;
  - Edge-aligned variational Galerkin Schur mixed-boundary solver for capacitance/inductance matrices;
  - Frequency-dependent Riegler resistive graphite shielding (`1–10 MΩ/□`);
  - Vertical-pin differential fused termination (`PCB 0,2,4 → +`, `PCB 1,3 → -`, `24 ps/layer`, `50 Ω` pin segments);
  - **Zero-free-parameter EM benchmarks**: `1 GHz` half-infinite differential impedance **`Z_det = 30.80 + j6.22 Ω`** (matches lab TDR `~30 Ω`), median modal velocity **`1.5813 × 10⁸ m/s`** (matches lab `~1.58 × 10⁸ m/s`), `2.70 ns` midpoint reflection period.
- **Causal `35 µm` Copper Skin-Effect Impedance (`copper.py`)**:
  - Smooth & optional rough electro-deposited (ED, $R_q = 1.5\,\mu\mathrm{m}$) causal skin impedance, verified to `< 7.4e-16` causality residual (`2nd` reflection attenuated by `0.728%` smooth / `0.966%` rough).
- **3D Inclined Cosmic Tracks (`tracks.py`, `inclined.py`)**:
  - Supports vertical ($\theta = 0^\circ$) and 3D inclined cosmic-ray tracks ($\theta \le 30^\circ$), lifting mean cluster size from `1.256 → 1.373` (`c2 = 36.6%` vs. lab `35.3%`).

### Stage 2: Experimentally Anchored Lu-NINO Front-End & Calibration (`readout/electronics_lu_nino.py`, `tune_v3.py`)
Directly digitized from Jiaming Lu's USTC PhD thesis (*CEE 中飞行时间探测器原型电子学研究*) with **zero ad-hoc fit parameters**:

1. **Fig. 3.23 (p. 56) 2D Nonlinear Input Impedance $Z_{\text{in,diff}}(|V|; R_{\text{ext}}) = 2 Z_{\text{in,SE}}(|V|/2; R_{\text{ext}})$**:
   - Bilinear table over `R_ext ∈ [1, 10, 20, 30, 40, 50] Ω` × `V_se ∈ [0, 10, 20, 30, 40, 50, 60, 100] mV` (controlled last-slope extrapolation capped at `300 Ω` SE above `100 mV`; out-of-range `R_ext` explicitly rejected);
   - Vectorized fixed-point port solver converged to relative residual **`< 1e-10`** (`solve_loading()`).
2. **MOSFET Common-Gate $R_{\text{ext}}$ Transconductance Scaling**:
   - $g_{m,\text{rel}} = (28.0 / R_{\text{ext}})^{0.5}$, scaling $\tau_{\text{eff}} = \tau_0 / g_{m,\text{rel}}$ and $\sigma_{I,\text{eff}} = \sigma_{I,0} / \sqrt{g_{m,\text{rel}}}$;
   - Uses exact causal held-bin two-pole shaper `electronics_lp2.lp2` + stationary noise `lp2_unit_noise` (zero circular FFT wraparound).
3. **Optional Causal Bilinear Interconnect Parasitics (`L_pin_nH`, `C_pad_pF`)**:
   - Models vertical-pin / fly-wire series inductance (`L_pin`) and BAV99 ESD / pad shunt capacitance (`C_pad`, ~`2–3 pF`) via exact transposed direct-form II bilinear IIR (`filter_parasitic()`), verified unity DC gain `< 1e-10` and zero pre-trigger leakage `< 1e-12`.
4. **Fig. 6.4 / Fig. 6.13 / Fig. 6.14 Parameterization (Uncensored in `v3.1`)**:
   - Threshold helper: `q_th_fC(v_th_mV) = 6.5 + 0.095 * v_th_mV` (`130 mV ≈ 18.85 fC`);
   - Intrinsic NINO+TDM jitter: `6.5 ps` default;
   - Single-pulse logarithmic TOT saturation (`15–4000 fC → 5.0–15.5 ns`) smoothly merged with multi-reflection analog width (`base_tot_ns(Q_in) + max(0, w_ab - 2.0)`).
   - **`v3.1` Uncensored Digital TOT**: Analytical digital NINO stretcher widths exceeding the `19.975 ns` waveform cache window are **retained** (never dropped to `NaN`); analog right-edge touches (`analog_right_touch_n`) and window overruns (`digital_tot_over_window_n`) are logged purely as diagnostic counters.
5. **Lab-Aligned Reconstruction (`tune_v3.py`)**:
   - Default strip selection: **`max_tot`** (largest dual-end mean TOT, matching real lab `calibrationiTOF4.C`; `--strip-select earliest` kept for ablation);
   - **Adaptive-bin CDF-rank iterative slewing**: `nb = max(5, min(40, N_train // 20))` with minimum `5` events/bin (prevents empty-bin skips on small slices);
   - Built-in contiguous 2-fold time-block CV (`blk1→2`, `blk2→1`), `even→odd` split, `corr(dt, TOT)`, and 2D `(z, TOT)` systematic vs. within-cell random variance decomposition.

---

## 2. CLI Reference & Python API Examples / 命令行与 Python API 示例

### A. Command-Line Interface (`readout/launch.py`)

```bash
# Inspect release metadata & run self-verification
python3 readout/launch.py info
python3 readout/launch.py verify

# Tune one termination (e.g., r_200) from 25-ps v2 waveform shards (.npz)
python3 readout/launch.py tune-v3 /path/to/waveforms_25ps/inclined/r_200/*.npz \
    --rext-ohm 28.0 \
    --amp-scale 20.0 \
    --l-pin-nh 0.0 \
    --c-pad-pf 0.0 \
    --tau-ns 0.75 \
    --threshold-ua 22.0 \
    --noise-ua 4.5 \
    --jitter-ps 6.5 \
    --tot-mode lu_saturation \
    --strip-select max_tot \
    --z-window-mm 320.0 \
    --max-theta-deg 30.0 \
    --json-out out_r200.json

# Legacy v2 linear lp2 mode & strict regression check
python3 readout/launch.py tune-v2 --help
python3 readout/launch.py tune-v2 --regression
```

| Flag | Default | Description |
| :--- | :---: | :--- |
| `--rext-ohm` | `28.0` | NINO external bias resistor `R_ext` (`[1, 50] Ω`, controls $Z_{\text{in}}$ and $g_m$) |
| `--amp-scale` | `20.0` | Explicit gain factor aligning frozen `0.16 mm` library (`~20 fC`) to 24-gap lab scale (`~400 fC`); always recorded in output JSON |
| `--l-pin-nh` | `0.0` | Series interconnect inductance `L_pin` in nH (e.g., `12.0–15.0`) |
| `--c-pad-pf` | `0.0` | Shunt ESD/pad capacitance `C_pad` in pF (e.g., `2.0–3.0`) |
| `--tau-ns` | `0.75` | Nominal 2-pole NINO shaping time constant at `R_ext = 28 Ω` |
| `--threshold-ua` | `22.0` | Comparator current threshold in µA |
| `--noise-ua` | `4.5` | Post-filter RMS current noise at `R_ext = 28 Ω` in µA |
| `--jitter-ps` | `6.5` | Intrinsic per-end NINO+TDM jitter in ps (Lu Fig. 6.13) |
| `--tot-mode` | `lu_saturation` | `lu_saturation` (Lu Fig. 6.14 log TOT) or `linear_stretch` (`v2` constant stretch) |
| `--strip-select` | `max_tot` | `max_tot` (maximum dual-end mean TOT) or `earliest` (earliest arrival) |

### B. Direct Python API Usage (Works on Any Machine Without `.npz` Caches)

```python
import sys
import numpy as np
sys.path.insert(0, "readout")

import electronics_lu_nino as lu
import tune_v3

# Evaluate nonlinear differential Z_in(V; R_ext)
v_diff_mV = np.array([20.0, 60.0, 120.0, 200.0])
print("R_ext=28 Ohm Z_in_diff:", lu.zin_diff_ohm(v_diff_mV, rext_ohm=28.0))
print("R_ext=50 Ohm Z_in_diff:", lu.zin_diff_ohm(v_diff_mV, rext_ohm=50.0))

# Causal interconnect L/C filter check on a synthetic 25-ps pulse
t_ns = np.arange(800) * 0.025
pulse = np.where(t_ns >= 2.0, np.exp(-((t_ns - 2.4) / 0.25) ** 2), 0.0)
filtered = lu.filter_parasitic(pulse, L_pin_nH=15.0, C_pad_pF=3.0, z_eq_nom_ohm=66.7)
print("Pre-trigger max leakage:", float(np.max(np.abs(filtered[t_ns < 2.0]))))

# Run full unit-test self-check on strip selection & adaptive CDF slewing
print("tune_v3 selftest:", tune_v3.selftest(np))
```

---

## 3. Audited `v3.1` Verification Results (`zx = 3,403` Narrow-Telescope Events)

Archived verbatim in [`readout/benchmarks/SUMMARY_V3_1_LU_NINO.csv`](../readout/benchmarks/SUMMARY_V3_1_LU_NINO.csv) and [`readout/benchmarks/V3_TO_V3_1_WINDOW_COMPARISON.csv`](../readout/benchmarks/V3_TO_V3_1_WINDOW_COMPARISON.csv):

| Group | `R_match` | `R_ext` | `L_pin / C_pad` | `strip_select` | `eff` | `cl` | `Q_in` (fC) | `raw → corr` (ps) | `TOT_p50` (ns) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **G1** | `43 Ω` | `28 Ω` | `0 / 0` | `max_tot` | `91.68%` | `1.17` | `167` | `73.8 → 36.07` | `9.55` |
| **G1** | `100 Ω` | `28 Ω` | `0 / 0` | `max_tot` | `95.27%` | `1.25` | `268` | `61.5 → 33.23` | `13.01` |
| **G1** | **`200 Ω`** | `28 Ω` | `0 / 0` | `max_tot` | `96.65%` | `1.29` | `349` | `56.6 →` **`33.06`** | `15.72` |
| **G1** | `∞` | `28 Ω` | `0 / 0` | `max_tot` | `97.88%` | `1.38` | `501` | `51.9 → 34.11` | `20.96` |
| **G2** | `200 Ω` | `20 Ω` | `0 / 0` | `max_tot` | `98.71%` | `1.46` | `412` | `43.5 → 26.22` | `17.30` |
| **G2** | `200 Ω` | `35 Ω` | `0 / 0` | `max_tot` | `93.42%` | `1.22` | `316` | `72.3 → 41.70` | `14.90` |
| **G2** | `200 Ω` | **`50 Ω`** | `0 / 0` | `max_tot` | `83.04%` | `1.11` | `271` | `125.4 →` **`83.78`** | `13.86` |
| **G3** | `43 / 100 /` **`200`** `/ ∞ Ω` | `28 Ω` | `15 nH / 3 pF` | `max_tot` | `91.6–98.3%` | `1.17–1.41` | `174–507` | `44.61 / 41.70 /` **`39.78`** `/ 42.45` | `9.7–21.0` |
| **G4** | `200 Ω` | `28 Ω` | `0 / 0` | `earliest` | `96.65%` | `1.29` | `347` | `55.9 → 34.03` | `15.62` |
