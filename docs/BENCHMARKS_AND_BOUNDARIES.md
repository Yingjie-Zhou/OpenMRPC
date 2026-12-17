# Audited Benchmarks, Lab Validation & Scientific Boundaries

**全量独立审计基准、实验室数据对标与科学诚实边界声明**

---

## 1. Independent Audit Provenance (Work F) / 独立只读审计凭证

All three flagship engines in **OpenMRPC** passed independent read-only audits (`Work F`, zero imports of production execution/solver modules; author-side `independent_audit_receipt` left `null`):

| Engine | Release Directory | Release Manifest SHA256 | Work F Audit SHA256 | Compute Ledger Summary |
| :--- | :--- | :--- | :--- | :--- |
| **`avalanche_3d_v2`** | `micro/` | `ace417f2…` | `18b6f6ff…` | `v2c` (`6314f62a…`), `12.12×` vs `v02` / `9.01×` vs ref |
| **`p2c_large_v3`** | `macro/` | `8c0ed31f…` | `99588260…` (release) / `8e8d316b…` (4×80M) | `S2b` (`847b5d72…`), `2.112×` speedup, `-158.86` core-h saved |
| **`signals_v3_4stack_v3_1`** | `readout/` | `2046fee5…` | `dc5c9de5…` | Single-CPU Slurm `909404` (`287` core-s, `stderr 0 B`, `/tmp` clean) |

---

## 2. Experimental Validation Against Real CEE-iTOF 4-Stack Cosmic Data / 实验室实测对标

Real cosmic-ray validation datasets were acquired on 4-Stack 24-gap 5-PCB CEE-iTOF MRPC prototypes (`±5700 V` batch test `batch_5_6_7_8`, plus `5700 / 5750 / 5850 / 6200 V × 43 / 100 / 200 / 1000 Ω` termination scans with NINO + 25 ps FPGA-TDC):

| Observable | Real Lab Measurement | OpenMRPC (`readout/`) Prediction | Status |
| :--- | :---: | :---: | :---: |
| Strip differential impedance $Z_{\text{det}}$ (TDR) | `~30 Ω` | **`30.80 + j6.22 Ω`** (zero free params) | **Matched** |
| Signal propagation velocity $v$ | `~1.58 × 10⁸ m/s` | **`1.5813 × 10⁸ m/s`** (thickened 5-PCB) | **Matched** |
| Detection efficiency (`5700 V`, `200 Ω`) | `97.67%` (unbiased 3-of-4) | **`96.65% – 97.97%`** | **Matched** |
| Cluster multiplicity (`3D inclined ≤ 30°`) | `c2 = 35.3%`, avalanche `mean_cl ≈ 1.40` | **`c2 = 36.6%`**, `mean_cl = 1.29 – 1.37` | **Matched** |
| Multi-reflection TOT sub-peak spacing & slewing step | `2.50 ns` spacing, `12.5 ns` non-monotonic step | Reproduced by 2-pole NINO + 45-conductor MTL | **Matched** |
| Optimal parallel termination `R_match` | **`200 Ω`** (`35.3 ps`, batch `33.7 ± 1.2 ps`) | **`200 Ω`** (`33.06 ps` bare / `39.78 ps` with `L/C`) | **Matched** |
| `R_ext = 28 Ω → 50 Ω` cold-end tuning | Timing resolution degrades `~2×` | **`33.06 → 83.78 ps` (`2.53×`)** (zero free params) | **Matched** |
| Strip selection (`max_tot` vs `earliest`) | `max_tot` preferred in lab analysis | **`33.06 vs 34.03 ps`** (`-0.97 ps` gain) | **Matched** |
| **`R_match = 43 Ω` anomaly (`5700–5750 V`)** | **`65.0 ps`** (`+21–25 ps` worse than `100/200 Ω`) | **`36.07 ps` (`+3.0 ps`) / `44.61 ps` (`+4.8 ps` with `L/C`)** | **Open / Explicitly Unfitted** |

---

## 3. Explicit Scientific Honesty & Known Limitations / 科学诚实声明与已知局限

In accordance with strict scientific reporting standards, every release manifest and summary JSON preserves these explicit qualification flags:

```json
{
  "complete_four_canonical_body_reconstruction_qualified": false,
  "physical_universal_accuracy_qualified": false,
  "science_complete": false,
  "r43_lab_anomaly_fully_explained": false
}
```

### Specific Known Scope Boundaries
1. **Unexplained `R_match = 43 Ω` Lab Anomaly (`r43_lab_anomaly_fully_explained = false`)**:
   - In real `5700–5750 V` tests, replacing `R_match = 43 Ω` with `200 Ω` on the exact same chambers immediately restored normal timing resolution, while `43 Ω` exhibited `~+21–25 ps` extra spread accompanied by TOT span compression (`2.96 → 1.90 ns`) and a drop in `|corr(dt, ΔTOT)|` (`0.793 → 0.664`).
   - Exhaustive forensics ruled out bad strips, efficiency collapse, multi-strip crosstalk, `(z, TOT)` / `(asym, TOT)` offline calibration interactions (`98.4%` is within-cell random spread), smooth nonlinear $Z_{\text{in}}(V)$, logarithmic TOT saturation, and passive `L_pin/C_pad` parasitics (all combined yield at most `+3–6 ps`).
   - Because all `43 Ω` chambers were reworked to `200 Ω` and delivered (and no sub-nanosecond bench pulser matching MRPC rise time was available), the residual `43 Ω` active-circuit/hardware effect remains open and is **deliberately not fudged** in `OpenMRPC`.
2. **Readout `v3.1` Raw-Waveform Replay Denominator (`full_20000_raw_replayed = false`)**:
   - The `v3.1` Lu-NINO verification matrix (`G1–G5`) replays the exact `5,000` paired inclined raw 25-ps waveforms (`IDs 0–4999`, `z = 3,828`, `zx = 3,403`) archived across all four terminations in frozen `v2`, while `tune-v2` strict regression covers both the full `20,000` inclined + `5,000` vertical compact observations and the `5,000` raw waveforms.
3. **Explicit `amp_scale = 20.0` Gain Anchor**:
   - Frozen `v2` waveforms were generated from a `0.16 mm` gap avalanche library (`Q_in,med ≈ 19.6 fC` at `r_200`). `tune-v3` applies an explicit, configurable `amp_scale = 20.0` (always logged in outputs) to map signals into the real 24-gap CEE-iTOF operating window (`~200–1000 fC`, `10–100 mV` SE) where Lu's Fig. 3.23 and Fig. 6.14 measurements apply.
4. **No Streamer Model in Current Readout Cache**:
   - Current 4-stack readout caches model pure avalanche operation (`5700 V` regime). Heavy streamer regimes (`≥ 6200 V`, where lab `TOT > 20 ns` exceeds `58%`) are outside the present avalanche library scope.

---

## 4. v2.0 Audited Milestones (`2026-12-06` – `2026-12-07`) / v2.0 新增独立审计里程碑

All v2.0 milestones preserved strict read-only provenance, zero self-signing (`independent_audit_receipt = null` on author receipts), and independent Work F read-only verification (`PASS`):

| Milestone | Scope & Key Verification Numbers | Work F Audit SHA256 |
| :--- | :--- | :---: |
| **`signals_v3_4stack_v3_2`** (5-module generic config + `0.15/0.57 mm` hardware alignment) | Aligned `0.15 mm` gap + **`0.57 mm` glass** + `0.64 mm` square vertical twin pins (`3.400 mm` pitch, `negative_stub=True`) + `33.81 mm` `100 Ω` FR4 lead + inverted cosmic placement + USTC FELAB NINO (`τ = 0.28 ns / 366 MHz`, `th = 18 µA`). On `577` real-geometry dual-board same-strip pairs, `200 Ω` honest `5fCV smooth MLE ±2.5σ` is **`42.20 ps`** (`[8,18] ns`) / **`43.40 ps`** (`[3,25] ns`) vs real `5700 V` lab **`42.10 / 43.05 ps`** (`34/34` `launch.py verify` PASS). | `adbe4f46…` |
| **`oblique_single_gap_1900v_v1`** (`0°–30°` `7×1,000` 3D prompt library) | Unified `600×400×150 µm` (`72×48×96`) box, `1900 V`, `0°–30°` every `5° × 1,000` (`7,000` full denominator: `5,136` waveforms + `1,844` true-zeros + `19` primary rejections + `1` typed native stop `th20_i0523`; `0` lateral escape; Gauss `≤ 2.03e-12`, ion mass `≤ 7.77e-16`; `277.86 h < 300 h`). From `0°→30°`: non-zero rate `70.97→76.20%`, mean $Q_{\text{ind},e}$ `15.13→17.94 fC`, intrinsic avalanche `t_CF10 ≈ 346 ± 44 ps` angle-invariant, and anode centroid shifts toward cathode by $\langle x_{\text{anode}}\rangle_{\text{av}} = -46.43\,\mu\text{m}\cdot\tan\theta$ ($z_{\text{eff}} = 28.6\,\mu\text{m}$). Explicitly tagged `ion_tail_simulated = false`, `macro_count_rate_qualified = false`. | `e956b2aa…` |
| **`signals_v3_4stack_v3_3_oblique_dev`** (`0°–30°` three-arm signal benchmark + `opt_zero_risk`) | Exact piecewise-constant Laplace ingestion (`DC ≤ 2.09e-15`, `CF10 ≤ 0.0188 ps`). Across `0°→30°` (`200 Ω, 18 µA, [3,25] ns`), 4-stack geometry drives `43.11 → 50.23 ps` (`30°` cross-strip `53.7 ps` vs along-strip `42.6 ps`), oblique charge gain improves timing by `~1–6 ps` vs `NEW_0DEG` (`15°`: `-5.34 / -6.68 ps`), and `30°` centroid shift is negligible (`+0.18 ps`, CI straddles 0). Zero-physical-risk hot-loop + shared-sweep optimization verified same-node: **`1.79e-12`** waveform / **`1.34e-12 ps`** `CV5` parity, **`1.968×`** speedup on 3 angles (**`2.091×`** projected on 9 cohorts). | `f3e986f6…` / `ea21b5be…` |
| **`avalanche_3d_v3_dev`** (Generic flexible 3D avalanche suite) | Config-driven arbitrary `(nx,ny,nz)` / `(Lx,Ly,gap_m)`, asymmetric resistive plates & single/double `metal_dirichlet` electrodes, 2D `V × θ` sweeps with cross-voltage primary reuse, `K`-event atomic checkpoints + cooperative wall stop + `--resume` + node-spread Slurm. G1–G5 PASS (`2.26e-16` compact / bit-exact prompt & clocks, G2 Gauss `≤ 1.12e-13` / metal perturbation `0`, G3 `50/50`, G4 byte-exact `SIGTERM→resume`). | `d7b8c85e…` |
| **`mrpcsim_portable_v1` (Rev.4)** (`portable/`) | Self-contained `105`-file generic Linux & zero-context AI suite (`2.98 MB` tarball, SHA `bad2f59e…`, zero external C++ deps). Verified across 3 Linux toolchains (`GCC 7.5 AVX2`, `GCC 8.5 AVX-512`, `Clang 17 SSE2`; `Python 3.6–3.12`) and 3 rounds of blind zero-context AI deployment testing (including `20 ns` Bromwich valid-window cropping and uniform exit code `2` structured error JSON). | `2367c8a7…` |

---

## 5. v3.0 First-Principles Route A Upgrades (`2026-12-10` – `2026-12-18`) / v3.0 Route A 第一性原理升级里程碑

OpenMRPC v3.0 (`portable/`, `AGENT_MANIFEST.json` rev. 4, `105` SHA-pinned files, `4,042,972 B < 5 MB`) integrates the experimentally anchored upgrades verified across Route A Stages 1–19 (see [ROUTE_A_VALIDATION_AND_BENCHMARKS.md](ROUTE_A_VALIDATION_AND_BENCHMARKS.md) for figures and complete numbers):

| Milestone | Scope & Key Verified Findings | Code Integration in `portable/` |
| :--- | :--- | :--- |
| **Stage 12B / 16 / 17 (`avalanche_3d_v3`)** | Bit-exact explicit ion-drift optimization (sparse `60.51 → 30.55 ms`, SHA `02b6e361…`); `M01` high-side weighting gradient topology fix; `M08` `rep_cap 1024 → 2048/4096` eliminates `14.69 → 2.75 E₀` sparse-grid spikes and clears `6/6` giant clusters; `50M` live-electron limit explicitly separated as `NUMERIC_STOP_LIVE_ELECTRON_CAP` (not streamer). | Native C++17 engine + CLI `--rep-cap` / `--live-electron-cap` + provenance-only `M10_P03` metadata |
| **Stages 13–14 (FastPrint `iTOF-v12` & `268`-run Beam Calibration)** | `268` clean `B=0` beam runs (`29.86M` dual-end hits) pin `T425 = 2.68153 ns` (`v_eff = 158.49 mm/ns`); 13 mass-production assembly logs pin `0.57 mm` glass, `0.151 mm` fishing line, `0.125 mm × 2` Kapton; decisively rejects low-Dk glass (`ε_r=4.6`, `108–157 ps` too fast) and yields conditional `ε_r = 5.869 / 6.348 / 6.872` for `0 / 0.06 / 0.12 mm/stack` residual air. | New named presets **`itof_4stack_v12_em6`** (`ε_r=6.589, 150 µm`) and **`itof_4stack_v12_qc`** (`ε_r=6.348, 151 µm, 60 µm` air) |
| **Stages 6.8–18 (Unity-Gain Front-Ends & `ITOF055` Bench)** | `1.0×` charge-conserving `usenko2018_u18` (`R_ext = 28 Ω`, `Z_in = 99.2 Ω`) and Stage 18 `ITOF055` `200–2000 fC` bench-anchored `itof055_bench_diag` (`T = 8.496 ns`, 18-pt RK4 parity `≤ 3.56e-15 ns`). `V06` proves `T425` velocity ruler shifts by only `−5.64..+7.07 ps` across front-ends. | `core/electronics_u18.py`; `usenko2018_u18` default on `v12` presets; `itof055_bench_diag` opt-in with `diagnostic_only=true` & `low_charge_below_200fC_uncalibrated=true` |
| **Stages 15 & 19 (24-Module Wall & 4-Layer Cosmic Overburden)** | `24/24` installed boards refute permanent FEE-side width asymmetry (`|IQR₀−IQR₁| = 0.048 ns` at center, `24/24` flip across `±100 mm`); `299,358` 4-layer cosmic triggers + Geant4 10.5.1/CRY 1.7 4-floor concrete + middle Al-rail model bound overburden `Adj` contribution to `1.155 ± 0.128 pp` and prove `0` extra external correlation for unequal-width 2-strip events (`p = 0.449`). | `0°–45°` portable oblique domain (`~97%` cosmic coverage); documented in `docs/ROUTE_A_VALIDATION_AND_BENCHMARKS.md` |

### Remaining Open Experimental Boundaries (v3.0)
- `absolute_microscopic_charge_calibrated = false`: No independent bare-charge spectrum or `<200 fC` post-capacitor FEE bench scan (`8–200 fC`) is yet available to jointly close near-threshold turn-on and high-charge compression.
- `r43_lab_anomaly_fully_explained = false`: Unchanged; never fitted with ad-hoc fudge factors.
- Single-plate broadband dielectric spectroscopy (`ε_r(f), tan δ(f)`) of an installed resistive glass plate remains an open experimental input.
