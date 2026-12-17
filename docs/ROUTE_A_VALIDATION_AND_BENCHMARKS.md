# Route A First-Principles Validation & v3.0 Benchmarks (Stages 1–19)

**Route A 第一性原理闭环检验与 OpenMRPC v3.0 基准汇总（Stages 1–19）**

> This document summarizes the experimentally anchored physics upgrades integrated into **OpenMRPC v3.0 (`portable/`, `AGENT_MANIFEST.json` rev. 4)**, together with all audited beam, cosmic-ray, bench-electronics, and numerical convergence milestones—and an explicit ledger of what remains open experimentally.

---

## 1. Summary of v3.0 Engine & Physics Upgrades (`portable/`)

| Component | Upgrade in v3.0 | Physical / Numerical Basis | Backward Compatibility |
| :--- | :--- | :--- | :--- |
| **`avalanche_3d_v3`** | **Bit-exact explicit ion-drift optimization** (`xyz_full_tensor_transport_v01.cpp`, `structured_advection.hpp`, `structured_midpoint.hpp`) | Stage 12B ownership swap + exact-zero row skip (`60.51 → 30.55 ms` on sparse cross-domain sweeps, bit-exact SHA `02b6e361…` vs gold) | Bit-exact parity with v2.0 |
| **`avalanche_3d_v3`** | **Configurable representative cap (`--rep-cap`, `2–65536`)** | Stage 17 `M08` proved raising `rep_cap` `1024 → 2048/4096` eliminates `14.69 → 2.75 E₀` sparse-grid field spikes and clears all 6 previously censored giant clusters to the anode | Default `1024` preserved |
| **`avalanche_3d_v3`** | **De-physicalized live-electron numerical guard (`--live-electron-cap`, `0` disables)** | Stage 11B/12B proved the box-wide `50M` live-electron limit is a numerical guard (`NUMERIC_STOP_LIVE_ELECTRON_CAP`), **not** a physical streamer transition | Default `50,000,000` guard preserved |
| **`avalanche_3d_v3`** | **Topology-consistent reference weighting field (`M01`) + optional `M10_P03` Penning provenance** | Stage 16/17 `M01` fixed `+7.13%` high-side diagnostic gradient discrepancy across all 5 electrode topologies; optional `penning_probability: 0.03` / `penning_source_version: "M10_P03"` metadata recorded cleanly | Zero effect on legacy `AVALANCHE_3D_V3_CONFIG_V1` |
| **`signals_v3_4stack`** | **True FastPrint `iTOF-v12` pressed PCB stackup (`itof_4stack_v12_em6`) & batch QC (`itof_4stack_v12_qc`) presets** | Stage 13/14: `IT-180A` (`ε_r = 4.39`), `BOT→TOP` copper (`L2/L2/L2/L2/L3`), zero artificial solid ground plane, real `0.125 mm × 2` Kapton (replacing old `0.050 mm`), `0.57 mm` glass, `425 mm` strip / `416 mm` graphite HV / `420 mm` glass; `QC` adds `0.151 mm` gap + `0.06 mm/stack` residual air + beam-calibrated `ε_r = 6.348` | All 9 legacy presets (`itof_4stack_v32`, etc.) canonical JSON SHA unchanged |
| **`signals_v3_4stack`** | **True unity-gain (`1.0×`) physical front-ends (`usenko2018_u18` & diagnostic `itof055_bench_diag`)** | Stages 6.8–18: charge-conserving `1.0×` RK4 front-ends driven through real `R_ext = 28 Ω` (`Z_in = 99.2 Ω`) and `200 Ω` cross-differential termination; 18-point Stage 18 bench TOT parity `≤ 3.56e-15 ns` | Legacy `lu_nino` (`amp_scale=20` / explicit `charge_gain`) untouched |
| **`signals_v3_4stack`** | **`0°–45°` portable oblique angle contract** | Covers `~97.0%` of cosmic-ray acceptance; strict `EXTRAPOLATION_REJECTED` above `45°` (`50°` verified) | Archived 7,000-event `0°–30°` reader preserved |

---

## 2. Experimental & Numerical Milestones (Route A Stages 14–19)

### Stage 14 — Beam Velocity & Resistive-Glass Permittivity Calibration (`268` Clean `B = 0` Beam Runs)
- Analyzed `29,860,465` dual-end `CeeiTOFDigi` hits across `268` clean `B = 0` `1.1 GeV C + C/Pb` beam runs anchored to front-wall TPC Pad & MWDC tracking:
  - End-to-end delay across `425 mm` copper strip: **`T425 = 2.68153 ns`** (**`v_eff = 158.49 mm/ns`**), MWDC cross-check **`2.68323 ns`** (`MWDC − TPC = +1.32 ps`), dual-`erf` hitmap span **`2.67209 ns`** (`L_50 = 414.89 mm` on `416 mm` graphite HV zone).
- Audited `13` mass-production assembly sheets (`#01–#30`): `13/13` glass plates `0.57 mm`, fishing-line spacer median `0.151 mm` (`0.148–0.154 mm`), Kapton `0.125 mm × 2`, inter-stack residual mechanical thickness `+0.119 mm/stack`.
- **Decisive rejection of low-Dk glass (`ε_r = 4.6`)**: predicts `2.525–2.573 ns` (`108–157 ps` too fast). Conditional `EM6_QC` inversion for `0 / 0.06 / 0.12 mm/stack` residual air yields **`ε_r = 5.869 / 6.348 / 6.872`** (EDX reference `6.589` requires only `0.090 mm/stack`).

![Stage 14 Beam Velocity & Glass Permittivity](figures/fig_stage14_beam_velocity_glass_er.png)

### Stage 15 — Full 24-Module iTOF Wall Survey (`63.97M` Triggers, `416.5M` Hits)
- Surveyed all `24` installed `200 Ω` iTOF MRPC modules across `268` beam runs and `11` vertical cosmic runs:
  - **Refuted permanent FEE-side width asymmetry**: `0/24` installed modules exhibit the lab's narrow/wide split; at true geometric center (`|x| ≤ 24 mm`), board median `|IQR₀ − IQR₁| = 0.048 ns`, and scanning `x` from `−100 → +100 mm` cleanly flips **`24/24` boards** (`−1.905 → +1.963 ns`).
  - **Zero connector-seam cliff** at `7|8`, `15|16`, `23|24` once `u₀` centering offset is removed (`18.67% vs 19.17%`).

![Stage 15 All-24 Module Survey](figures/fig_stage15_all24_position_flip.png)

### Stages 16–17 — Adversarial Red-Team Audit & Resolution of All 7 In-Hand Blind Spots
- **`L01` (Position-dependence sign)**: Verified identical clock polarity; on `687` matched strips (`23/24` boards), low-`dE/dx` (`<225 ADC/cm`) yields `Near − Far = +1.164/+1.102 ns` (matching lab `+1.11/+0.50 ns` and `EM6 +3.40/+3.44 ns`), while high-`dE/dx` heavy ions (`300–600`) invert to `−2.100/−2.494 ns`.
- **`V05` (High- vs low-TOT delay sign)**: `+85.92 ps` raw shift was driven by `76.7%` weak non-primary strips; restricting to primary strips recovers **`−25.64 ps`** (matched `QC12`: `−28.34 ps` vs `EM6 −39.73 ps`).
- **`M03` (3D vs 2D Ramo weighting-field check)**: `12` native 3D tracks × `4,097` frequencies (`12,960` projections) confirm `0.067%` median peak difference (`P95 = 0.821%`) and negligible neighbor-hit shift (`3,524 → 3,525 / 13,824`).
- **`M08 + M07` (Large-cluster representative convergence & high-field ion mobility)**: Raising `rep_cap` `1024 → 2048/4096` clears `6/6` previously censored giant clusters and cuts sparse-grid peak field `5×` (`14.69 → 2.75 E₀`); power-law ion mobility extrapolation above `505.963 Td` shifts fast `Q` by `2.15%`.

![Stage 17 Blind-Spot Resolution](figures/fig_stage17_blindspots_overview.png)

### Stage 18 — Real Mass-Production FEE (`ITOF055`) Bench Anchor (`200–2000 fC`)
- Decoded `181,656` hardware bench triggers (`R_ext = 28 Ω`, `0 Ω` direct after `10 nF` coupling cap, `500 ps / 1.5 ns` triangular pulses, `10 fC/mV` post-balun/cap).
- Bench-locked `NINO_ITOF055` (`T = 8.496 ns`, 9-point RMSE `0.104/0.100 ns` vs `U18` `1.872 ns`) collapses `43 Ω` IQR (`1.271/1.021 → 0.418/0.252 ns` vs lab `0.608/0.472 ns`), **but** compresses `200 Ω` middle-band occupancy (`36 → 0`) and drops unequal-width 2-strip rate to `6.37%` (hypothesis A: `12.10 fC`) / `2.32%` (hypothesis B: `19.39 fC`).
- **`V06` velocity ruler stability PASSED**: Swapping `U18 → NINO_ITOF055` shifts `T425` by only `−5.64..+7.07 ps`, leaving the Stage 14 glass permittivity calibration invariant (`QC06 ε_r: 6.348 → 6.381 / 6.246`).
- Consequently, `itof055_bench_diag` is exposed in v3.0 strictly as an **explicit opt-in diagnostic** (`diagnostic_only = true`, `low_charge_below_200fC_uncalibrated = true`).

![Stage 18 ITOF055 Bench Front-End](figures/fig_stage18_itof055_bench_frontend.png)

### Stage 19 — 4-Layer Mass-Production Cosmic Stand & 4-Floor Geant4/CRY Overburden
- Analyzed `299,358` triggers from 7 mass-production 4-layer cosmic runs (`detid 0..3`): central 8-strip `Adj200 = 34.83%` (`32.85%` after `>18 ns` streamer cut, `−1.98 pp`; `≥3` drops `3.95% → 2.75%`).
- `999×` cross-layer permutation test proves strong 4-layer correlation for `≥3` gapped (`p = 0.001`) and `≥3` contiguous (`p = 0.001`) events, but **zero extra external correlation** for unequal-width 2-strip events (`86,527 vs 86,494.5, p = 0.449`).
- Full Geant4 10.5.1 + `CRY 1.7` simulation (`72 cm` 4-floor concrete + 4 open-PCB MRPCs + `1 mm` single-side Al + 5 pairs of middle `30×30 mm` Al rails; `106,538` 4-floor / `33,301` 2-floor / `32,256` 0-floor coincidences) shows external/overburden secondaries contribute only `1.155 ± 0.128 pp` to central 8-strip `Adj` (`4−0` floor net `+0.227 ± 0.357 pp`).

![Stage 19 4-Layer Overburden Simulation](figures/fig_stage19_4layer_cosmic_overburden.png)

---

## 3. Explicit Remaining Experimental Boundaries (Honest Disclosure)

OpenMRPC v3.0 strictly preserves:
- `complete_four_canonical_body_reconstruction_qualified = false`
- `physical_universal_accuracy_qualified = false`
- `science_complete = false`
- `absolute_microscopic_charge_calibrated = false`
- `r43_lab_anomaly_fully_explained = false`

Three concrete experimental measurements remain outside the current archive and prevent claiming universal 7/7 closure:
1. **Low-charge (`8–200 fC`) post-capacitor FEE bench scan**: Needed to pin `NINO_ITOF055` near-threshold turn-on (`Q50` and sub-200 fC TOT slope) without extrapolating from `200–2000 fC`.
2. **Independent bare-charge spectrum**: Needed to decouple microscopic avalanche gain from front-end threshold/compression.
3. **Direct broadband permittivity measurement (`ε_r(f), tan δ(f)`) of an installed resistive-glass plate**: Needed to break the remaining `0–0.12 mm/stack` air-gap vs `ε_r = 5.87–6.87` degeneracy.
