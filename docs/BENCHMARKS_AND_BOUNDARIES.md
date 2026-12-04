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
