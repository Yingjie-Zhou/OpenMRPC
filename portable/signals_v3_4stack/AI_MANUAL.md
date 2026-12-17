# Four-stack signal synthesis

This module computes the layered weighting fields, coupled transmission-line transport, and NINO front-end timing. It consumes a hash-pinned portable avalanche library using exact Laplace integration of the 1 ps interval-averaged currents. Obtain a library with the [root quickstart](../AI_MANUAL.md) or by [publishing a custom campaign](../avalanche_3d_v3/AI_MANUAL.md). Keep the index, manifest and shards together.

## Discover inputs and run

Run these commands from the bundle root. Set `index` to a published `LIBRARY_INDEX.json`. Open `PHYSICS_SUMMARY.json` beside the index. Its `cells` list gives each exact `cell` identifier, voltage, angle and accepted count. Bind the intended identifier as `cell_id`.

```sh
python3 -B signals_v3_4stack/launch.py doctor --json
python3 -B signals_v3_4stack/launch.py verify --json
python3 -B signals_v3_4stack/launch.py presets --json
python3 -B signals_v3_4stack/launch.py schema --preset itof_4stack_v32 --json
```

## Edit a typed configuration

The `config` field from `schema --preset ... --json` contains the complete `RunConfig`. Give `run --config` that object, including its `config_schema` and `value` keys. Each record uses `{"$type": "RecordName", "fields": {...}}`. Preserve its `$type` and nesting. Each finite binary64 field uses `{"$f64": "<Python float.hex()>"}`. Use this encoding even for a whole-valued physical float. A bare decimal such as `0.000022` is rejected. Integer fields such as `fft_length` remain JSON integers. Booleans and strings retain their ordinary JSON types.

This example changes the NINO threshold to **22 µA**, represented in SI as `22e-6 A`. The field path is `value.fields.experiment.fields.frontend.fields.threshold_A`. The command writes a canonical float tag of `{"$f64": "0x1.711947cfa26a2p-16"}`.

```sh
work=${work:-./signals_config_work}
mkdir -p "$work"
python3 -B signals_v3_4stack/launch.py schema --preset itof_4stack_v32 --json > "$work/signals.schema.json"
python3 -B - "$work/signals.schema.json" "$work/signals.json" <<'EDIT_CONFIG'
import json
import sys

with open(sys.argv[1], encoding="utf-8") as f:
    config = json.load(f)["config"]
frontend = config["value"]["fields"]["experiment"]["fields"]["frontend"]["fields"]
frontend["threshold_A"] = {"$f64": float("22e-6").hex()}
with open(sys.argv[2], "w", encoding="utf-8") as f:
    json.dump(config, f, indent=2, allow_nan=False)
    f.write("\n")
EDIT_CONFIG
```

Set `index` and `cell_id` as described above, then run the edited configuration:

```sh
python3 -B signals_v3_4stack/launch.py run --config "$work/signals.json" \
  --library-index "$index" --cell "$cell_id" --output "$work/readout" --json
```

Use `--preset itof_4stack_v32` in place of `--config` to run the reference hardware unchanged. For reproducible donor selection, pass `--event-id` for an admissible record. A selected source must match the requested bias, gap, gas, physical electrode properties, and angle domain. The source reference weighting field is an input-library constant. Recomputing it from the target geometry would mis-scale charge.

## Plan for the runtime and choose a grid

The full 45-conductor `itof_4stack_v32` run uses 4,097 frequency points on an
8,192-sample, 10 ps inverse grid. Allow about 10–15 minutes on a reference
desktop core and longer on slower hosts. The absence of progress messages during
this solve is normal. Use a timeout above 15 minutes.

For a roughly 40-second exploratory run, export a typed config with 256 samples
at 100 ps and a shift of `1.5e8 s^-1`. The command below uses the schema
already exported above.

```sh
python3 -B -c 'import json,sys; c=json.load(sys.stdin)["config"]; n=c["value"]["fields"]["simulation"]["fields"]["numerical"]["fields"]; n.update(fft_length=256,sample_period_s={"$f64":(1e-10).hex()},laplace_shift_per_s={"$f64":(1.5e8).hex()}); json.dump(c,sys.stdout,indent=2)' < "$work/signals.schema.json" > "$work/signals.explore.json"
```

Pass `--config "$work/signals.explore.json"` to `run` with a fresh output
directory. Use the full grid when validating reported physics.

Both `SIGNALS_RESULT.json` and `TERMINAL_WAVEFORMS*.npz` record
`valid_window_s` and `valid_samples`. The three terminal extrema cover
exactly the saved samples at `0 <= t < valid_window_s`. For the default
full grid this is the first 2,000 samples, from 0 to 19.99 ns. The FFT grid
metadata still describes the internal inverse transform. The
`quickstart` demo uses a smaller grid and reports a separate causal CFD. Weak demo pulses may fall below the NINO threshold.

A source with `prompt_electron_clear` contains the prompt current only. The run receipt discloses source phase and physics qualification. Invalid or unsupported geometry, extrapolated source conditions, failed hashes, and already existing output directories return structured errors with exit code 2. Source incompatibilities include the mismatching fields. Use a new output directory after fixing the indicated input.


## v3 FastPrint profiles and unit-gain circuits

| preset | glass permittivity | gas per gap | air per stack |
|---|---:|---:|---:|
| `itof_4stack_v12_em6` | 6.589 | 150 µm | 0 |
| `itof_4stack_v12_qc` | 6.348 | 151 µm | 60 µm |

Both presets have 24 gaps at 1900 V per gap, 570 µm glass, two 125 µm
Kapton films per stack and IT-180A (4.39). BOT to TOP follows B through T.
The five pickup planes are L2, L2, L2, L2, L3 with alternating polarity.
See `AGENT_MANIFEST.json` for board thickness and copper centres.
The nine-strip uniform calculation uses 425 mm copper and a 416 mm HV
acceptance on 420 mm glass. It approximates the cross section as constant
up to each copper endpoint, omitting local end fringing. There is no added
solid PCB ground plane. It uses coupled twin pins, the portable symmetric
lead model, 1.5 nH series and 3 pF differential pad capacitance.
The nominal 200 Ω termination spans the differential pair.

The EM6 permittivity is a sample reference. QC uses the Stage 14 conditional
inversion (268 runs, 2.6815 ns over 425 mm, 158.49 mm/ns) and 13 assembly
records. The extra air is split equally between the two faces. Glass loss
uses an assumed 0.02 tangent at 1 GHz plus DC conduction. Individual installed
plates have no independent broadband calibration in this bundle.

### Matched source and run

Export `avalanche_3d_v3/launch.py presets --name portable_prompt_demo --json`
and take its `config`. Set both geometry electrode `er` values and
`geometry.gap_m` to the row above in SI. For QC, provide external 151 µm
primary JSONL. Use the avalanche manual to plan, run and publish. Keep
`index` and `cell_id` from that exact library. A 5.5 glass fixture will
fail the dielectric check. A single donor is repeated across gaps for a
terminal trace. This does not measure a detector efficiency.

```sh
python3 -B signals_v3_4stack/launch.py run --library-index "$index" --cell "$cell_id" --preset itof_4stack_v12_em6 --output "$work/em6" --json
python3 -B signals_v3_4stack/launch.py run --library-index "$index" --cell "$cell_id" --preset itof_4stack_v12_em6 --frontend itof055_bench_diag --output "$work/diag" --json
```

For a typed config use `FrontendSpec(model="usenko2018_u18")` or
`FrontendSpec(model="itof055_bench_diag")` in `config.experiment.frontend`.
An explicit `--frontend` is for named presets only. The earlier LP2 threshold
example applies only to legacy `lu_nino`. Its original scaling is unchanged.
The archived v2 portable default is `amp_scale=20`. The typed
`charge_gain` keyword aliases this pre-loading linear scale. Choose
`FrontendSpec(model="lu_nino", charge_gain=10.8108)` for an explicit
compatibility gain or `charge_gain=1.` for the unity diagnostic. The two
new frontends reject any gain other than one.

Both new chains use differential voltage divided by 99.2 Ω (Rext 28 Ω),
unity gain, 25 ps input sampling and 5 ps RK4 integration. They use
noiseless Stage 18 gates at nominal 130 mV with no jitter. The default
U18_ASYM_04 has a 9.35 ns hold. The optional ITOF055 ch6 reset circuit
models compression with an 8.49575574733 ns hold. It uses post-cap Q50
hypothesis A (12.10 fC), with 19.39 fC remaining an alternative hypothesis.
Only the 200–2000 fC triangular bench constrains the response. Config and
receipt mark `diagnostic_only=true` and
`low_charge_below_200fC_uncalibrated=true`. There is no independent
bare-charge spectrum. The analog window is 20 ns. An open merged pulse
is censored. A known fixed digital hold can extend past that window.

### Angle support

A portable library accepts exact published cells in [0°, 45°] relative
to the local normal. This range covered approximately 97% of the reference
cosmic selection. Use independent primaries for each requested angle.
The bundled examples contain 0° and 20°. The hash-pinned 7000-event
archival reader retains its original 0°–30° grid. A 50° request raises
`EXTRAPOLATION_REJECTED`. The signal `verify` checks all eleven preset
round trips, angular bounds and nine frozen width references per new model.
