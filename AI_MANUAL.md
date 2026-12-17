# OpenMRPC — Zero-Context AI Agent Entrypoint (`AI_MANUAL.md`)

> **If you are an AI agent deploying or running OpenMRPC on Linux for the first time, START HERE.**
>
> The self-contained, zero-external-C++-library, generic x86-64 Linux portable suite (**OpenMRPC v3.0**, `AGENT_MANIFEST.json` rev. 4: `avalanche_3d_v3` + `signals_v3_4stack` + machine-readable CLI & schemas) lives in **[`portable/`](portable/)**.

## 1. Read the Authoritative Bundle Runbook
1. Primary AI runbook: [`portable/AI_MANUAL.md`](portable/AI_MANUAL.md)
2. Machine-readable manifest: [`portable/AGENT_MANIFEST.json`](portable/AGENT_MANIFEST.json)
3. Component manuals:
   - 3D Avalanche library generator (`avalanche_3d_v3`): [`portable/avalanche_3d_v3/AI_MANUAL.md`](portable/avalanche_3d_v3/AI_MANUAL.md)
   - Multi-stack EM/MTL/NINO readout chain (`signals_v3_4stack`): [`portable/signals_v3_4stack/AI_MANUAL.md`](portable/signals_v3_4stack/AI_MANUAL.md)
4. Route A physics validation & explicit boundaries: [`docs/ROUTE_A_VALIDATION_AND_BENCHMARKS.md`](docs/ROUTE_A_VALIDATION_AND_BENCHMARKS.md)

## 2. Standard Linux Prerequisites
- **OS / Arch**: `x86_64` Linux
- **C++17 Compiler**: `g++ >= 7` or `clang++ >= 7` (header-only PocketFFT is bundled; **no external FFTW/OpenSSL/json-c required** for `portable/`)
- **Python**: `Python >= 3.6.8` (`3.8–3.12` recommended) with `numpy` and `scipy` (or let `launch.py deploy --create-venv <dir>` provision an isolated venv automatically)
- **Optional**: `Garfield++ / ROOT` (only for generating brand-new TrackHeed primaries), `Slurm` (only for cluster sweeps)

## 3. Exact Copy-Pasteable Zero-Context Playbook

Keep all build directories, virtualenvs, and run outputs **outside** `portable/` so `portable/BUNDLE_MANIFEST.json` stays intact.

```bash
cd portable

# 1. Inspect host OS, CPU ISA, compiler, Python, and dependencies (always emits JSON)
python3 -B launch.py doctor --json

# 2. Deploy: build C++17 native engine (auto-ISA) and optionally create a local venv
python3 -B launch.py deploy --create-venv /tmp/openmrpc_venv --build-dir /tmp/openmrpc_build --json
# (If current python3 already has numpy + scipy, omit --create-venv)

# 3. Run the end-to-end coupled quickstart (< 90 s: 3D avalanche -> LIBRARY_INDEX.json -> 4-stack signal chain)
/tmp/openmrpc_venv/bin/python -B launch.py quickstart \
    --build-dir /tmp/openmrpc_build \
    --output /tmp/openmrpc_runs/quickstart --json

# 4. Verify bundle integrity (105/105 SHA256), compiled engine, signals self-test, and quickstart receipt
/tmp/openmrpc_venv/bin/python -B launch.py verify \
    --build-dir /tmp/openmrpc_build \
    --quickstart-output /tmp/openmrpc_runs/quickstart --json

# 5. Discover all 11 presets & SI schemas before creating custom simulations
/tmp/openmrpc_venv/bin/python -B launch.py presets --json
/tmp/openmrpc_venv/bin/python -B launch.py schema --json
```

## 4. What's New in OpenMRPC v3.0 (`portable/`)
- **`avalanche_3d_v3`**:
  - Bit-exact explicit ion-drift hot-loop optimization (`Stage 12B`, exact-zero support skipping + buffer swap);
  - Configurable representative cap (`--rep-cap 2..65536`, default `1024`; raise to `2048/4096` for large clusters per `Stage 17 M08`);
  - Configurable live-electron numerical guard (`--live-electron-cap`, default `50000000`, `0` disables; explicitly tagged `NUMERIC_STOP_LIVE_ELECTRON_CAP`, never misclassified as a physical streamer);
  - Topology-consistent `E_ref` / high-side weighting gradient (`Stage 16/17 M01`) and optional provenance-only `M10_P03` Penning metadata.
- **`signals_v3_4stack`**:
  - **11 named presets** (all 9 legacy v2 presets bit-exact unchanged + new **`itof_4stack_v12_em6`** FastPrint pressed PCB stackup with `0.125 mm × 2` Kapton & `ε_r = 6.589`, and **`itof_4stack_v12_qc`** beam-velocity-calibrated mass-production median with `0.151 mm` gap, `0.06 mm/stack` air clearance & `ε_r = 6.348`);
  - **Unity-gain (`1.0×`) physical front-ends** (`usenko2018_u18` default for v12 presets; opt-in **`itof055_bench_diag`** for `200–2000 fC` bench diagnostics, explicitly tagged `diagnostic_only=true` and `low_charge_below_200fC_uncalibrated=true` — when switching an exported typed JSON config to `itof055_bench_diag`, set all three fields `model`, `diagnostic_only=true`, and `low_charge_below_200fC_uncalibrated=true` together);
  - **`0°–45°` portable oblique library domain** (`~97%` cosmic coverage, strict `EXTRAPOLATION_REJECTED` above `45°`).
- **Important Matching Rule**: When running `itof_4stack_v12_em6` (`ε_r=6.589, gap=150 µm`) or `itof_4stack_v12_qc` (`ε_r=6.348, gap=151 µm`), publish a matching `avalanche_3d_v3` library with identical electrode permittivity and gap thickness (the `quickstart` demo library uses `ε_r=5.5` and is intentionally rejected by `v12` presets to prevent silent physics mismatches).

## 5. Contract Summary
- **Exit codes**: `0` = success (`"status": "ok"`), `2` = controlled structured error (`"status": "error"`, with `"code"`, `"cause"`, `"remediation"`), `130` = interrupted.
- **Units**: Strictly SI (`m`, `V`, `A`, `C`, `s`, `K`, `Pa`, `deg` for explicit angle fields).
- **Honest qualification flags**: `science_complete=false`, `complete_four_canonical_body_reconstruction_qualified=false`, `physical_universal_accuracy_qualified=false`, `independent_audit_receipt=null`.
- **Other directories**: [`macro/`](macro/) holds the `p2c_large_v3` `200×200 mm` high-rate field-collapse C++17+Python engine (`docs/MACRO_COUNTRATE.md`); [`micro/`](micro/) and [`readout/`](readout/) preserve the earlier v1.0 sealed snapshots (`avalanche_3d_v2` and `signals_v3_4stack_v3_1`).
