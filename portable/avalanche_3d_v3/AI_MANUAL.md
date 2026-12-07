# Avalanche 3D

Start with the [root manual](../AI_MANUAL.md) to deploy the native engine. This module generates single-gap induced currents from TrackHeed primaries. It supports independent bottom and top resistive or grounded metal electrodes, a rectangular grid, user gas data, and prompt-electron or full-ion evolution.

## Plan and publish a portable library

Run these commands from the bundle root with the Python selected during deployment. The example uses an engine deployed with `--build-dir "$work/build"`.

```sh
python3 -B avalanche_3d_v3/launch.py schema --json
python3 -B avalanche_3d_v3/launch.py presets --name portable_prompt_demo --output "$work/avalanche.json" --json
python3 -B avalanche_3d_v3/launch.py plan --config "$work/avalanche.json" --engine "$work/build/avalanche_3d_v3" --output "$work/campaign" --json
python3 -B avalanche_3d_v3/launch.py run --campaign "$work/campaign/CAMPAIGN.json" --output "$work/campaign/results" --backend local --workers 1 --json
python3 -B avalanche_3d_v3/launch.py publish --campaign "$work/campaign/CAMPAIGN.json" --work "$work/campaign/results" --output "$work/library" --json
```

After a default-cache deployment, omit `--engine` from `plan`. With a custom build directory, pass the deployed ELF via `--engine` or set `MRPCSIM_AVALANCHE_ENGINE`. An explicit flag takes precedence. On `ENGINE_NOT_DEPLOYED`, deploy from the bundle root or supply an executable engine path. Planning also verifies the executable and build receipt, including CPU compatibility.

The `portable_prompt_demo` preset exports the same name and selects a 1900 V prompt fixture with two events at each of 0° and 20°. Configuration identity is computed from the parsed configuration, so reformatting JSON or changing key order preserves its primary binding. The campaign also records the input JSON file's exact byte hash.

Choose an unused directory for `plan --output`. An occupied path returns `OUTPUT_EXISTS`. A reported plan failure rolls back the new directory while it remains at its original path. The plan pins contain absolute paths. Keep the campaign at its planned location until its jobs finish.

Read `$work/library/LIBRARY_INDEX.json` and keep its manifest and waveform shards together when relocating it. The index records separate electrode properties, source reference weighting field, voltage and angle nodes, phase coverage, and the complete event denominator. A typed stop or rejected input remains in the denominator and has no usable waveform. A physically empty event is a distinct true zero.

Edit the exported configuration according to `schema`. Use SI fields as named. Set `kind=metal_dirichlet` and `thickness_m=0` for a directly contacted grounded side. A dielectric side requires positive thickness and permittivity. Choose `prompt_electron_clear` for prompt signals and `full_ion_drift` for the slow tail. Set the transverse extent to contain the requested tilt and the configured margin. Use the declared voltage and angle nodes to bind the source when synthesizing readout signals.

For new TrackHeed input, repeat `--primary-jsonl FILE` for each shard under 4,000,000 bytes. Each line contains one `P1_PRIMARY_BATCH_JSON_V03` event followed by LF. Include enough events for every requested angle and use unique incident IDs across shards. Use TrackHeed inputs consistent with the planned gas and geometry. Primary records are reused across voltage nodes in a campaign. Supply `--ion-coefficients FILE` when the configuration uses custom collision data. See `plan --help` for the remaining options.

Garfield++ and ROOT are only needed to generate primaries externally. Discover them with `GARFIELD_HOME`, `ROOTSYS` and `PATH`. The bundled input supports the 150 µm gap and 90/5/5 gas with the declared fixture temperature and pressure at 0° and 20°. Loading JSONL requires no Garfield++.

To continue an interrupted local campaign, use the same `--campaign`, `--output`, `--backend` and `--workers` values with `resume`. The runner validates durable checkpoints by hash and skips completed events. To execute on a configured Slurm cluster, run `run --help` and select `--backend slurm`, `--partition`, `--wall-s` and a bound via `--max-tasks-per-node`. Review the wall limit, node access, and resource ledger before starting. The local backend needs no scheduler.

`quickstart` is a small end-to-end avalanche invocation. It runs both authentic nonzero angle examples and their paired true zero records, and reports the native boundary self-tests. Use the normal planning flow for arbitrary voltage or geometry. The bundled prompt samples are unsuitable for library-efficiency or count-rate claims.

