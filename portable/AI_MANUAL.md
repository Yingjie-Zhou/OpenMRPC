# MRPCSim Portable v1

The archive is a source distribution for x86-64 Linux. It contains a C++17 3D avalanche solver, a Python EM/MTL and readout solver, and real TrackHeed input examples. You need CPython 3.6.8 or newer, GCC or Clang 7 or newer, and NumPy plus SciPy for signal synthesis. Garfield++, FFTW, and Slurm are optional for this workflow. Choose a directory where you can write build and run files.

## Deploy, run, and check

Run these commands from the directory containing the archive. If you already extracted it, start with the `cd bundle` line. Set `work` once and reuse it for all commands.

```sh
tar -xzf mrpcsim_portable_v1.tar.gz
cd bundle
work=$(mktemp -d "${TMPDIR:-/tmp}/mrpcsim.XXXXXXXX")
PYTHON=python3
"$PYTHON" -B launch.py doctor --json
```

If `doctor` reports `ready=true`, deploy into the build directory.

```sh
"$PYTHON" -B launch.py deploy --build-dir "$work/build" --json
```

A successful doctor call exits 0 after reporting all probes. If `ready=false` and `problems.python_dependencies.code` is `PYTHON_DEPENDENCY_MISSING`, run the following instead. Resolve any compiler problem reported in the same response. This explicitly creates a virtual environment and installs NumPy and SciPy in it.

```sh
python3 -B launch.py deploy --create-venv "$work/venv" --build-dir "$work/build" --json
PYTHON="$work/venv/bin/python"
"$PYTHON" -B launch.py doctor --json
```

If the base Python lacks `ensurepip`, deployment uses a compatible installed pip when it can, and installs both packages inside the new venv. If neither route is available, install venv support for your Python or use a Python environment with NumPy and SciPy. Use the returned remediation command to retry. A failed setup removes the partial directory it created so the same path can be reused.

After successful deployment, use the selected interpreter for the run and verification.

```sh
"$PYTHON" -B launch.py quickstart --build-dir "$work/build" --output "$work/quickstart" --json
"$PYTHON" -B launch.py verify --build-dir "$work/build" --quickstart-output "$work/quickstart" --json
```

Deployment selects the fastest ISA supported by the current CPU. The cache checks the compiler, sources, flags, and binary hash before reuse. Use `--isa portable` and a new build directory to request the baseline when taking the executable to other machines. Use `CXX` to select an installed compiler. On CEE, invoke the launcher with `/usr/bin/python3 -E -S -B`. Auto mode resolves the CEE registry only under those flags. Set `MRPCSIM_CEE_ROOT` to the project root if running an extracted copy outside that tree, or use `--env generic` with an interpreter that already imports NumPy and SciPy.

## Read the evidence and choose a custom run

Open `$work/quickstart/QUICKSTART.json`. The avalanche stage creates a hash-pinned `LIBRARY_INDEX.json` and verifies non-symmetric dielectric and grounded metal boundaries. The two known nonzero examples are 1900 V TrackHeed inputs at 0° and 20°. The signal stage reads that library and reports a terminal pulse, peak voltage and causal 50% constant-fraction time for the `demo_fast_grid` engineering case. The single-core quickstart gate is 90 seconds after deployment. The terminal time is an engineering measurement of the raw pulse. The separate NINO discriminator may stay below threshold on these weak fixtures. The reduced frequency grid and small fixture cohort qualify the connection between solvers. They cannot support population statistics, production timing precision or a slow-ion-tail conclusion.

```sh
"$PYTHON" -B launch.py schema --json
"$PYTHON" -B launch.py presets --json
```

The [avalanche manual](avalanche_3d_v3/AI_MANUAL.md) gives a complete config → plan → run/resume → publish example. The [signals manual](signals_v3_4stack/AI_MANUAL.md) gives a custom configuration example and the full 4,097-frequency `itof_4stack_v32` invocation. [AGENT_MANIFEST.json](AGENT_MANIFEST.json) lists machine-readable command contracts.

| Field | Unit and constraint |
|---|---|
| Length, gap and electrode thickness | m. A `metal_dirichlet` electrode has exactly zero thickness. |
| Electric potential, current, charge and time | V, A, C and s unless a field name explicitly gives another unit. |
| Track angle | Degrees where named `theta_deg`, with the declared box-width safety margin. A source request must match an available voltage and angle node. |
| Avalanche lifetime | `prompt_electron_clear` stops just after electron clearing. Select `full_ion_drift` when the slow ion tail is required. |
| Local worker and libraries | Defaults to a single avalanche worker. Launchers set OMP, OpenBLAS, MKL and NumExpr threads to one. |

## Recover from a rejected command

A command emits one JSON object. Exit 0 means success, exit 2 carries `status=error`, `code`, `cause`, `remediation`, and exit 130 means interruption. Inspect fields before continuing.

| Code | Action |
|---|---|
| `CXX_MISSING_OR_OLD` | Install a supported C++ compiler or point `CXX` to it. |
| `PYTHON_DEPENDENCY_MISSING` | Use the explicit venv workflow above or a Python with existing packages. |
| `VENV_CREATION_FAILED` | Read the combined Python output. Install venv support or use the compatible-pip fallback command in the response. |
| `E_NATIVE_BUILD` | Read the compiler output in `cause` and run `doctor --json` to check the selected compiler and ISA. Rebuild in a new build directory if changing compiler or ISA. |
| `AVALANCHE_OPERATION_FAILED` | Check the reported config, source files, or run state. Run the avalanche schema command and use `resume` if the run has a valid checkpoint. |
| `ENGINE_NOT_DEPLOYED` | Deploy with the same `--build-dir` as quickstart. |
| `OUTPUT_EXISTS` | Choose a fresh output directory. Avalanche `resume` is the supported way to continue durable events. |
| `INPUT_OR_RUNTIME_ERROR`, `MANIFEST_INVALID` | Check reported paths and file hashes. Re-extract the archive if package bytes differ. |

Keep build and experiment outputs outside the bundle. Preserve the original archive and the run receipts if another operator will verify or reproduce the result.


## OpenMRPC v3.0

The v2 quickstart and all nine legacy readout presets retain their original inputs. Use
`python3 -B signals_v3_4stack/launch.py presets --json` for the eleven choices.
For FastPrint, select `itof_4stack_v12_em6` or `itof_4stack_v12_qc` with a **matching**
published source. The demo library has different electrode permittivity.
Both profiles use `usenko2018_u18` at unit gain. Explicitly opt into
`itof055_bench_diag` only for the 200–2000 fC bench diagnostic.
No sub-200 fC threshold closure, independent bare-charge spectrum or broadband
measurement of an individual installed glass plate is supplied.

The [avalanche guide](avalanche_3d_v3/AI_MANUAL.md) describes `--rep-cap`,
the numeric population guard and Penning metadata. The
[signal guide](signals_v3_4stack/AI_MANUAL.md) gives exact cell binding,
0°–45° support, QC assumptions and frontend commands.
The root `verify` checks inventory and runs signal regressions. Use
`python3 -B avalanche_3d_v3/launch.py verify --json` for the configuration checks.
All results remain engineering evidence. Independent audit is external.
