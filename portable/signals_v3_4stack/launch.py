"""Portable, typed avalanche-to-RPC readout entry point."""

import argparse
import json
import math
import os
import platform as platform_info
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent
for directory in (HERE / "core", BUNDLE):
    sys.path.insert(0, str(directory))

from portable_runtime import AgentError, dependencies, validate_platform
from source_contract import CapabilityError

FLAGS = dict(independent_audit_receipt=None, science_complete=False,
             physical_universal_accuracy_qualified=False,
             complete_four_canonical_body_reconstruction_qualified=False)
DEMO_FFT_POINTS = 128
DEMO_SAMPLE_S = 2.e-10
DEMO_SHIFT_PER_S = 1.5e8
DEMO_THRESHOLD_UA = .02


class Parser(argparse.ArgumentParser):
    def error(self, message):
        raise AgentError("INVALID_ARGUMENT", message, "Run launch.py --help and schema --json.")


def _parser():
    p = Parser(description=__doc__)
    commands = p.add_subparsers(dest="command")
    for cmd in ("doctor", "verify", "presets", "schema", "quickstart", "run"):
        sub = commands.add_parser(cmd)
        sub.add_argument("--env", choices=("auto", "generic", "cee"), default="auto")
        sub.add_argument("--json", action="store_true", help="emit a single JSON object (default)")
        if cmd == "schema":
            sub.add_argument("--preset")
        if cmd not in ("quickstart", "run"):
            continue
        sub.add_argument("--library-index", type=Path, required=True)
        sub.add_argument("--library-sha256")
        sub.add_argument("--output", type=Path, required=True, help="new output directory")
        if cmd == "run":
            cfg = sub.add_mutually_exclusive_group(required=True)
            cfg.add_argument("--preset")
            cfg.add_argument("--config", type=Path)
            sub.add_argument("--frontend",choices=("usenko2018_u18","itof055_bench_diag"),
                             help="Explicit unit-gain circuit for a named preset")
            sub.add_argument("--cell", help="exact cell ID; required if the index has multiple cells")
            sub.add_argument("--event-id", action="append",
                             help="admitted library event ID; repeat for a named cohort of at most 12")
            sub.add_argument("--x-m", type=float, default=0., help="transverse coordinate from stack centre")
            sub.add_argument("--z-m", type=float, default=0., help="longitudinal coordinate from stack centre")
            sub.add_argument("--phi-deg", type=float, default=0., help="azimuth around the gap normal")
    return p


def _dump(data):
    return json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"


def _presets():
    from presets import PRESET_NAMES, get_preset
    from geometry_compile import compile_geometry

    rows = {}
    for name in sorted(PRESET_NAMES):
        cfg = get_preset(name)
        geo = compile_geometry(cfg.geometry, cfg.operating)
        rows[name] = dict(frontend=cfg.experiment.frontend.model,gaps=len(geo.gaps), conductors=len(geo.conductors),
                          declared_scope=cfg.qualification, compatibility=cfg.simulation.compatibility,
                          capability=geo.capability.code,
                          configured_frequency_points=cfg.simulation.numerical.fft_length//2+1)
    return rows


def _schema(name):
    from detector_config import SCHEMA_VERSION, _TYPES
    from presets import get_preset

    contracts = {key: dict(fields=list(cls.__slots__), optional=sorted(cls._defaults))
                 for key, cls in sorted(_TYPES.items())}
    result = dict(config_schema=SCHEMA_VERSION, record_fields=contracts,
                  encoding="an exact typed RunConfig JSON document; FP64 fields use $f64 hex tags",
                  preset_export="schema --preset itof_4stack_v32 --json; extract the config object",
                  inputs=dict(library_index="path to verified avalanche LIBRARY_INDEX.json",
                              cell="exact avalanche source cell ID with supported geometry and state",
                              event_id="admitted TRAIN event ID; repeated option selects a bounded slab",
                              x_m="transverse centre-plane coordinate in metres",
                              z_m="longitudinal centre-plane coordinate in metres",
                              phi_deg="azimuth in degrees; polar angle comes from the exact source cell"))
    result.update(frontend_models=["lu_nino","usenko2018_u18","itof055_bench_diag"],
                  portable_angle_deg=[0,45],angle_policy="exact published cells, no extrapolation")
    if name is not None:
        result["preset"] = name
        result["config"] = get_preset(name).to_dict()
    return result


def _verify(np):
    from detector_config import RunConfig
    from presets import PRESET_NAMES, get_preset
    from source_contract import PortableAvalancheSource, _portable_gap_reasons
    from electronics_phase1b import frontend
    from wave_opt import _factor_arrivals

    for name in PRESET_NAMES:
        cfg = get_preset(name)
        if RunConfig.from_json(cfg.canonical_json()) != cfg:
            raise ValueError("typed configuration round trip differs for " + name)
    cfg = get_preset("itof_4stack_v32", boards=1)
    op = cfg.operating
    plate = dict(kind="resistive_plate", thickness_m=.00057, er=5.5)
    portable = PortableAvalancheSource(
        index_name="LIBRARY_INDEX.json", index_sha256="a"*64, cell_id="identifier",
        angle_deg=20., gap_m=.00015, voltage_V=1900., bottom=plate, top=plate,
        reference_weighting_field_per_m=1./(.00015+.00057/5.5+.00057/5.5),
        gas_composition={"C2H2F4": .9, "SF6": .05, "iC4H10": .05},
        temperature_K=op.temperature_K, pressure_Pa=op.pressure_Pa,
        magnetic_field_T=op.magnetic_field_T, field_model=op.field_model,
        phase_scope="electron_clear_prompt_signal_only", train_runtime_count=1)
    if _portable_gap_reasons(cfg, portable) or not _portable_gap_reasons(
            get_preset("itof_4stack_phase1e_055mm"), portable):
        raise ValueError("portable microscopic/material source admission fixture differs")
    cfg = cfg.with_updates(simulation=cfg.simulation.with_updates(source_contract=portable))
    if RunConfig.from_json(cfg.canonical_json()) != cfg:
        raise ValueError("typed portable source contract round trip differs")
    pulse = np.zeros((1, 9, 2, 800))
    pulse[:, 4, :, 90:140] = .5
    nino = frontend(np, pulse, 200., np.asarray([0]), noise_uA=0., jitter_ps=0.)
    lead = nino["leading_ns"][0, 4]
    if not nino["tot_valid"][0, 4].all() or not np.array_equal(lead, lead[::-1]):
        raise ValueError("LP2/NINO pulse smoke failed")
    a = np.asarray([[[1.+2.j, 3.], [4.-5.j, 2.j]]])
    u = np.asarray([[[1.j], [2.]]])
    f = np.asarray([[[.5, .25], [.125, .5]]], dtype=complex)
    g = f*.5
    actual = _factor_arrivals(np, a, f, g, u)
    expected = np.stack(((f*a*u).sum(axis=1), (g*a*u).sum(axis=1)), axis=1)
    if not np.array_equal(actual[..., 0], expected):
        raise ValueError("zero-risk modal contraction no longer matches the direct fixture")
    from source_contract import angle_node, ARCHIVED_NODES
    from detector_config import FrontendSpec
    from electronics_u18 import response
    from presets import V12
    for theta in range(0,46,5):
        if angle_node(theta)!=theta or _portable_gap_reasons(cfg,portable.with_updates(angle_deg=theta)):
            raise ValueError("supported exact angle rejected")
    for bad in (lambda:angle_node(50),lambda:portable.with_updates(angle_deg=50.),
                lambda:angle_node(35,nodes=ARCHIVED_NODES)):
        try:
            bad()
        except ValueError as e:
            if "EXTRAPOLATION_REJECTED" not in str(e):
                raise
        else:
            raise ValueError("angle extrapolation was accepted")
    if cfg.experiment.frontend.with_updates(threshold_uA=22.).threshold_A!=22.*1.e-6:
        raise ValueError("legacy threshold alias differs")
    for gain in (10.8108,1.):
        if cfg.experiment.frontend.with_updates(charge_gain=gain).amp_scale!=gain:
            raise ValueError("Lu gain alias differs")
    for profile,gap,er in zip(V12,(.00015,.000151),(6.589,6.348)):
        v=get_preset(profile)
        geo=v.geometry
        if (v.experiment.frontend.model!="usenko2018_u18" or geo.materials["glass"].er!=er
            or [x.thickness_m for x in geo.bulk_layers if x.gap_id]!=[gap]*24
            or [x.thickness_m for x in geo.bulk_layers if x.kind=="kapton"]!=[.000125]*8
            or len(geo.readout_planes)!=5 or any(x.pattern!="strip" for x in geo.readout_planes)
            or v.experiment.network.r_match_ohm!=200.):
            raise ValueError("FastPrint geometry or default changed")
    # Independent frozen post-cap triangular test vectors from the Stage 18 solver.
    expected={'usenko2018_u18': [15.466077637022911, 15.837540260105769, 16.098978892772486, 16.50889502345107, 16.889561992719152, 17.286091562691674, 17.68504443724399, 18.472347463209857, 19.25508042644227],
              'itof055_bench_diag': [13.969266933627438, 14.30346095800888, 14.53636814717609, 14.871784460800898, 15.141217460020952, 15.41103378148697, 15.707182825244278, 16.33472773423017, 16.970699524818826]}
    t=np.arange(800)*.025
    pulse=np.clip(np.minimum((t-2.5)/.5,(4.5-t)/1.5),0.,1.)
    drive=np.outer([200,300,400,600,800,1000,1200,1600,2000],pulse)
    errors={}
    for model,ref in expected.items():
        spec=FrontendSpec(model=model)
        test=response(np,drive,model)
        if (not test["tot_valid"].all() or spec.amp_scale!=1.
                or spec.diagnostic_only!=(model=="itof055_bench_diag")):
            raise ValueError("invalid unity bench response")
        errors[model]=float(np.max(np.abs(test["tot_ns"]-ref)))
        if not errors[model]<1.e-9:
            raise ValueError("Stage 18 triangular TOT reference differs")
    return dict(bench_max_abs_error_ns=errors,angle_limit_deg=45,extrapolation_rejected=True,
                preset_roundtrips=len(PRESET_NAMES), portable_source_admission_checked=True,
                nino_fixture_leading_ns=lead.tolist(),
                modal_factorization_exact=True)


def _select(options, library):
    cells = sorted(library.reader.cells)
    demo = options.command == "quickstart"
    if demo:
        chosen = [key for key in cells if library.reader.cells[key]["train_runtime_count"]]
        if not 1 <= len(chosen) <= 2:
            raise ValueError("quickstart expects its closed-loop 1–2-cell avalanche output")
    elif options.cell is not None:
        if options.cell not in cells:
            raise ValueError("unknown exact source cell: " + options.cell)
        chosen = [options.cell]
    elif len(cells) == 1:
        chosen = cells
    else:
        raise ValueError("specify --cell for this multi-cell library; available: " + ", ".join(cells))
    plans = []
    for key in chosen:
        admitted = list(library.reader.roster(key, admitted_only=True))
        ids = set(row["id"] for row in admitted)
        requested = None if demo else options.event_id
        if requested is None:
            first = next((row["id"] for row in admitted if not row["is_true_zero"]), None)
            if first is None and admitted and not demo:
                first = admitted[0]["id"]
            if first is None:
                raise ValueError("no suitable source event in " + key)
            requested = [first]
        if len(set(requested)) != len(requested) or not set(requested) <= ids:
            raise ValueError("event IDs must be distinct admitted TRAIN records in " + key)
        plans.extend((key, i) for i in requested)
    return plans


def _calculate(options, np, environment):
    import hashlib
    import io
    from detector_config import RunConfig
    from presets import get_preset
    from source_contract import avalanche_v3_library
    from wave_engine import CAP, synthesize

    output = options.output.expanduser().absolute()
    if output.exists() or output.is_symlink():
        raise AgentError("EXISTING_OUTPUT", str(output), "Pass a fresh output directory.")
    library = avalanche_v3_library(options.library_index, expected_sha256=options.library_sha256)
    plans = _select(options, library)
    demo = options.command == "quickstart"
    if demo:
        config = get_preset("itof_4stack_v32", boards=1)
        policy = config.simulation.numerical.with_updates(fft_length=DEMO_FFT_POINTS,
                    sample_period_s=DEMO_SAMPLE_S, laplace_shift_per_s=DEMO_SHIFT_PER_S)
        front = config.experiment.frontend.with_updates(threshold_uA=DEMO_THRESHOLD_UA, noise_uA=0., jitter_ps=0.)
        config = config.with_updates(preset_id="demo_fast_grid", qualification="parallel_validation",
                    experiment=config.experiment.with_updates(frontend=front),
                    simulation=config.simulation.with_updates(numerical=policy))
    elif options.config is not None:
        config = RunConfig.from_json(options.config.read_text(encoding="utf-8"))
    else:
        config = get_preset(options.preset)
    if not demo and options.frontend:
        if options.config is not None:
            raise ValueError("set the frontend inside the typed configuration or use --preset")
        front=config.experiment.frontend.with_updates(model=options.frontend)
        config=config.with_updates(experiment=config.experiment.with_updates(frontend=front))
    contract = library.contract(plans[0][0])
    if (options.command == "run" and options.config is not None
            and getattr(config.simulation.source_contract, "index_sha256", None) is not None
            and config.simulation.source_contract != contract):
        raise ValueError("typed configuration already pins a different source library or cell")
    config = config.with_updates(simulation=config.simulation.with_updates(source_contract=contract))
    placement = (0., 0., 0.) if demo else (options.x_m, options.z_m, options.phi_deg)
    if not all(math.isfinite(v) for v in placement):
        raise ValueError("position and azimuth must be finite")
    wave, result = synthesize(np, config, library, plans, *placement)
    if demo and any(row["terminal_abs_peak_V"] <= 0. or row["terminal_cfd"]["dual_mean_time_ns"] is None
                    for row in result["events"]):
        raise AgentError("DEMO_MISSING_PULSE", "No unambiguous double-ended terminal CFD pulse for one source.",
                         "Check the source provenance and re-run the named avalanche quickstart.")
    if config.experiment.frontend.model!="lu_nino":
        result.update(diagnostic_only=config.experiment.frontend.diagnostic_only,
                      low_charge_below_200fC_uncalibrated=config.experiment.frontend.low_charge_below_200fC_uncalibrated,
                      independent_bare_charge_spectrum_available=False)
    from presets import V12, FASTPRINT
    if config.simulation.compatibility in V12:
        result["stackup"]=dict(board_thickness_pickup_mm=FASTPRINT,
             copper_m=.425,graphite_active_m=.416,glass_m=config.geometry.glass_length_m,
             single_glass_broadband_measurement=False,
             er_basis="conditional beam inversion" if config.simulation.compatibility==V12[1] else "EDX sample reference",
             shunt="differential",r_match_ohm=config.experiment.network.r_match_ohm,
             domain="nine-strip uniform section, longitudinal acceptance set by HV footprint")
    result.update(flags=FLAGS, runtime=environment, status="ok", operation=options.command, **FLAGS)
    result.update(
                  proof_scope="demo_fast_grid" if demo else "configured_grid",
                  source_library_index=library.reader.pin, config_sha256=config.run_sha,
                  output=str(output), beam_x_m=placement[0], beam_z_m=placement[1],
                  beam_phi_deg=placement[2])
    valid_samples = result["valid_samples"]
    if wave.shape[-1] != valid_samples:
        raise ValueError("terminal waveform length differs from its valid sample count")
    time_s = np.arange(valid_samples) * result["sample_period_s"]
    config_bytes = (config.canonical_json()+"\n").encode("ascii")
    if len(config_bytes) >= CAP:
        raise ValueError("configuration exceeds the bounded result artifact size")
    output.mkdir(parents=True, exist_ok=False)
    config_path = output / "RUN_CONFIG.json"
    config_path.write_bytes(config_bytes)
    outputs = {}
    for event, row in enumerate(result["events"]):
        suffix = "" if len(result["events"]) == 1 else "_{:03d}".format(event)
        name = "TERMINAL_WAVEFORMS"+suffix+".npz"
        path = output / name
        with io.BytesIO() as encoded:
            np.savez_compressed(encoded, voltage_V=wave[event], time_s=time_s,
                                valid_window_s=np.asarray(result["valid_window_s"], dtype=np.float64),
                                valid_samples=np.asarray(valid_samples, dtype=np.int64))
            if encoded.tell() >= CAP:
                raise ValueError("terminal result exceeds the bounded artifact size")
            path.write_bytes(encoded.getvalue())
        row["waveform_artifact"] = name
        outputs[name] = _pin(path, hashlib)
    outputs[config_path.name] = _pin(config_path, hashlib)
    result["artifacts"] = outputs
    destination = output / "SIGNALS_RESULT.json"
    temp = output / ".result.tmp"
    temp.write_text(_dump(result), encoding="ascii")
    temp.replace(destination)
    return result


def _pin(path, hashlib):
    raw = path.read_bytes()
    return dict(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())


def main(argv=None):
    try:
        options = _parser().parse_args(argv)
        if options.command is None:
            raise AgentError("INVALID_ARGUMENT", "Missing command.", "Run launch.py --help.")
        if options.command == "schema":
            result = _schema(options.preset)
        elif options.command == "presets":
            result = dict(presets=_presets())
        else:
            for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
                os.environ[key] = "1"
            validate_platform()
            environment = dependencies(options.env)
            import numpy as np
            if options.command == "doctor":
                result = dict(platform=platform_info.system(), architecture=platform_info.machine(), runtime=environment)
            elif options.command == "verify":
                result = dict(runtime=environment, **_verify(np))
            else:
                result = _calculate(options, np, environment)
        result["status"] = "ok"
        print(_dump(result), end="")
        return 0
    except KeyboardInterrupt:
        error = AgentError("INTERRUPTED", "Execution was interrupted.",
                           "Use a fresh output directory to run signal synthesis again.")
        print(_dump(error.as_json()), end="")
        return 130
    except AgentError as exc:
        print(_dump(exc.as_json()), end="")
        return 2
    except CapabilityError as exc:
        decision = exc.decision
        error = AgentError(decision["code"], decision.get("source_diagnostic") or str(exc),
                           "Select a source cell matching the detector config and operating point.")
        response = error.as_json()
        if "source_mismatches" in decision:
            response["source_mismatches"] = decision["source_mismatches"]
        print(_dump(response), end="")
        return 2
    except Exception as exc:
        code="EXTRAPOLATION_REJECTED" if str(exc).startswith("EXTRAPOLATION_REJECTED") else "SIGNALS_INPUT_OR_SOLVER_ERROR"
        err = AgentError(code, str(exc) or type(exc).__name__,
                         "Inspect the config, source identity, and dependency doctors. "
                         "Use schema --json to obtain a canonical configuration.")
        print(_dump(err.as_json()), end="")
        return 2


if __name__ == "__main__":
    sys.exit(main())
