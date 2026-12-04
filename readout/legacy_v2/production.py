"""Synthesize a preregistered four-load, two-cohort group."""

import argparse
import io
import os
from pathlib import Path
import socket
import time

from io_v2 import FLAGS, LOADS, RUN, document, publish, publish_json, read


CACHE_LIMIT = {
    "inclined": dict(r_200=5000, r_inf=5000, r_100=5000, r_43=5000),
    "vertical": dict(r_200=5000, r_inf=2000, r_100=0, r_43=0),
}
META = ("id", "x", "z", "theta_rad", "phi_rad")
PHYSICS_COLUMNS = ("positive_peak_L_mV", "positive_peak_R_mV",
                   "absolute_peak_L_mV", "absolute_peak_R_mV",
                   "total_load_Q_L_fC", "total_load_Q_R_fC",
                   "NINO_Q_L_fC", "NINO_Q_R_fC")


def seal_npz(np, target, values):
    from cosmic_gen import encode_npz
    data = encode_npz(np, **values)
    pin = publish(target, data)
    with np.load(io.BytesIO(read(target, pin)[0]), allow_pickle=False) as restored:
        if sorted(values) != sorted(restored.files):
            raise ValueError("NPZ field set differs")
        for k, v in values.items():
            q = restored[k]
            if q.dtype != v.dtype or q.shape != v.shape or q.tobytes() != v.tobytes():
                raise ValueError("NPZ byte roundtrip failed " + k)
    return pin


def waveform_cache(np, folder, match, speed, events, q, scale):
    refs = []
    for head in range(0, len(q), 100):
        sl = slice(head, head + 100)
        ids = events["id"][sl]
        fields = {k: events[k][sl] for k in META}
        fields.update(wave_q=q[sl], scale_mV=scale[sl].astype("<f8"),
                      strip_index=np.broadcast_to(np.arange(9, dtype="u1"), (len(ids), 9)),
                      r_match_ohm=np.array(match, dtype="<f8"),
                      nominal_v_m_s=np.array(speed, dtype="<f8"),
                      dt_ps=np.array(25., dtype="<f8"))
        pin = seal_npz(np, folder/("wave_%05d.npz" % int(ids[0])), fields)
        refs.append(dict(first_event=int(ids[0]), last_event=int(ids[-1]), count=len(ids), **pin))
    return refs


def scope_cache(np, folder, match, events, wave):
    count = min(50, len(events["id"]))
    if wave.shape != (count, 9, 2, 2000):
        raise ValueError("scope overlay shape differs")
    refs = []
    for head in range(0, count, 10):
        sl = slice(head, min(head + 10, count))
        body = {k: events[k][sl] for k in META}
        body.update(wave_mV=wave[sl].astype("<f8"),
                    dt_ps=np.array(10., dtype="<f8"),
                    r_match_ohm=np.array(match, dtype="<f8"))
        refs.append(seal_npz(np, folder/("scope_%05d.npz" % int(body["id"][0])), body))
    return refs


def worker_gate(path, sha):
    g, pin = document(path)
    if pin["sha256"] != sha or g["production_gate_passed"] is not True:
        raise ValueError("preflight is absent or changed")
    for key, p in g["source_pins"].items():
        read(Path(key), p)
    for p in g["proofs"].values():
        read(Path(p["path"]), p)
    return g, pin


def worker_runtime():
    from cosmic_gen import attach_scipy, open_library
    lib = open_library()
    provider = attach_scipy(lib)
    from stage2_run import physical_rows, quantize
    from tracks import read_group
    from v2bank import CopperBank, require_memory
    from v2wave import donors_on_contour, synthesize
    from tune_stage2 import Scanner
    return (lib, provider, physical_rows, quantize, read_group,
            CopperBank, require_memory, donors_on_contour, synthesize, Scanner)


def main(argv):
    if argv == ["--startup-check"]:
        import json
        import sys
        lib, provider, *dependencies = worker_runtime()
        pin = read(Path(__file__))[1]
        print(json.dumps(dict(passed=True, production_source=pin, numpy=lib.np.__version__,
                              numpy_path=lib.np.__file__, scipy=sys.modules["scipy"].__version__,
                              scipy_provider=provider, dependency_count=len(dependencies),
                              argv_flags=dict(ignore_environment=sys.flags.ignore_environment,
                                  no_site=sys.flags.no_site,dont_write_bytecode=int(sys.dont_write_bytecode)),
                              solver_runs=0),sort_keys=True))
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", type=int, choices=range(4), required=True)
    parser.add_argument("--gate", type=Path, required=True)
    parser.add_argument("--gate-sha256", required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    a = parser.parse_args(argv)
    threads = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")
    if len(os.sched_getaffinity(0)) != 1 or any(os.environ.get(k) != "1" for k in threads):
        raise RuntimeError("one pinned CPU and single-thread runtimes required")
    if (os.environ.get("SLURM_JOB_PARTITION") != "comput"
        or os.environ.get("SLURM_CPUS_PER_TASK") != "1"
        or os.environ.get("SLURM_RESTART_COUNT", "0") != "0"):
        raise RuntimeError("one pinned CPU is required under the authorized partition")
    gate, gate_pin = worker_gate(a.gate, a.gate_sha256)
    execution = RUN
    if gate.get("execution_root") != str(execution):
        raise ValueError("output root not authorized for this execution")
    reference = document(Path(gate["proofs"]["electronics"]["path"]),
                         gate["proofs"]["electronics"])[0]
    start = time.monotonic()
    (lib, provider, physical_rows, quantize, read_group, CopperBank,
     require_memory, donors_on_contour, synthesize, Scanner) = worker_runtime()
    root = execution/"segments"/("group_%d" % a.group)
    root.mkdir(parents=True, exist_ok=False)
    np = lib.np
    donor_spectra, source = donors_on_contour(lib, gate['laplace_shift_per_s'])
    roster = np.array(source["selected_member_ids"], dtype="<u4")
    tracks_sha=gate["proofs"]["track_index"]["sha256"]
    cohorts, pins = read_group(np, a.group, tracks_sha)
    bank = CopperBank.prepare(gate['laplace_shift_per_s'], a.scratch, rough=(a.group == 0))
    field = publish_json(root/"FREQUENCY_BANK.json",
                         dict(smooth=bank.proof, rough=None if bank.rough is None else bank.rough.proof, **FLAGS))
    print("frequency bank certified", a.group, time.monotonic()-start, flush=True)
    outputs = {}
    times = dict(prepare_s=time.monotonic()-start, synthesize_s=0., synthesis_including_shared_rough_s=0., electronics_s=0., encode_s=0.)
    for name, events in cohorts.items():
        count = len(events["id"])
        expected = 5000 if name == "inclined" else 1250
        if count != expected:
            raise ValueError("unapproved group event denominator")
        donor_indices = np.searchsorted(roster, events["members"])
        if np.max(donor_indices) >= len(roster) or not np.array_equal(roster[donor_indices], events["members"]):
            raise ValueError("cohort contains an unapproved donor")
        side = root/name
        scanner = Scanner(name, reference)
        metrics = {label: np.empty((count, len(PHYSICS_COLUMNS)), dtype="<f8") for label,_ in LOADS}
        refs = {label: dict(waveform_cache=[], overlays=[], max_quantization_error_mV=0.) for label,_ in LOADS}
        rough_count = min(1000, count) if bank.rough is not None and name == "inclined" else 0
        rough_base = np.empty((rough_count, len(LOADS), 2, len(PHYSICS_COLUMNS)), dtype="<f8") if rough_count else None
        slab = gate["event_slab"]
        for i in range(0, count, slab):
            j = min(count, i + slab)
            cut = slice(i, j)
            data = {k: v[cut] for k,v in events.items()}
            overlay = min(50, j-i) if a.group == 0 and name == "inclined" and i == 0 else 0
            rough_n = max(0, min(j, rough_count) - i)
            if rough_n not in (0, j-i):
                raise ValueError("the slab must divide the fixed 1000-event diagnostic")
            tick = time.monotonic()
            waves = synthesize(bank, data, donor_indices[cut], donor_spectra, overlay_count=overlay,
                               rough_bank=bank.rough if rough_n else None)
            duration = time.monotonic() - tick
            times["synthesize_s"] += duration
            if rough_n:
                times["synthesis_including_shared_rough_s"] += duration
            for k, (label, resistance) in enumerate(LOADS):
                tick = time.monotonic()
                wave = waves[label]["sampled_mV"]
                row = refs[label]
                physical = physical_rows(np, wave, data["x"], resistance)
                metrics[label][cut] = physical
                if rough_n:
                    rough_base[i:i+rough_n,k,0] = physical
                    rough_base[i:i+rough_n,k,1] = physical_rows(
                        np, waves[label]["rough_sampled_mV"], data["x"], resistance)
                q, scale, error = quantize(np, wave)
                row["max_quantization_error_mV"] = max(error, row["max_quantization_error_mV"])
                n = int(np.count_nonzero(data["id"] < CACHE_LIMIT[name][label]))
                if n:
                    cached = {key:v[:n] for key,v in data.items()}
                    row["waveform_cache"].extend(waveform_cache(
                        np, side/"cache"/label, resistance, bank.nominal_velocity_m_s, cached, q[:n], scale[:n]))
                if overlay and label in ("r_200", "r_inf"):
                    row["overlays"] = scope_cache(np, side/"overlay"/label, resistance, data,
                                                  waves[label]["overlay_mV"])
                times["encode_s"] += time.monotonic() - tick
                tick = time.monotonic()
                scanner.add(label, q, scale, data["x"], data["z"], data["id"],
                            np.broadcast_to(np.arange(9, dtype="u1"), (len(q),9)),
                            bank.nominal_velocity_m_s, data["theta_rad"], data["phi_rad"])
                times["electronics_s"] += time.monotonic() - tick
            del waves
            require_memory()
            if j == count or j//1000 != i//1000:
                print(name, "group", a.group, j, "/", count, flush=True)
        for label, _ in LOADS:
            values = dict({k: events[k] for k in META}, metrics=metrics[label])
            refs[label]["physical"] = seal_npz(np, side/("physical_"+label+".npz"), values)
        manifest = Path(scanner.finish(side/"observations"))
        rough_receipt = None
        if rough_base is not None:
            rough_receipt = seal_npz(np, side/("PAIRED_ROUGHNESS_%04d.npz"%rough_count),
                                     dict(values=rough_base, **{k:events[k][:rough_count] for k in META}))
        outputs[name] = dict(events=count, first_id=int(events["id"][0]), last_id=int(events["id"][-1]),
                             observations=read(manifest)[1], loads=refs, paired_rough_diagnostic=rough_receipt)
    receipt = publish_json(root/"GROUP_RECEIPT.json",dict(
        group=a.group, job=os.environ.get("SLURM_JOB_ID"), node=socket.gethostname(), preflight=gate_pin,
        track_inputs=pins, source_catalogue=source["catalogue"], donor_counts=source["counts"],
        scipy_provider=provider, laplace_shift_per_s=source["laplace_shift_per_s"], outputs=outputs, field_gate=field,
        physics_columns=PHYSICS_COLUMNS, wall_s=time.monotonic()-start,
        times=times, peak_rss_B=require_memory(), **FLAGS))
    print(receipt, flush=True)
