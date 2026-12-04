"""Bounded Stage 2 electronics scans for the paired 4-stack cosmic caches.

The Stage 1 tuner is an unchanged dependency. Stage 2 preserves its
comparator and fitting definitions, adds an impulse-normalized CR-RC and
pairs the noise, jitter and TDC phase by event ID before any selection.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import time

import tune_electronics as v1

np = v1.np
STAGE1_SHA = "c5dbe05897cda46dc05b19b85e206d09da646c5150832996a443551b7f30c81a"
if hashlib.sha256(Path(v1.__file__).read_bytes()).hexdigest() != STAGE1_SHA:
    raise ValueError("required unchanged Stage 1 tuner SHA256 differs")

SEED = 20261203
THRESHOLDS = (.25, .50, 1., 1.50)
INPUT_NOISE = (0., .25, .50)
SHAPERS = ("none", "cr_rc_norm")
CONFIGS = tuple((s, n, t) for s in SHAPERS for n in INPUT_NOISE for t in THRESHOLDS)
MATCH_OHM = {"r_200": 200., "r_inf": math.inf, "r_100": 100., "r_43": 43.}
DT_NS = v1.DT_NS
SAMPLES = v1.SAMPLES
CAP = 4_000_000
TAU_NS = .4
STRETCH_NS = 10.
JITTER_PS = 8.
TDC_PS = 25.
OBSERVATIONS = "ELECTRONICS_OBSERVATIONS.json"
FIELDS = np.dtype([
    ("flags", "u1"),
    ("cluster", "u1"),
    ("cluster_any", "u1"),
    ("pulses_side", "<u2", (2,)),
    ("ts_side", "<f8", (2,)),
    ("tot_side", "<f8", (2,)),
    ("ts_pair", "<f8", (2,)),
    ("tot_pair", "<f8", (2,)),
])
OBS_SCHEMA = "SIGNALS_4STACK_STAGE2_OBSERVATIONS_1"


def match_label(match):
    for label, ohm in MATCH_OHM.items():
        if match == label or match == ohm:
            return label
    raise ValueError("unknown Rmatch")


def _flags(observed, index):
    return (observed["flags"] & (1 << index)) != 0


def shape(trace, kind, tau_ns, initial=None):
    """Apply the Stage 1 transfer, with no gain underflow in the normalized path.

    For a = exp(-dt/tau), the first analog sample of a unit positive
    impulse is a(1-a) in the original CR-RC. This sample is the positive
    peak of the discrete response. Cancel the high-pass prefactor a before
    dividing the low-pass output by (1-a).
    """
    if kind != "cr_rc_norm":
        return v1.shaped(trace, kind, tau_ns, initial)
    ratio = DT_NS / tau_ns
    low_start = None if initial is None else initial[..., 0]
    low = trace.copy()
    v1._rc_inplace(low, tau_ns, low_start)
    trace[..., 1:] -= low[..., :-1]
    if low_start is not None:
        trace[..., 0] -= low_start
    if initial is None or ratio >= 36.:
        outer_start = None
    else:
        outer_start = (initial[..., 0] - initial[..., 1]) * math.exp(ratio)
    v1._rc_inplace(trace, tau_ns, outer_start)
    trace /= -math.expm1(-ratio)
    return trace


def _random_inputs(event, stripes, want_noise, jitter_ps, tdc_bin_ps, seed):
    """An event's draws are invariant to shard, case, selection and cohort."""
    n = len(event)
    lag = np.empty((n, 9, 2))
    phase = np.empty((n, 1, 1))
    noise = np.empty((n, 9, 2, SAMPLES), dtype=np.float32) if want_noise else None
    state = np.empty((n, 9, 2, 2), dtype=np.float32) if want_noise else None
    for i, identity in enumerate(event):
        rng = np.random.default_rng(np.random.SeedSequence([int(seed), int(identity)]))
        lag[i] = (jitter_ps / 1000.) * rng.standard_normal((9, 2))
        phase[i, 0, 0] = (tdc_bin_ps / 1000.) * rng.random()
        if want_noise:
            noise[i] = rng.standard_normal((9, 2, SAMPLES), dtype=np.float32)
            state[i] = rng.standard_normal((9, 2, 2), dtype=np.float32)
    if stripes.shape[1] == 9:
        return lag, phase, noise, state
    selected = (np.arange(n)[:, None], stripes)
    return lag[selected], phase, None if noise is None else noise[selected], None if state is None else state[selected]


def _colored(noise, normals, kind, tau_ns):
    if kind == "none":
        return noise
    a = math.exp(-DT_NS / tau_ns)
    b = -math.expm1(-DT_NS / tau_ns)
    state = normals.copy()
    state *= math.sqrt(b / (1. + a))
    state[..., 1] = (state[..., 0] + a * state[..., 1]) / (1. + a)
    return shape(noise.copy(), kind, tau_ns, state)


def _row_observations(analog, analog_peak, local_near, lag, phase, threshold, stretch_ns, tdc_bin_ps):
    n, ns = analog.shape[:2]
    hit, lead, trail, pulses = v1.comparator(analog.reshape(-1, SAMPLES), threshold, stretch_ns)
    hit = hit.reshape(n, ns, 2)
    lead = lead.reshape(n, ns, 2) + lag
    trail = trail.reshape(n, ns, 2) + lag
    pulses = pulses.reshape(n, ns, 2)
    quantum = tdc_bin_ps / 1000.
    if quantum:
        lead = quantum * np.rint((lead + phase) / quantum) - phase
        trail = quantum * np.rint((trail + phase) / quantum) - phase
    tot = trail - lead
    row = np.arange(n)
    both = hit.all(axis=2)
    coinc = both.any(axis=1)
    nearest_hit = hit[row, local_near]
    best_score = np.where(both, analog_peak.min(axis=2), -np.inf)
    best_coinc = np.where(both[row, local_near], local_near, best_score.argmax(axis=1))
    result = np.empty(n, dtype=FIELDS)
    result["ts_pair"] = np.where(coinc[:, None], lead[row, best_coinc], np.nan)
    result["tot_pair"] = np.where(coinc[:, None], tot[row, best_coinc], np.nan)
    result["flags"] = hit[:, :, 0].any(axis=1)
    result["flags"] |= hit[:, :, 1].any(axis=1).astype("u1") << 1
    result["flags"] |= nearest_hit[:, 0].astype("u1") << 2
    result["flags"] |= nearest_hit[:, 1].astype("u1") << 3
    result["flags"] |= coinc.astype("u1") << 4
    result["cluster"] = both.sum(axis=1)
    result["cluster_any"] = hit.any(axis=2).sum(axis=1)
    for end in range(2):
        side = hit[:, :, end]
        strongest = np.argmax(np.where(side, analog_peak[:, :, end], -np.inf), axis=1)
        best = np.where(side[row, local_near], local_near, strongest)
        result["ts_side"][:, end] = lead[row, best, end]
        result["tot_side"][:, end] = tot[row, best, end]
        result["pulses_side"][:, end] = pulses[row, best, end]
    return result


def _observations(q, scale, x, event, strip, configs, tau_ns=TAU_NS, gain=1., stretch_ns=STRETCH_NS,
                  tdc_bin_ps=TDC_PS, jitter_ps=JITTER_PS, seed=SEED, polarity=1):
    """Amortize raw scaling, shaped signal, noise realization and each peak."""
    near = np.argmin(abs(x[:, None] - v1.CENTERS), axis=1)
    local_near = np.argmax(strip == near[:, None], axis=1)
    if not np.all(strip[np.arange(len(q)), local_near] == near):
        raise ValueError("cache does not contain the closest strip")
    raw = q.astype(np.float32)
    raw *= scale.astype(np.float32)[:, None, None, None]
    central = raw[np.arange(len(q)), local_near]
    peak_raw = central.max(axis=-1) if polarity > 0 else -central.min(axis=-1)
    integral = (central.sum(axis=-1, dtype=np.float64) -
                .5 * central[..., 0] - .5 * central[..., -1]) * DT_NS * 1000.
    if polarity < 0:
        raw *= -1.
    lag, phase, noise, state = _random_inputs(event, strip, any(z[1] for z in configs), jitter_ps, tdc_bin_ps, seed)
    result = np.empty((len(configs), len(q)), dtype=FIELDS)
    for kind in dict.fromkeys(c[0] for c in configs):
        signal = shape(raw.copy(), kind, tau_ns)
        signal *= gain
        colored = None
        if any(c[0] == kind and c[1] for c in configs):
            colored = _colored(noise, state, kind, tau_ns) * gain
        for amplitude in dict.fromkeys(c[1] for c in configs if c[0] == kind):
            analog = signal if amplitude == 0. else signal + amplitude * colored
            analog_peak = analog.max(axis=-1)
            for i, (s, a, t) in enumerate(configs):
                if s == kind and a == amplitude:
                    result[i] = _row_observations(analog, analog_peak, local_near, lag, phase, t,
                                                  stretch_ns, tdc_bin_ps)
    return result, peak_raw, integral


def _check_input(q, scale, x, z, event, strip, all_strips=True):
    n = len(event)
    widths = (9,) if all_strips else (5, 9)
    if (not n or q.ndim != 4 or q.shape[0] != n or q.shape[1] not in widths
            or q.shape[2:] != (2, SAMPLES) or q.dtype.kind != "i" or q.dtype.itemsize != 2):
        raise ValueError("invalid signed int16 waveform extent")
    if (event.dtype.kind not in "iu" or np.any(event < 0) or np.any(event[1:] <= event[:-1])
            or any(a.shape != (n,) or not np.isfinite(a).all() for a in (x, z, scale))
            or np.any((x < 0.) | (x > .098)) or np.any((z < 0.) | (z > .420))
            or np.any((scale < 0.) | (scale > np.finfo(np.float32).max / 32768.))
            or (np.any(scale == 0.) and np.any(q[scale == 0.]))):
        raise ValueError("invalid event identities, coordinates or LSB")
    if (strip.shape != q.shape[:2] or strip.dtype.kind not in "iu"
            or np.any((strip < 0) | (strip > 8)) or np.any(np.diff(strip.astype("<i2"), axis=1) != 1)):
        raise ValueError("invalid physical strip identities")


def _arrays(q, scale, x, z, event, strip, configs, **kwargs):
    _check_input(q, scale, x, z, event, strip, all_strips=False)
    blocks = []
    for start in range(0, len(q), 96):
        sl = slice(start, start + 96)
        blocks.append(_observations(q[sl], scale[sl], x[sl], event[sl], strip[sl], configs, **kwargs))
    return dict(obs=np.concatenate([b[0] for b in blocks], axis=1),
                peak=np.concatenate([b[1] for b in blocks]), integral=np.concatenate([b[2] for b in blocks]),
                id=event.astype("<u8", copy=False), x=x.astype("<f8", copy=False), z=z.astype("<f8", copy=False))


def _join(blocks):
    if not blocks:
        raise ValueError("no event observations")
    return {k: np.concatenate([x[k] for x in blocks], axis=1 if k == "obs" else 0) for k in blocks[0]}


def _exclusive(path, body, cap=CAP):
    if not 0 < len(body) <= cap:
        raise ValueError("oversized output " + str(path))
    with path.open("xb") as f:
        f.write(body)
        f.flush()
        os.fsync(f.fileno())
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != hashlib.sha256(body).hexdigest():
        raise OSError("public SHA256 readback differs")
    return dict(path=path.name, bytes=len(body), sha256=digest)


def _json(data):
    return (json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


class Scanner:
    """Incrementally convert quantized waveform slabs to compact event records."""

    def __init__(self):
        self.parts = {}
        self.velocity = None
        self.wall_s = 0.
        self.sealed = False

    def add(self, match, q, scale_mV, x, z, id, strip_index, nominal_v_m_s):
        start = time.monotonic()
        if self.sealed:
            raise ValueError("observations already emitted")
        key = match_label(match)
        q, scale, x, z, event, strip = map(np.asarray, (q, scale_mV, x, z, id, strip_index))
        _check_input(q, scale, x, z, event, strip)
        if np.any(np.diff(event.astype(np.int64)) != 1):
            raise ValueError("worker requires contiguous increasing event IDs")
        velocity = float(nominal_v_m_s)
        if self.velocity is None:
            self.velocity = velocity
        if not 0. < velocity <= 299792458. or velocity != self.velocity:
            raise ValueError("propagation calibration changes between slabs")
        parts = self.parts.setdefault(key, [])
        if parts and int(parts[-1]["id"][-1]) + 1 != int(event[0]):
            raise ValueError("worker slabs overlap or omit events")
        part = _arrays(q, scale, x, z, event, strip, CONFIGS)
        parts.append(part)
        self.wall_s += time.monotonic() - start

    def finish(self, out_dir):
        out = Path(out_dir)
        if self.sealed or set(self.parts) != set(MATCH_OHM):
            raise ValueError("all four paired loads required before emitting observations")
        data = {k: _join(v) for k,v in self.parts.items()}
        reference = data["r_200"]
        for part in data.values():
            for name in ("id", "x", "z"):
                if part[name].tobytes() != reference[name].tobytes():
                    raise ValueError("load pair identities or coordinates differ")
        limits = (int(reference["id"][0]), int(reference["id"][-1]) + 1)
        event_count = len(reference["id"])
        nmax = max(1, (CAP - 65536) // (len(CONFIGS) * FIELDS.itemsize + 48))
        out.mkdir(parents=True)
        entries = {}
        for key, part in data.items():
            shards = []
            for j in range(0, event_count, nmax):
                sl = slice(j, j + nmax)
                doc = io.BytesIO()
                np.savez_compressed(doc, **{k: v[:, sl] if k == "obs" else v[sl] for k,v in part.items()})
                pin = _exclusive(out / ("%s_%05d.npz" % (key, int(reference["id"][j]))), doc.getvalue())
                shards.append(dict(first=int(reference["id"][j]), count=len(reference["id"][sl]), **pin))
            entries[key] = shards
        payload = dict(schema=OBS_SCHEMA, event_bounds=list(limits), count=event_count, entries=entries,
                       configs=[list(c) for c in CONFIGS], nominal_v_m_s=self.velocity,
                       seed=SEED, observation_compute_wall_s=self.wall_s, **v1.FLAGS)
        _exclusive(out / OBSERVATIONS, _json(payload))
        self.parts.clear()
        self.sealed = True
        return out / OBSERVATIONS


def _load_sources(manifests, expected):
    sources = []
    for source in map(Path, manifests):
        if source.is_dir():
            source = source / OBSERVATIONS
        raw = source.read_bytes()
        doc = json.loads(raw)
        if (not 0 < len(raw) <= CAP or doc["schema"] != OBS_SCHEMA or doc["seed"] != SEED
                or doc["configs"] != [list(c) for c in CONFIGS]
                or set(doc["entries"]) != set(MATCH_OHM)):
            raise ValueError("wrong observation manifest")
        sources.append((source, doc, hashlib.sha256(raw).hexdigest(), len(raw)))
    sources.sort(key=lambda item:item[1]["event_bounds"][0])
    position = 0
    for _, doc, _, _ in sources:
        lo, hi = doc["event_bounds"]
        if position != lo or hi <= lo or hi - lo != doc["count"]:
            raise ValueError("worker event bounds do not form one exact prefix")
        position = hi
    if position != expected or len({x[1]["nominal_v_m_s"] for x in sources}) != 1:
        raise ValueError("wrong cohort count or velocity across workers")
    return sources


def _read_match(sources, match, prefix=None):
    blocks = []
    position = 0
    for path, manifest, _, _ in sources:
        for entry in manifest["entries"][match]:
            if prefix is not None and position >= prefix:
                return _join(blocks)
            file = path.parent / entry["path"]
            if file.name != entry["path"] or file.is_symlink():
                raise ValueError("unexpected observation member path")
            raw = file.read_bytes()
            if (not 0 < len(raw) <= CAP or len(raw) != entry["bytes"]
                    or hashlib.sha256(raw).hexdigest() != entry["sha256"]):
                raise ValueError("observation member integrity mismatch")
            with np.load(io.BytesIO(raw), allow_pickle=False) as packet:
                n = entry["count"]
                part = {k: packet[k] for k in ("obs", "peak", "integral", "id", "x", "z")}
            if (part["obs"].dtype != FIELDS or part["obs"].shape != (len(CONFIGS), n)
                    or part["peak"].shape != (n, 2) or part["integral"].shape != (n, 2)
                    or part["id"].dtype != np.dtype("<u8") or entry["first"] != position
                    or not np.array_equal(part["id"], np.arange(position, position + n))
                    or part["x"].shape != (n,) or part["z"].shape != (n,)
                    or any(not np.isfinite(part[k]).all() for k in ("peak", "integral", "x", "z"))):
                raise ValueError("observation cohort or wire shape mismatch")
            if prefix is not None and position + n > prefix:
                sl = slice(0, prefix - position)
                part = {k:v[:, sl] if k == "obs" else v[sl] for k,v in part.items()}
            position += n
            blocks.append(part)
    return _join(blocks)


def _dataset(block, config, resistance):
    observed = block["obs"][config]
    q_total = block["integral"] / (1. / (.01 + 1. / resistance))
    return dict(event=block["id"], x=block["x"], z=block["z"],
                peak_raw=block["peak"], charge_load=q_total, charge_nino=block["integral"]/100.,
                hits=np.column_stack((_flags(observed, 0), _flags(observed, 1))),
                nearest_hit=np.column_stack((_flags(observed, 2), _flags(observed, 3))),
                dual=_flags(observed, 4), **{k: observed[k] for k in FIELDS.names if k != "flags"})


def _paired_diagnostics(data, mask, style):
    """Reconstruct independently calibrated mean time on the same parity cohort."""
    event = data["event"][mask]
    lead, tot = data["ts_pair"][mask], data["tot_pair"][mask]
    valid = np.isfinite(lead).all(axis=1) & np.isfinite(tot).all(axis=1)
    train = valid & ((event & 1) == 0)
    test = valid & ((event & 1) != 0)
    result = dict(n_train=int(train.sum()), n_test=int(test.sum()), independent_end_mean_ps=None)
    if style != "none":
        fit = [v1.slew(tot[train,i], lead[train,i], tot[test,i], style) for i in (0,1)]
        if all(x is not None for x in fit):
            independent = lead[test].mean(axis=1) - .5 * (fit[0] + fit[1])
            result["independent_end_mean_ps"] = v1.distribution(independent * 1000., core=True)
    return result


def _metrics(data, cohort, style, velocity):
    result = {}
    for region,(lo,hi) in v1.FIDUCIALS.items():
        use = cohort & (data["x"] >= lo) & (data["x"] <= hi)
        row = v1.summarize_fiducial(data,use,style,velocity)
        row["time"]["dual_mean"]["another_calibration_same_holdout"] = _paired_diagnostics(data,use,style)
        long = row["longitudinal"]
        long["mean_tot_common_correction_same_cohort_mm"] = (
            long["raw_paired_tot_holdout_mm"] if row["time"]["dual_mean"]["corrected_paired_holdout_ps"] is not None else None)
        result[region] = row
    return result


def _csv_row(match, population, config, metrics):
    s, n, t = config
    m = metrics["full_98mm"]
    eff = m["efficiency"]
    dual = m["time"]["dual_mean"]
    raw, slew = dual["paired_raw_holdout_ps"], dual["corrected_paired_holdout_ps"]
    ends = dual["another_calibration_same_holdout"]["independent_end_mean_ps"]
    z = m["longitudinal"]
    rev = z["corrected_paired_holdout_mm"]
    core = lambda x: x["gaussian_core"]["sigma_ps"] if x else None
    scatter = lambda x: x["std"] if x else None
    return dict(match=match,cohort=population,shaper=s,input_noise_mV=n,threshold_mV=t,
        n=m["n_events"],left_n=eff["left_any"]["n"],right_n=eff["right_any"]["n"],dual_n=eff["dual_same_strip"]["n"],
        geometric_dual_n=eff["dual_geometric_strip"]["n"],dual_eff=eff["dual_same_strip"]["fraction"],
        active_dual_denominator=metrics["active_87mm"]["n_events"],
        active_dual_n=metrics["active_87mm"]["efficiency"]["dual_same_strip"]["n"],
        raw_v_med_L_mV=m["geometric_strip_raw_peak_mV"]["left"]["median"],
        raw_v_med_R_mV=m["geometric_strip_raw_peak_mV"]["right"]["median"],
        qeq_med_sum_fC=m["geometric_strip_window_charge_fC"]["total_load_sum_lr"]["median"],
        qnino_med_sum_fC=m["geometric_strip_window_charge_fC"]["nino_sum_lr"]["median"],
        cluster_hit_mean=m["cluster_size_dual"]["mean_conditional_detected"],
        cluster_counts=json.dumps(m["cluster_size_dual"]["counts"],separators=(",",":")),
        tot_dual_n=m["tot_ns"]["dual_mean"]["n"],tot_dual_p50_ns=m["tot_ns"]["dual_mean"]["median"],
        tot_dual_censored_n=m["tot_ns"]["dual_mean"]["n_censored_or_no_lead"],
        tot_dual_peak_centers_ns=json.dumps(m["tot_ns"]["dual_mean"]["histogram"]["peak_bin_centers_ns"],separators=(",",":")),
        even_train_n=dual["n_train_tot_valid"],odd_test_n=dual["n_holdout_tot_valid"],
        raw_dual_time_core_ps=core(raw),raw_dual_time_rms_ps=scatter(raw),
        mean_tot_time_core_ps=core(slew),mean_tot_time_rms_ps=scatter(slew),
        per_end_time_core_ps=core(ends),per_end_time_rms_ps=scatter(ends),
        left_time_core_ps=core(m["time"]["left"]["raw_holdout_ps"]),
        right_time_core_ps=core(m["time"]["right"]["raw_holdout_ps"]),
        raw_z_n=z["raw_holdout_mm"]["n"],raw_z_sigma_mm=scatter(z["raw_holdout_mm"]),
        raw_z_bias_mm=z["raw_holdout_mm"]["mean"],per_end_z_sigma_mm=scatter(rev),
        per_end_z_bias_mm=rev["mean"] if rev else None)


def _parameters(shaper, noise, threshold, tau, gain, stretch, tdc, jitter, seed, polarity, style, resistance):
    z_eq = 1. / (.01 + 1. / resistance)
    _,power = v1.impulse_gain("cr_rc" if shaper == "cr_rc_norm" else shaper, tau)
    imp = v1.impulse_gain("cr_rc" if shaper == "cr_rc_norm" else shaper,tau)[0]
    if shaper == "cr_rc_norm":
        imp = 1.
        a = math.exp(-DT_NS/tau)
        b = -math.expm1(-DT_NS/tau)
        power = math.sqrt(2./(b*(1.+a)**3))
    return dict(shaper=shaper,tau_ns=tau,input_referred_noise_mV=noise,
                comparator_noise_rms_mV=noise*gain*power,threshold_mV=threshold,gain=gain,
                threshold_impulsive_input_load_equivalent_fC=threshold*DT_NS*1000./(gain*z_eq*imp) if imp else None,
                r_match_ohm=None if math.isinf(resistance) else resistance,effective_load_ohm=z_eq,
                nino_stretch_ns=stretch,tdc_bin_ps=tdc,elec_jitter_ps=jitter,seed=seed,polarity=polarity,slewing=style)


def _semantics():
    return dict(
        raw_window="signed 0 to 19.975 ns cache integral using trapezoidal sample endpoints",
        voltage_calibration="cr_rc_norm has unit positive peak for a unit one-bin 25 ps impulse; pulse-family response still depends on shape",
        noise="event-keyed Gaussian sample RMS before shaping and gain; output RMS separately reported; counts include electronic noise triggers",
        trigger="any same-strip two-ended coincidence or any hit at single end, geometric strip preferred",
        tot="10 ns minimum high time, contiguous analog highs and retrigger preserved, unresolved trailing edge censored",
        time="dual mean TOT and per-end alternative fitted on even IDs and evaluated on the same paired TOT-valid odd IDs",
        longitudinal="raw time-difference primary; common mean-TOT time correction preserves the same-cohort raw z, per-end correction is diagnostic",
        random_stream="PCG64 SeedSequence([seed,event_id]), physical-strip-major: jitter Gaussian, common phase uniform, then noise and stationary state",
    )


def combine_observations(manifests, out_dir, expected=50000, prefix=5000):
    """Reduce compact observation shards without estimating or pooling fitted results."""
    if not 0 < prefix <= expected:
        raise ValueError("expected a bounded first-N cohort")
    start = time.monotonic()
    sources = _load_sources(manifests,expected)
    velocity = sources[0][1]["nominal_v_m_s"]
    out = Path(out_dir)
    out.mkdir(parents=True)
    pair = None
    csv_rows = []
    reports = []
    for name, resistance in MATCH_OHM.items():
        block = _read_match(sources,name)
        observed = block["id"]
        if not np.array_equal(observed,np.arange(expected,dtype="<u8")):
            raise ValueError("full matrix is not exactly the requested event IDs")
        # No copy of waveforms at reduction. Verify each load has a byte-exact cohort.
        pin = hashlib.sha256(block["id"].tobytes()+block["x"].tobytes()+block["z"].tobytes()).hexdigest()
        if pair is None:
            pair = pin
        if pin != pair:
            raise ValueError("paired-load coordinates changed across full production")
        for label,count in (("full",expected),("prefix",prefix)):
            cohort = observed < count
            rows = []
            for i,c in enumerate(CONFIGS):
                s,n,t = c
                fields = _dataset(block,i,resistance)
                m = _metrics(fields,cohort,"cdf_lut",velocity)
                knobs = _parameters(s,n,t,TAU_NS,1.,STRETCH_NS,TDC_PS,JITTER_PS,SEED,1,"cdf_lut",resistance)
                rows.append(dict(parameters=knobs,metrics=m))
                csv_rows.append(_csv_row(name,label,c,m))
            payload = dict(match=name,cohort=label,n_events=count,event_set_sha256_full=pair,
                           nominal_v_m_s=velocity,configs=rows,semantics=_semantics(),**v1.FLAGS)
            # Bounded per shaper files regardless of the number of histogram bins.
            for shaper in SHAPERS:
                selected = [r for r in rows if r["parameters"]["shaper"] == shaper]
                compact = dict(payload,configs=selected,shaper=shaper)
                body = (json.dumps(compact,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
                reports.append(dict(match=name,cohort=label,shaper=shaper,count=count,
                                    **_exclusive(out/("ELECTRONICS_%s_%s_%s.json"%(name,label,shaper)),body)))
    table = io.StringIO(newline="")
    writer = csv.DictWriter(table,fieldnames=list(csv_rows[0]))
    writer.writeheader()
    writer.writerows(csv_rows)
    tab = _exclusive(out/"ELECTRONICS_STAGE2_COMPARISON.csv",table.getvalue().encode())
    index = dict(schema="SIGNALS_4STACK_STAGE2_ELECTRONICS_1",match_count=len(MATCH_OHM),
                 full_paired_events=expected,prefix_paired_events=prefix,settings_per_load=len(CONFIGS),
                 csv_rows=len(csv_rows),csv=tab,per_match=reports,paired_id_xyz_sha256=pair,
                 input_manifests=[dict(path=str(src),sha256=sha,bytes=n) for src,_,sha,n in sources],
                 nominal_v_m_s=velocity,author_reduction_wall_s=time.monotonic()-start,
                 semantics=_semantics(),**v1.FLAGS)
    path = out/"ELECTRONICS_STAGE2_INDEX.json"
    _exclusive(path,_json(index))
    return path


def _read_raw(paths, configs, **kwargs):
    blocks = []
    inputs = []
    rm = None
    velocity = None
    last = None
    for path in v1.validate_paths(paths):
        q,scale,x,z,event,strip,r,v,pin = v1.read_cache(path)
        if last is not None and int(event[0]) <= last:
            raise ValueError("source cache event identities overlap or change order")
        if r is not None:
            if rm is not None and r != rm:
                raise ValueError("mixed cache termination")
            rm = r
        if v is not None:
            if velocity is not None and v != velocity:
                raise ValueError("mixed cache velocity")
            velocity = v
        last = int(event[-1])
        blocks.append(_arrays(q,scale,x,z,event,strip,configs,**kwargs))
        inputs.append(pin)
    return _join(blocks),rm,velocity,inputs


def verify_prefix_cache(paths, manifests, match, expected=50000, prefix=5000):
    """Verify raw compressed first-N independently re-read by the scanner."""
    key = match_label(match)
    sources = _load_sources(manifests,expected)
    saved = _read_match(sources,key,prefix=prefix)
    reread,r,v,pins = _read_raw(paths,CONFIGS)
    if (r != MATCH_OHM[key] or v != sources[0][1]["nominal_v_m_s"]
            or not np.array_equal(reread["id"], np.arange(prefix,dtype="<u8"))
            or any(reread[k].tobytes() != saved[k].tobytes() for k in saved)):
        raise ValueError("cache whole-prefix independently replayed observables differ")
    return dict(match=key,events=prefix,settings=len(CONFIGS),checks="all compact arrays byte-exact",shards=pins)


def summarize(paths, shaper="cr_rc",tau_ns=.4,gain=1.,noise_mv=0.,threshold_mv=.5,
              nino_stretch_ns=10.,tdc_bin_ps=25.,elec_jitter_ps=8.,slewing="cdf_lut",
              fiducial="full_98mm",r_match_ohm=None,nominal_v_m_s=None,seed=SEED,polarity=1):
    start = time.monotonic()
    if (shaper not in ("none","cr_rc","cr_rc_norm","rc_lp") or slewing not in ("none","cdf_lut","poly_tot")
            or fiducial not in v1.FIDUCIALS or polarity not in (-1,1) or not isinstance(seed,int) or seed < 0):
        raise ValueError("invalid tuning mode")
    scalars = (tau_ns,gain,noise_mv,threshold_mv,nino_stretch_ns,tdc_bin_ps,elec_jitter_ps)
    if (not all(math.isfinite(x) for x in scalars) or min(scalars) < 0
            or tau_ns < 1.e-4 or tau_ns > 1000. or gain <= 0 or threshold_mv <= 0):
        raise ValueError("invalid front-end calibration")
    config = ((shaper,noise_mv,threshold_mv),)
    data,r,v,pins = _read_raw(paths,config,tau_ns=tau_ns,gain=gain,stretch_ns=nino_stretch_ns,
                             tdc_bin_ps=tdc_bin_ps,jitter_ps=elec_jitter_ps,seed=seed,polarity=polarity)
    if (r_match_ohm is not None and r is not None and r_match_ohm != r
            or nominal_v_m_s is not None and v is not None and nominal_v_m_s != v):
        raise ValueError("requested termination or propagation calibration differs from cache")
    r = r_match_ohm if r_match_ohm is not None else (r if r is not None else 200.)
    v = nominal_v_m_s if nominal_v_m_s is not None else (v if v is not None else 1.58e8)
    if not r > 0. or not 0. < v <= 299792458.:
        raise ValueError("invalid termination or propagation calibration")
    obs = _dataset(data,0,r)
    metrics = _metrics(obs,np.ones(len(data["id"]),dtype=bool),slewing,v)
    knobs = _parameters(shaper,noise_mv,threshold_mv,tau_ns,gain,nino_stretch_ns,
                        tdc_bin_ps,elec_jitter_ps,seed,polarity,slewing,r)
    knobs.update(nominal_v_m_s=v,fiducial=fiducial)
    return dict(parameters=knobs,metrics=metrics,cache_shards=pins,events=len(data["id"]),
                wall_s=time.monotonic()-start,semantics=_semantics(),**v1.FLAGS)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("paths",nargs="+")
    p.add_argument("--shaper",choices=("none","cr_rc","cr_rc_norm","rc_lp"),default="cr_rc")
    p.add_argument("--tau-ns",type=float,default=.4)
    p.add_argument("--gain",type=float,default=1.)
    p.add_argument("--noise-mv",type=float,default=0.,help="input-referred sample RMS in mV")
    p.add_argument("--threshold-mv",type=float,default=.5)
    p.add_argument("--nino-stretch-ns",type=float,default=10.)
    p.add_argument("--tdc-bin-ps",type=float,default=25.)
    p.add_argument("--elec-jitter-ps",type=float,default=8.)
    p.add_argument("--slewing",choices=("none","cdf_lut","poly_tot"),default="cdf_lut")
    p.add_argument("--fiducial",choices=tuple(v1.FIDUCIALS),default="full_98mm")
    p.add_argument("--r-match-ohm",type=float)
    p.add_argument("--nominal-v-m-s",type=float)
    p.add_argument("--polarity",type=int,choices=(-1,1),default=1)
    p.add_argument("--seed",type=int,default=SEED)
    p.add_argument("--output",type=Path)
    args=vars(p.parse_args(argv))
    output=args.pop("output")
    raw=_json(summarize(**args))
    if output is None:
        print(raw.decode(),end="")
    else:
        _exclusive(output,raw)


if __name__=="__main__":
    main()
