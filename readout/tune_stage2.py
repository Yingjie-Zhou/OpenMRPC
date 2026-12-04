"""Read and tune 4-stack v2 caches, or reduce packed production observations."""

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import time

import electronics_reference as base
from electronics_lp2 import lp2, lp2_unit_noise


v1 = base.v1
np = base.np
REFERENCE_TUNER_SHA = "eaf87f5ea468068348144e209ccb4af3cbff21c196128a97e1da1d4c939a751b"
if hashlib.sha256(Path(base.__file__).read_bytes()).hexdigest() != REFERENCE_TUNER_SHA:
    raise ValueError("unchanged v1 comparator implementation SHA256 differs")

CALIBRATION_SHA = "9e2b3e4bdcf1eb0133e024e75f3a7664ef5fdfbccff5a71c9b390806530d940d"
COHORTS = {"inclined": 20000, "vertical": 5000}
TAUS = (.55, .75, .95)
SNRS = (6, 4, 3)
CONFIGS = tuple((tau, snr) for tau in TAUS for snr in SNRS)
THETA = (0, 15, 20, 25, 30)
Z_WINDOW_MM = 320.
DEFAULT_THRESHOLD = .25
DEFAULT_TAU = .75
STRETCH = 9.25
OBSERVATIONS = base.OBSERVATIONS
WIRE = ("obs", "noise", "peak", "integral", "id", "x", "z", "theta_rad", "phi_rad")
PAIRED_WIRE = ("id", "x", "z", "theta_rad", "phi_rad")
ALTITUDE_KEYS = ("theta_rad", "phi_rad")
SCHEMA = "SIGNALS_4STACK_V2_OBSERVATIONS_1"


def calibration_reference(value):
    """Accept the pinned JSON path, or a dict decoded from its exact bytes."""
    if isinstance(value, dict):
        doc = value
    else:
        body = Path(value).read_bytes()
        if hashlib.sha256(body).hexdigest() != CALIBRATION_SHA:
            raise ValueError("v1 fixed calibration-reference SHA256 differs")
        doc = json.loads(body)
    peak = doc["reference_peak_mV"]
    amplitudes = [doc["postfilter_noise_mV_by_snr"][str(s)] for s in SNRS]
    if (doc["schema"] != "SIGNALS_4STACK_V2_LP2_REFERENCE_1" or
            peak != 0.38783876706564563 or doc["threshold_mV"] != DEFAULT_THRESHOLD or
            amplitudes != [peak/s for s in SNRS]):
        raise ValueError("invalid common reference amplitude, SNR or comparator threshold")
    return doc


def _track(theta, phi, n, cohort=None):
    for arr, limit in ((theta, math.pi/6), (phi, 2.*math.pi)):
        if arr.shape != (n,) or not np.isfinite(arr).all() or np.any((arr < 0.) | (arr > limit)):
            raise ValueError("invalid theta/phi metadata")
    if np.any(phi == 2.*math.pi) or (cohort == "vertical" and (np.any(theta) or np.signbit(theta).any())):
        raise ValueError("vertical theta must be exact +0.0 and phi within [0,2pi)")


def _join(parts):
    if not parts:
        raise ValueError("no electronics parts")
    return {k:np.concatenate([a[k] for a in parts], axis=1 if k in ("obs", "noise") else 0)
            for k in WIRE}


def _postfiltered_noise(noise, state, shaper, tau):
    if shaper == "lp2":
        return lp2_unit_noise(noise, state, tau)
    if shaper == "none":
        return noise
    _, norm = v1.impulse_gain("cr_rc" if shaper == "cr_rc_norm" else shaper, tau)
    if shaper == "cr_rc_norm":
        a = math.exp(-base.DT_NS/tau)
        b = -math.expm1(-base.DT_NS/tau)
        norm = math.sqrt(2./(b*(1.+a)**3))
    return base._colored(noise, state, shaper, tau) / norm


def _batch(q, scale, event, x, strip, settings, gain, stretch, tdc, jitter, seed, polarity):
    # settings: (shaper, tau_ns, comparator noise RMS mV, threshold mV)
    row = np.arange(len(event))
    near = np.argmin(abs(x[:, None] - v1.CENTERS), axis=1)
    local = np.argmax(strip == near[:, None], axis=1)
    if not np.all(strip[row, local] == near):
        raise ValueError("cache omits the geometric strip")
    raw = q.astype(np.float64)
    raw *= scale[:, None, None, None]
    central = raw[row, local]
    peak = np.max(polarity*central, axis=-1)
    charge = (central.sum(axis=-1) - .5*(central[...,0]+central[...,-1])) * base.DT_NS * 1000.
    if polarity < 0:
        raw *= -1.
    lag, phase, noise, state = base._random_inputs(event, strip, any(c[2] for c in settings),
                                                   jitter, tdc, seed)
    if noise is not None:
        noise = noise.astype(np.float64)
        state = state.astype(np.float64)
    obs = np.empty((len(settings),len(event)),dtype=base.FIELDS)
    dark = np.zeros((len(settings),len(event)),dtype="u1")
    for shaper, tau in dict.fromkeys(s[:2] for s in settings):
        signal = (lp2(raw.copy(), tau) if shaper == "lp2" else base.shape(raw.copy(), shaper, tau)) * gain
        aliases = {i:c for i,c in enumerate(settings) if c[:2] == (shaper,tau)}
        norm = _postfiltered_noise(noise,state,shaper,tau) if any(c[2] for c in aliases.values()) else None
        dark_peaks = norm.max(axis=-1) if norm is not None else None
        for i, (_, _, sigma, threshold) in aliases.items():
            analog = signal if sigma == 0. else signal + sigma*norm
            obs[i] = base._row_observations(analog,analog.max(axis=-1),local,lag,phase,threshold,stretch,tdc)
            if sigma:
                active = sigma*dark_peaks >= threshold
                dark[i] = active[:,:,0].any(axis=1)
                dark[i] |= active[:,:,1].any(axis=1).astype("u1") << 1
                dark[i] |= active.all(axis=2).any(axis=1).astype("u1") << 2
    return obs,dark,peak,charge


def _observations(q, scale, x, z, event, strip, theta, phi, settings, gain=1., stretch=STRETCH,
                  tdc=base.TDC_PS, jitter=base.JITTER_PS, seed=base.SEED, polarity=1):
    blocks = []
    for start in range(0,len(event),96):
        sl = slice(start,start+96)
        blocks.append(_batch(q[sl],scale[sl],event[sl],x[sl],strip[sl],settings,
                             gain,stretch,tdc,jitter,seed,polarity))
    data = {name:np.concatenate([part[i] for part in blocks],axis=1 if i < 2 else 0)
            for i,name in enumerate(WIRE[:4])}
    data.update(id=event.astype("<u8",copy=False),x=x.astype("<f8",copy=False),
                z=z.astype("<f8",copy=False),theta_rad=theta.astype("<f8",copy=False),
                phi_rad=phi.astype("<f8",copy=False))
    return data


def _settings(reference):
    return tuple(("lp2",tau,reference["postfilter_noise_mV_by_snr"][str(snr)],reference["threshold_mV"])
                 for tau,snr in CONFIGS)


class Scanner:
    """Build complete one-cohort/one-worker packets from paired 25-ps cache slabs."""

    def __init__(self, cohort, reference):
        if cohort not in COHORTS:
            raise ValueError("unknown cosmic cohort")
        self.cohort = cohort
        self.reference = calibration_reference(reference)
        self.settings = _settings(self.reference)
        self.parts = {}
        self.velocity = None
        self.wall_s = 0.
        self.sealed = False

    def add(self, match, q, scale_mV, x, z, id, strip_index, nominal_v_m_s, theta_rad, phi_rad):
        if self.sealed:
            raise ValueError("observations already emitted")
        start = time.monotonic()
        key = base.match_label(match)
        q,scale,x,z,event,strip,theta,phi = map(np.asarray,(q,scale_mV,x,z,id,strip_index,theta_rad,phi_rad))
        base._check_input(q,scale,x,z,event,strip)
        _track(theta,phi,len(event),self.cohort)
        velocity = float(nominal_v_m_s)
        if self.velocity is None:
            self.velocity = velocity
        parts = self.parts.setdefault(key,[])
        if (not 0. < velocity <= 299792458. or self.velocity != velocity or
                np.any(np.diff(event.astype(np.int64)) != 1) or
                (parts and int(parts[-1]["id"][-1])+1 != int(event[0]))):
            raise ValueError("velocity or contiguous cohort extent changed")
        parts.append(_observations(q,scale,x,z,event,strip,theta,phi,self.settings))
        self.wall_s += time.monotonic()-start

    def finish(self, out_dir):
        if self.sealed or set(self.parts) != set(base.MATCH_OHM):
            raise ValueError("four pairs of observations required")
        data = {key:_join(blocks) for key,blocks in self.parts.items()}
        anchor = data["r_200"]
        out = Path(out_dir)
        for part in data.values():
            if any(part[name].tobytes() != anchor[name].tobytes() for name in PAIRED_WIRE):
                raise ValueError("load pair coordinate or angle wire differs")
        out.mkdir(parents=True)
        count = len(anchor["id"])
        nmax = (base.CAP-65536)//(len(CONFIGS)*(base.FIELDS.itemsize+1)+72)
        entries = {}
        for key,part in data.items():
            rows = []
            for j in range(0,count,nmax):
                sl = slice(j,j+nmax)
                doc = io.BytesIO()
                np.savez_compressed(doc,**{k:v[:,sl] if k in ("obs","noise") else v[sl] for k,v in part.items()})
                first = int(part["id"][j])
                pin = base._exclusive(out/("%s_%05d.npz"%(key,first)),doc.getvalue())
                rows.append(dict(first=first,count=len(part["id"][sl]),**pin))
            entries[key] = rows
        manifest = dict(schema=SCHEMA,cohort=self.cohort,count=count,seed=base.SEED,
            event_bounds=[int(anchor["id"][0]),int(anchor["id"][-1])+1],nominal_v_m_s=self.velocity,
            calibration_reference_sha256=CALIBRATION_SHA,configs=[list(x) for x in CONFIGS],
            settings=[list(x) for x in self.settings],entries=entries,wall_s=self.wall_s,**v1.FLAGS)
        base._exclusive(out/OBSERVATIONS,base._json(manifest))
        self.parts.clear()
        self.sealed = True
        return out/OBSERVATIONS


def _manifest_sources(manifests, expected):
    groups = {cohort:[] for cohort in expected}
    settings = None
    for src in map(Path,manifests):
        if src.is_dir():
            src = src/OBSERVATIONS
        body = src.read_bytes()
        doc = json.loads(body)
        cohort = doc["cohort"]
        if settings is None:
            settings = doc["settings"]
        if (not 0 < len(body) <= base.CAP or doc["schema"] != SCHEMA or cohort not in groups or
                doc["seed"] != base.SEED or doc["calibration_reference_sha256"] != CALIBRATION_SHA or
                doc["configs"] != [list(x) for x in CONFIGS] or doc["settings"] != settings or
                set(doc["entries"]) != set(base.MATCH_OHM) or any(doc[k] is not v for k,v in v1.FLAGS.items())):
            raise ValueError("electronics manifest differs")
        pin = dict(path=str(src.resolve()),bytes=len(body),sha256=hashlib.sha256(body).hexdigest())
        groups[cohort].append((doc,src,pin))
    for cohort,sources in groups.items():
        if not sources:
            raise ValueError("missing cohort "+cohort)
        sources.sort(key=lambda x:x[0]["event_bounds"][0])
        first = sources[0][0]["event_bounds"][0]
        cursor = first
        for doc,_,_ in sources:
            lo,hi = doc["event_bounds"]
            if lo != cursor or doc["count"] <= 0 or hi-lo != doc["count"]:
                raise ValueError("manifest ID extents overlap or leave a gap")
            cursor = hi
        if cursor-first != expected[cohort] or (cohort == "inclined" and first != 0):
            raise ValueError("wrong cohort denominator")
    velocities = {doc["nominal_v_m_s"] for group in groups.values() for doc,_,_ in group}
    peak = .38783876706564563
    required = [list(x) for x in _settings(dict(
        postfilter_noise_mV_by_snr={str(s):peak/s for s in SNRS},threshold_mV=DEFAULT_THRESHOLD))]
    if len(velocities) != 1 or not 0. < next(iter(velocities)) <= 299792458. or settings != required:
        raise ValueError("wrong fixed electronics calibration or velocity")
    return groups,tuple(tuple(row) for row in settings),next(iter(velocities))


def _read_match(sources, key, prefix=None):
    parts = []
    rest = prefix
    for doc,src,_ in sources:
        cursor,end = doc["event_bounds"]
        for entry in doc["entries"][key]:
            name = entry["path"]
            path = src.parent/name
            if path.name != name or path.is_symlink():
                raise ValueError("unexpected observation member path")
            body = path.read_bytes()
            if (not 0 < len(body) <= base.CAP or len(body) != entry["bytes"] or
                    hashlib.sha256(body).hexdigest() != entry["sha256"]):
                raise ValueError("observation member integrity mismatch")
            with np.load(io.BytesIO(body),allow_pickle=False) as f:
                part = {k:f[k] for k in WIRE}
            n = entry["count"]
            if (n <= 0 or cursor != entry["first"] or
                    not np.array_equal(part["id"],np.arange(cursor,cursor+n,dtype="<u8")) or
                    part["id"].dtype != np.dtype("<u8") or part["obs"].dtype != base.FIELDS or
                    part["obs"].shape != (len(CONFIGS),n) or part["noise"].shape != (len(CONFIGS),n) or
                    part["noise"].dtype != np.dtype("u1") or
                    any(part[k].shape != (n,) for k in PAIRED_WIRE[1:]) or
                    any(part[k].shape != (n,2) for k in ("peak","integral")) or
                    any(not np.isfinite(part[k]).all() for k in ("x","z","peak","integral"))):
                raise ValueError("invalid observation wire extent")
            _track(part["theta_rad"],part["phi_rad"],n,doc["cohort"])
            if rest is not None and rest <= n:
                parts.append({k:v[:,:rest] if k in ("obs","noise") else v[:rest] for k,v in part.items()})
                return _join(parts)
            parts.append(part)
            if rest is not None:
                rest -= n
            cursor += n
        if cursor != end:
            raise ValueError("observation shards do not close the event manifest")
    if rest is not None:
        raise ValueError("cache prefix exceeds complete observations")
    return _join(parts)


def _selection(block, z_window_mm, max_theta_deg, fiducial="full_98mm"):
    if not (math.isfinite(z_window_mm) and 0. < z_window_mm <= 420.
            and math.isfinite(max_theta_deg) and 0. <= max_theta_deg <= 30.):
        raise ValueError("z and theta cuts cannot exceed the board and angular support")
    lo,hi = v1.FIDUCIALS[fiducial]
    half_width = .0005*z_window_mm
    return ((np.abs(block["z"]-.210) <= half_width) &
            (block["theta_rad"] <= math.radians(max_theta_deg)) &
            (block["x"] >= lo) & (block["x"] <= hi))


def _metrics(block, i, eligible, stretch, velocity, slewing):
    Id = block["id"][eligible]
    obs,dark = block["obs"][i][eligible],block["noise"][i][eligible]
    n = len(Id)
    dual = base._flags(obs,4)
    clusters = obs["cluster"]
    either = obs["cluster_any"]
    both_found = int(dual.sum())
    c = np.bincount(clusters,minlength=10)
    c_any = np.bincount(either,minlength=10)
    pair = obs["ts_pair"]
    mean_time = pair.mean(axis=1)
    total = obs["tot_pair"].mean(axis=1)
    odd = (Id & 1) != 0
    valid = np.isfinite(total) & np.isfinite(mean_time)
    train,held = valid & ~odd,valid & odd
    correction = None
    corrected = None
    if slewing != "none":
        correction = v1.slew(total[train],mean_time[train],total[held],slewing)
        if correction is not None:
            corrected = v1.distribution((mean_time[held]-correction)*1000.,core=True)
    # Center component windows on a fixed model/lab 2.50-ns peak spacing.
    # Counts in these windows are distinct from unrestricted histogram maxima.
    bin_centers = stretch + 2.5*np.arange(3)
    edges = np.r_[stretch-1.25,bin_centers+1.25]
    tot_counts = [int(np.count_nonzero((low <= total)&(total < high))) for low,high in zip(edges,edges[1:])]
    n_tot = int(valid.sum())
    dt = pair[:,0]-pair[:,1]
    paired_dt = dt[dual & np.isfinite(dt)]
    span = np.percentile(paired_dt,[2.,98.]) if len(paired_dt) else None
    z = 1000.*(.210+.5e-9*velocity*dt-block["z"][eligible])
    raw = v1.distribution(mean_time[held]*1000.,core=True)
    raw_all = v1.distribution(mean_time[odd]*1000.,core=True)
    per_end_tot = obs["tot_pair"]
    return dict(
        n=n, left_n=int(base._flags(obs,0).sum()), right_n=int(base._flags(obs,1).sum()), dual_n=both_found,
        dual_eff=both_found/n if n else None, nearest_dual_n=int((base._flags(obs,2)&base._flags(obs,3)).sum()),
        noise_only_left_n=int(np.count_nonzero(dark&1)), noise_only_right_n=int(np.count_nonzero(dark&2)),
        noise_only_dual_n=int(np.count_nonzero(dark&4)),
        noise_only_measured_denominator=n,
        mean_cl=float(clusters[dual].mean()) if both_found else None,
        mean_cl_unconditional=float(clusters.mean()) if n else None,
        mean_cl_any_end=float(either[either>0].mean()) if np.any(either) else None,
        c1=int(c[1]),c2=int(c[2]),c3=int(c[3]),c4_plus=int(c[4:].sum()),
        cluster_denominator_detected=both_found,cluster_counts=c.tolist(),cluster_any_end_counts=c_any.tolist(),
        tot_denominator=n_tot,tot_censored_dual_n=both_found-n_tot,
        p1=tot_counts[0],p2=tot_counts[1],p3=tot_counts[2],tot_other_n=n_tot-sum(tot_counts),
        p1_p2=tot_counts[0]/tot_counts[1] if tot_counts[1] else None,
        p3_p2=tot_counts[2]/tot_counts[1] if tot_counts[1] else None,
        tot_family_edges_ns=edges.tolist(),tot_histogram=v1.histogram(total),
        tot_left_ns=v1.distribution(per_end_tot[:,0]),tot_right_ns=v1.distribution(per_end_tot[:,1]),
        tot_dual_mean_ns=v1.distribution(total),
        train_even_tot_valid_n=int(train.sum()),test_odd_tot_valid_n=int(held.sum()),
        odd_dual_n=int(np.count_nonzero(dual & odd)),all_even_n=int(np.count_nonzero(~odd)),
        all_odd_n=int(odd.sum()),raw_dual_mean_ps=raw,raw_all_dual_mean_odd_ps=raw_all,
        mean_tot_corrected_ps=corrected,
        slewing_span_ps=float(np.ptp(correction)*1000.) if correction is not None else None,
        tDiff_count=len(paired_dt),tDiff_p02_ns=float(span[0]) if span is not None else None,
        tDiff_p98_ns=float(span[1]) if span is not None else None,
        tDiff_2_98_ns=float(span[1]-span[0]) if span is not None else None,
        raw_z_odd_tot_valid_mm=v1.distribution(z[held]))


def _semantics():
    return dict(
        noise="The specified mV is the theoretical stationary RMS after filtering, at the comparator "
              "input and independent of signal gain. SNR uses the same archived R200 noiseless weaker-end "
              "median reference for every load, tau and angle. Pure-noise counts use the exact paired noise on zero signal.",
        threshold="Fixed 0.25 mV in the production sweep, anchored to the previous scan; actual laboratory "
                  "input-referred threshold and gain are uncalibrated in this data set.",
        front_end="Exact held-bin causal lp2; first comparator crossing, retriggerable 9.25 ns minimum, "
                  "25 ps TDC with event-common random phase, 8 ps independent channel jitter. Raw noise hits "
                  "are retained. Timing is conditional on same-strip dual acceptance.",
        rates="dual_eff=dual_n/n for any two-end same-strip hit; c1/c2/c3 use the number of chips firing at "
              "both ends over the same dual-detected events. One-or-both-end cluster counts are separate.",
        tot="First retriggered output pulse. Use the mean of the dual-end TOTs on the paired selected strip. "
            "Discard right-censored TOTs with explicit counts. P1/P2/P3 are disjoint width-2.5 ns component "
            "windows centered at stretch+[0,2.5,5.0] ns. Raw histograms remain independent diagnostics.",
        timing="Even IDs train the CDF-median LUT on mean TOT. Odd IDs evaluate paired raw and corrected "
               "mean time on the same TOT-valid sample. Also report all odd dual times, including censored TOT. "
               "Single-MRPC time is the dual mean of this simulated detector.",
        tdiff="Breadth P98 minus P02 of left minus right leading time (ns) on all accepted dual events.",
        cuts="Uniform midplane z is selected before discrimination. Theta=0 row uses the separately "
             "generated exact vertical cohort. Positive angle rows use the inclined cohort with inclusive cut.",
        random_stream="PCG64 SeedSequence([seed,event_id]); one physical channel-order sequence for jitter, "
                      "event-common TDC phase, Gaussian residuals and stationary state. Load and parameter variations reuse each draw.")


def _row(match, cohort, tau, snr, sigma, threshold, theta, n_input, m):
    raw = m["raw_dual_mean_ps"]
    corrected = m["mean_tot_corrected_ps"]
    wide = m["raw_all_dual_mean_odd_ps"]
    z = m["raw_z_odd_tot_valid_mm"]
    den = m["cluster_denominator_detected"]
    return dict(match=match,cohort=cohort,tau_ns=tau,SNR=snr,postfilter_noise_mV=sigma,
        threshold_mV=threshold,z_window_mm=Z_WINDOW_MM,max_theta_deg=theta,source_events=n_input,
        n=m["n"],dual_n=m["dual_n"],eff=m["dual_eff"],left_n=m["left_n"],right_n=m["right_n"],
        nearest_dual_n=m["nearest_dual_n"],noise_only_dual_n=m["noise_only_dual_n"],
        noise_only_denominator=m["noise_only_measured_denominator"],mean_cl=m["mean_cl"],
        mean_cl_unconditional=m["mean_cl_unconditional"],mean_cl_any_end=m["mean_cl_any_end"],
        c1=m["c1"],c2=m["c2"],c3=m["c3"],c4_plus=m["c4_plus"],cluster_denominator_detected=den,
        c1_fraction=m["c1"]/den if den else None,c2_fraction=m["c2"]/den if den else None,
        c3_fraction=m["c3"]/den if den else None,tot_dual_mean_median_ns=m["tot_dual_mean_ns"]["median"],
        p1=m["p1"],p2=m["p2"],p3=m["p3"],p1_p2=m["p1_p2"],p3_p2=m["p3_p2"],
        tot_family_other_n=m["tot_other_n"],tot_denominator=m["tot_denominator"],
        tot_censored_dual_n=m["tot_censored_dual_n"],train_even_tot_valid_n=m["train_even_tot_valid_n"],
        test_odd_tot_valid_n=m["test_odd_tot_valid_n"],odd_dual_n=m["odd_dual_n"],
        slewing_span_ps=m["slewing_span_ps"],tDiff_2_98_ns=m["tDiff_2_98_ns"],
        tDiff_p02_ns=m["tDiff_p02_ns"],tDiff_p98_ns=m["tDiff_p98_ns"],tDiff_n=m["tDiff_count"],
        sigma_t_raw_core_ps=raw["gaussian_core"]["sigma_ps"],sigma_t_raw_RMS_ps=raw["std"],
        sigma_t_raw_all_odd_core_ps=wide["gaussian_core"]["sigma_ps"],sigma_t_raw_all_odd_RMS_ps=wide["std"],
        sigma_t_meanTOT_core_ps=corrected["gaussian_core"]["sigma_ps"] if corrected else None,
        sigma_t_meanTOT_RMS_ps=corrected["std"] if corrected else None,raw_z_RMS_mm=z["std"])


def combine_observations(manifests, out_dir, expected=None):
    """Generate the 180-cell table from all author output shards."""
    start = time.monotonic()
    expected = COHORTS if expected is None else expected
    if set(expected) != set(COHORTS):
        raise ValueError("both vertical and inclined cohorts required")
    groups,settings,velocity = _manifest_sources(manifests,expected)
    rows,detail = [],[]
    identities = {}
    for key in base.MATCH_OHM:
        blocks = {cohort:_read_match(sources,key) for cohort,sources in groups.items()}
        for cohort,block in blocks.items():
            digest = hashlib.sha256(b"".join(block[k].tobytes() for k in PAIRED_WIRE)).hexdigest()
            if identities.setdefault(cohort,digest) != digest:
                raise ValueError("different track identities or coordinates across loads")
        for angle in THETA:
            cohort = "inclined" if angle else "vertical"
            block = blocks[cohort]
            use = _selection(block,Z_WINDOW_MM,angle)
            for i,(tau,snr) in enumerate(CONFIGS):
                _,_,sigma,threshold = settings[i]
                m = _metrics(block,i,use,STRETCH,velocity,"cdf_lut")
                row = _row(key,cohort,tau,snr,sigma,threshold,angle,len(block["id"]),m)
                rows.append(row)
                detail.append(dict(row=row,metrics=m))
    if len(rows) != 180:
        raise ValueError("incomplete design matrix")
    out = Path(out_dir)
    out.mkdir(parents=True,exist_ok=True)
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    table = base._exclusive(out/"CALIBRATION_V2_SWEEP.csv",stream.getvalue().encode("utf-8"))
    result = out/"CALIBRATION_V2_SUMMARY.json"
    base._exclusive(result,base._json(dict(schema="SIGNALS_4STACK_V2_NINO_CALIBRATION_SWEEP_1",
        rows=180,conditioning=_sweep_parameters(),cohort_counts=expected,nominal_v_m_s=velocity,
        calibration_reference_sha256=CALIBRATION_SHA,paired_track_wire_sha256=identities,
        csv=table,entries=detail,semantics=_semantics(),
        observation_manifests=[r[2] for s in groups.values() for r in s],
        reduction_wall_s=time.monotonic()-start,**v1.FLAGS)))
    return result


def _sweep_parameters():
    return dict(shaper="lp2",tau_ns=list(TAUS),SNR=list(SNRS),max_theta_deg=list(THETA),
                z_window_mm=Z_WINDOW_MM,nino_stretch_ns=STRETCH,tdc_bin_ps=base.TDC_PS,
                elec_jitter_ps=base.JITTER_PS,seed=base.SEED,threshold_mV=DEFAULT_THRESHOLD)


def _read_cached_wave(path, allow_legacy):
    parsed = v1.read_cache(path)
    q,scale,x,z,event,rank,match,velocity,pin = parsed
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != pin["sha256"]:
        raise ValueError("waveform bytes changed while reading theta/phi metadata")
    with np.load(io.BytesIO(raw),allow_pickle=False) as data:
        names = tuple(k for k in ALTITUDE_KEYS if k in data.files)
        if names == ALTITUDE_KEYS:
            theta,phi = (np.asarray(data[k]) for k in ALTITUDE_KEYS)
            metadata = "explicit_cache_theta_phi"
        elif not names and allow_legacy:
            theta,phi = np.zeros(len(event)),np.zeros(len(event))
            metadata = "legacy_v1_vertical_cache_without_theta_phi"
        else:
            raise ValueError("missing one or both track columns")
    _track(theta,phi,len(event))
    return q,scale,x,z,event,rank,theta,phi,match,velocity,pin,metadata


def _raw(paths, settings, allow_legacy=False, **kwargs):
    blocks,pins = [],[]
    resistance,velocity,kind,last = None,None,None,None
    for path in v1.validate_paths(paths):
        q,scale,x,z,event,rank,theta,phi,r,v,pin,k = _read_cached_wave(path,allow_legacy)
        if ((last is not None and int(event[0]) <= last) or
                (resistance is not None and r is not None and r != resistance) or
                (velocity is not None and v is not None and v != velocity) or
                (kind is not None and kind != k)):
            raise ValueError("unexpected cache shard order, mixed track schema, termination or velocity")
        resistance = r if r is not None else resistance
        velocity = v if v is not None else velocity
        kind,last = k,int(event[-1])
        blocks.append(_observations(q,scale,x,z,event,rank,theta,phi,settings,**kwargs))
        pins.append(pin)
    return _join(blocks),resistance,velocity,kind,pins


def verify_prefix_cache(paths, manifests, cohort, match, prefix, expected=None):
    groups,settings,velocity = _manifest_sources(manifests,COHORTS if expected is None else expected)
    key = base.match_label(match)
    if prefix <= 0:
        raise ValueError("positive replay extent required")
    saved = _read_match(groups[cohort],key,prefix)
    again,r,v,_,pins = _raw(paths,settings)
    if (r != base.MATCH_OHM[key] or v != velocity or
            any(again[k].tobytes() != saved[k].tobytes() for k in WIRE)):
        raise ValueError("replayed portable electronics observations differ")
    return dict(match=key,cohort=cohort,events=prefix,settings=len(settings),
                checks="all nine config wire and coordinate/angle arrays byte exact",shards=pins)


def summarize(paths, shaper="lp2",tau_ns=DEFAULT_TAU,gain=1.,noise_mv=0.,threshold_mv=DEFAULT_THRESHOLD,
              nino_stretch_ns=STRETCH,tdc_bin_ps=base.TDC_PS,elec_jitter_ps=base.JITTER_PS,
              slewing="cdf_lut",fiducial="full_98mm",r_match_ohm=None,nominal_v_m_s=None,
              seed=base.SEED,polarity=1,z_window_mm=420.,max_theta_deg=30.):
    start = time.monotonic()
    if (shaper not in ("lp2","none","cr_rc","cr_rc_norm","rc_lp") or
            slewing not in ("none","cdf_lut","poly_tot") or fiducial not in v1.FIDUCIALS or
            not isinstance(seed,int) or seed < 0 or polarity not in (-1,1)):
        raise ValueError("invalid electronics tuning mode")
    params = (tau_ns,gain,noise_mv,threshold_mv,nino_stretch_ns,tdc_bin_ps,elec_jitter_ps)
    if (not all(math.isfinite(x) for x in params) or min(params) < 0. or
            not 1.e-4 <= tau_ns <= 1000. or gain <= 0. or threshold_mv <= 0.):
        raise ValueError("invalid voltage, timing or comparator controls")
    config = ((shaper,tau_ns,noise_mv,threshold_mv),)
    block,r,v,metadata,pins = _raw(paths,config,allow_legacy=True,gain=gain,stretch=nino_stretch_ns,
                                   tdc=tdc_bin_ps,jitter=elec_jitter_ps,seed=seed,polarity=polarity)
    if ((r_match_ohm is not None and r is not None and r_match_ohm != r) or
            (nominal_v_m_s is not None and v is not None and nominal_v_m_s != v)):
        raise ValueError("requested termination or propagation calibration differs from cache")
    r = r_match_ohm if r_match_ohm is not None else (200. if r is None else r)
    v = nominal_v_m_s if nominal_v_m_s is not None else (1.58e8 if v is None else v)
    if not r > 0. or not 0. < v <= 299792458.:
        raise ValueError("invalid termination or propagation velocity")
    selected = _selection(block,z_window_mm,max_theta_deg,fiducial)
    metrics = _metrics(block,0,selected,nino_stretch_ns,v,slewing)
    metrics["geometric_raw_peak_L_mV"] = v1.distribution(block["peak"][selected,0])
    metrics["geometric_raw_peak_R_mV"] = v1.distribution(block["peak"][selected,1])
    metrics["geometric_raw_total_load_charge_both_fC"] = v1.distribution(
        block["integral"][selected].sum(axis=1)*(.01+1./r))
    return dict(events=len(block["id"]),selected_events=metrics["n"],track_metadata=metadata,
                parameters=dict(shaper=shaper,tau_ns=tau_ns,gain=gain,postfilter_noise_mV=noise_mv,
                    threshold_mV=threshold_mv,nino_stretch_ns=nino_stretch_ns,tdc_bin_ps=tdc_bin_ps,
                    elec_jitter_ps=elec_jitter_ps,slewing=slewing,seed=seed,polarity=polarity,
                    fiducial=fiducial,z_window_mm=z_window_mm,max_theta_deg=max_theta_deg,
                    r_match_ohm=None if math.isinf(r) else r,nominal_v_m_s=v),
                metrics=metrics,cache_shards=pins,wall_s=time.monotonic()-start,semantics=_semantics(),**v1.FLAGS)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("paths",nargs="+")
    p.add_argument("--shaper",choices=("lp2","none","cr_rc","cr_rc_norm","rc_lp"),default="lp2")
    p.add_argument("--tau-ns",type=float,default=DEFAULT_TAU)
    p.add_argument("--gain",type=float,default=1.)
    p.add_argument("--noise-mv",type=float,default=0.,help="stationary comparator RMS after filtering")
    p.add_argument("--threshold-mv",type=float,default=DEFAULT_THRESHOLD)
    p.add_argument("--nino-stretch-ns",type=float,default=STRETCH)
    p.add_argument("--tdc-bin-ps",type=float,default=base.TDC_PS)
    p.add_argument("--elec-jitter-ps",type=float,default=base.JITTER_PS)
    p.add_argument("--slewing",choices=("none","cdf_lut","poly_tot"),default="cdf_lut")
    p.add_argument("--fiducial",choices=tuple(v1.FIDUCIALS),default="full_98mm")
    p.add_argument("--r-match-ohm",type=float)
    p.add_argument("--nominal-v-m-s",type=float)
    p.add_argument("--polarity",type=int,choices=(-1,1),default=1)
    p.add_argument("--seed",type=int,default=base.SEED)
    p.add_argument("--z-window-mm",type=float,default=420.)
    p.add_argument("--max-theta-deg",type=float,default=30.)
    p.add_argument("--output",type=Path)
    args = vars(p.parse_args(argv))
    output = args.pop("output")
    result = base._json(summarize(**args))
    if output is None:
        print(result.decode(),end="")
    else:
        base._exclusive(output,result)


if __name__ == "__main__":
    main()
