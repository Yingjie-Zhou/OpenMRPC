"""Reconstruct paired MRPC times and cross-validate adaptive TOT correction."""

import argparse
import hashlib
import io
import json
import math
from pathlib import Path

FLAGS = dict(independent_audit_receipt=None, science_complete=False,
             complete_four_canonical_body_reconstruction_qualified=False,
             physical_universal_accuracy_qualified=False,
             r43_lab_anomaly_fully_explained=False,
             native_solver_reruns=0, holdout_waveform_reads=0)
R43_BOUNDARY = (
    "The smooth frontend and interconnect model do not explain the extra "
    "43-ohm timing degradation at 5700–5750 V. Prior modeled contrast was "
    "+3.7 to +6 ps. No fit to that anomaly is applied here."
)


def reconstruct(np, observations, event_ids, x_m, z_m, theta_rad=None, strip_select="max_tot"):
    """Return one compact row per event, including rejected and censored rows."""
    if strip_select not in ("max_tot", "earliest"):
        raise ValueError("unknown strip selection policy")
    ids = np.asarray(event_ids)
    n = len(ids)
    x = np.asarray(x_m, dtype=np.float64)
    z = np.asarray(z_m, dtype=np.float64)
    theta = np.zeros(n) if theta_rad is None else np.asarray(theta_rad, dtype=np.float64)
    if (ids.shape != (n,) or ids.dtype.kind not in "ui" or n == 0 or
            np.any(ids < 0) or np.any(ids[1:] <= ids[:-1]) or
            any(a.shape != (n,) or not np.isfinite(a).all() for a in (x, z, theta)) or
            np.any((x < 0.) | (x > .098) | (z < 0.) | (z > .420) |
                   (theta < 0.) | (theta > math.pi/6 + 1.e-15))):
        raise ValueError("malformed or unordered event coordinates")
    t, tot, ipk, qin, hit, tot_valid = (
        np.asarray(observations[k]) for k in
        ("leading_ns", "tot_ns", "I_pk_uA", "Q_in_fC", "threshold_hit", "tot_valid")
    )
    if (any(a.shape != (n, 9, 2) for a in (t, tot, ipk, qin, hit, tot_valid)) or
            hit.dtype.kind != "b" or tot_valid.dtype.kind != "b" or
            not np.isfinite(ipk).all() or not np.isfinite(qin).all()):
        raise ValueError("unexpected electronics observation shape or values")
    hits_both = hit.all(axis=2)
    timed = hits_both & np.isfinite(t).all(axis=2)
    valid_tot = timed & tot_valid.all(axis=2) & np.isfinite(tot).all(axis=2) & (tot > 0.).all(axis=2)
    t_mean = t.mean(axis=2)
    tot_mean = tot.mean(axis=2)
    if strip_select == "max_tot":
        selected = valid_tot.any(axis=1)
        strip = np.argmax(np.where(valid_tot, tot_mean, -np.inf), axis=1)
    else:
        selected = timed.any(axis=1)
        strip = np.argmin(np.where(timed, t_mean, np.inf), axis=1)
    row = np.arange(n)
    picked_valid_tot = selected & valid_tot[row, strip]
    return dict(
        id=ids.astype("<u8", copy=False), x=x, z=z, theta_rad=theta,
        strip=np.where(selected, strip, -1).astype("i1"),
        dual_hit=hits_both.any(axis=1), dual_timing=timed.any(axis=1),
        paired_valid_tot=valid_tot.any(axis=1),
        left_hit=hit[:, :, 0].any(axis=1), right_hit=hit[:, :, 1].any(axis=1),
        cluster=hits_both.sum(axis=1).astype("u1"),
        time_ps=np.where(selected, 1000.*t_mean[row, strip], np.nan),
        lr_difference_ps=np.where(selected, 1000.*(t[row, strip, 0]-t[row, strip, 1]), np.nan),
        tot_ns=np.where(picked_valid_tot, tot_mean[row, strip], np.nan),
        I_pk_uA=np.where(selected, ipk[row, strip].mean(axis=1), np.nan),
        Q_in_fC=np.where(selected, qin[row, strip].mean(axis=1), np.nan),
    )


def merge(np, parts):
    if not parts:
        raise ValueError("no reconstructed observations")
    rows = {k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
    if np.any(rows["id"][1:] <= rows["id"][:-1]):
        raise ValueError("slabs must be globally sorted and nonoverlapping")
    return rows


def adaptive_nb(n_train):
    """Return the requested number of quantile cells before checking support."""
    return max(5, min(40, n_train//20))


def fit_lut(np, train_tot_ns, train_time_ps):
    """Fit median time at empirical-CDF ranks using training pairs exclusively."""
    tot = np.asarray(train_tot_ns, dtype=np.float64)
    time_ps = np.asarray(train_time_ps, dtype=np.float64)
    if tot.shape != time_ps.shape or tot.ndim != 1:
        raise ValueError("expected paired one-dimensional TOT and times")
    keep = np.isfinite(tot) & np.isfinite(time_ps)
    valid = int(keep.sum())
    nb = adaptive_nb(valid)
    info = dict(n_train=valid, requested_cells=nb, supported=False,
                min_cell_n=5, cells=[], lut_knots=[])
    if valid < 5*nb:
        info["reason"] = "insufficient_training_pairs_for_minimum_population"
        return info
    order = np.argsort(tot[keep], kind="mergesort")
    x, y = tot[keep][order], time_ps[keep][order]
    levels, first, counts = np.unique(x, return_index=True, return_counts=True)
    ranks = (first + .5*counts)/valid
    if len(levels) < 2:
        info["reason"] = "constant_training_tot"
        return info
    row_rank = np.repeat(ranks, counts)
    # Equal-population cells by rank, with exact ties held at the same
    # empirical midrank. Merge coincident median ranks before interpolation.
    groups = np.array_split(np.arange(valid), nb)
    at = {}
    for g in groups:
        if len(g) < 5:
            raise AssertionError("adaptive bin failed its count invariant")
        rank = float(np.median(row_rank[g]))
        info["cells"].append(dict(count=len(g), median_rank=rank,
              tot_lo_ns=float(x[g[0]]), tot_hi_ns=float(x[g[-1]]),
              median_tot_ns=float(np.median(x[g])), median_time_ps=float(np.median(y[g]))))
        at.setdefault(rank, []).append(g)
    for rank, g in sorted(at.items()):
        i = np.concatenate(g)
        info["lut_knots"].append(dict(rank=rank, count=len(i),
                                     median_time_ps=float(np.median(y[i]))))
    if len(at) < 2:
        info["reason"] = "insufficient_distinct_cell_ranks"
        return info
    info.update(supported=True, reason=None, effective_knots=len(at),
                fitted_curve_span_ps=float(np.ptp([k["median_time_ps"] for k in info["lut_knots"]])),
                cdf_tot_levels_ns=levels, cdf_ranks=ranks)
    return info


def predict_lut(np, fit, tot_ns):
    if not fit["supported"]:
        raise ValueError("unsupported TOT fit has no predictions")
    cdf = np.interp(tot_ns, fit["cdf_tot_levels_ns"], fit["cdf_ranks"])
    knots = fit["lut_knots"]
    return np.interp(cdf, [k["rank"] for k in knots], [k["median_time_ps"] for k in knots])


def _distribution(np, values, core_fit):
    a = np.asarray(values)
    a = a[np.isfinite(a)]
    if not len(a):
        return dict(n=0, mean_ps=None, std_ps=None, median_ps=None, iqr_sigma_ps=None,
                    core=core_fit(a), core_ps=None)
    core = core_fit(a)
    q = np.percentile(a, [25., 50., 75.])
    return dict(n=len(a), mean_ps=float(a.mean()), std_ps=float(a.std()), median_ps=float(q[1]),
                iqr_sigma_ps=float((q[2]-q[0])/1.3489795003921634),
                core=core, core_ps=core["sigma_ps"])


def _one_fold(np, tot, t, train, test, core_fit):
    valid_train = train & np.isfinite(t) & np.isfinite(tot)
    valid_test = test & np.isfinite(t) & np.isfinite(tot)
    fit = fit_lut(np, tot[valid_train], t[valid_train])
    compact = {k:v for k,v in fit.items() if k not in ("cdf_tot_levels_ns", "cdf_ranks")}
    raw = _distribution(np,t[valid_test],core_fit)
    answer = dict(training_candidates=int(train.sum()), holdout_candidates=int(test.sum()),
                  held_with_finite_tot=int(valid_test.sum()), fit=compact, raw=raw,
                  corrected=None, slewing_span_ps=None, held_q025_q975_ns=None)
    if not fit["supported"] or not valid_test.any():
        answer["supported"] = False
        answer["reason"] = fit["reason"] or "no_finite_holdout_pairs"
        return answer,valid_test,None
    test_tot = tot[valid_test]
    prediction = predict_lut(np,fit,test_tot)
    corrected = t[valid_test]-prediction
    answer.update(supported=True, reason=None, corrected=_distribution(np,corrected,core_fit),
                  slewing_span_ps=float(np.ptp(prediction)),
                  held_q025_q975_ns=np.percentile(test_tot,[2.5,97.5]).tolist(),
                  held_below_train_tot_n=int(np.count_nonzero(test_tot < fit["cdf_tot_levels_ns"][0])),
                  held_above_train_tot_n=int(np.count_nonzero(test_tot > fit["cdf_tot_levels_ns"][-1])))
    return answer,valid_test,corrected


def cross_validate(np, rows, eligible, core_fit):
    """Presplit the time-ordered candidate stream and the even/odd IDs."""
    t, tot, ids = rows["time_ps"], rows["tot_ns"], rows["id"]
    index = np.flatnonzero(eligible)
    early = np.zeros(len(ids), dtype=bool)
    early[index[:len(index)//2]] = True
    late = eligible & ~early
    a, held_a, corr_a = _one_fold(np,tot,t,early,late,core_fit)
    b, held_b, corr_b = _one_fold(np,tot,t,late,early,core_fit)
    even = eligible & ((ids & 1)==0)
    parity, _, _ = _one_fold(np,tot,t,even,eligible & ~even,core_fit)
    a["held_id_bounds"] = [int(ids[late][0]),int(ids[late][-1])] if late.any() else None
    b["held_id_bounds"] = [int(ids[early][0]),int(ids[early][-1])] if early.any() else None
    corrected = np.full(len(ids),np.nan)
    supported = a["supported"] and b["supported"]
    if supported:
        corrected[held_a] = corr_a
        corrected[held_b] = corr_b
    common = np.isfinite(corrected)
    avg = {}
    for key,result in (("raw_core_ps",(a["raw"],b["raw"])),
                       ("corr_core_ps",(a["corrected"],b["corrected"]))):
        values = [x["core_ps"] if x is not None else None for x in result]
        avg[key] = float(.5*(values[0]+values[1])) if all(x is not None for x in values) else None
    avg["slewing_span_ps"] = .5*(a["slewing_span_ps"]+b["slewing_span_ps"]) if supported else None
    blocks = dict(supported=supported, blk1_to_2=a, blk2_to_1=b, equal_fold_mean=avg,
                  pooled_holdout_raw=_distribution(np,t[common],core_fit),
                  pooled_holdout_corrected=_distribution(np,corrected[common],core_fit),
                  split_rule="split eligible acquisition IDs at their ordered midpoint, before TOT validity")
    return dict(continuous_blocks=blocks, even_to_odd=parity), corrected


def z_tot_decomposition(np, z, tot, times, z_min, z_max, bins=8, min_cell=5):
    """Compute count-weighted within- and between-cell timing variances."""
    valid = np.isfinite(z) & np.isfinite(tot) & np.isfinite(times)
    z, tot, times = z[valid], tot[valid], times[valid]
    if not len(times):
        return dict(n_input=0,n_supported=0,supported=False,cells=[])
    q_edges = np.unique(np.percentile(tot,np.linspace(0.,100.,bins+1)))
    zi = np.searchsorted(np.linspace(z_min,z_max,bins+1)[1:-1],z,side="right")
    qi = np.searchsorted(q_edges[1:-1],tot,side="right")
    cells = []
    retained = np.zeros(len(times), dtype=bool)
    for iz in range(bins):
        for iq in range(max(1,len(q_edges)-1)):
            which = (zi==iz) & (qi==iq)
            t = times[which]
            if len(t)<min_cell:
                continue
            retained |= which
            mu = t.mean()
            ss = np.sum((t-mu)**2)
            cells.append(dict(z_bin=iz,tot_bin=iq,n=len(t),mean_ps=float(mu),
                              within_rms_ps=float(np.sqrt(ss/len(t)))))
    n = int(retained.sum())
    result = dict(n_input=len(times),n_supported=n,n_skipped_low_population=len(times)-n,
                  supported=len(cells)>=2, min_cell_count=min_cell,
                  z_edges_m=np.linspace(z_min,z_max,bins+1).tolist(),tot_edges_ns=q_edges.tolist(),cells=cells,
                  system_rms_ps=None, within_rms_ps=None, total_rms_ps=None)
    if result["supported"]:
        grand = sum(c["n"]*c["mean_ps"] for c in cells)/n
        between = sum(c["n"]*(c["mean_ps"]-grand)**2 for c in cells)/n
        within = sum(c["n"]*c["within_rms_ps"]**2 for c in cells)/n
        direct = float(times[retained].var())
        result.update(grand_mean_ps=float(grand), system_rms_ps=math.sqrt(between),
                      within_rms_ps=math.sqrt(within), total_rms_ps=math.sqrt(direct),
                      variance_identity_error_ps2=abs(direct-between-within))
    return result


def _correlation(np, a, b):
    keep = np.isfinite(a) & np.isfinite(b)
    u, v = a[keep], b[keep]
    if len(u)<2 or not np.ptp(u) or not np.ptp(v):
        return dict(n=len(u), pearson_r=None)
    return dict(n=len(u), pearson_r=float(np.corrcoef(u,v)[0,1]))


def _quantiles(np, a, q):
    finite = a[np.isfinite(a)]
    return np.percentile(finite,q).tolist() if len(finite) else [None for _ in q]


def _view(np, rows, use, z_min, z_max, core_fit):
    ids = rows["id"][use]
    paired_time = np.isfinite(rows["time_ps"][use])
    cluster = rows["cluster"][use]
    hit = rows["dual_hit"][use]
    clusters = np.bincount(cluster, minlength=10)
    n, n_hit = len(ids), int(hit.sum())
    cv, correction = cross_validate(np,rows,use,core_fit)
    raw, tot = rows["time_ps"][use], rows["tot_ns"][use]
    valid = use & np.isfinite(rows["tot_ns"]) & np.isfinite(correction)
    k = np.flatnonzero(valid)
    k = k[np.argsort(rows["tot_ns"][k],kind="mergesort")]
    quartile_n = len(k)//4
    quartiles = {}
    for name, subset in (("lo25",k[:quartile_n]),("hi25",k[len(k)-quartile_n:])):
        quartiles[name] = dict(raw=_distribution(np,rows["time_ps"][subset],core_fit),
                          corrected=_distribution(np,correction[subset],core_fit))
    p10,p50,p90 = _quantiles(np,tot,[10.,50.,90.])
    ppk = _quantiles(np,rows["I_pk_uA"][use],[50.])[0]
    qin = _quantiles(np,rows["Q_in_fC"][use],[50.])[0]
    corr = _correlation(np,raw,tot)
    block = cv["continuous_blocks"]
    avg = block["equal_fold_mean"]
    return dict(n=n, dual_hit_n=n_hit, efficiency_denominator=n,
                eff=n_hit/n if n else None, selected_timing_n=int(paired_time.sum()),
                selected_eff=float(paired_time.sum())/n if n else None,
                selected_valid_tot_n=int(np.isfinite(tot).sum()),
                paired_timing_candidate_n=int(rows["dual_timing"][use].sum()),
                any_valid_tot_candidate_n=int(rows["paired_valid_tot"][use].sum()),
                left_hit_n=int(rows["left_hit"][use].sum()), right_hit_n=int(rows["right_hit"][use].sum()),
                mean_cl=float(cluster[hit].mean()) if n_hit else None, cluster_denominator=n_hit,
                c1=int(clusters[1]),c2=int(clusters[2]),c3=int(clusters[3]),c4_plus=int(clusters[4:].sum()),
                I_pk_med_uA=ppk,Q_in_med_fC=qin,
                corr_dt_tot=corr["pearson_r"],corr_dt_tot_n=corr["n"],
                corr_lr_tot=_correlation(np,rows["lr_difference_ps"][use],tot),
                raw_core_ps=avg["raw_core_ps"],corr_core_ps=avg["corr_core_ps"],
                slewing_span_ps=avg["slewing_span_ps"], raw_all_selected=_distribution(np,raw,core_fit),
                lo25_ps=quartiles["lo25"]["corrected"]["core_ps"],
                hi25_ps=quartiles["hi25"]["corrected"]["core_ps"],quartiles=quartiles,
                TOT_p10_ns=p10,TOT_p50_ns=p50,TOT_p90_ns=p90,cross_validation=cv,
                z_tot_raw=z_tot_decomposition(np,rows["z"][use],tot,raw,z_min,z_max),
                z_tot_corrected=z_tot_decomposition(np,rows["z"][use],tot,correction[use],z_min,z_max))


def summarize(np, rows, settings, z_window_mm=320., max_theta_deg=30., core_fit=None):
    if core_fit is None:
        # Ship and reuse the exact frozen Stage 1/2 core-statistic helper.
        from tune_electronics import fit_core as core_fit
    if not (math.isfinite(z_window_mm) and 0. < z_window_mm <= 420. and
            math.isfinite(max_theta_deg) and 0. <= max_theta_deg <= 30.):
        raise ValueError("invalid telescope conditioning")
    ids = rows["id"]
    if not len(ids) or np.any(ids[1:] <= ids[:-1]):
        raise ValueError("unsorted or empty reconstructed cohort")
    half_mm = .5*z_window_mm
    z_min,z_max = (210.-half_mm)*.001,(210.+half_mm)*.001
    theta = rows["theta_rad"]<=math.radians(max_theta_deg)+1.e-15
    all_board = theta & (rows["z"]>=z_min) & (rows["z"]<=z_max)
    joint = all_board & (rows["x"]>=.0055) & (rows["x"]<=.0925)
    return dict(settings=settings,input_events=len(ids),first_id=int(ids[0]),last_id=int(ids[-1]),
                telescope=dict(z_min_mm=z_min*1000.,z_max_mm=z_max*1000.,
                               max_theta_deg=max_theta_deg,joint_x_mm=[5.5,92.5],inclusive=True,
                               nominal_view="z_window_all_x"),
                counts=dict(full_cohort=len(ids),angle_only=int(theta.sum()),
                            z_window_all_x=int(all_board.sum()),z_window_joint_x=int(joint.sum())),
                z_window_all_x=_view(np,rows,all_board,z_min,z_max,core_fit),
                z_window_joint_x=_view(np,rows,joint,z_min,z_max,core_fit),
                metric_conventions=dict(
                    efficiency="same-strip two-end threshold detection; selected-timing efficiency also given",
                    cluster="number of physical strips detected at both ends, conditional on dual detection",
                    ipk_qin="arithmetic mean of the selected strip's two end observables, then median across events",
                    tot="two-end mean, finite positive widths with a detected leading edge",
                    strip="max_tot selects greatest valid pair TOT; earliest selects least finite pair mean leading time; ties use lower strip index",
                    corr_dt_tot="Pearson correlation of selected mean leading time vs selected mean TOT; left-right difference also reported",
                    core="existing truncated-Gaussian core implementation, evaluated on holdout data",
                    quartiles="lowest and highest quarters by stable TOT rank among pooled out-of-fold corrected events; both raw and corrected core reported",
                    variance="population within-/between-cell variances of z and TOT bins with >=5 observations; the within-cell component is unresolved at this binning, not a proof of an irreducible floor",
                    time_blocks="monotone archived event IDs serve as acquisition order; timestamps are not stored"),
                r43_model_boundary=R43_BOUNDARY,**FLAGS)


def tune(np, slabs, r_match_ohm, strip_select="max_tot", z_window_mm=320.,
         max_theta_deg=30., **frontend_options):
    """Run bounded raw slabs through the frontend and accumulate compact rows."""
    from electronics_lu_nino import frontend
    parts = []
    metadata = None
    loading = {}
    for slab in slabs:
        now = frontend(np,slab["wave_mV"],r_match_ohm,slab["id"],**frontend_options)
        current = dict(now["metadata"])
        diagnostic = current.pop("loading")
        if metadata is not None and current != metadata:
            raise ValueError("frontend policy changed across slabs")
        metadata = current
        if not loading:
            loading = dict(diagnostic)
        else:
            for name in ("samples","se_above_100mV_samples","se_capped_samples",
                         "analog_right_touch_n","digital_tot_over_window_n"):
                loading[name] += diagnostic[name]
            for name in ("max_relative_residual","iterations","max_abs_v_port_mV"):
                loading[name] = max(loading[name],diagnostic[name])
        parts.append(reconstruct(np,now,slab["id"],slab["x"],slab["z"],slab.get("theta_rad"),strip_select))
    rows = merge(np,parts)
    settings = dict(metadata,loading=loading,strip_select=strip_select)
    return summarize(np,rows,settings,z_window_mm,max_theta_deg)


def cli_main(argv=None):
    """Tune one termination from ordered v2 cache files using the v3 frontend."""
    from tune_electronics import np, read_cache
    p = argparse.ArgumentParser(description=cli_main.__doc__)
    p.add_argument("paths",nargs="+",type=Path)
    p.add_argument("--rext-ohm",type=float,default=28.)
    p.add_argument("--amp-scale",type=float,default=20.)
    p.add_argument("--l-pin-nh",type=float,default=0.)
    p.add_argument("--c-pad-pf",type=float,default=0.)
    p.add_argument("--tau-ns",type=float,default=.75)
    p.add_argument("--threshold-ua",type=float,default=22.)
    p.add_argument("--noise-ua",type=float,default=4.5)
    p.add_argument("--jitter-ps",type=float,default=6.5)
    p.add_argument("--tot-mode",choices=("lu_saturation","linear_stretch"),default="lu_saturation")
    p.add_argument("--strip-select",choices=("max_tot","earliest"),default="max_tot")
    p.add_argument("--z-window-mm",type=float,default=320.)
    p.add_argument("--max-theta-deg",type=float,default=30.)
    p.add_argument("--json-out",type=Path)
    a = p.parse_args(argv)
    first = read_cache(a.paths[0])
    resistance = first[6]
    if resistance is None:
        raise ValueError("a pinned v2 termination must be archived per shard")
    def slabs():
        for j,path in enumerate(a.paths):
            q,scale,x,z,ids,rank,r,velocity,pin = first if j==0 else read_cache(path)
            if r!=resistance or q.shape[1]!=9 or not np.array_equal(rank,np.broadcast_to(np.arange(9),rank.shape)):
                raise ValueError("expected one termination and all nine physical strips")
            raw = path.read_bytes()
            if hashlib.sha256(raw).hexdigest()!=pin["sha256"]:
                raise ValueError("cache changed while importing track angles")
            with np.load(io.BytesIO(raw),allow_pickle=False) as data:
                theta = data["theta_rad"]
            for start in range(0,len(q),16):
                s = slice(start,start+16)
                yield dict(wave_mV=q[s]*scale[s,None,None,None],id=ids[s],x=x[s],z=z[s],theta_rad=theta[s])
    metrics = tune(np,slabs(),resistance,strip_select=a.strip_select,z_window_mm=a.z_window_mm,
                   max_theta_deg=a.max_theta_deg,rext_ohm=a.rext_ohm,amp_scale=a.amp_scale,
                   L_pin_nH=a.l_pin_nh,C_pad_pF=a.c_pad_pf,tau_ns=a.tau_ns,
                   threshold_uA=a.threshold_ua,noise_uA=a.noise_ua,jitter_ps=a.jitter_ps,tot_mode=a.tot_mode)
    text = json.dumps(metrics,sort_keys=True,indent=2,allow_nan=False)+"\n"
    if a.json_out is None:
        print(text,end="")
    else:
        if len(text.encode("utf-8"))>4_000_000:
            raise ValueError("summary exceeds 4,000,000 B")
        with a.json_out.open("x",encoding="utf-8") as out:
            out.write(text)


def selftest(np):
    shape = (2,9,2)
    a = dict(leading_ns=np.full(shape,np.nan),tot_ns=np.full(shape,np.nan),
             I_pk_uA=np.zeros(shape),Q_in_fC=np.zeros(shape),threshold_hit=np.zeros(shape,dtype=bool),
             tot_valid=np.zeros(shape,dtype=bool))
    a["leading_ns"][:,0:2] = [[2.,2.2],[4.,4.1]]
    a["tot_ns"][:,0:2] = [[8.,8.1],[10.,10.1]]
    a["threshold_hit"][:,0:2] = True
    a["tot_valid"][:,0:2] = True
    a["tot_valid"][1,1,0] = False
    def selected(policy):
        return reconstruct(np,a,np.arange(2),[.04,.05],[.210,.22],strip_select=policy)["strip"].tolist()
    if selected("max_tot")!=[1,0] or selected("earliest")!=[0,0]:
        raise AssertionError("same-strip maximum TOT, earliest, or censor accounting differs")
    x = np.linspace(5.,16.,150)
    fit = fit_lut(np,x,1000.-15.*x)
    if not fit["supported"] or fit["requested_cells"]!=7 or len(fit["cells"])!=7:
        raise AssertionError("adaptive N=150 unexpectedly dropped cells")
    if fit_lut(np,x[:24],x[:24])["supported"] or fit_lut(np,np.ones(50),x[:50])["supported"]:
        raise AssertionError("small or nonidentifiable LUT silently accepted")
    lim = predict_lut(np,fit,np.array([-10.,50.]))
    if not np.array_equal(lim,np.array([p["median_time_ps"] for p in
                                        (fit["lut_knots"][0],fit["lut_knots"][-1])])):
        raise AssertionError("LUT extrapolated outside training ranks")
    return dict(passed=True,max_tot=selected("max_tot"),earliest=selected("earliest"),
                adaptive_nb_150=fit["requested_cells"],
                training_cell_n=[q["count"] for q in fit["cells"]],
                below_25_training_unsupported=True,constant_tot_unsupported=True,clamps_tail_ranks=True)


if __name__ == "__main__":
    cli_main()
