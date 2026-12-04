"""Tune a raw 4-stack differential cache without rerunning readout physics.

Cache: wave_q (signed int16, event/strip/end/time), scale_mV (one LSB per
event), x and z in metres, increasing event id, physical strip_index, and
scalar dt_ps=25, r_match_ohm and optional nominal_v_m_s. The 800 samples
start at t=0. Outputs use finite cache-window signed charge integrals.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

CEE = Path("/public/home/zhouyingjie/software/macro/MRPCSim")
RUNTIME_SHA = "870694a033cf8349d58d9b4701ec84ba6f0c9211b6e48c6c55b004ad1b94b0aa"
DT_NS = .025
SAMPLES = 800
SHARD_CAP = 4000000
GLASS_WIDTH, STRIP_LENGTH = .098, .420
FIDUCIALS = {"full_98mm": (.0, .098), "active_87mm": (.0055, .0925),
             "central_67mm": (.0155, .0825)}
FLAGS = dict(independent_audit_receipt=None, science_complete=False,
             physical_universal_accuracy_qualified=False,
             complete_four_canonical_body_reconstruction_qualified=False)


def load_numpy():
    """Apply the pinned MRPC package on CEE and ordinary NumPy on Windows."""
    if CEE.is_dir() and sys.platform.startswith("linux"):
        if (sys.executable != "/usr/bin/python3" or sys.version_info[:3] != (3, 6, 8)
                or not sys.flags.ignore_environment or not sys.flags.no_site or not sys.dont_write_bytecode):
            raise RuntimeError("use /usr/bin/python3 -E -S -B on CEE")
        spec = CEE / "mrpcsim_releases/p1_5_v1/registry/runtime.json"
        body = spec.read_bytes()
        if hashlib.sha256(body).hexdigest() != RUNTIME_SHA:
            raise RuntimeError("frozen runtime registry SHA256 differs")
        runtime = json.loads(body)
        pins = {key: value for key, value in runtime["runtime_required_members"].items()
                if key.startswith("numpy_")}
        if set(pins) != {"numpy_init", "numpy_core", "numpy_blas", "numpy_version"}:
            raise RuntimeError("incomplete frozen NumPy runtime")
        for value in pins.values():
            raw = Path(value["path"]).read_bytes()
            if len(raw) != value["bytes"] or hashlib.sha256(raw).hexdigest() != value["sha256"]:
                raise RuntimeError("NumPy provider SHA256 differs")
        if runtime["numpy_site"] not in sys.path:
            sys.path.append(runtime["numpy_site"])
        import numpy
        if numpy.__version__ != "1.19.5" or any(
                Path(sys.modules[v["module"]].__file__).resolve() != Path(v["path"])
                for v in pins.values() if v["module"]):
            raise RuntimeError("wrong frozen NumPy provider")
        return numpy
    import numpy
    return numpy


np = load_numpy()
CENTERS = .009 + .010*np.arange(9)
GAUSS_X, GAUSS_W = np.polynomial.legendre.leggauss(40)


def validate_paths(paths):
    if isinstance(paths, (str, Path)):
        paths = [paths]
    selected = []
    for path in map(Path, paths):
        selected.extend(sorted(path.glob("*.npz")) if path.is_dir() else [path])
    if not selected:
        raise ValueError("select at least one waveform cache shard")
    if len(set(path.resolve() for path in selected)) != len(selected):
        raise ValueError("duplicate waveform cache shard")
    return selected


def read_cache(path):
    """Read one bounded NPZ shard without object-array deserialization."""
    raw = path.read_bytes()
    if not 0 < len(raw) <= SHARD_CAP:
        raise ValueError("cache shard exceeds the decimal 4,000,000 B cap")
    import io
    with np.load(io.BytesIO(raw), allow_pickle=False) as data:
        q = np.asarray(data["wave_q"])
        if (q.dtype.kind != "i" or q.dtype.itemsize != 2 or q.ndim != 4 or not len(q)
                or q.shape[1] not in (5, 9) or q.shape[2:] != (2, SAMPLES)):
            raise ValueError("expected signed int16 [event,5 or 9,2,800]")
        def one(name):
            field = np.asarray(data[name])
            if field.shape != (len(q),):
                raise ValueError("unexpected event field shape: "+name)
            return field
        scale, x, z, event = (one(key) for key in ("scale_mV","x","z","id"))
        rank = np.asarray(data["strip_index"])
        if (rank.shape != q.shape[:2] or rank.dtype.kind not in "iu"
                or np.any((rank < 0)|(rank > 8))
                or not np.all(np.diff(rank.astype(np.int16), axis=1)==1)):
            raise ValueError("expected contiguous, increasing physical strips per event")
        if (event.dtype.kind not in "iu" or np.any(event < 0) or np.any(event[1:] <= event[:-1])):
            raise ValueError("event IDs must be increasing and nonnegative")
        for v, lo, hi in ((x,0.,GLASS_WIDTH),(z,0.,STRIP_LENGTH)):
            if not np.isfinite(v).all() or np.any((v<lo)|(v>hi)):
                raise ValueError("cache coordinates are outside detector")
        if (not np.isfinite(scale).all() or np.any(scale<0.)
                or np.any(scale>np.finfo(np.float32).max/32768.)):
            raise ValueError("invalid millivolt LSB")
        dead = scale==0.
        if np.any(dead) and np.any(q[dead]):
            raise ValueError("zero millivolt LSB with nonzero samples")
        def meta(name,default):
            if name not in data.files:
                return default
            v=np.asarray(data[name])
            if v.shape!=() or v.dtype.kind not in "fiu":
                raise ValueError("invalid scalar cache metadata: "+name)
            return float(v)
        if meta("dt_ps",25.)!=25.:
            raise ValueError("unexpected sampling interval")
        rm=meta("r_match_ohm",None)
        velocity=meta("nominal_v_m_s",None)
    return (q,scale,x,z,event,rank,rm,velocity,
            dict(path=str(path), bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest()))


def _rc_inplace(trace, tau_ns, initial=None):
    """Exact sampled one-pole relaxation, with bounded exponential factors."""
    ratio=DT_NS/tau_ns
    if ratio>=36.:
        return
    a=math.exp(-ratio)
    b=-math.expm1(-ratio)
    width=min(SAMPLES,max(1,int(40./ratio)))
    for start in range(0,trace.shape[-1],width):
        stop=min(start+width,trace.shape[-1])
        block=trace[...,start:stop]
        log_scale=np.arange(stop-start,dtype=np.float64)*ratio
        np.multiply(block,(b*np.exp(log_scale)).astype(trace.dtype),out=block)
        np.cumsum(block,axis=-1,out=block)
        if start:
            block += (a*trace[...,start-1])[...,None]
        elif initial is not None:
            block += (a*initial)[...,None]
        np.multiply(block,np.exp(-log_scale).astype(trace.dtype),out=block)


def shaped(trace, kind, tau_ns, initial=None):
    """Exact sampled voltage RC, or one RC high-pass followed by one RC low-pass."""
    if kind=="none":
        return trace
    low_start=None if initial is None else initial[...,0]
    if kind=="rc_lp":
        _rc_inplace(trace,tau_ns,low_start)
        return trace
    low=trace.copy()
    _rc_inplace(low,tau_ns,low_start)
    trace[...,1:] -= low[...,:-1]
    if low_start is not None:
        trace[...,0] -= low_start
    trace *= math.exp(-DT_NS/tau_ns)
    high_start=None if initial is None else initial[...,0]-initial[...,1]
    _rc_inplace(trace,tau_ns,high_start)
    return trace


def stationary_shaped_noise(n, kind, tau_ns, rngs):
    """Draw filtered white input with exact stationary initial conditions."""
    noise=rngs["noise"].standard_normal((n,9,2,SAMPLES),dtype=np.float32)
    initial=None
    if kind!="none":
        a=math.exp(-DT_NS/tau_ns)
        b=-math.expm1(-DT_NS/tau_ns)
        state=rngs["noise_initial"].standard_normal((n,9,2,2)).astype(np.float32)
        state *= math.sqrt(b/(1.+a))
        state[...,1]=(state[...,0]+a*state[...,1])/(1.+a)
        initial=state
    return shaped(noise,kind,tau_ns,initial)


def impulse_gain(kind,tau_ns):
    """Peak transfer and infinite-sequence noise norm for unit sampled voltage."""
    if kind=="none":
        return 1.,1.
    r=DT_NS/tau_ns
    a=math.exp(-r)
    b=-math.expm1(-r)
    peak=b if kind=="rc_lp" else a*b
    if kind=="rc_lp":
        power=b/(1.+a)
    else:
        # h[n] = b a^n * (a-n b). An algebraically reduced positive sum
        # avoids subtracting almost equal terms as tau increases.
        power=2.*b*a*a/(1.+a)**3
    return peak,math.sqrt(power)


def comparator(trace, threshold_mv, stretch_ns):
    """First upward crossings and retriggered first output pulse per channel.

    Every analog high interval extends at least to rise + stretch. A rise
    inside the extended interval merges and can retrigger the one-shot.
    Right-censored TOTs retain an explicit mask and no fabricated end.
    """
    nrt,nt=trace.shape
    above=trace>=threshold_mv
    ra=np.empty_like(above)
    ra[:,0]=above[:,0]
    ra[:,1:]=above[:,1:] & ~above[:,:-1]
    row,rise=np.nonzero(ra)
    del ra
    fa=np.empty_like(above)
    fa[:,-1]=above[:,-1]
    fa[:,:-1]=above[:,:-1] & ~above[:,1:]
    fall_row,fall=np.nonzero(fa)
    if not np.array_equal(row,fall_row):
        raise ArithmeticError("leading/falling crossing alignment")
    lead=np.full(nrt,np.nan)
    trail=np.full(nrt,np.nan)
    hits=np.zeros(nrt,dtype=bool)
    pulses=np.zeros(nrt,dtype=np.int32)
    if not len(row):
        return hits,lead,trail,pulses
    tr=rise.astype(np.float64)*DT_NS
    interior=rise>0
    j,k=row[interior],rise[interior]
    vw=trace[j,k-1].astype(np.float64)
    tr[interior]=(k-1 + (threshold_mv-vw)/(trace[j,k]-vw))*DT_NS
    tf=fall.astype(np.float64)*DT_NS
    interior=fall+1<nt
    j,k=row[interior],fall[interior]
    vh=trace[j,k].astype(np.float64)
    tf[interior]=(k + (vh-threshold_mv)/(vh-trace[j,k+1]))*DT_NS
    high_end=np.maximum(tf,tr+stretch_ns)
    new_row=np.r_[True,row[1:]!=row[:-1]]
    new_pulse=np.r_[True,new_row[1:] | (tr[1:]>high_end[:-1])]
    first_i=np.flatnonzero(new_row)
    pulse_starts=np.flatnonzero(new_pulse)
    pulse_ends=np.r_[pulse_starts[1:]-1,len(row)-1]
    pulse_row=row[pulse_starts]
    first_pulse=np.r_[True,pulse_row[1:]!=pulse_row[:-1]]
    first_end=pulse_ends[first_pulse]
    owners=row[first_i]
    hits[owners]=True
    lead[owners]=np.where(rise[first_i]==0,np.nan,tr[first_i])
    accepted=(fall[first_end]+1<nt)&(high_end[first_end]<(nt-1)*DT_NS)
    trail[owners]=np.where(accepted,high_end[first_end],np.nan)
    pulses[:]=np.bincount(pulse_row,minlength=nrt)
    return hits,lead,trail,pulses


def fit_core(values):
    """Gaussian maximum-likelihood estimate conditioned on a fixed core.

    Select median +/- 2.5 IQR-sigmas. The bounded normal log normalizer
    and its moment derivatives are evaluated by Gauss-Legendre quadrature.
    """
    if len(values)<8:
        return dict(n_core=0, sigma_ps=None, mean_ps=None)
    q1,median,q3=np.percentile(values,(25.,50.,75.))
    scale=(q3-q1)/1.348979500392
    if scale<=1.e-12:
        return dict(n_core=0, sigma_ps=None, mean_ps=None)
    x=(values-median)/scale
    selected=x[np.abs(x)<=2.5]
    out=dict(n_core=int(len(selected)),sigma_ps=None,mean_ps=None)
    if len(selected)<8 or np.ptp(selected)<=1.e-12:
        return out
    terms=np.vstack((2.5*GAUSS_X,(2.5*GAUSS_X)**2))
    observed=np.array([np.mean(selected),np.mean(selected**2)])
    theta=np.array([0.,-.5])
    def model(t):
        log=t@terms
        shift=np.max(log)
        w=GAUSS_W*np.exp(log-shift)
        total=w.sum()
        moments=terms@(w/total)
        matrix=((terms-moments[:,None])*w)@(terms-moments[:,None]).T/total
        likelihood=float(t@observed-math.log(total)-shift)
        return moments,matrix,likelihood
    for _ in range(25):
        moments,matrix,old=model(theta)
        gradient=observed-moments
        if np.max(np.abs(gradient))<1.e-10:
            sigma=math.sqrt(-1./(2.*theta[1]))
            return dict(n_core=int(len(selected)), sigma_ps=float(sigma*scale),
                        mean_ps=float(median-theta[0]*scale/(2.*theta[1])),
                        core_window_ps=[float(median-2.5*scale),float(median+2.5*scale)])
        try:
            direction=np.linalg.solve(matrix,gradient)
        except np.linalg.LinAlgError:
            return out
        for k in range(20):
            candidate=theta + (2.**(-k))*direction
            if candidate[1]<-1.e-10 and model(candidate)[2]>=old-1.e-13:
                theta=candidate
                break
        else:
            return out
    return out


def distribution(values, core=False):
    v=values[np.isfinite(values)]
    if not len(v):
        return dict(n=0, mean=None, median=None, p90=None, std=None,
                    **({"gaussian_core":fit_core(v)} if core else {}))
    mid,hi=np.percentile(v,(50.,90.))
    d=dict(n=int(len(v)),mean=float(np.mean(v)),median=float(mid),
           p90=float(hi),std=float(np.std(v)))
    if core:
        d["gaussian_core"]=fit_core(v)
    return d


def rate(mask):
    n=int(len(mask))
    hit=int(np.count_nonzero(mask))
    return dict(n=hit,denominator=n,fraction=hit/n if n else None)


def histogram(tot):
    valid=tot[np.isfinite(tot)]
    edges=np.arange(0.,25.00001,.25)
    count,_=np.histogram(valid,bins=edges)
    smooth=np.convolve(count,[.25,.50,.25],mode="same")
    peaks=np.flatnonzero((smooth[1:-1]>smooth[:-2])&(smooth[1:-1]>=smooth[2:])
                         &(smooth[1:-1]>=max(3.,.02*smooth.max())))+1
    return dict(bin_edges_ns=edges.tolist(),count=count.tolist(),
                peak_bin_centers_ns=((edges[peaks]+edges[peaks+1])/2.).tolist(),
                outside_histogram=int(len(valid)-count.sum()))


def slew(train_tot,train_t,hold_tot,style):
    if len(train_tot)<8 or not len(hold_tot):
        return None
    lo=float(np.min(train_tot))
    hi=float(np.max(train_tot))
    median=float(np.median(train_t))
    if hi==lo:
        return np.zeros(len(hold_tot))
    if style=="cdf_lut":
        order=np.argsort(train_tot,kind="mergesort")
        groups=np.array_split(order,min(18,max(1,len(order)//8)))
        knots=np.array([np.median(train_tot[g]) for g in groups])
        unique,left,counts=np.unique(knots,return_index=True,return_counts=True)
        values=np.array([np.median(train_t[np.concatenate(groups[i:i+count])])
                         for i,count in zip(left,counts)])
        return np.interp(hold_tot,unique,values)-median
    t=2.*(train_tot-lo)/(hi-lo)-1.
    test=2.*(np.clip(hold_tot,lo,hi)-lo)/(hi-lo)-1.
    a=np.column_stack((np.ones_like(t),t,t*t))
    coeff,_,rank,_=np.linalg.lstsq(a,train_t-median,rcond=None)
    if rank<3:
        return None
    return coeff[0]+coeff[1]*test+coeff[2]*test*test


def timing(event, leading, tot, style):
    observed=np.isfinite(leading)
    valid=observed & np.isfinite(tot)
    odd=(event & 1)!=0
    eligible_even=valid & ~odd
    eligible_odd=valid & odd
    ttest=leading[observed&odd]
    result=dict(all_parities_raw_ps=distribution(1000.*leading[observed],core=True),
                raw_holdout_ps=distribution(1000.*ttest,core=True),
                n_train_tot_valid=int(eligible_even.sum()),
                n_holdout_tot_valid=int(eligible_odd.sum()),
                paired_raw_holdout_ps=distribution(1000.*leading[eligible_odd],core=True),
                corrected_paired_holdout_ps=None)
    if style!="none":
        corr=slew(tot[eligible_even],leading[eligible_even],tot[eligible_odd],style)
        if corr is not None:
            result["corrected_paired_holdout_ps"]=distribution(
                1000.*(leading[eligible_odd]-corr),core=True)
    return result


def selected_channels(q, scale, strip, nearest, cfg, rngs, z_eq):
    """One microbatch derives only per-event observables retained downstream."""
    n,ns=q.shape[:2]
    row=np.arange(n)
    local_near=np.argmax(strip==nearest[:,None],axis=1)
    if not np.all(strip[row,local_near]==nearest):
        raise ValueError("cache does not contain the geometric closest strip")
    raw=q.astype(np.float32)
    raw*=scale.astype(np.float32)[:,None,None,None]
    central=raw[row,local_near]
    if cfg["polarity"]>0:
        raw_peak=central.max(axis=-1)
    else:
        raw_peak=-central.min(axis=-1)
    # mV ns / ohm = 1000 fC.
    integral=(central.sum(axis=-1,dtype=np.float64)-.5*central[...,0]-.5*central[...,-1])*DT_NS*1000.
    if cfg["polarity"]<0:
        raw *= -1.
    flat=raw.reshape(-1,SAMPLES)
    shaped(flat,cfg["shaper"],cfg["tau_ns"])
    flat*=cfg["gain"]
    if cfg["noise_mv"]:
        _,noise_gain=impulse_gain(cfg["shaper"],cfg["tau_ns"])
        if noise_gain==0.:
            raise ValueError("no finite shaper noise transfer at requested tau")
        noise=stationary_shaped_noise(n,cfg["shaper"],cfg["tau_ns"],rngs)
        raw += noise[row[:,None],strip]*(cfg["noise_mv"]/noise_gain)
    hits,lead,trail,pulses=comparator(flat,cfg["threshold_mv"],cfg["nino_stretch_ns"])
    hits=hits.reshape(n,ns,2)
    lead=lead.reshape(n,ns,2)
    trail=trail.reshape(n,ns,2)
    pulses=pulses.reshape(n,ns,2)
    jitter=(cfg["elec_jitter_ps"]/1000.)*rngs["jitter"].standard_normal((n,9,2))
    jitter=jitter[row[:,None],strip]
    lead+=jitter
    trail+=jitter
    quantum=cfg["tdc_bin_ps"]/1000.
    if quantum:
        phase=quantum*rngs["tdc"].random((n,1,1))
        lead[:]=quantum*np.rint((lead+phase)/quantum)-phase
        trail[:]=quantum*np.rint((trail+phase)/quantum)-phase
    tot=trail-lead
    peak=raw.max(axis=-1)
    both=np.all(hits,axis=2)
    has_both=both.any(axis=1)
    # Prefer the geometric hit strip if it fired; otherwise the strongest
    # same-strip coincidence / side on a distinct neighboring strip.
    dual=np.where(both,np.minimum(peak[...,0],peak[...,1]),-np.inf)
    pair=np.where(both[row,local_near],local_near,np.argmax(dual,axis=1))
    pair_ts=np.where(has_both[:,None],lead[row,pair],np.nan)
    pair_tot=np.where(has_both[:,None],tot[row,pair],np.nan)
    single_t=np.full((n,2),np.nan)
    single_tot=np.full((n,2),np.nan)
    single_pulses=np.zeros((n,2),dtype=np.int32)
    for e in (0,1):
        col=hits[:,:,e]
        best=np.argmax(np.where(col,peak[:,:,e],-np.inf),axis=1)
        k=np.where(col[row,local_near],local_near,best)
        single_t[:,e]=lead[row,k,e]
        single_tot[:,e]=tot[row,k,e]
        single_pulses[:,e]=pulses[row,k,e]
    return dict(peak_raw=raw_peak,charge_load=integral/z_eq,charge_nino=integral/100.,
                hits=hits.any(axis=1), nearest_hit=hits[row,local_near],dual=has_both,
                cluster=both.sum(axis=1),cluster_any=np.any(hits,axis=2).sum(axis=1),
                ts_side=single_t,tot_side=single_tot,pulses_side=single_pulses,
                ts_pair=pair_ts,tot_pair=pair_tot)


def summarize_fiducial(data, member, style, velocity):
    d={k:v[member] for k,v in data.items()}
    ids,z=d["event"],d["z"]
    pair, tot_pair=d["ts_pair"],d["tot_pair"]
    left=d["ts_side"][:,0]
    right=d["ts_side"][:,1]
    n=len(ids)
    def cluster(mark):
        counts=np.bincount(mark,minlength=10)
        keep=mark>0
        return dict(counts=counts.tolist(),denominator=n,
                    mean=float(mark.mean()) if n else None,
                    mean_conditional_detected=float(mark[keep].mean()) if keep.any() else None)
    def total(tot, detected, pulse=None):
        record=distribution(tot)
        record["n_censored_or_no_lead"]=int(detected.sum()-np.isfinite(tot).sum())
        record["histogram"]=histogram(tot)
        if pulse is not None:
            record["n_with_multiple_separate_pulses"]=int((pulse>1).sum())
        return record
    tot_mean=tot_pair.mean(axis=1)
    time_mean=pair.mean(axis=1)
    z_raw=1.e3*(STRIP_LENGTH/2. + .5*velocity*(pair[:,0]-pair[:,1])*1.e-9-z)
    odd=(ids&1)!=0
    finite=np.all(np.isfinite(pair)&np.isfinite(tot_pair),axis=1)
    train=finite&~odd
    held=finite&odd
    long=dict(raw_holdout_mm=distribution(z_raw[odd]),
              raw_paired_tot_holdout_mm=distribution(z_raw[held]),corrected_paired_holdout_mm=None)
    if style!="none":
        a=slew(tot_pair[train,0],pair[train,0],tot_pair[held,0],style)
        b=slew(tot_pair[train,1],pair[train,1],tot_pair[held,1],style)
        if a is not None and b is not None:
            corrected=z_raw[held]-.5*velocity*(a-b)*1.e-6
            long["corrected_paired_holdout_mm"]=distribution(corrected)
    return dict(n_events=n,n_even_split=int(np.count_nonzero(~odd)),n_odd_split=int(odd.sum()),
                efficiency=dict(left_any=rate(d["hits"][:,0]),right_any=rate(d["hits"][:,1]),
                                dual_same_strip=rate(d["dual"]),
                                dual_geometric_strip=rate(d["nearest_hit"].all(axis=1)),
                                left_geometric_strip=rate(d["nearest_hit"][:,0]),
                                right_geometric_strip=rate(d["nearest_hit"][:,1])),
                cluster_size_dual=cluster(d["cluster"]),
                cluster_size_any_end=cluster(d["cluster_any"]),
                geometric_strip_raw_peak_mV=dict(left=distribution(d["peak_raw"][:,0]),
                                                  right=distribution(d["peak_raw"][:,1])),
                geometric_strip_window_charge_fC=dict(
                    total_load_left=distribution(d["charge_load"][:,0]),
                    total_load_right=distribution(d["charge_load"][:,1]),
                    total_load_sum_lr=distribution(d["charge_load"].sum(axis=1)),
                    nino_left=distribution(d["charge_nino"][:,0]),
                    nino_right=distribution(d["charge_nino"][:,1]),
                    nino_sum_lr=distribution(d["charge_nino"].sum(axis=1))),
                tot_ns=dict(left=total(d["tot_side"][:,0],d["hits"][:,0],d["pulses_side"][:,0]),
                            right=total(d["tot_side"][:,1],d["hits"][:,1],d["pulses_side"][:,1]),
                            dual_mean=total(tot_mean,d["dual"])),
                time=dict(dual_mean=timing(ids,time_mean,tot_mean,style),
                          left=timing(ids,left,d["tot_side"][:,0],style),
                          right=timing(ids,right,d["tot_side"][:,1],style)),
                longitudinal=long)


def summarize(paths, shaper="cr_rc",tau_ns=.4,gain=1.,noise_mv=0.,threshold_mv=.5,
              nino_stretch_ns=10.,tdc_bin_ps=25.,elec_jitter_ps=8.,slewing="cdf_lut",
              fiducial="full_98mm",r_match_ohm=None,nominal_v_m_s=None,seed=20261203,
              polarity=1):
    """Return JSON-safe electronics metrics and measured timings."""
    start=time.perf_counter()
    cfg=dict(shaper=shaper,tau_ns=tau_ns,gain=gain,noise_mv=noise_mv,threshold_mv=threshold_mv,
             nino_stretch_ns=nino_stretch_ns,tdc_bin_ps=tdc_bin_ps,elec_jitter_ps=elec_jitter_ps,
             slewing=slewing,fiducial=fiducial,seed=seed,polarity=polarity)
    if (shaper not in ("none","cr_rc","rc_lp") or slewing not in ("none","cdf_lut","poly_tot")
            or fiducial not in FIDUCIALS or polarity not in (-1,1)
            or not isinstance(seed,int) or not 0<=seed<2**31):
        raise ValueError("unknown electronics setting")
    scalars=(tau_ns,gain,noise_mv,threshold_mv,nino_stretch_ns,tdc_bin_ps,elec_jitter_ps)
    if (not all(math.isfinite(v) for v in scalars) or min(scalars)<0.
            or not 1.e-4<=tau_ns<=1000. or gain<=0. or threshold_mv<=0.):
        raise ValueError("invalid analogue time, gain, noise or threshold")
    rm=float(r_match_ohm) if r_match_ohm is not None else None
    velocity=float(nominal_v_m_s) if nominal_v_m_s is not None else None
    supplied_term=rm is not None
    supplied_v=velocity is not None
    first_event,reader,records,blocks=None,[],[],[]
    load_s=0.
    rngs={name:np.random.default_rng(seed+offset) for name,offset in
          (("noise",0),("jitter",1),("tdc",2),("noise_initial",3))}
    for path in validate_paths(paths):
        tick=time.perf_counter()
        q,scale,x,z,event,strip,meta_rm,meta_v,pin=read_cache(path)
        reader.append(pin)
        load_s+=time.perf_counter()-tick
        if first_event is not None and int(event[0])<=first_event:
            raise ValueError("cache shard IDs overlap or are out of order")
        first_event=int(event[-1])
        if rm is None:
            rm=meta_rm if meta_rm is not None else 200.
        if velocity is None:
            velocity=meta_v if meta_v is not None else 1.58e8
        if (not rm>0. or not 0.<velocity<=299792458. or
                (meta_rm is not None and rm!=meta_rm) or
                (meta_v is not None and velocity!=meta_v)):
            raise ValueError("inconsistent cache termination or propagation calibration")
        supplied_term=supplied_term or meta_rm is not None
        supplied_v=supplied_v or meta_v is not None
        z_eq=1./(.01+1./rm)
        records.append(dict(event=event,x=x,z=z))
        nearest=np.argmin(abs(x[:,None]-CENTERS),axis=1)
        # Bound working arrays while allowing any legal compressed shard size.
        for at in range(0,len(q),256):
            sl=slice(at,at+256)
            blocks.append(selected_channels(q[sl],scale[sl],strip[sl],nearest[sl],cfg,rngs,z_eq))
    arrays={k:np.concatenate([a[k] for a in blocks]) for k in blocks[0]}
    arrays.update({k:np.concatenate([r[k] for r in records]) for k in records[0]})
    metrics={}
    for key,(lo,hi) in FIDUCIALS.items():
        member=(arrays["x"]>=lo)&(arrays["x"]<=hi)
        metrics[key]=summarize_fiducial(arrays,member,slewing,velocity)
    imp,_=impulse_gain(shaper,tau_ns)
    factor=gain*z_eq*imp/(DT_NS*1000.)
    cfg.update(r_match_ohm=None if math.isinf(rm) else rm,
               r_match_open=math.isinf(rm),r_match_cache_or_explicit=supplied_term,
               nominal_v_m_s=velocity,nominal_v_cache_or_explicit=supplied_v,
               effective_differential_load_ohm=z_eq,
               threshold_impulsive_input_load_equivalent_fC=threshold_mv/factor if factor else None,
               noise_reference="comparator RMS for stationary input noise filtered by the chosen voltage shaper")
    return dict(parameters=cfg,metrics=metrics,n_events=len(arrays["event"]),cache_shards=reader,
                cache_decode_and_sha_wall_s=load_s,wall_s=time.perf_counter()-start,
                semantics=dict(
                    threshold="diagnostic comparator setting; keep explicit for lab comparison",
                    voltage_shaper="exact sampled one-pole recursion; cr_rc uses a high-pass then a low-pass",
                    totals="signed Vdiff integrated only over cache samples then divided by Zeq or 100 ohm for the NINO branch",
                    coincidence="any same physical strip at both ends; nearest strip preferred, then strongest pair",
                    shaper_threshold_equivalent="charge-equivalent for an impulsive one-bin load current; waveform dependent",
                    NINO="each analog high interval extended to at least rise+stretch; overlapping intervals retrigger and merge",
                    tdc="random common event phase and per-channel common leading/trailing Gaussian jitter before nearest-bin quantization",
                    timing="fixed even event IDs train and odd IDs evaluate; full raw also supplied for diagnosis",
                    gaussian_core="truncated-normal likelihood on median +/- 2.5 IQR sigmas",
                    longitudinal="z=L/2 + v_nominal (t_L-t_R)/2; independently corrected value imputed only for paired TOT-valid holdout"),
                **FLAGS)


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths",nargs="+",help="one termination's cache .npz shard(s) or a directory")
    parser.add_argument("--shaper",choices=("none","cr_rc","rc_lp"),default="cr_rc")
    parser.add_argument("--tau-ns",type=float,default=.40)
    parser.add_argument("--gain",type=float,default=1.)
    parser.add_argument("--noise-mv",type=float,default=0.)
    parser.add_argument("--threshold-mv",type=float,default=.5)
    parser.add_argument("--nino-stretch-ns",type=float,default=10.)
    parser.add_argument("--tdc-bin-ps",type=float,default=25.)
    parser.add_argument("--elec-jitter-ps",type=float,default=8.)
    parser.add_argument("--slewing",choices=("none","cdf_lut","poly_tot"),default="cdf_lut")
    parser.add_argument("--fiducial",choices=tuple(FIDUCIALS),default="full_98mm")
    parser.add_argument("--r-match-ohm",type=float,default=None)
    parser.add_argument("--nominal-v-m-s",type=float,default=None)
    parser.add_argument("--seed",type=int,default=20261203)
    parser.add_argument("--polarity",type=int,choices=(-1,1),default=1)
    parser.add_argument("--output",type=Path,help="new JSON file, otherwise stdout")
    args=vars(parser.parse_args(argv))
    output=args.pop("output")
    result=summarize(**args)
    raw=(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+"\n").encode()
    if len(raw)>=5000000:
        raise ValueError("public tune result exceeds file size limit")
    if output is None:
        sys.stdout.write(raw.decode())
    else:
        with output.open("xb") as stream:
            stream.write(raw)
            stream.flush()
            os.fsync(stream.fileno())
        if output.read_bytes()!=raw:
            raise OSError("tune report readback differs")


if __name__=="__main__":
    main()
