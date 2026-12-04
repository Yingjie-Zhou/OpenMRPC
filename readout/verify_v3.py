"""Verify the electronics matrix on the common archived raw prefix."""

import argparse
import csv
from collections import defaultdict
import hashlib
import io
import json
import os
from pathlib import Path
import time

from data_v3 import FLAGS, LOADS, RUN, RULING_SHA, SCOPE, doc, load, obs_sources, wave_index, write
from regression_v2 import raw


LU = dict(amp_scale=20.,threshold_uA=22.,noise_uA=4.5,tau_ns=.75,jitter_ps=6.5)
COLUMNS = ("eff","mean_cl","c1","c2","c3","c4_plus","I_pk_med_uA","Q_in_med_fC",
           "corr_dt_tot","slewing_span_ps","raw_core_ps","corr_core_ps","lo25_ps","hi25_ps",
           "TOT_p10_ns","TOT_p50_ns","TOT_p90_ns","z_tot_systematic_rms_ps","z_tot_random_rms_ps")
DIAGNOSTIC_MASKS = ("analog_right_touch","digital_tot_over_window")
DIAGNOSTIC_COUNTS = tuple(name+"_n" for name in DIAGNOSTIC_MASKS)
DIAGNOSTIC_COLUMNS = ("diagnostic_channel_denominator",)+DIAGNOSTIC_COUNTS
ADDITIVE_LOADING = ("samples","se_above_100mV_samples","se_capped_samples",
                    "diagnostic_channel_denominator")+DIAGNOSTIC_COUNTS
DIAGNOSTIC_SCOPE = (
    "Counts per frontend configuration and reported telescope view, one trial per strip/end. "
    "The joint x-z counts are masked from the same electronics pass as z-only. Counts precede "
    "strip selection and are not independent across configurations or G1/G2/G4 repeated rows."
)


def merge_loading(aggregate,loading,trace_count,samples_per_trace):
    if loading["samples"]!=trace_count*samples_per_trace:
        raise ValueError("frontend sample count differs from its slab dimensions")
    for name in DIAGNOSTIC_COUNTS:
        value=loading[name]
        if not 0<=value<=trace_count or int(value)!=value:
            raise ValueError("invalid frontend diagnostic count: "+name)
    for name,value in dict(loading,diagnostic_channel_denominator=trace_count).items():
        before=aggregate.get(name,0)
        aggregate[name]=before+value if name in ADDITIVE_LOADING else max(before,value)


def event_diagnostics(np,obs,loading,shape):
    counts={}
    for mask_name,count_name in zip(DIAGNOSTIC_MASKS,DIAGNOSTIC_COUNTS):
        mask=np.asarray(obs[mask_name])
        if mask.shape!=shape or mask.dtype.kind!="b":
            raise ValueError("invalid frontend diagnostic mask: "+mask_name)
        per_event=np.count_nonzero(mask,axis=(1,2))
        if int(per_event.sum())!=loading[count_name]:
            raise ValueError("frontend diagnostic mask and slab total differ: "+mask_name)
        counts[count_name]=per_event.astype("u1")
    return counts


def cases():
    result=[]
    def add(group,key,rext=28.,L=0.,C=0.,strip="max_tot",model="lu_nino"):
        result.append(dict(group=group,match=key,rext_ohm=rext,L_pin_nH=L,C_pad_pF=C,
                           strip_select=strip, model=model))
    for k in LOADS:
        add("G1",k)
    for r in (20.,28.,35.,50.):
        add("G2", "r_200", r)
    for k in LOADS:
        if k!="r_200":
            add("G2", k, 50.)
    for k in LOADS:
        add("G3",k,L=15.,C=3.)
    add("G4","r_200")
    add("G4","r_200",strip="earliest")
    for k in LOADS:
        add("G5",k,rext=None,L=None,C=None,strip="v2_original",model="v2_lp2")
    return result


def narrow(np,x):
    return (x>=.0055)&(x<=.0925)


def central(np,z):
    return (z>=.050)&(z<=.370)


def packed(np,parts):
    return {k:np.concatenate([part[k] for part in parts],axis=0) for k in parts[0]}


def old_metrics(t, key, block, keep, speed):
    cond=tuple(t.CONFIGS).index((.75,6))
    x=t._metrics(block,cond,keep,t.STRETCH,speed,"cdf_lut")
    a=t._row(key,"inclined",.75,6,.38783876706564563/6,.25,30,len(block["id"]),x)
    return dict(n=a["n"], dual_n=a["dual_n"], eff=a["eff"],mean_cl=a["mean_cl"],
                c1=a["c1"],c2=a["c2"],c3=a["c3"],c4_plus=a["c4_plus"],I_pk_med_uA=None,
                Q_in_med_fC=None,corr_dt_TOT=None,slewing_span_ps=a["slewing_span_ps"],
                raw_core_ps=a["sigma_t_raw_core_ps"],corr_core_ps=a["sigma_t_meanTOT_core_ps"],
                lo25_ps=None,hi25_ps=None,TOT_p10_ns=None,TOT_p50_ns=a["tot_dual_mean_median_ns"],
                TOT_p90_ns=None,z_tot_systematic_rms_ps=None,z_tot_random_rms_ps=None,
                raw_scope="exact vendored v2 lp2 observations and original CDF LUT",
                noise_only_dual_n=a["noise_only_dual_n"],noise_only_denominator=a["noise_only_denominator"],
                test_odd_tot_valid_n=a["test_odd_tot_valid_n"],v2_details=x)


def scalar(o):
    if hasattr(o,"item"):
        return o.item()
    raise TypeError("not a scalar JSON value: "+str(type(o)))


def setup():
    import tune_stage2 as older
    from electronics_lu_nino import frontend
    from tune_v3 import reconstruct, summarize
    return older,frontend,reconstruct,summarize


def matrix(pilot, release=None):
    t,frontend,reconstruct,summarize=setup()
    np=t.np
    source,index=wave_index()
    compact,_,speed=t._manifest_sources(obs_sources(),t.COHORTS)
    raw_count=100 if pilot else 5000
    target=RUN/"pilot_preflight" if pilot else RUN
    srows=cases()
    evidence=[]
    result=[]
    identity=None
    start=time.monotonic()
    for key,ref in source.items():
        lu=[r for r in srows if r["match"]==key and r["model"]=="lu_nino"]
        groups=defaultdict(set)
        for c in lu:
            groups[(c["rext_ohm"],c["L_pin_nH"],c["C_pad_pF"])].add(c["strip_select"])
        accum=defaultdict(list)
        loading_by_config={}
        joint_by_config={}
        settings_by_config={}
        inputs={k:[] for k in ("id","x","z","theta_rad","phi_rad")}
        probes=defaultdict(list)
        for pin in ref[:1 if pilot else len(ref)]:
            q,scale,x,z,event,strip,theta,phi,termination,velocity=raw(t,pin)
            if velocity!=speed or termination!=LOADS[key] or not np.array_equal(strip[0],np.arange(9)):
                raise ValueError("production input load, geometry or velocity differs")
            for k,v in zip(inputs,(event,x,z,theta,phi)):
                inputs[k].append(v)
            take=central(np,z)
            if not np.any(take):
                continue
            w=np.ascontiguousarray(q[take]*scale[take,None,None,None])
            for (rext,L,C), selectors in groups.items():
                f=frontend(np,w,termination,event[take],rext_ohm=rext,L_pin_nH=L,C_pad_pF=C,**LU)
                k_case=(rext,L,C)
                metadata=dict(f["metadata"])
                loading=metadata.pop("loading")
                if settings_by_config.setdefault(k_case,metadata)!=metadata:
                    raise ValueError("physical electronics settings changed between shards")
                aggregate=loading_by_config.setdefault(k_case,{})
                merge_loading(aggregate,loading,w.shape[0]*w.shape[1]*w.shape[2],w.shape[3])
                event_counts=event_diagnostics(np,f,loading,w.shape[:3])
                in_joint=narrow(np,x[take])
                joint=joint_by_config.setdefault(k_case,{k:0 for k in DIAGNOSTIC_COLUMNS})
                joint["diagnostic_channel_denominator"]+=int(in_joint.sum())*w.shape[1]*w.shape[2]
                for name,array in event_counts.items():
                    joint[name]+=int(array[in_joint].sum())
                if not aggregate["max_relative_residual"]<1.e-4:
                    raise ValueError("nonlinear load solve exceeded its residual gate")
                for sel in sorted(selectors):
                    d=reconstruct(np,f,event[take],x[take],z[take],theta[take],strip_select=sel)
                    accum[(rext,L,C,sel)].append(d)
                    if L==C==0. and sel=="max_tot" and (rext==28. or (key=="r_200" and rext==50.)):
                        member=np.asarray(event[take])%97==0
                        if np.any(member):
                            extract={k:v[member] for k,v in d.items()}
                            extract.update({name:array[member] for name,array in event_counts.items()})
                            probes[rext].append(extract)
        all_ids={k:np.concatenate(v) for k,v in inputs.items()}
        if not np.array_equal(all_ids["id"],np.arange(raw_count)):
            raise ValueError("incomplete signed raw roster")
        pairing=hashlib.sha256(b"".join(all_ids[k].tobytes() for k in inputs)).hexdigest()
        n_z=int(np.sum(central(np,all_ids["z"])))
        n_xz=int(np.sum(central(np,all_ids["z"])&narrow(np,all_ids["x"])))
        if identity is None:
            identity=(pairing,n_z,n_xz)
        if (pairing,n_z,n_xz)!=identity:
            raise ValueError("four load rows are not exactly paired")
        for rext,parts in probes.items():
            buffer=io.BytesIO()
            np.savez_compressed(buffer,**packed(np,parts))
            evidence.append(write(target/("%s_REXT%d_AUDIT_SAMPLE.npz"%(key.replace("_","").upper(),rext)),
                                  buffer.getvalue()))
        by_config={}
        for c in lu:
            k=(c["rext_ohm"],c["L_pin_nH"],c["C_pad_pF"],c["strip_select"])
            if k not in by_config:
                rows=packed(np,accum[k])
                tuning=summarize(np,rows,dict(c,**LU),z_window_mm=320.,max_theta_deg=30.)
                by_config[k]=(tuning["z_window_all_x"],tuning["z_window_joint_x"])
            z,xz=by_config[k]
            aggregate=loading_by_config[k[:3]]
            params=dict(LU); params.update(settings_by_config[k[:3]])
            views=dict(z={name:aggregate[name] for name in DIAGNOSTIC_COLUMNS},
                       zx=joint_by_config[k[:3]])
            if views["z"]["diagnostic_channel_denominator"]!=18*n_z or views["zx"]["diagnostic_channel_denominator"]!=18*n_xz:
                raise ValueError("frontend diagnostic views differ from telescope denominators")
            result.append(dict(c,parameters=params,loading=aggregate,diagnostics_by_view=views,
                               z_metrics=z,zx_metrics=xz))
        old=t._read_match(compact["inclined"],key,raw_count)
        if (any(old[k].tobytes()!=all_ids[k].tobytes() for k in inputs)):
            raise ValueError("G5 compact comparison is not paired to the checked raw scope")
        c=next(d for d in srows if d["match"]==key and d["group"]=="G5")
        keep=central(np,old["z"])
        no_diagnostics={name:None for name in DIAGNOSTIC_COLUMNS}
        result.append(dict(c,parameters=dict(amp_scale=1.,tot_mode="linear_stretch",
                       tau_ns=.75,postfilter_noise_mV=.38783876706564563/6,threshold_mV=.25,jitter_ps=8.),
                      loading=no_diagnostics,diagnostics_by_view=dict(z=no_diagnostics,zx=no_diagnostics),
                      z_metrics=old_metrics(t,key,old,keep,speed),
                      zx_metrics=old_metrics(t,key,old,keep&narrow(np,old["x"]),speed)))
        print(key,"completed",raw_count,"z",n_z,"zx",n_xz,flush=True)
    result.sort(key=lambda r:(r["group"],r["match"],r["rext_ohm"] or 0,r["strip_select"]))
    if len(result)!=len(srows):
        raise ValueError("incomplete G1–G5 design")
    pscope=dict(SCOPE,raw_cohort_events=raw_count,frontend_boundary_diagnostics=DIAGNOSTIC_SCOPE)
    if pilot:
        pscope["raw_waveform_cohort"]="pilot_v2_inclined_ids_0_to_99"
    _,rule=load(RUN/"RULING_ACTIVE.md",RULING_SHA)
    out=[]
    for r in result:
        for view in ("z","zx"):
            m=r[view+"_metrics"]
            n_expected=identity[1 if view=="z" else 2]
            if m["n"]!=n_expected:
                raise ValueError((r["group"],r["match"],view,m["n"],n_expected))
            row={k:r[k] for k in ("group","match","model","rext_ohm","L_pin_nH","C_pad_pF","strip_select")}
            row.update({k:r["parameters"].get(k) for k in ("tau_ns","amp_scale","tot_mode","threshold_uA","noise_uA","jitter_ps")})
            row.update(max_load_relative_residual=r.get("loading",{}).get("max_relative_residual"),
                       se_above_100mV_samples=r.get("loading",{}).get("se_above_100mV_samples"),
                       se_capped_samples=r.get("loading",{}).get("se_capped_samples"),
                       tau_eff_ns=r["parameters"].get("tau_eff_ns"),
                       noise_eff_uA=r["parameters"].get("noise_eff_uA"))
            row.update(r["diagnostics_by_view"][view])
            row.update(fidelity_scope=view,selected_n=m["n"],dual_n=m.get("dual_n",m.get("dual_hit_n")),
                       z_selected_n=identity[1],zx_selected_n=identity[2],
                       raw_waveform_cohort=pscope["raw_waveform_cohort"],raw_cohort_events=raw_count,
                       full_20000_raw_replayed=False, **{k:m.get(k) for k in COLUMNS},**FLAGS)
            variance=m.get("z_tot_corrected",{})
            row.update(z_tot_systematic_rms_ps=variance.get("system_rms_ps"),
                       z_tot_random_rms_ps=variance.get("within_rms_ps"))
            out.append(row)
    data=io.StringIO(newline="")
    writer=csv.DictWriter(data,fieldnames=list(out[0]))
    writer.writeheader()
    writer.writerows(out)
    csvpin=write(target/"SUMMARY_V3_1_LU_NINO.csv",data.getvalue().encode())
    summary=dict(
        schema="MRPC_4STACK_V3_1_LU_NINO_VERIFY_1",scope=pscope,design_cases=len(result),rows=result,
        csv=csvpin,csv_rows=len(out),z_selected_events=identity[1],zx_selected_events=identity[2],
        raw_paired_identity_sha256=identity[0],wave_index=index,ruling=rule,audit_samples=evidence,
        g5_scope="Paired raw prefix independently established byte-exact to vendored v2 observations; G5 keeps v2 electronics and fitter.",
        wall_s=time.monotonic()-start,pilot=pilot,release=release,**FLAGS)
    body=json.dumps(summary,default=scalar,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n"
    print(write(target/"SUMMARY_V3_1_LU_NINO.json",body.encode()))


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pilot",action="store_true",help="same full pipeline on the first 100 paired raw events, isolated")
    p.add_argument("--release-sha256")
    args=p.parse_args(argv)
    if (len(os.sched_getaffinity(0))!=1 or
        any(os.getenv(k)!="1" for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"))):
        raise ValueError("use one pinned CPU with single-thread runtimes")
    if not args.pilot:
        if (os.getenv("SLURM_JOB_PARTITION")!="comput" or os.getenv("SLURM_CPUS_PER_TASK")!="1"
             or os.getenv("SLURM_RESTART_COUNT","0")!="0"):
            raise ValueError("full verification requires the one authorized Slurm job")
        if args.release_sha256 is None:
            raise ValueError("missing published qualification")
        from runcontrol import read_gate
        release=read_gate(args.release_sha256)
        matrix(False,release)
    else:
        matrix(True)
