"""Byte-compare the vendored v2 reducer and its raw-cache observations."""

import csv
from pathlib import Path

from data_v3 import FLAGS, RUN, V2, V2_CSV_SHA, V2_JSON_SHA, doc, load, obs_sources, wave_index, write_json


def restore_layout(np,q):
    return np.moveaxis(np.ascontiguousarray(np.moveaxis(q,-1,0)),0,-1)


def raw(tuner, ref):
    np=tuner.np
    p=Path(ref["path"])
    load(p,ref["sha256"],ref["bytes"])
    q,scale,x,z,id,strip,theta,phi,r,v,pin,mode=tuner._read_cached_wave(p,False)
    if mode!="explicit_cache_theta_phi" or not np.array_equal(id,np.arange(ref["first_event"],ref["last_event"]+1)):
        raise ValueError("unpaired raw cache entries: "+str(p))
    return restore_layout(np,q),scale,x,z,id,strip,theta,phi,r,v


def main():
    import tune_stage2 as t
    paths=obs_sources()
    parts,index=wave_index()
    groups,settings,speed=t._manifest_sources(paths,t.COHORTS)
    proof=[]
    for label,refs in parts.items():
        chunks=[]
        for rf in refs:
            q,s,x,z,id,ch,theta,phi,r,v=raw(t,rf)
            if r!=t.base.MATCH_OHM[label] or v!=speed:
                raise ValueError("reference electrical condition changed")
            chunks.append(t._observations(q,s,x,z,id,ch,theta,phi,settings))
        n=sum(len(x["id"]) for x in chunks)
        expected=t._read_match(groups["inclined"],label,5000)
        got=t._join(chunks)
        changed=[k for k in t.WIRE if got[k].tobytes()!=expected[k].tobytes()]
        if n!=5000 or changed:
            raise ValueError((label,n,changed))
        proof.append(dict(match=label,events=n,exact_fields=list(t.WIRE),settings=len(settings)))
        print("raw exact",label,n,flush=True)
    target=RUN/"v2_compat_regression"
    reduction=t.combine_observations(paths,target)
    actual,_=doc(reduction)
    old,reference=doc(V2/"CALIBRATION_V2_SUMMARY.json",V2_JSON_SHA,1701269)
    csv_bytes,csv_reference=load(V2/"CALIBRATION_V2_SWEEP.csv",V2_CSV_SHA,96407)
    regenerated,check=load(target/"CALIBRATION_V2_SWEEP.csv")
    excluded=("reduction_wall_s",)
    if (regenerated!=csv_bytes
        or {k:v for k,v in actual.items() if k not in excluded}!={k:v for k,v in old.items() if k not in excluded}):
        raise ValueError("v2 compact full-cohort reducer differs")
    with (target/"CALIBRATION_V2_SWEEP.csv").open(newline="") as f:
        n=len(list(csv.DictReader(f)))
    if n!=180:
        raise ValueError("incomplete v2 regression")
    print(write_json(RUN/"V2_STRICT_REGRESSION.json",dict(
        passed=True, raw_cache_index=index, raw_prefix=proof,
        compact_cohorts={"inclined":20000,"vertical":5000}, full_summary_reference=reference,
        full_csv_reference=csv_reference, full_csv_regenerated=check, covered_rows=n,
        exact_csv=True, exact_all_summary_data=True, excluded_volatile_fields=list(excluded),
        regression_runtime="vendored byte-identical v2 Tanner modules under Python -E -S -B",
        **FLAGS)))
