"""Assemble paired physical contrasts and a portable source inventory."""

import csv
import io
from pathlib import Path

from io_v2 import CAP, DEV, FLAGS, LOADS, OLD_RUN, RUN, document, publish, publish_json, read
from closeout import ACCOUNT, AUDIT, PREFLIGHT, SUBMISSIONS, SUMMARY


def item(p):
    return read(p)[1]


def checked_npz(np, pin):
    with np.load(io.BytesIO(read(pin["path"], pin)[0]), allow_pickle=False) as z:
        return {k:z[k] for k in z.files}


def stats(np, a):
    quantiles = np.percentile(a, [5,50,95], axis=0)
    return dict(mean=np.mean(a,axis=0).tolist(), rms=np.sqrt(np.mean(a*a,axis=0)).tolist(),
                p05=quantiles[0].tolist(), median=quantiles[1].tolist(), p95=quantiles[2].tolist())


def same_metadata(np, first, other, keys):
    if any(first[k].dtype!=other[k].dtype or first[k].tobytes()!=other[k].tobytes() for k in keys):
        raise ValueError("event pairing changed")


def combine_physics(groups):
    from cosmic_gen import open_library
    from production import META, PHYSICS_COLUMNS
    np = open_library().np
    refs=[]
    by_cohort={}
    for cohort,want in (("inclined",20000),("vertical",5000)):
        values = {}
        for label,_ in LOADS:
            parts=[]
            for group in groups:
                pin=group["outputs"][cohort]["loads"][label]["physical"]
                refs.append(pin)
                parts.append(checked_npz(np,pin))
            data={k:np.concatenate([p[k] for p in parts]) for k in META+("metrics",)}
            if not np.array_equal(data["id"],np.arange(want)) or data["metrics"].shape!=(want,8):
                raise ValueError("incomplete unquantized physical rows")
            if label!="r_200":
                same_metadata(np,values["r_200"],data,META)
            values[label]=data
        by_cohort[cohort]=values
    old,oldpin=document(OLD_RUN/"stage2/segments/group_0/GROUP_RECEIPT.json")
    rough_pin=groups[0]["outputs"]["inclined"]["paired_rough_diagnostic"]
    rough=checked_npz(np,rough_pin)
    if rough["values"].shape!=(1000,4,2,8):
        raise ValueError("roughness control must be 1000 identical events and four loads")
    center=np.abs(by_cohort["inclined"]["r_200"]["z"]-.210)<=.160
    rows=[]
    for i,(label,_) in enumerate(LOADS):
        inclined=by_cohort["inclined"][label]
        vertical=by_cohort["vertical"][label]
        a={k:v[:5000] for k,v in inclined.items()}
        same_metadata(np,a,vertical,("id","x","z"))
        same_metadata(np,{k:v[:1000] for k,v in inclined.items()},rough,META)
        if not np.array_equal(inclined["metrics"][:1000],rough["values"][:,i,0,:]):
            raise ValueError("roughness baseline differs from smooth production")
        leg_pin=old["match_results"][label]["physical"]
        leg=checked_npz(np,leg_pin)
        same_metadata(np,vertical,{k:v[:5000] for k,v in leg.items()},("id","x","z"))
        refs.append(leg_pin)
        tests=(
            ("V2_inclined_full",inclined["metrics"]),
            ("V2_inclined_z320",inclined["metrics"][center]),
            ("V2_vertical_full",vertical["metrics"]),
            ("V1_lossless_vertical_pair",leg["v"][:5000]),
            ("copper_smooth_minus_v1_vertical_pair",vertical["metrics"]-leg["v"][:5000]),
            ("inclined_minus_vertical_smooth_pair",a["metrics"]-vertical["metrics"]),
            ("ED_rough_minus_smooth_inclined_pair",rough["values"][:,i,1,:]-rough["values"][:,i,0,:]),
        )
        for scope,values in tests:
            if not np.isfinite(values).all():
                raise ValueError("nonfinite physical rows")
            rows.append(dict(match=label,scope=scope,n=len(values),**stats(np,values)))
    pjson=publish_json(RUN/"PHYSICAL_V2_SUMMARY.json",dict(
        rows=rows,columns=PHYSICS_COLUMNS,unquantized_physics=True,
        paired_vertical_v1_group=oldpin,telemetry=refs,paired_rough=rough_pin,**FLAGS))
    table=[]
    for row in rows:
        cells={k:row[k] for k in ("match","scope","n")}
        for q in ("mean","rms","p05","median","p95"):
            cells.update({name+"_"+q:value for name,value in zip(PHYSICS_COLUMNS,row[q])})
        table.append(cells)
    s=io.StringIO(newline="")
    writer=csv.DictWriter(s,fieldnames=list(table[0]))
    writer.writeheader()
    writer.writerows(table)
    return [pjson,publish(RUN/"PHYSICAL_V2_SUMMARY.csv",s.getvalue().encode())]


def verify_cache(groups):
    from production import CACHE_LIMIT
    wire=[]
    scope=[]
    for cohort,limits in CACHE_LIMIT.items():
        for label, end in limits.items():
            entries=[]
            overlays=[]
            for group in groups:
                g=group["outputs"][cohort]["loads"][label]
                entries.extend(g["waveform_cache"])
                overlays.extend(g["overlays"])
            expected=0
            for p in entries:
                if p["first_event"]!=expected or p["last_event"]-expected+1!=p["count"] or p["bytes"]>CAP:
                    raise ValueError("archive identity/range error")
                expected+=p["count"]
                read(p["path"],{k:p[k] for k in ("path","bytes","sha256")})
                wire.append(dict(cohort=cohort,match=label,**p))
            n_scope=5 if cohort=="inclined" and label in ("r_200","r_inf") else 0
            if end!=expected or len(overlays)!=n_scope:
                raise ValueError("wrong raw or oscilloscope cache extent")
            for p in overlays:
                read(p["path"],p)
                scope.append(dict(cohort=cohort,match=label,**p))
    return publish_json(RUN/"V2_WAVEFORM_CACHE_INDEX.json",dict(
        raw_shards=wire,scope_shards=scope,event_counts=CACHE_LIMIT,bytes=sum(p["bytes"] for p in wire+scope),
        raw_shape=[9,2,800],raw_dt_ps=25,scope_dt_ps=10,metadata_angles_in_radians=True,**FLAGS))


def finalize(segments=None, all_attempts=None):
    from tune_stage2 import combine_observations, verify_prefix_cache
    ledger,ledger_pin=document(ACCOUNT)
    if ledger["terminal_qualified"] is not True:
        raise ValueError("scheduler or scratch cleanup qualification failed")
    groups=[]
    gp=[]
    for g in range(4):
        path=(segments or RUN/"segments")/("group_%d"%g)/"GROUP_RECEIPT.json"
        d,p=document(path)
        if (d["group"]!=g or d.get("login_pilot") or d["job"]!=ledger["groups"][g]["bare"]["JobIDRaw"]
          or d["peak_rss_B"]>16_000_000_000 or any(d[k]!=v for k,v in FLAGS.items())):
            raise ValueError("group terminal receipt differs")
        groups.append(d)
        gp.append(p)
    phase,release=document(PREFLIGHT)
    obs=[Path(row["observations"]["path"]) for g in groups for row in g["outputs"].values()]
    for g in groups:
        for row in g["outputs"].values():
            read(row["observations"]["path"],row["observations"])
    physical=combine_physics(groups)
    wire=verify_cache(groups)
    raw,_=document(wire["path"],wire)
    replays=[]
    for cohort,limits in raw["event_counts"].items():
        for match,limit in limits.items():
            if limit:
                paths=[Path(p["path"]) for p in raw["raw_shards"]
                       if p["cohort"]==cohort and p["match"]==match]
                replays.append(verify_prefix_cache(paths,obs,cohort,match,limit))
                print("replayed actual raw cache",cohort,match,limit,flush=True)
    replay=publish_json(RUN/"PORTABLE_V2_REPLAY_VERIFICATION.json",dict(
        complete_byte_exact=True, configurations_per_cache=9, results=replays, **FLAGS))
    combine_observations(obs,RUN)
    cal=[item(p) for p in sorted(RUN.glob("CALIBRATION_V2_*"))]
    table=RUN/"CALIBRATION_V2_SWEEP.csv"
    with table.open(newline="") as f:
        count=len(list(csv.DictReader(f)))
    if count!=180:
        raise ValueError("default tuning matrix is not exactly 180 cells")
    report=publish_json(SUMMARY,dict(
        status="AUTHOR_V2_COMPLETE_PENDING_WORK_F",paired_incident_main=20000,vertical_controls=5000,
        main_condition_responses=80000,vertical_condition_responses=20000,roughness_diagnostic_paired=1000,
        telescope_cells=count,group_receipts=gp,peak_rss_B=max(x["peak_rss_B"] for x in groups),
        preflight=release,ledger=ledger_pin,physical=physical,calibration=cal,waveform_cache=wire,portable_replay=replay,
        all_attempts_accounting=all_attempts,**FLAGS))
    print(report)


def mirror(destination):
    author,source=document(SUMMARY)
    audit,fp=document(AUDIT)
    audited = audit.get("author_artifact", {})
    if audit.get("passed") is not True or any(audited.get(k)!=v for k,v in source.items()):
        raise ValueError("fresh independent Work F examination of this run is required")
    index,_=document(author["waveform_cache"]["path"],author["waveform_cache"])
    preflight,_=document(PREFLIGHT,author["preflight"])
    paths=[]
    used=set()
    def add(p,target):
        if target in used:
            raise ValueError("duplicate mirror path "+target)
        used.add(target)
        read(p["path"],p)
        if p["bytes"]>CAP:
            raise ValueError("oversized mirror component")
        paths.append(dict(CEE_source_path=p["path"],relative_path=target,
                          bytes=p["bytes"],sha256=p["sha256"]))
    for row in index["raw_shards"]+index["scope_shards"]:
        p={k:row[k] for k in ("path","bytes","sha256")}
        folder="waveforms_25ps" if "count" in row else "scope_10ps"
        add(p,"/".join((folder,row["cohort"],row["match"],Path(p["path"]).name)))
    for p in author["physical"]+author["calibration"]:
        add(p,"tables/"+Path(p["path"]).name)
    for k in ("tune_stage2.py","tune_electronics.py","electronics_reference.py","electronics_lp2.py"):
        add(preflight["source_pins"][str(DEV.parent/k)],"tuner/"+k)
    proofs=[source,fp,author["ledger"],author["waveform_cache"],author["preflight"],author["portable_replay"],
            item(SUBMISSIONS)]
    if author.get("all_attempts_accounting"):
        proofs.append(author["all_attempts_accounting"])
    for p in proofs:
        add(p,"audit/"+Path(p["path"]).name)
    for key,p in preflight["proofs"].items():
        add(p,"audit/"+key+"/"+Path(p["path"]).name)
        if key in ("copper","original_copper_fail"):
            report,_=document(p["path"],p)
            for witness in report["causal_impulse"]["trace_witnesses"].values():
                add(witness,"audit/"+key+"/"+Path(witness["path"]).name)
    for p in sorted((RUN/"workf").glob("*.json")):
        add(item(p),"audit/workf/"+p.name)
    for g in author["group_receipts"]:
        row,_=document(g["path"],g)
        p=row["field_gate"]
        suffix="group_%d/"%row["group"]
        add(g,"audit/"+suffix+Path(g["path"]).name)
        add(p,"audit/"+suffix+Path(p["path"]).name)
    from tracks import RUN as TRACK_SOURCE
    for p in sorted((TRACK_SOURCE/"tracks").glob("*.npz")):
        add(item(p),"tracks/"+p.name)
    print(publish_json(RUN/"WINDOWS_V2_MIRROR_MANIFEST.json",dict(
        schema="SIGNALS_4STACK_V2_COMPATIBILITY_SOURCE_INVENTORY",entries=paths,
        export_destination=destination,
        mapped_files=len(paths),mapped_bytes=sum(p["bytes"] for p in paths),
        largest_B=max(p["bytes"] for p in paths),source_readback_complete=True,
        windows_readback_performed=False,independent_work_f=fp,**FLAGS)))
