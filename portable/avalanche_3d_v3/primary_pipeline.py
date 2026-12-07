"""Lossless portable transport hydration and explicit exact primary ingestion."""
from collections import Counter
import gzip
import io
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import tempfile

from avalanche_config import DEFAULT_COMPOSITION
from library_contract import CAP, digest, file_pin, read_pin, write_bytes, write_json, syncdir


ROOT=Path(__file__).resolve().parent
FIXTURES=ROOT/"fixtures"
TRANSPORT=FIXTURES/"transport"
READY="READY_NONZERO"
ZERO="TRUE_ZERO_PRIMARY"
OOB="OUT_OF_BOX_PRIMARY_REJECTED"
CLOSURE="SOURCE_COUNT_CLOSURE_REJECTED"
STATES=(READY,ZERO,OOB,CLOSURE)
ROLES=("namespace_seed","collision","mean","resample","tail")


def require(p,message):
    if not p:
        raise ValueError(message)


def _name(s):
    require(isinstance(s,str) and re.fullmatch(r"[A-Za-z0-9_.-]+",s) is not None and
            s not in (".",".."),"Unsafe fixture/member name")
    return s


def _transport_description():
    ref=file_pin(TRANSPORT/"TRANSPORT.json")
    doc=json.loads(read_pin(ref,TRANSPORT,CAP))
    require(doc["schema"]=="MRPC_PORTABLE_COLLISION_INPUTS_V1" and
            len(doc["components"])==8,"Unsupported portable transport fixture")
    return doc,ref


def hydrate_transport(output):
    """Write or verify one immutable portable copy of the exact native inputs."""
    output=Path(output).resolve()
    doc,origin=_transport_description()
    ion=_name(doc["ion"]["path"])
    entries=[dict(path=_name(x["name"]),bytes=x["unpacked_bytes"],SHA256=x["unpacked_sha256"])
             for x in doc["components"]]
    require(len({q["path"] for q in entries})==len(entries),"Repeated transport fixture")
    native=dict(schema="MRPC_PORTABLE_COLLISION_MANIFEST_V1",origin_sha256=doc["source_native_manifest_sha256"],
                files=entries)
    output.mkdir(parents=True,exist_ok=True)
    for item,ref in zip(doc["components"],entries):
        member=output/ref["path"]
        if not member.exists():
            z=item["gzip"]
            require(Path(z["path"]).name==z["path"],"Invalid compressed input path")
            wire=read_pin(z,TRANSPORT,CAP)
            with gzip.GzipFile(fileobj=io.BytesIO(wire),mode="rb") as source:
                content=source.read(ref["bytes"]+1)
            require(len(content)==ref["bytes"] and digest(content)==ref["SHA256"],
                    "Hydrated collision array differs from its exact frozen bytes")
            write_bytes(member,content)
    if not (output/ion).exists():
        write_bytes(output/ion,read_pin(doc["ion"],TRANSPORT,CAP))
    if not (output/"MANIFEST31.json").exists():
        write_json(output/"MANIFEST31.json",native)
    live=(output/"MANIFEST31.json")
    require(json.loads(live.read_bytes())==native,"Existing transport manifest changed")
    for leaf in entries+[dict(path=ion,bytes=doc["ion"]["bytes"],SHA256=doc["ion"]["sha256"])]:
        read_pin(dict(path=leaf["path"],bytes=leaf["bytes"],sha256=leaf["SHA256"]),output,CAP)
    return dict(collision_dir=str(output),collision_manifest_sha256=file_pin(live)["sha256"],
                ion_coefficient_csv=str(output/ion),ion_coefficient_csv_sha256=doc["ion"]["sha256"],
                portable_transport_origin=dict(bytes=origin["bytes"],sha256=origin["sha256"]))


def discover_garfield():
    """Expose optional installations without requiring their presence."""
    home=os.environ.get("GARFIELD_HOME")
    roots=[Path(home).expanduser()] if home else []
    headers=[str(root/"include/Garfield/TrackHeed.hh") for root in roots
             if (root/"include/Garfield/TrackHeed.hh").is_file()]
    root_config=shutil.which("root-config")
    rootsys=os.environ.get("ROOTSYS")
    if root_config is None and rootsys:
        candidate=Path(rootsys)/"bin/root-config"
        if candidate.is_file() and os.access(str(candidate),os.X_OK):
            root_config=str(candidate)
    generator=os.environ.get("MRPC_TRACKHEED_GENERATOR") or shutil.which("mrpcsim-trackheed")
    return dict(GARFIELD_HOME=home,headers=headers,root_config=root_config,standalone_generator=generator,
                available=bool(headers or generator),required_for_fixture_or_jsonl=False)


def _finite(value):
    return type(value) in (int,float) and math.isfinite(value)


def _carrier_count(event,config):
    require(event.get("schema")=="P1_PRIMARY_BATCH_JSON_V03","Unsupported primary schema")
    iid=_name(event["incident_id"])
    require(event["case_id"]==iid and event["status"] in STATES and
            event.get("initial_electron_launch") in ("legacy_v04_archived_calendar",
                "isotropic_rz_new_independent_seeds_0p1_eV"),
            "Invalid primary event identity or launch policy")
    seeds=event["seeds"]
    require(set(seeds)==set(ROLES) and len(set(seeds.values()))==len(ROLES) and
            all(type(x) is int and 0<x<2**64 for x in list(seeds.values())+[event["primary_seed"]]),
            "Expected all five independent u64 transport seeds")
    births=event["births"]
    require(len(births)==event["particle_count"] and len({q["original_row"] for q in births})==len(births),
            "Incomplete primary births or duplicate row")
    electrons,outside=0,0
    clusters=Counter()
    dims=(config.grid.lx_m/2.,config.grid.ly_m/2.,config.geometry.gap_m)
    earlier=-math.inf
    for row in births:
        oid,cid,vid,pid=(row[k] for k in ("original_row","cluster_id","vertex_id","pair_id"))
        require(all(type(v) is int and 0<=v<2**64 for v in (oid,cid,vid,pid)),
                "Invalid primary row identities")
        species=row["species"]
        pos=row["position_m"]; direction=row["direction"]; clock=row["time_s"]
        require(species in ("electron","positive_effective") and len(pos)==len(direction)==3 and
                _finite(clock) and clock>=0 and clock>=earlier and all(_finite(v) for v in pos+direction)
                and _finite(row["particle_weight"]) and row["particle_weight"]>0.,
                "Unsafe primary coordinates, clock, or species")
        earlier=clock
        is_e=species=="electron"
        require(row["energy_eV"]==(.1 if is_e else 0.) and
                abs(math.fsum(v*v for v in direction)-(1. if is_e else 0.))<1.e-12,
                "Unsupported exact 0.1 eV electron launch")
        clusters[cid]+=-1 if is_e else 1
        electrons+=is_e
        outside+=not (abs(pos[0])<=dims[0] and abs(pos[1])<=dims[1] and 0.<pos[2]<dims[2])
    require(type(event["n_primary_e"]) is int and electrons==event["n_primary_e"] and
            event["is_zero"]==(event["status"]==ZERO),
            "Primary count and true-zero metadata differ")
    if event["status"] in (OOB,CLOSURE):
        return event["status"]
    if outside:
        return OOB
    if any(clusters.values()) or event.get("native_photons"):
        return CLOSURE
    return READY if births else ZERO


def _fixture_sources(config):
    allowed=({k:v for k,v in config.gas.composition}==dict(DEFAULT_COMPOSITION) and
             config.gas.temperature_K==293.15 and config.gas.pressure_Torr==760. and
             config.geometry.gap_m==150.e-6)
    require(allowed,"Default fixture primaries bind only 150 um and the bundled 90/5/5 gas. Supply primary JSONL.")
    return [FIXTURES/"angle_{:02d}.jsonl".format(int(q)) for q in config.sweep.angle_nodes_deg if q in (0.,20.)]


def generate(config,output_dir,sources=None):
    """Admit exact existing primaries, keeping one unchanged body across volts."""
    output=Path(output_dir).resolve()
    source_paths=[Path(x).resolve() for x in sources] if sources else _fixture_sources(config)
    expected=set(config.sweep.angle_nodes_deg)
    sources_by_angle={a:[] for a in expected}
    seen=set()
    for path in source_paths:
        proof=file_pin(path)
        require(proof["bytes"]<CAP,"Source JSONL files must be sharded below 4,000,000 bytes")
        wire=read_pin(proof,cap=CAP)
        require(wire.endswith(b"\n"),"Primary JSONL requires one LF after every event")
        for line in wire.splitlines(keepends=True):
            event=json.loads(line)
            angle=event["angle_deg"]
            require(_finite(angle) and angle in expected,"Unrequested primary angle")
            key=event["incident_id"]
            require(key not in seen,"Duplicate source ID across primary files")
            seen.add(key)
            sources_by_angle[angle].append((event,line,proof))
    n=config.sweep.events_per_cell
    require(all(len(x)>=n for x in sources_by_angle.values()),"Not enough primary events at every requested angle")
    output.mkdir(parents=True,exist_ok=False)
    shared=[]
    for i,angle in enumerate(config.sweep.angle_nodes_deg):
        records,shards,state=[],[],Counter()
        selected=sources_by_angle[angle][:n]
        buf=bytearray()
        for event,line,_ in selected:
            require(len(line)<CAP,"One primary event exceeds the decimal cap")
            count=_carrier_count(event,config)
            if buf and len(buf)+len(line)>=CAP:
                shards.append(write_bytes(target,bytes(buf)))
                buf.clear()
            if not buf:
                target=output/("angle_{:04d}_{:04d}.jsonl".format(i,len(shards)))
            ptr=dict(path=str(target),bytes=len(line),sha256=digest(line),offset=len(buf))
            buf.extend(line)
            state[count]+=1
            records.append(dict(id=event["incident_id"],source_status=count,calendar=ptr))
        if buf:
            shards.append(write_bytes(target,bytes(buf)))
        roster=write_json(output/("angle_{:04d}.json".format(i)),
                          dict(angle_deg=angle,records=records,shards=shards,states=dict(state),
                               provenance=[dict(bytes=x[2]["bytes"],sha256=x[2]["sha256"]) for x in selected]))
        shared.append(dict(angle_deg=angle,records=n,states=dict(state),calendar_index=roster))
    cells=[dict(voltage_V=v,angle_deg=q["angle_deg"],calendar_index=q["calendar_index"])
           for v in config.sweep.voltage_nodes_V for q in shared]
    return write_json(output/"PRIMARY_GRID_INDEX.json",dict(schema="AVALANCHE_V3_PRIMARY_GRID_V1",
            configuration_sha256=config.sha256,preserve_source_record_bytes=True,
            fixture_or_user_inputs="user" if sources else "bundled TrackHeed archives",
            total_independent_primaries=n*len(shared),total_voltage_angle_cells=len(cells),
            shared_by_angle=shared,cells=cells))
