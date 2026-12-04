"""Resolve the read-only raw and compact v2 evidence and publish v3 results."""

import hashlib
import json
import os
from pathlib import Path
import tempfile


HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
RUN = BASE / "mrpcsim_runs/signals_v3_4stack_v3_1_verify"
V2 = BASE / "mrpcsim_runs/signals_v3_4stack_v2_cosmic"
CAP = 4_000_000
LOADS = {"r_43":43., "r_100":100., "r_200":200., "r_inf":float("inf")}
FLAGS = dict(complete_four_canonical_body_reconstruction_qualified=False,
             physical_universal_accuracy_qualified=False, science_complete=False,
             r43_lab_anomaly_fully_explained=False, independent_audit_receipt=None)
SCOPE = dict(raw_waveform_cohort="v2_inclined_ids_0_to_4999", raw_cohort_events=5000,
             full_20000_raw_replayed=False, z_range_mm=[50.,370.], narrow_x_range_mm=[5.5,92.5])
CACHE_SHA = "01f5a12d39327036508ce01e2bc7729e9ab2f6e4ffae4c8ecf4e5d5e486ac29d"
V2_JSON_SHA = "040433ff2dadefe8b0c7e25c4e3f74905204bce7bdbbafde5e8ae1572760435f"
V2_CSV_SHA = "0da136a263bd40640e4eb96926aa6dee688556a4e53654e6f44cc4c11d9fee16"
RULING_SHA = "1ae3bfaae9404a1768af0ae09e92172a47b7d5d236c1d3d0c6b67231cf8cc6c6"


def load(path, sha=None, bytes_expected=None):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError("expected regular audited input: "+str(path))
    b = path.read_bytes()
    h = hashlib.sha256(b).hexdigest()
    if (sha is not None and h!=sha) or (bytes_expected is not None and len(b)!=bytes_expected):
        raise ValueError("body or length differs: "+str(path))
    return b, dict(path=str(path),bytes=len(b),sha256=h)


def doc(path, sha=None, bytes_expected=None):
    b,pin=load(path,sha,bytes_expected)
    return json.loads(b),pin


def write(path,data):
    path=Path(path)
    if not 0<len(data)<=CAP or RUN not in path.resolve().parents:
        raise ValueError("result outside v3 output root or over decimal size bound")
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(prefix=".seal-",dir=str(path.parent)) as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
        os.link(f.name,str(path))
    body,pin=load(path)
    if body!=data:
        raise OSError("public byte readback failed")
    return pin


def write_json(path,value):
    return write(path,(json.dumps(value,sort_keys=True,indent=2,allow_nan=False)+"\n").encode())


def wave_index():
    index,pin=doc(V2/"V2_WAVEFORM_CACHE_INDEX.json",CACHE_SHA,121130)
    out={k:[] for k in LOADS}
    for p in index["raw_shards"]:
        if p["cohort"]=="inclined":
            out[p["match"]].append(p)
    for k,parts in out.items():
        cursor=0
        for p in parts:
            path=Path(p["path"])
            if (V2 not in path.resolve().parents or p["first_event"]!=cursor
                or p["count"]!=100 or p["last_event"]!=cursor+99 or not 0<p["bytes"]<=CAP):
                raise ValueError("incorrect raw prefix in "+k)
            cursor+=p["count"]
        if cursor!=SCOPE["raw_cohort_events"]:
            raise ValueError("wrong reconstructible denominator in "+k)
    return out,pin


def obs_sources():
    actual,_=doc(V2/"V2_AUTHOR_SUMMARY.json","dca08387c61397d3fa3069c981632b177b58eb46378d2da50b337a0c67a54f85",4107)
    paths=[]
    for p in actual["group_receipts"]:
        r,_=doc(p["path"],p["sha256"],p["bytes"])
        for c in ("inclined","vertical"):
            q=r["outputs"][c]["observations"]
            load(q["path"],q["sha256"],q["bytes"])
            paths.append(Path(q["path"]))
    return paths
