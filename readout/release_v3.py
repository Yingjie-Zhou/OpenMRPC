"""Seal and verify a self-contained, read-only v3 software release."""

import json
import os
from pathlib import Path

from data_v3 import BASE, CAP, FLAGS, HERE, RUN, doc, load, write_json


FINAL = BASE/"mrpcsim_releases/signals_v3_4stack_v3_1"
MANIFEST = "RELEASE_MANIFEST.json"
AUDIT = RUN/"WORKF_SIGNALS_V3_4STACK_V3_1_LU_NINO_AUDIT.json"
EVIDENCE = (
    "RULING_ACTIVE.md","SUMMARY_V3_1_LU_NINO.csv","SUMMARY_V3_1_LU_NINO.json",
    "R43_REXT28_AUDIT_SAMPLE.npz","R100_REXT28_AUDIT_SAMPLE.npz","R200_REXT28_AUDIT_SAMPLE.npz",
    "RINF_REXT28_AUDIT_SAMPLE.npz","R200_REXT50_AUDIT_SAMPLE.npz",
    "V3_TO_V3_1_WINDOW_COMPARISON.csv",
    "BARE_SACCT_LEDGER.json","WORKF_SIGNALS_V3_4STACK_V3_1_LU_NINO_AUDIT.json",
    "VALIDATION_PREFLIGHT.json","V2_STRICT_REGRESSION.json",
    "workf/FROZEN_V2_RAW_COVERAGE_READBACK.json",
)


def paths(root):
    for p in sorted(root.rglob("*")):
        rel=p.relative_to(root)
        if p.is_symlink():
            raise ValueError("unexpected symlink in release "+str(p))
        if p.is_file() and rel.as_posix()!=MANIFEST and not any(part=="__pycache__" for part in rel.parts):
            yield p,rel


def describe(root, verify=False):
    actual,proof=doc(root/MANIFEST)
    if verify:
        known={r["name"]:r for r in actual["files"]}
        seen=set()
        for f,rel in paths(root):
            key=rel.as_posix()
            if key not in known:
                raise ValueError("unmanifested release file "+key)
            r=known[key]
            load(f,r["sha256"],r["bytes"])
            seen.add(key)
            if f.stat().st_mode & 0o222:
                raise ValueError("release file is writable "+str(f))
        if (set(known)!=seen or any(p.stat().st_mode & 0o222 for p in [root,root/MANIFEST]+
                [q for q in root.rglob("*") if q.is_dir()])):
            raise ValueError("partial or writable release")
    print(json.dumps(dict(release=str(root),manifest=proof,files=len(actual["files"]),
                          passed=bool(verify),evidence=actual["evidence"],**FLAGS),sort_keys=True))


def freeze():
    a,ap=doc(AUDIT)
    job,jp=doc(RUN/"BARE_SACCT_LEDGER.json")
    _,gp=doc(RUN/"VALIDATION_PREFLIGHT.json")
    if a.get("passed") is not True or job["terminal_qualified"] is not True:
        raise ValueError("actual independent audit and terminal qualification required")
    if FINAL.exists():
        raise FileExistsError(str(FINAL))
    gate,_=doc(gp["path"],gp["sha256"],gp["bytes"])
    for file in gate["sources"]:
        load(file["path"],file["sha256"],file["bytes"])
    firmware=[]
    staging=FINAL.with_name(FINAL.name+".building")
    staging.mkdir()
    for source,rel in paths(HERE):
        if source.suffix not in (".py",".sh",".md",".json"):
            raise ValueError("unapproved release file type "+str(source))
        target=staging/rel
        target.parent.mkdir(parents=True,exist_ok=True)
        data,pin=load(source)
        if not 0<len(data)<=CAP:
            raise ValueError("bad software artifact size "+str(source))
        with target.open("xb") as out:
            out.write(data);out.flush();os.fsync(out.fileno())
        firmware.append(dict(name=rel.as_posix(),sha256=pin["sha256"],bytes=pin["bytes"]))
    assets=[load(RUN/n)[1] for n in EVIDENCE]
    manifest=dict(schema="MRPC_SIGNALS_4STACK_V3_1_RELEASE_1", release="signals_v3_4stack_v3_1",
                  files=firmware,evidence=assets,independent_work_f=ap,actual_bare_account=jp,**FLAGS)
    wire=(json.dumps(manifest,sort_keys=True,indent=2,allow_nan=False)+"\n").encode()
    with (staging/MANIFEST).open("xb") as out:
        out.write(wire);out.flush();os.fsync(out.fileno())
    for p in sorted(staging.rglob("*"),key=lambda f:len(f.parts),reverse=True):
        p.chmod(0o555 if p.is_dir() else 0o444)
    staging.chmod(0o555)
    if FINAL.exists():
        raise FileExistsError(str(FINAL))
    staging.rename(FINAL)
    describe(FINAL,verify=True)
    release_pin=load(FINAL/MANIFEST)[1]
    copied=[dict(CEE_source_path=str(FINAL/row["name"]),relative_path="release/"+row["name"],
                 bytes=row["bytes"],sha256=row["sha256"]) for row in firmware]
    copied.append(dict(CEE_source_path=release_pin["path"],relative_path="release/"+MANIFEST,
                       bytes=release_pin["bytes"],sha256=release_pin["sha256"]))
    for name,pin in zip(EVIDENCE,assets):
        copied.append(dict(CEE_source_path=pin["path"],relative_path="verification/"+name,
                           bytes=pin["bytes"],sha256=pin["sha256"]))
    print(write_json(RUN/"WINDOWS_V3_1_MIRROR_MANIFEST.json",dict(
        schema="MRPC_SIGNALS_4STACK_V3_1_PORTABLE_INVENTORY_1",entries=copied,
        mapped_files=len(copied),mapped_bytes=sum(x["bytes"] for x in copied),
        source_is_verified=True,windows_readback_performed=False, **FLAGS)))


if __name__=="__main__":
    freeze()
