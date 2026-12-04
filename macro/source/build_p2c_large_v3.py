"""Verify or build a future isolated candidate from the frozen S2b sources."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

SOURCE=Path(__file__).resolve().parent
RELEASE=SOURCE.parent
BUILDS=RELEASE.parents[1]/"mrpcsim_runs/p2c_large_v3_builds"
GXX="/usr/bin/g++"
TIERS={
    "avx512":("avx512f","avx512dq","avx512vl","avx512bw","avx2"),
    "avx2":("avx2",),
    "sse2":(),
}
UNITS=("native/engine.cpp","native/epoch_pending.cpp","native/epoch_grid.cpp",
       "native/prepared_layered.cpp","native/local_response.cpp","native/records.cpp","fft_adapter.cpp")


def need(ok,message):
    if not ok: raise ValueError(message)


def identity(path):
    h=hashlib.sha256()
    total=0
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""):
            h.update(block)
            total+=len(block)
    return dict(bytes=total,sha256=h.hexdigest())


def features():
    allowed=os.sched_getaffinity(0)
    rows={}
    for rec in Path("/proc/cpuinfo").read_text(encoding="ascii").split("\n\n"):
        row={k.strip():v.strip() for k,_,v in (l.partition(":") for l in rec.splitlines())}
        if "flags" in row and "processor" in row:
            rows[int(row["processor"])]=set(row["flags"].split())
    need(allowed and allowed<=set(rows),"CPU affinity feature inventory")
    return set.intersection(*(rows[n] for n in allowed))


def tier_for(wanted,cpu):
    need("sse2" in cpu,"SSE2 is required")
    tier=next(t for t in ("avx512","avx2","sse2") if
              set(TIERS[t])<=cpu and (t=="sse2" or "fma" in cpu))
    if wanted=="auto":
        return tier
    need(set(TIERS[wanted])<=cpu and (wanted=="sse2" or "fma" in cpu),
         "requested tier and FMA are unavailable")
    return wanted


def verified_sources():
    m=json.loads((RELEASE/"release_manifest.json").read_bytes())
    native={Path(row["relative_path"]).relative_to("source").as_posix():row
            for row in m["files"] if row["relative_path"].startswith("source/")
            and row["relative_path"].endswith((".cpp",".h",".hpp",".inc"))}
    existing={p.relative_to(SOURCE).as_posix() for p in SOURCE.rglob("*")
              if p.is_file() and p.suffix in (".cpp",".h",".hpp",".inc")}
    need(existing==set(native) and set(UNITS)<=existing,"frozen C++ source coverage")
    for path,row in native.items():
        p=SOURCE/path
        need(p.resolve()==p and identity(p)=={k:row[k] for k in ("bytes","sha256")},
             "source changed "+path)
    provider=m["frozen_runtime_dependencies"]
    for row in [provider["fftw_header"]]+provider["dynamic_libraries"]:
        p=Path(row["path"])
        need(Path("/public/software") in p.resolve().parents and
             identity(p)=={k:row[k] for k in ("bytes","sha256")},"provider changed "+str(p))
    return native,provider


def assembly(path):
    cmd=["/usr/bin/objdump","-dw","-Mintel",str(path)]
    att=re.compile(r"^\s*[0-9a-f]+:\s+(?:[0-9a-f]{2}\s+)+(\S+)")
    fus=re.compile(r"^vf(?:madd|msub|nmadd|nmsub)")
    r=dict(decoded=0,x87=0,unknown=0,gather=0,fma=0)
    with subprocess.Popen(cmd,stdout=subprocess.PIPE,universal_newlines=True) as p:
        for line in p.stdout:
            m=att.match(line)
            if not m: continue
            op=m[1]
            r["decoded"]+=1
            r["x87"]+=op=="wait" or op.startswith("f")
            r["unknown"]+=op in ("(bad)",".byte","[bad]")
            r["gather"]+=op.startswith("vgather")
            r["fma"]+=bool(fus.match(op))
        need(p.wait()==0,"objdump failed")
    need(r["decoded"]>0 and r["x87"]==r["unknown"]==r["gather"]==0,"candidate ISA audit")
    return r


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--isa",choices=("auto","avx512","avx2","sse2"),default="auto")
    mode=cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check",action="store_true",help="verify source and runtime pins only")
    mode.add_argument("--output-dir",type=Path,help="new named directory directly below "+str(BUILDS))
    args=cli.parse_args()
    need(sys.version_info[:3]==(3,6,8) and sys.flags.ignore_environment
         and sys.flags.no_site and sys.dont_write_bytecode,"use /usr/bin/python3 -E -S -B")
    native,provider=verified_sources()
    tier=tier_for(args.isa,features())
    header=Path(provider["fftw_header"]["path"])
    lib=next(Path(x["path"]) for x in provider["dynamic_libraries"] if Path(x["path"]).name=="libfftw3f.so")
    rpath=":".join(provider["rpath"])
    flags=["-std=c++17","-O3"]+["-m"+f for f in TIERS[tier]]
    flags+=["-ffp-contract=off"] if tier=="sse2" else ["-mfma","-ffp-contract=fast"]
    flags+=["-msse2","-mfpmath=sse","-fno-fast-math","-fopenmp","-fPIC","-shared",
            "-DP2C_EPOCH_BATCHED","-Wall","-Wextra","-Werror","-DP2C_USE_FFTW3F=1","-I"+str(header.parent)]
    cmd=[GXX]+flags+[str(SOURCE/name) for name in UNITS]+[
        "-Wl,--disable-new-dtags","-Wl,-rpath,"+rpath,"-Wl,-rpath-link,"+rpath,str(lib)]
    if args.check:
        print(json.dumps(dict(mode="static_readback",compiler_invoked=False,source_count=len(native),
                              derived_tier=tier,flags=flags),sort_keys=True))
        return
    out=args.output_dir
    need(out.is_absolute() and out.parent==BUILDS and out.resolve()==out and not out.exists(),
         "build output must be a new canonical child under "+str(BUILDS))
    need("login" in os.uname().nodename and not os.getenv("SLURM_JOB_ID"),"build on the login host")
    env={k:v for k,v in os.environ.items() if not k.startswith("LD_")}
    version=subprocess.check_output([GXX,"-dumpfullversion"],env=env).decode("ascii").strip()
    need(version=="8.5.0","GCC 8.5.0 required")
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    BUILDS.mkdir(exist_ok=True)
    out.mkdir()
    dest=out/"libp2c_large_v3_candidate.so"
    cmd+=["-o",str(dest)]
    with (out/"gcc.stdout").open("xb") as o,(out/"gcc.stderr").open("xb") as e:
        subprocess.run(cmd,env=env,cwd=str(out),stdout=o,stderr=e,check=True)
    need(verified_sources()==(native,provider),"source changed during compile")
    review=assembly(dest)
    need(tier=="sse2" or review["fma"]>0,"candidate FMA required")
    result=dict(qualified_production_release=False,compiler=version,tier=tier,argv=cmd,
                candidate=dict(path=str(dest),**identity(dest)),instruction_audit=review)
    with (out/"BUILD.json").open("x",encoding="utf-8") as stream:
        json.dump(result,stream,sort_keys=True,indent=2)
        stream.write("\n")
    print(json.dumps(result,sort_keys=True))


if __name__=="__main__":
    main()
