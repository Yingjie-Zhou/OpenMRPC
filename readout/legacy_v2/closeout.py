"""Release a bounded four-group production; reconcile and package terminal output."""

import argparse
import fcntl
import json
import os
from pathlib import Path
import re
import subprocess

from io_v2 import BASE, CAP, DEV, FLAGS, LOADS, OLD_RUN, RUN, document, publish, publish_json, read


GROUPS = 4
PREFLIGHT = RUN/"PREFLIGHT.json"
EXECUTION = RUN/"execution"
SUBMISSIONS = EXECUTION/"SUBMISSION_INDEX.json"
AUDIT = RUN/"WORKF_SIGNALS_V3_4STACK_V2_AUDIT.json"
ACCOUNT = RUN/"BARE_SACCT_LEDGER.json"
SUMMARY = RUN/"V2_AUTHOR_SUMMARY.json"
NODES = ("comput6","comput7","comput8","comput9","comput11","comput12",
         "comput14","comput20","comput21","comput24","comput25","comput5")
ACCT_FIELDS = ("JobIDRaw","JobName","Partition","State","ElapsedRaw","CPUTimeRAW",
               "TotalCPU","AllocCPUS","AllocTRES","ExitCode","DerivedExitCode","MaxRSS","NodeList")
TERMINAL = {"COMPLETED","FAILED","CANCELLED","TIMEOUT","OUT_OF_MEMORY",
            "NODE_FAIL","BOOT_FAIL","PREEMPTED","DEADLINE"}

def command(args):
    proc = subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True,timeout=30)
    if proc.stderr:
        raise RuntimeError(proc.stderr.decode())
    return proc.stdout.decode().strip()


def fields(l):
    return dict(f.split("=", 1) for f in l.split() if "=" in f)


def submit():
    from production import worker_gate
    gate, pin = document(PREFLIGHT)
    gate, pin = worker_gate(PREFLIGHT,pin["sha256"])
    EXECUTION.mkdir(exist_ok=True)
    with (EXECUTION/"submit.lock").open("a") as lock:
        fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        if SUBMISSIONS.exists() or any(EXECUTION.glob("GROUP_*_INTENT.json")):
            raise RuntimeError("a submission intent already exists")
        live = command(["squeue","-h","-u",os.environ["USER"],"-o","%A %j %t %C"])
        if any(prefix in live for prefix in ("cosmic4_v2_g","cosmic4_legacy_g")):
            raise RuntimeError("v2 job already exists")
        nodes = []
        for name in NODES:
            raw = command(["scontrol","show","node",name,"-o"])
            node = fields(raw)
            if ("comput" in node["Partitions"].split(",") and node["State"]=="IDLE"
                and int(node["CPUTot"])>int(node["CPUAlloc"])
                and int(node["RealMemory"])-int(node["AllocMem"]) >= gate["slurm_memory_MiB"]):
                nodes.append((name,raw))
            if len(nodes) == GROUPS:
                break
        if len(nodes) != GROUPS:
            raise RuntimeError("four distinct idle nodes not presently available")
        h,left = divmod(gate["slurm_wall_s"],3600)
        m,s = divmod(left,60)
        rows = []
        for g,(node,raw) in enumerate(nodes):
            name = "cosmic4_legacy_g%d" % g
            cmd = ["sbatch","--parsable","-p","comput","--no-requeue","--ntasks=1","--cpus-per-task=1",
                   "--mem=%dM" % gate["slurm_memory_MiB"],"--nodelist="+node,
                   "--time=%02d:%02d:%02d" % (h,m,s),"--job-name="+name,
                   "--output="+str(EXECUTION/("group_%d_%%j.out"%g)),
                   "--error="+str(EXECUTION/("group_%d_%%j.err"%g)),
                   str(DEV/"job.sh"),str(g),str(PREFLIGHT),pin["sha256"],str(DEV.parent/"launch.py")]
            intent=publish_json(EXECUTION/("GROUP_%d_INTENT.json"%g),dict(
                group=g,node=node,live_before=live,node_before=raw,argv=cmd,preflight=pin))
            p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=30)
            out=p.stdout.decode().strip()
            receipt=publish_json(EXECUTION/("GROUP_%d_SBATCH.json"%g),
                                 dict(intent=intent,stdout=out,stderr=p.stderr.decode(),rc=p.returncode))
            if p.returncode or not re.fullmatch(r"[0-9]+(;[A-Za-z0-9_.-]+)?",out):
                raise RuntimeError("ambiguous or failed sbatch acceptance, keep existing intents")
            job = out.split(";")[0]
            actual = command(["scontrol","show","job",job,"-o"])
            f=fields(actual)
            if f["Partition"]!="comput" or f["Requeue"]!="0" or f["NumCPUs"]!="1":
                raise RuntimeError("actual request differs for "+job)
            fact=dict(group=g,job=job,node=node,receipt=receipt,scontrol=actual,
                      initial_state=f["JobState"],preflight=pin)
            row=publish_json(EXECUTION/("GROUP_%d_ACTUAL_SUBMISSION.json"%g),fact)
            rows.append(dict(fact,pin=row))
            print(g,job,node,f["JobState"],flush=True)
        print(publish_json(SUBMISSIONS,dict(groups=rows,preflight=pin,**FLAGS)))


def slurm():
    index,pin=document(SUBMISSIONS)
    ids=[g["job"] for g in index["groups"]]
    if len(set(ids))!=GROUPS or [g["group"] for g in index["groups"]]!=list(range(GROUPS)):
        raise ValueError("four unique registered groups required")
    args=["sacct","-n","-P","-j",",".join(ids),"--format",",".join(ACCT_FIELDS)]
    rows=[dict(zip(ACCT_FIELDS,row.split("|"))) for row in command(args).splitlines() if row]
    bare={r["JobIDRaw"]:r for r in rows if "." not in r["JobIDRaw"]}
    return index,pin,bare,rows,args


def state(row):
    return row["State"].split()[0].rstrip("+")


def status():
    index,_,bare,_,_ = slurm()
    all_terminal = True
    for group in index["groups"]:
        g,job=group["group"],group["job"]
        row=bare.get(job)
        if row:
            state_name=state(row)
            all_terminal=all_terminal and state_name in TERMINAL
            print(job,state_name,row["ExitCode"],row["ElapsedRaw"],row["NodeList"])
        else:
            all_terminal=False
            print(job,"UNKNOWN")
        for ext in ("out","err"):
            p=EXECUTION/("group_%d_%s.%s"%(g,job,ext))
            if p.is_file() and p.stat().st_size:
                print(g,ext,p.read_text(errors="replace").splitlines()[-1][:1024])
    if all_terminal:
        print("ALL_TERMINAL")
    if any(state(row) in TERMINAL-{"COMPLETED"} for row in bare.values()):
        print("HAS_FAILURE")


def seconds(value):
    days,sep,clock=value.partition("-")
    return (int(days)*86400 if sep else 0)+sum(float(x)*60**i for i,x in
                         enumerate(reversed((clock if sep else days).split(":"))))


def rss_bytes(v):
    factor={"K":1024,"M":1024**2,"G":1024**3}
    return int(float(v[:-1])*factor[v[-1]]) if v and v[-1] in factor else int(v or 0)


def accounts():
    index,pin,bare,rows,cmd=slurm()
    if len(bare)!=GROUPS or any(state(r) not in TERMINAL for r in bare.values()):
        raise RuntimeError("waiting for all four bare-parent terminal records")
    out=[]
    for g in index["groups"]:
        i,job = g["group"],g["job"]
        row=bare[job]
        cp=EXECUTION/("GROUP_%d_NODE_CLEANUP_%s.json"%(i,job))
        sout=EXECUTION/("group_%d_%s.out"%(i,job))
        serr=EXECUTION/("group_%d_%s.err"%(i,job))
        cl,c_pin=document(cp) if cp.is_file() else ({},None)
        step_peak=max([rss_bytes(r["MaxRSS"]) for r in rows if r["JobIDRaw"].startswith(job+".")]+[0])
        good=(state(row)=="COMPLETED" and row["ExitCode"]==row["DerivedExitCode"]=="0:0"
              and row["Partition"]=="comput" and row["AllocCPUS"]=="1" and row["NodeList"]==g["node"]
              and serr.is_file() and serr.stat().st_size==0 and 0<step_peak<=16_000_000_000
              and cl.get("job")==job and cl.get("node")==g["node"] and cl.get("group")==i
              and cl.get("exit_code")==0 and cl.get("tmp_cleanup",{}).get("removed")
              and cl.get("preflight_sha256")==index["preflight"]["sha256"])
        out.append(dict(group=i,bare=row,max_slurm_step_rss_B=step_peak,cleanup=c_pin,qualified=bool(good),
                        stdout=read(sout)[1] if sout.is_file() else None,
                        stderr=read(serr)[1] if serr.is_file() else None))
    costs=dict(allocation_core_seconds=sum(int(r["CPUTimeRAW"]) for r in bare.values()),
               displayed_cpu_seconds=sum(seconds(r["TotalCPU"]) for r in bare.values()))
    print(publish_json(ACCOUNT,dict(groups=out,terminal_qualified=all(x["qualified"] for x in out),
           v2_bare_cost=costs, v1_historical_separate=read(OLD_RUN/"stage2/BARE_SACCT_LEDGER.json")[1],
           scheduler_steps_diagnostic_only=[r for r in rows if "." in r["JobIDRaw"]],
           submission_index=pin, command=cmd, **FLAGS)))


