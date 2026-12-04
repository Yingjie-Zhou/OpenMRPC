"""Gate, submit and account for exactly one v3 verification allocation."""

import argparse
import fcntl
import os
from pathlib import Path
import re
import subprocess
import sys
import unittest

from data_v3 import FLAGS, HERE, RUN, SCOPE, doc, load, write_json


EXEC=RUN/"execution"
GATE=RUN/"VALIDATION_PREFLIGHT.json"
SUBMIT=EXEC/"SUBMISSION.json"
FIELDS=("JobIDRaw","JobName","Partition","State","ElapsedRaw","CPUTimeRAW","TotalCPU",
        "AllocCPUS","AllocTRES","ExitCode","DerivedExitCode","MaxRSS","NodeList")
NODES=("comput6","comput7","comput8","comput9","comput11","comput12","comput14","comput20","comput21","comput24","comput25")


def command(args):
    p=subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True,timeout=40)
    if p.stderr:
        raise RuntimeError(p.stderr.decode())
    return p.stdout.decode().strip()


def preflight():
    from electronics_reference import np
    from tune_v3 import selftest
    suite=unittest.defaultTestLoader.loadTestsFromName("test_electronics_lu_nino")
    test=unittest.TextTestRunner(verbosity=1).run(suite)
    basic=selftest(np)
    if not test.wasSuccessful() or basic["passed"] is not True:
        raise ValueError("electronics or reconstruction gate failed")
    rg,rpin=doc(RUN/"V2_STRICT_REGRESSION.json")
    pilot,ppin=doc(RUN/"pilot_preflight/SUMMARY_V3_1_LU_NINO.json")
    input_audit,ipin=doc(RUN/"workf/FROZEN_V2_RAW_COVERAGE_READBACK.json",
                        "cde7a8c08aa49888b3a6bf8eb64c52aa911bb25a65c15f1425e6ae8feeda2426",8983)
    if (rg["passed"] is not True or pilot["pilot"] is not True or pilot["design_cases"]!=21
        or pilot["csv_rows"]!=42 or pilot["z_selected_events"]!=79 or pilot["zx_selected_events"]!=71):
        raise ValueError("actual archive pipeline proof missing")
    source_names=("launch.py","data_v3.py","runcontrol.py","verify_job.sh","verify_v3.py",
                  "regression_v2.py","tune_v3.py","electronics_lu_nino.py","test_electronics_lu_nino.py",
                  "electronics_reference.py","electronics_lp2.py","tune_electronics.py","tune_stage2.py")
    sources=[load(HERE/n)[1] for n in source_names]
    fields=dict(passed=True, sources=sources, compact_and_raw_v2=rpin, actual_pilot=ppin,
                independent_archive_intake=ipin,reconstruction_test=basic, frontend_unit_test_count=test.testsRun,
                raw_scope=SCOPE,allocation=dict(partition="comput",cpus=1,memory_MiB=4096,wall_s=900,no_requeue=True),
                **FLAGS)
    print(write_json(GATE,fields))


def read_gate(sha):
    current,pin=doc(GATE,sha)
    if current["passed"] is not True or current["raw_scope"]!=SCOPE:
        raise ValueError("wrong verification gate or scope")
    for q in current["sources"]+[current[n] for n in ("compact_and_raw_v2","actual_pilot","independent_archive_intake")]:
        load(q["path"],q["sha256"],q["bytes"])
    return pin


def fields(line):
    return dict(kv.split("=",1) for kv in line.split() if "=" in kv)


def submit():
    config,pin=doc(GATE)
    read_gate(pin["sha256"])
    EXEC.mkdir(exist_ok=True)
    with (EXEC/"submission.lock").open("a") as lk:
        fcntl.flock(lk.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        if (EXEC/"SUBMISSION_INTENT.json").exists():
            raise ValueError("the single launch intent was already written")
        live=command(["squeue","-h","-u",os.environ["USER"],"-o","%A %j %t %C"])
        if "signals4_lu_v31" in live:
            raise ValueError("the single scientific job already exists")
        a=config["allocation"]
        for host in NODES:
            raw=command(["scontrol","show","node",host,"-o"])
            node=fields(raw)
            if ("comput" in node["Partitions"].split(",") and node["State"]=="IDLE"
                and int(node["RealMemory"])-int(node["AllocMem"])>=a["memory_MiB"]):
                break
        else:
            raise RuntimeError("no eligible idle node")
        h,tail=divmod(a["wall_s"],3600)
        m,sec=divmod(tail,60)
        wall="%02d:%02d:%02d"%(h,m,sec)
        argv=["sbatch","--parsable","-p","comput","--no-requeue","--ntasks=1","--cpus-per-task=1",
              "--mem=%dM"%a["memory_MiB"],"--time="+wall,"--nodelist="+host,"--job-name=signals4_lu_v31",
              "--output="+str(EXEC/"verify_%j.out"),"--error="+str(EXEC/"verify_%j.err"),
              str(HERE/"verify_job.sh"),str(HERE),str(RUN),pin["sha256"]]
        intent=write_json(EXEC/"SUBMISSION_INTENT.json",dict(argv=argv,preflight=pin,
                          live_user_before=live,requested_node=host,node_before=raw,**FLAGS))
        raw=command(argv)
        if not re.fullmatch(r"[0-9]+(;[A-Za-z0-9_.-]+)?",raw):
            raise RuntimeError("ambiguous unique sbatch answer, preserve intent")
        jid=raw.split(";")[0]
        actual=command(["scontrol","show","job",jid,"-o"])
        f=fields(actual)
        if f["NumCPUs"]!="1" or f["Requeue"]!="0" or f["Partition"]!="comput":
            raise RuntimeError("actual submission request differs")
        print(write_json(SUBMIT,dict(job=jid,request=raw,node=host,slurm_readback=actual,
                                    preflight=pin,intent=intent,initial_state=f["JobState"],**FLAGS)))


def accounting(publish):
    record,pin=doc(SUBMIT)
    jid=record["job"]
    cmd=["sacct","-n","-P","-j",jid,"--format",",".join(FIELDS)]
    data=[dict(zip(FIELDS,l.split("|"))) for l in command(cmd).splitlines() if l]
    bare=[v for v in data if v["JobIDRaw"]==jid]
    if len(bare)!=1:
        raise ValueError("expected single bare parent")
    b=bare[0]
    print(b)
    if not publish:
        return
    if b["State"] in ("PENDING","RUNNING","COMPLETING"):
        raise ValueError("account after real terminal")
    cleanup,cp=doc(EXEC/("CLEANUP_"+jid+".json"))
    cout=load(EXEC/("verify_"+jid+".out"))[1]
    cerr=load(EXEC/("verify_"+jid+".err"))[1]
    ok=(b["State"]=="COMPLETED" and b["ExitCode"]==b["DerivedExitCode"]=="0:0"
        and b["Partition"]=="comput" and b["AllocCPUS"]=="1" and b["NodeList"]==record["node"]
        and cleanup["job"]==jid and cleanup["node"]==record["node"]
        and cleanup["preflight_sha256"]==record["preflight"]["sha256"]
        and cleanup["exit_code"]==0 and cleanup["tmp_cleanup"]["removed"] is True and cerr["bytes"]==0)
    print(write_json(RUN/"BARE_SACCT_LEDGER.json",dict(terminal_qualified=ok, submission=pin,
              bare_parent=b,step_rows_diagnostic_only=[v for v in data if v["JobIDRaw"]!=jid],
              accounting_command=cmd, stdout=cout,stderr=cerr,cleanup=cp,**FLAGS)))
    if not ok:
        raise SystemExit("terminal qualification failed")


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=("preflight","submit","status","account"))
    action=p.parse_args(argv).action
    if action=="preflight":
        preflight()
    elif action=="submit":
        submit()
    elif action=="status":
        accounting(False)
    else:
        accounting(True)


if __name__=="__main__":
    main()
