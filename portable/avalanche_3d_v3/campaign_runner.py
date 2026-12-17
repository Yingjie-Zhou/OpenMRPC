"""Plan and run one-core avalanche sweeps with durable per-batch prefixes."""
from collections import Counter
from contextlib import contextmanager
import errno
import fcntl
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import signal
import stat
import subprocess
import sys
from tempfile import mkdtemp
import time
import zipfile

from avalanche_config import load_config
from library_contract import (ROOT, CAP, STREAMS, REQUIRED_STREAMS, canonical, commit_checkpoint,
                              digest, file_pin, read_checkpoint, read_pin, write_json)

PYTHON = sys.executable
COMMAND = (PYTHON,"-B",str(ROOT/"launch.py"))
ELF = ROOT/"bin"/"avalanche_3d_v3"
THREADS = ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS")
TEMPORARY = (errno.ENOENT,errno.ESTALE)
VOLATILE_NAME = "LIVE_PROGRESS.json"
FAIL_STATES = {"FAILED","TIMEOUT","NODE_FAIL","OUT_OF_MEMORY","BOOT_FAIL","DEADLINE","PREEMPTED","CANCELLED"}
CAP_CORE_S = 18000


def verified_engine(engine):
    import portable_runtime
    path=Path(engine).resolve()
    ref=file_pin(path)
    sidecar=file_pin(path.with_name(path.name+".build.json"))
    record=json.loads(read_pin(sidecar,cap=CAP))
    required=set(record["recipe"]["required_cpu_flags"])
    if record["recipe"]["schema"]!="MRPC_AVALANCHE_PORTABLE_BUILD_V1" or (
            {key:ref[key] for key in ("sha256","bytes")}!=record["binary"]) or not os.access(str(path),os.X_OK):
        raise ValueError("Native engine/build identity mismatch. Rebuild this release on the target host")
    missing=required-portable_runtime.cpu_flags()
    if missing:
        raise portable_runtime.AgentError("CPU_ISA_INCOMPATIBLE",",".join(sorted(missing)),
                                           "Rebuild with --isa=portable or --isa=auto on this host.")
    return ref


def runtime_guard(cpu=None):
    if sys.version_info[:3]<(3,6,8) or not sys.platform.startswith("linux"):
        raise RuntimeError("Expected Linux and Python >= 3.6.8")
    affinity=os.sched_getaffinity(0)
    if cpu is not None and cpu not in affinity:
        raise RuntimeError("Requested worker CPU is outside the process allowed set")
    os.sched_setaffinity(0,{min(affinity) if cpu is None else cpu})
    os.environ.update({key:"1" for key in THREADS})


def _json(path):
    return json.loads(Path(path).read_bytes())


def _run(args):
    return subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                          universal_newlines=True,check=True).stdout


def _plain(name):
    if type(name) is not str or not re.fullmatch(r"[A-Za-z0-9_.-]+",name) or name in (".",".."):
        raise ValueError("invalid batch/incident name")
    return name


def _read_index(ref):
    doc = json.loads(read_pin(ref,cap=CAP))
    if isinstance(doc,list):
        return doc
    return doc["records"]


def _code_label(x):
    return float(x).hex().replace("-","m").replace("+","p").replace(".","d")


def plan(config_path, source_path, out, *, engine, ion_coefficients=None, max_batch=100,
         arm="REFINE02_WORKING"):
    from primary_pipeline import hydrate_transport
    config = load_config(config_path)
    base=Path(out).parent
    if config.gas.collision_dir is None:
        tables=hydrate_transport(base/"transport")
        config.gas.verify_collision_binding(tables["collision_dir"],tables["collision_manifest_sha256"])
    else:
        path,sha,_=config.gas.verify_collision_binding()
        if ion_coefficients is None:
            raise ValueError("Custom collision data needs --ion-coefficients")
        ions=file_pin(Path(ion_coefficients).resolve())
        tables=dict(collision_dir=str(path),collision_manifest_sha256=sha,
                    ion_coefficient_csv=ions["path"],ion_coefficient_csv_sha256=ions["sha256"])
    if ion_coefficients is not None:
        ions=file_pin(Path(ion_coefficients).resolve())
        tables.update(ion_coefficient_csv=ions["path"],ion_coefficient_csv_sha256=ions["sha256"])
    cfg, prim = file_pin(config_path),file_pin(source_path)
    original = json.loads(read_pin(prim,cap=CAP))
    counts = config.sweep.events_per_cell
    if not (1<=max_batch<=100 and 1<=config.run.checkpoint_events<=100):
        raise ValueError("batch size must be 1..100")
    if original["configuration_sha256"]!=config.sha256:
        raise ValueError("primary index is not bound to this exact canonical configuration")
    requested = {(v,t) for v in config.sweep.voltage_nodes_V for t in config.sweep.angle_nodes_deg}
    declared = {(x["voltage_V"],x["angle_deg"]):x["calendar_index"] for x in original["cells"]}
    if requested!=set(declared) or len(declared)!=len(original["cells"]):
        raise ValueError("primary index != exact config voltage/angle grid")
    for a in config.sweep.angle_nodes_deg:
        if len({declared[v,a]["sha256"] for v in config.sweep.voltage_nodes_V})!=1:
            raise ValueError("same-angle voltage cells did not reuse identical primary bytes")
    binary = verified_engine(engine)
    jobs, cells = [], []
    for voltage,angle in sorted(requested):
        label = "c{}_v{}_a{}".format(config.sha256[:12],_code_label(voltage),_code_label(angle))
        ref = declared[voltage,angle]
        cases = _read_index(ref)
        if len(cases)!=counts or len({r["id"] for r in cases})!=counts:
            raise ValueError("primary denominator mismatch or duplicate ID")
        native = config.native_dict(voltage,tables["collision_dir"],tables["collision_manifest_sha256"],
                                    ion_scenario=arm)
        native.update({k:tables[k] for k in ("ion_coefficient_csv","ion_coefficient_csv_sha256")})
        c = dict(id=label,voltage_V=voltage,angle_deg=angle,events=len(cases),arm=arm,
                 primary_index=ref,run_mode=config.run.run_mode,post_clear_ion_s=config.run.post_clear_ion_s,
                 geometry=config.geometry.to_dict(),grid=config.grid.to_dict(),gas=config.gas.to_dict(),
                 jobs=[])
        for i in range(0,len(cases),max_batch):
            batch = "{}_b{:05d}".format(label,i//max_batch)
            p = dict(schema="AVALANCHE_3D_V3_BATCH_V1",id=batch,cell_id=label,
                     native=native,cases=cases[i:i+max_batch],binary=binary,checkpoint_every=config.run.checkpoint_events)
            pointer = write_json(Path(out).parent/"plans"/(batch+".json"),p)
            c["jobs"].append(pointer)
            jobs.append(pointer)
        cells.append(c)
    return write_json(out,dict(schema="AVALANCHE_3D_V3_CAMPAIGN_V1",config=cfg,
                               configs_sha256=[config.sha256],primaries=prim,cells=cells,plans=jobs,binary=binary))


def read_calendar(ref):
    path = Path(ref["path"])
    if not path.is_absolute() or path.is_symlink() or path.resolve()!=path:
        raise ValueError("primary pin has an indirect/nonabsolute file")
    blob = ref.get("member")
    with path.open("rb") as f:
        if blob is None:
            f.seek(ref.get("offset",ref.get("offset_B",0)))
            data = f.read(ref["bytes"])
        else:
            with zipfile.ZipFile(f) as z:
                if z.getinfo(blob).file_size!=ref["bytes"]:
                    raise ValueError("primary member size mismatch")
                data = z.read(blob)
    if len(data)!=ref["bytes"] or digest(data)!=ref["sha256"]:
        raise ValueError("primary record SHA256 mismatch")
    return data


def primary_for_consumer(data):
    old = b'"initial_electron_launch":"legacy_v04_archived_calendar"'
    new = b'"initial_electron_launch":"isotropic_rz_new_independent_seeds_0p1_eV"'
    if new not in data:
        return data
    if data.count(new)!=1 or old in data:
        raise ValueError("ambiguous original producer descriptor")
    return data.replace(new,old,1)


def read_progress(path, attempts=4, opener=None, wait=time.sleep):
    """Read one opened inode. Only the volatile progress path gets race tolerance."""
    if Path(path).name!=VOLATILE_NAME or not 1<=attempts<=8:
        raise ValueError("retries reserved for volatile LIVE_PROGRESS.json")
    opener = open if opener is None else opener
    for i in range(attempts):
        try:
            with opener(str(path),"rb") as f:
                raw = f.read(CAP)
            if len(raw)>=CAP:
                raise ValueError("oversized progress document")
            return json.loads(raw)
        except OSError as e:
            if e.errno not in TEMPORARY:
                raise
            if i+1<attempts:
                wait(min(.2,.025*2**i))
    return None


def slurm_state(s):
    return s.split()[0].rstrip("+")


def revision_guard(statuses,committed,typed,charged_upper_core_s,allocated_budget_core_s=CAP_CORE_S):
    if any(slurm_state(s) in FAIL_STATES for s in statuses):
        raise RuntimeError("Slurm job failure was not an ephemeral progress race")
    if committed and typed*100>committed:
        raise RuntimeError("native typed-stop fraction exceeds 1%")
    if charged_upper_core_s>=allocated_budget_core_s:
        raise RuntimeError("cumulative hard core-second budget exhausted")


def _signal_stop(signum,_frame):
    raise InterruptedError(signum,"worker interrupted")


@contextmanager
def private_attempt(d,leaf):
    d.mkdir(parents=True,exist_ok=True)
    rec = d/(leaf+"_CLEANUP.json")
    root = Path("/tmp")
    job_id = os.environ.get("SLURM_JOB_ID")
    p = Path(mkdtemp(prefix="av3_{}_".format(_plain(job_id or "local")),dir=str(root)))
    owned = p.lstat()
    try:
        yield p
    finally:
        body_error = sys.exc_info()[1]
        cleanup_error = None
        try:
            current = p.lstat()
            if (p.parent!=root or not stat.S_ISDIR(current.st_mode) or p.resolve()!=p or
                    current.st_uid!=os.geteuid() or (current.st_dev,current.st_ino)!=(owned.st_dev,owned.st_ino)):
                raise RuntimeError("temporary worker directory identity changed")
            # mkdtemp has no finalizer, so this is the only removal owner.
            shutil.rmtree(str(p))
        except FileNotFoundError:
            pass
        except (OSError,RuntimeError) as error:
            cleanup_error = error
        removed = False
        try:
            p.lstat()
        except FileNotFoundError:
            removed = True
        except OSError as error:
            if cleanup_error is None:
                cleanup_error = error
        if not removed and cleanup_error is None:
            cleanup_error = RuntimeError("private worker directory still exists")
        receipt = dict(removed=removed,private_path=str(p),job_id=job_id,pid=os.getpid(),
                       hostname=os.uname().nodename)
        if cleanup_error is not None:
            receipt["cleanup_error"] = str(cleanup_error)
        try:
            write_json(rec,receipt)
        except Exception as error:
            if body_error is not None:
                raise body_error from error
            raise
        if cleanup_error is not None and body_error is None:
            raise RuntimeError("private worker cleanup failed: "+str(cleanup_error)) from cleanup_error


def _run_native(binary,config,requests,work,deadline=None):
    conf = canonical(config)
    cpath = work/"native_config.json"
    cpath.write_bytes(conf)
    wire = canonical(dict(schema="AVALANCHE_3D_V3_NATIVE_BATCH_V1",events=requests))
    bpath = work/"native_batch.json"
    bpath.write_bytes(wire)
    argv = [str(binary),"--config",str(cpath),"--config-sha256",digest(conf),
            "--batch",str(bpath),"--batch-sha256",digest(wire)]
    with subprocess.Popen(argv, stdout=subprocess.PIPE,stderr=subprocess.PIPE) as p:
        try:
            timeout = None if deadline is None else max(0.005,deadline-time.monotonic())
            stdout, stderr = p.communicate(timeout=timeout)
        except BaseException:
            p.terminate()
            try:
                p.wait(timeout=3)
            except subprocess.TimeoutExpired:
                p.kill()
                p.wait()
            raise
    if p.returncode or stderr:
        raise RuntimeError("native batch failed rc={}: {}".format(p.returncode, stderr.decode("utf8","replace")[-1800:]))
    return stdout


def _flatten_stream(directory,name,meta):
    output = directory/name
    if not meta.get("shards"):
        if not output.is_file():
            raise ValueError("missing native wire "+name)
        if file_pin(output)["sha256"]!=meta["sha256"] or output.stat().st_size!=meta["bytes"]:
            raise ValueError("native wire integrity mismatch")
        return output
    if output.is_file():
        raise ValueError("fragmented native wire also has an aggregate")
    with output.open("xb") as fd:
        import hashlib
        sha = hashlib.sha256()
        count = 0
        for info in meta["shards"]:
            path = directory/Path(info.get("name",info.get("path"))).name
            v = read_pin(dict(path=str(path),bytes=info["bytes"],sha256=info["sha256"]),directory,CAP)
            fd.write(v)
            sha.update(v)
            count += len(v)
    if count!=meta["bytes"] or ("sha256" in meta and sha.hexdigest()!=meta["sha256"]):
        raise ValueError("native fragmented wave SHA mismatch")
    return output


def _observables(raw):
    from struct import Struct
    unpack = Struct("<4d").iter_unpack
    previous = 0.
    q_e = q_all = peak = 0.
    for t,total,e,_ in unpack(raw.read_bytes()):
        dt = t-previous
        if not (math.isfinite(t) and math.isfinite(total) and math.isfinite(e) and dt>=0.):
            raise ValueError("non-finite or backward native waveform")
        q_e += e*dt
        q_all += total*dt
        peak = max(peak,abs(total))
        previous = t
    target = .1*peak
    t_cf10 = None
    if peak:
        prev_t = prev_y = 0.
        for t,total,_,_ in unpack(raw.read_bytes()):
            pulse = abs(total)
            if pulse>=target and pulse>prev_y:
                t_cf10 = prev_t+(t-prev_t)*(target-prev_y)/(pulse-prev_y)
                break
            prev_y,prev_t = pulse,t
    return dict(Q_ind_e_C=q_e,Q_ind_total_C=q_all,I_pk_A=peak,t_cf10_s=t_cf10)


def _stable_native(native):
    # Remove only telemetry and representation paths whose bytes change across attempts.
    volatile = {"native_wall_s","post_wall_s","native_process_CPU_s","elapsed_s","process_cpu_s",
                "pid","rss_B","allocation_job","node","path","profile_exclusive_wall_s",
                "full_drift_s","full_diffusion_s","full_reaction_s"}
    if isinstance(native,dict):
        def stable(key,value):
            if key=="native_detail" and isinstance(value,str):
                detail = _stable_native(json.loads(value))
                return canonical(detail).decode("ascii").strip()
            return _stable_native(value)
        return {k:stable(k,v) for k,v in native.items() if k not in volatile and not k.startswith("numeric_")}
    if isinstance(native,list):
        return [_stable_native(v) for v in native]
    return native


def _case_record(case,dir):
    native = None
    streams = {}
    status = case["source_status"]
    start = stop = terminal_bin = None
    metrics = {}
    row = dict(id=case["id"],primary_sha256=case["calendar"]["sha256"])
    if status == "READY_NONZERO":
        native = _json(dir/"RESULT.json")
        if native["id"]!=case["id"] or native["primary_sha256"]!=case["consumer_sha"]:
            raise ValueError("native result is not the requested primary")
        status = native["status"]
        if status in ("TYPED_STOP","NATIVE_TYPED_STOP_14"):
            if native["engine_status"]!=14 or native.get("waveform") is not None:
                raise ValueError("unqualified typed native fault")
            status = "NATIVE_TYPED_STOP_14"
            row["native_diagnostic"] = _stable_native(native)
        elif status == "NUMERIC_STOP_LIVE_ELECTRON_CAP":
            row["native_diagnostic"] = _stable_native(native)
        elif status == "COMPLETE":
            for name,key in zip(STREAMS,("waveform","waveform_1ps","legacy_waveform")):
                if native.get(key) is not None:
                    streams[name] = _flatten_stream(dir,name,native[key])
            if not all(name in streams for name in REQUIRED_STREAMS):
                raise ValueError("native complete record lacks one of its real waveform representations")
            metrics = _observables(streams[REQUIRED_STREAMS[0]])
            start,stop = 0.,native["uniform_end_s"]
            terminal_bin = native["last_truncated_bin_s"]
            for field in ("t_electron_clear_s","lateral_escape_e","gauss_residual","ion_mass_residual",
                          "centroid_x_m","centroid_y_m","centroid_z_m","spread_x_m","spread_y_m","spread_z_m"):
                if field in native:
                    metrics[field] = native[field]
            metrics.update(gauss_residual=native["max_Gauss_residual"],
                           ion_mass_residual=native["max_accepted_ion_mass_residual"],
                           I_pk_1ps_A=native["I_pk_A"],t_cf10_1ps_s=native["t_cf10_s"])
            row["native_metrics"] = _stable_native({k:v for k,v in native.items()
                                         if k not in ("waveform","waveform_1ps","legacy_waveform")})
        else:
            raise ValueError("unrecognized native termination "+status)
    elif status not in ("TRUE_ZERO_PRIMARY","OUT_OF_BOX_PRIMARY_REJECTED","SOURCE_COUNT_CLOSURE_REJECTED"):
        raise ValueError("invalid original primary admission")
    row.update(status=status, is_true_zero=status=="TRUE_ZERO_PRIMARY",
               admissible_for_downstream=status in ("COMPLETE","TRUE_ZERO_PRIMARY"),
               uniform_start_s=start,uniform_end_s=stop,last_truncated_bin_s=terminal_bin,metrics=metrics)
    return row,streams


def sealed_prefix(plan,plan_sha,dest):
    cases = plan["cases"]
    k = plan["checkpoint_every"]
    all_cp = sorted(dest.glob("checkpoint_*"))
    if (not 1<=k<=100 or not cases or len(all_cp)>(len(cases)+k-1)//k or
            [d.name for d in all_cp]!=["checkpoint_{:05d}".format(i) for i in range(len(all_cp))]):
        raise ValueError("checkpoint prefix has an invalid order or length")
    prior = None
    loaded = []
    for i,directory in enumerate(all_cp):
        ref,meta,_ = read_checkpoint(directory,plan_sha,plan["id"],i*k,[q["id"] for q in cases[i*k:(i+1)*k]],prior)
        for row,case in zip(meta["events"],cases[i*k:(i+1)*k]):
            if row["primary_sha256"]!=case["calendar"]["sha256"]:
                raise ValueError("checkpoint original source digest differs")
        prior = ref["sha256"]
        loaded.append((ref,meta,directory))
    return loaded


def execute(plan_path,result,*,resume=False,pause_after=None,stop_after=None,cpu=None):
    runtime_guard(cpu)
    signal.signal(signal.SIGTERM,_signal_stop)
    signal.signal(signal.SIGINT,_signal_stop)
    pointer = file_pin(plan_path)
    plan = json.loads(read_pin(pointer,cap=CAP))
    if plan["schema"]!="AVALANCHE_3D_V3_BATCH_V1" or len({q["id"] for q in plan["cases"]})!=len(plan["cases"]):
        raise ValueError("invalid native batch identity")
    binary = Path(plan["binary"]["path"])
    if verified_engine(binary)!=plan["binary"]:
        raise ValueError("unexpected native engine SHA")
    dest = Path(result)
    if not dest.is_absolute() or dest.resolve()!=dest:
        raise ValueError("checkpoint destination must be an absolute resolved path")
    dest.mkdir(parents=True,exist_ok=True)
    if stop_after is not None and not 10<=stop_after<CAP_CORE_S:
        raise ValueError("invalid cooperative stop window")
    deadline = None if stop_after is None else time.monotonic()+stop_after
    with (dest/"LOCK").open("ab") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        previous = sealed_prefix(plan,pointer["sha256"],dest)
        unchanged = [q[0] for q in previous]
        if previous and not resume:
            raise ValueError("explicit resume needed for an existing prefix")
        for item in dest.glob(".incoming.*"):
            if item.resolve()!=item or not item.is_dir():
                raise ValueError("invalid incomplete checkpoint directory")
            shutil.rmtree(str(item))
        done = sum(len(x[1]["events"]) for x in previous)
        if (dest/"TERMINAL.json").is_file():
            doc = _json(dest/"TERMINAL.json")
            if not resume or doc["checkpoints"]!=unchanged or done!=len(plan["cases"]):
                raise ValueError("existing batch terminal state mismatched")
            return file_pin(dest/"TERMINAL.json")
        attempted = []
        counts = Counter(q["status"] for x in previous for q in x[1]["events"])
        start = time.monotonic()
        leaf = "attempt_{}".format(os.getpid())
        with private_attempt(dest,leaf) as scratch:
            k = plan["checkpoint_every"]
            for first in range(done,len(plan["cases"]),k):
                cases = [dict(q) for q in plan["cases"][first:first+k]]
                work = scratch/"group"
                work.mkdir()
                native = []
                for case in cases:
                    sid = _plain(case["id"])
                    raw = read_calendar(case["calendar"])
                    if case["source_status"]=="READY_NONZERO":
                        data = primary_for_consumer(raw)
                        path = work/(sid+".json")
                        path.write_bytes(data)
                        case["consumer_sha"] = digest(data)
                        native.append(dict(id=sid,primary=str(path),primary_sha256=case["consumer_sha"],
                                            output=str(work/sid)))
                        attempted.append(sid)
                if native:
                    _run_native(binary,plan["native"],native,work,deadline=deadline)
                items = [_case_record(q,work/q["id"]) for q in cases]
                for row,_ in items:
                    if row["status"] in ("NATIVE_TYPED_STOP_14","NUMERIC_STOP_LIVE_ELECTRON_CAP"):
                        raw_diagnostic = _json(work/row["id"]/"RESULT.json")
                        write_json(dest/"diagnostics"/leaf/(row["id"]+".json"),raw_diagnostic)
                directory = dest/"checkpoint_{:05d}".format(len(previous))
                last = previous[-1][0]["sha256"] if previous else None
                ref = commit_checkpoint(directory,items,plan["id"],pointer["sha256"],first,last)
                refs = sealed_prefix(plan,pointer["sha256"],dest)
                if refs[-1][0]!=ref:
                    raise ValueError("new checkpoint failed durable readback")
                previous = refs
                counts.update(q[0]["status"] for q in items)
                shutil.rmtree(str(work))
                write_json(dest/VOLATILE_NAME,dict(committed=first+len(cases),counts=dict(counts),
                           latest_sha=ref["sha256"],plan_id=plan["id"],pid=os.getpid(),
                           elapsed_s=time.monotonic()-start),replace=True)
                if pause_after is not None and first+len(cases)>=pause_after:
                    # Gate G4 holds a real process at the durability boundary for SIGTERM.
                    write_json(dest/"INTERRUPT_GATE.json",dict(pid=os.getpid(),latest_sha=ref["sha256"]))
                    while True:
                        time.sleep(.1)
        return write_json(dest/"TERMINAL.json",dict(plan=pointer,elapsed_s=time.monotonic()-start,
                     checkpoints=[x[0] for x in previous],counts=dict(counts),resumed_prefix=len(unchanged),
                     reused_events=done,executed_native_ids=attempted,pid=os.getpid(),
                     cleanup=file_pin(dest/(leaf+"_CLEANUP.json")),job_id=os.environ.get("SLURM_JOB_ID")))


def packed_cells(campaign_path,work):
    campaign = _json(campaign_path)
    rows = []
    for cell in campaign["cells"]:
        loaded = []
        for plan_ref in cell["jobs"]:
            plan = json.loads(read_pin(plan_ref,cap=CAP))
            dest = work/_plain(plan["id"])
            checkpoints = sealed_prefix(plan,plan_ref["sha256"],dest)
            terminal = _json(dest/"TERMINAL.json")
            if terminal["checkpoints"]!=[q[0] for q in checkpoints]:
                raise ValueError("terminal prefix does not match the packed records")
            loaded.extend(checkpoints)
        rows.append(dict(cell,loaded_checkpoints=loaded))
    return rows


def _audit_campaign(campaign_path):
    ref=file_pin(Path(campaign_path).resolve())
    data=json.loads(read_pin(ref,cap=CAP))
    if data["schema"]!="AVALANCHE_3D_V3_CAMPAIGN_V1" or not data["plans"]:
        raise ValueError("Invalid campaign schema or empty schedule")
    names=set()
    for plan in data["plans"]:
        row=json.loads(read_pin(plan,cap=CAP))
        if row["binary"]!=data["binary"] or row["id"] in names:
            raise ValueError("Duplicate batch or engine mismatch")
        names.add(_plain(row["id"]))
    if verified_engine(data["binary"]["path"])!=data["binary"]:
        raise ValueError("Campaign native engine changed after planning")
    return ref,data


def run_local(campaign_path,work,*,resume=False,workers=1):
    """Bound concurrent children to distinct CPUs; checkpoint and verify each plan."""
    campaign,document=_audit_campaign(campaign_path)
    output=Path(work).resolve()
    output.mkdir(parents=True,exist_ok=True)
    mask=sorted(os.sched_getaffinity(0))
    if type(workers) is not int or not 1<=workers<=len(mask):
        raise ValueError("workers must fit the available CPU mask")
    work_items=[(item,output/_plain(json.loads(read_pin(item,cap=CAP))["id"]))
                for item in document["plans"]]
    children=[]
    results=[]
    start=time.monotonic()
    for offset in range(0,len(work_items),workers):
        try:
            for cpu,(plan,dest) in zip(mask,work_items[offset:offset+workers]):
                args=list(COMMAND)+["_worker","--plan",plan["path"],"--output",str(dest),"--cpu",str(cpu)]
                if resume:
                    args.append("--resume")
                p=subprocess.Popen(args,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                                   env=dict(os.environ,**{key:"1" for key in THREADS}))
                children.append((p,dest))
            for p,dest in children:
                stdout,stderr=p.communicate()
                if p.returncode or stderr:
                    detail=(stderr or stdout).decode("utf-8","replace")[-1800:]
                    raise RuntimeError("Local worker {} stopped: {}".format(dest.name,detail))
                pin=file_pin(dest/"TERMINAL.json")
                reply=json.loads(stdout)
                if reply.get("terminal")!=pin:
                    raise ValueError("Worker terminal proof differs from durable path")
                results.append(pin)
        finally:
            for p,_ in children:
                if p.poll() is None:
                    p.terminate()
                    try:
                        p.communicate(timeout=12)
                    except subprocess.TimeoutExpired:
                        p.kill()
                        p.communicate()
            children.clear()
    ledger=dict(schema="MRPC_PORTABLE_LOCAL_LEDGER_V1",backend="local",campaign=campaign,
                resumed=resume,wall_s=time.monotonic()-start,workers=workers,terminals=results,
                scheduler_allocation_core_s=None,slurm_jobs=0)
    index=sum(1 for _ in output.glob("LOCAL_ATTEMPT_*.json"))
    return write_json(output/("LOCAL_ATTEMPT_{:04d}.json".format(index)),ledger)


def slurm_placement(partition,count,max_tasks_per_node):
    if not re.fullmatch(r"[A-Za-z0-9_.-]+",partition) or not 1<=max_tasks_per_node<=4:
        raise ValueError("Slurm requires a valid partition and a node cap of 1–4")
    if any(shutil.which(tool) is None for tool in ("sbatch","sinfo","srun","sacct")):
        raise RuntimeError("Slurm tools unavailable. Use backend=local or a configured Slurm login")
    stdout=_run(["sinfo","--noheader","--Node","--partition",partition,"--format=%N|%T|%C"])
    eligible={}
    for line in stdout.splitlines():
        fields=line.strip().split("|")
        if len(fields)!=3:
            raise ValueError("Unexpected sinfo node response")
        host,state,cpu=fields
        if (state in ("idle","mixed") and re.fullmatch(r"[A-Za-z0-9_.-]+",host)
                and re.fullmatch(r"[0-9]+/[0-9]+/[0-9]+/[0-9]+",cpu)):
            reserved=min(max_tasks_per_node,int(cpu.split("/")[1]))
            if reserved:
                eligible[host]=reserved
    keys=sorted(eligible)
    placed=[host for slot in range(max_tasks_per_node) for host in keys if eligible[host]>slot]
    if len(placed)<count:
        raise RuntimeError("Insufficient currently available spread slots. Wait or use backend=local")
    return placed[:count]


def submit_slurm(campaign_path,work,*,partition,wall_s,resume=False,max_tasks_per_node=4):
    """Only explicit CLI selection submits. A persisted intent stops retries on ambiguity."""
    campaign,doc=_audit_campaign(campaign_path)
    if type(wall_s) is not int or wall_s<60:
        raise ValueError("Slurm requires explicit --wall-s >= 60 from a timed pilot")
    parent=Path(work).resolve()
    parent.mkdir(parents=True,exist_ok=True)
    workspace=parent/"slurm"
    workspace.mkdir(exist_ok=True)
    with (workspace/"submit.lock").open("ab") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return _submit_locked(campaign,doc,parent,workspace,partition,wall_s,resume,max_tasks_per_node)


def _submit_locked(campaign,doc,parent,workspace,partition,wall_s,resume,cap):
    attempts=sorted(workspace.glob("attempt_*"))
    if attempts and not resume:
        raise ValueError("An earlier Slurm intent exists; inspect accounting before resuming")
    if attempts:
        previous=attempts[-1]/"SUBMISSION.json"
        if not previous.is_file():
            raise ValueError("Earlier Slurm submission ambiguous. Reconcile the exact intent manually")
        old=_json(previous)
        ids=[q["job_id"] for q in old["submissions"]]
        raw=_run(["sacct","-n","-P","-j",",".join(ids),"--format=JobIDRaw,State"])
        jobs={a:b.split()[0].rstrip("+") for a,b in (l.split("|") for l in raw.splitlines() if l)
              if a in ids}
        if set(jobs)!=set(ids) or any(v not in FAIL_STATES|{"COMPLETED"} for v in jobs.values()):
            raise ValueError("Earlier jobs are not all terminal")
    requests=[]
    for ref in doc["plans"]:
        plan=json.loads(read_pin(ref,cap=CAP))
        dest=parent/_plain(plan["id"])
        if resume and (dest/"TERMINAL.json").is_file():
            # Completed destinations still get a complete durable prefix check.
            cp=sealed_prefix(plan,ref["sha256"],dest)
            if _json(dest/"TERMINAL.json")["checkpoints"]!=[q[0] for q in cp]:
                raise ValueError("Cannot skip an invalid or changed terminal destination")
            continue
        requests.append((ref,dest))
    if not requests:
        return dict(schema="MRPC_PORTABLE_SLURM_ALREADY_COMPLETE",backend="slurm",campaign=campaign,
                    submissions=[],all_earlier_jobs_terminal=True)
    nodes=slurm_placement(partition,len(requests),cap)
    attempt=workspace/("attempt_{:03d}".format(len(attempts)))
    attempt.mkdir()
    cmds=[]
    h,s=divmod(wall_s,3600)
    m,s=divmod(s,60)
    for (ref,dest),node in zip(requests,nodes):
        worker=list(COMMAND)+["_worker","--plan",ref["path"],"--output",str(dest)]
        if resume:
            worker.append("--resume")
        cmd=["sbatch","--parsable","--partition="+partition,"--nodelist="+node,
             "--nodes=1","--ntasks=1","--cpus-per-task=1","--no-requeue",
             "--mem=4G","--time={:02d}:{:02d}:{:02d}".format(h,m,s),
             "--output="+str(attempt/"%j.out"),"--error="+str(attempt/"%j.err"),
             "--wrap="+("exec srun --exact --cpu-bind=threads "+" ".join(shlex.quote(v) for v in worker))]
        cmds.append(dict(plan=ref,destination=str(dest),node=node,argv=cmd))
    intent=write_json(attempt/"INTENT.json",dict(campaign=campaign,jobs=cmds,wall_s=wall_s,
                                               max_tasks_per_node=cap,resume=resume))
    outcomes=[]
    for i,spec in enumerate(cmds):
        result=subprocess.run(spec["argv"],stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                              universal_newlines=True)
        readback=write_json(attempt/("RECEIPT_{:04d}.json".format(i)),dict(returncode=result.returncode,
                           stdout=result.stdout,stderr=result.stderr,issued=spec))
        if result.returncode or result.stderr or not re.fullmatch(r"[0-9]+(?:;[^;\s]+)?",result.stdout.strip()):
            raise RuntimeError("Submission ambiguous; read existing INTENT/RECEIPT and do not resubmit")
        outcomes.append(dict(job_id=result.stdout.split(";")[0].strip(),receipt=readback,**spec))
    return write_json(attempt/"SUBMISSION.json",dict(schema="MRPC_PORTABLE_SLURM_SUBMISSION_V1",
        backend="slurm",campaign=campaign,intent=intent,submissions=outcomes,
        budget_allocated_core_s_upper=len(outcomes)*wall_s,one_cpu_per_task=True,no_requeue=True))


def account_slurm(work):
    """Charge exact bare allocations across all attempts, including failures."""
    work=Path(work).resolve()
    selected=[]
    latest={}
    for attempt in sorted((work/"slurm").glob("attempt_*")):
        submission=attempt/"SUBMISSION.json"
        if not submission.is_file():
            raise ValueError("Ambiguous Slurm attempt cannot be closed: "+str(attempt))
        for row in _json(submission)["submissions"]:
            job=row["job_id"]
            if not re.fullmatch(r"[1-9][0-9]*",job):
                raise ValueError("Unexpected Slurm bare parent ID")
            dest=Path(row["destination"]).resolve()
            if dest.parent!=work or str(dest)!=row["destination"]:
                raise ValueError("Slurm destination escaped original work root")
            selected.append((job,row,attempt))
            latest[dest]=job
    ids=[q[0] for q in selected]
    if not ids or len(ids)!=len(set(ids)):
        raise ValueError("Missing or ambiguous Slurm submission inventory")
    fields=("JobIDRaw","State","ExitCode","DerivedExitCode","ElapsedRaw","AllocCPUS","CPUTimeRAW",
            "TotalCPU","Partition","NodeList","MaxRSS")
    cmd=["sacct","-n","-P","-j",",".join(ids),"--format="+",".join(fields)]
    raw=_run(cmd)
    parents,steps={},[]
    for line in raw.splitlines():
        parts=line.split("|")
        if len(parts)!=len(fields):
            raise ValueError("sacct parsable2 field count changed")
        row=dict(zip(fields,parts))
        job=row["JobIDRaw"]
        if job in ids:
            if job in parents:
                raise ValueError("Duplicated bare sacct parent")
            parents[job]=row
        elif job.split(".",1)[0] in ids:
            steps.append(row)
        else:
            raise ValueError("Unexpected scheduler accounting row "+job)
    finished={"COMPLETED","REVOKED","SPECIAL_EXIT"}|FAIL_STATES
    if set(parents)!=set(ids) or any(slurm_state(row["State"]) not in finished for row in parents.values()):
        raise ValueError("One or more bare-parent records are not yet terminal")
    reports=[]
    valid_jobs={}
    for job,spec,attempt in selected:
        parent=parents[job]
        if int(parent["AllocCPUS"]) not in (0,1) or int(parent["CPUTimeRAW"]) != (
                int(parent["ElapsedRaw"])*int(parent["AllocCPUS"])):
            raise ValueError("Invalid single-core allocation accounting")
        state=slurm_state(parent["State"])
        dest=Path(spec["destination"])
        err=attempt/(job+".err")
        trace=file_pin(err) if err.is_file() else None
        record=dict(parent=parent,stderr=trace,submission_receipt=spec["receipt"],
                    cleanup=None,terminal=None,verified_terminal=False)
        valid_jobs[job]=False
        if state=="COMPLETED" and parent["ExitCode"]==parent["DerivedExitCode"]=="0:0" and (
                trace is not None and trace["bytes"]==0 and int(parent["AllocCPUS"])==1 and
                parent["NodeList"]==spec["node"]):
            terminal=dest/"TERMINAL.json"
            if terminal.is_file():
                doc=_json(terminal)
                if doc.get("job_id")==job:
                    cleanup=doc["cleanup"]
                    body=json.loads(read_pin(cleanup,dest,CAP))
                    tmp=Path(body["private_path"])
                    valid_jobs[job]=(body["job_id"]==job and body["removed"] is True and
                         body["hostname"].split(".")[0]==spec["node"] and tmp.parent==Path("/tmp") and
                         tmp.name.startswith("av3_"+job+"_"))
                    record.update(cleanup=cleanup,terminal=file_pin(terminal),verified_terminal=valid_jobs[job])
        reports.append(record)
    ledger=dict(schema="MRPC_PORTABLE_SLURM_BARE_SACCT_V1",backend="slurm",raw_sacct_argv=cmd,
                raw_sacct_stdout=raw,parents=reports,diagnostic_steps=steps,steps_excluded_from_charge=True,
                total_bare_allocated_core_s=sum(int(x["CPUTimeRAW"]) for x in parents.values()),
                all_latest_jobs_qualified=all(valid_jobs[job] for job in latest.values()))
    out=work/"BARE_SACCT_LEDGER.json"
    wire=canonical(ledger)
    if out.is_file() and out.read_bytes()==wire:
        pin=file_pin(out)
    else:
        pin=write_bytes(out,wire,replace=out.is_file())
    return pin,ledger["all_latest_jobs_qualified"]
