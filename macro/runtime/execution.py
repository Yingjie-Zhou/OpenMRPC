"""One allocated production case and its owner/cleanup lifecycle."""
import fcntl
import json
import os
from pathlib import Path
import re
import shutil
import signal
import stat
import struct
import sys
import tempfile
import time
import traceback

from . import checkpoint as core, telemetry
from .engine import Config, inputs, read_pinned
from .production import recovery_pin, worker
from .records import sync, require

TRAIN = struct.Struct("<IIQd")
ENTRY = struct.Struct("<IHBBIIII")
NODES = {"comput%d" % n for n in (5, 6, 7, 8, 9, 11, 12, 14, 20, 21, 24, 25)}


def prepare(scope):
    config = scope["config"]
    table, palette, descriptor, provenance = inputs(int(config["rho"]))
    require(descriptor == scope["source"] and provenance["train_palette"] == scope["train_palette"],
            "certified rho-source table or TRAIN palette changed")
    index = read_pinned(json.loads(read_pinned(descriptor))["index"])
    require(index[:8] == b"P2CRSRC1", "native source table magic")
    members = frozenset(r[0] for r in TRAIN.iter_unpack(palette))
    roster = frozenset(r[0] for r in ENTRY.iter_unpack(index[28:]) if r[3] == 0)
    require(len(members) == 5040 and len(roster) == 2520 and roster <= members, "WORKING TRAIN roster differs")
    require(set(config) == {key for key, _ in Config._fields_ if key != "threads"} and
            config["arm"] == 0 and scope["width_channels"] == 3, "frozen native production ABI")
    return Config(threads=16, **config), table, palette, roster


def stop(signum, _frame):
    raise InterruptedError("production interrupt {}".format(signum))


def child(action, path, deadline):
    pid = os.fork()
    if pid == 0:
        try:
            signal.signal(signal.SIGINT, signal.SIG_DFL)
            signal.signal(signal.SIGTERM, signal.SIG_DFL)
            core.publish(path, dict(PID=os.getpid(), **action()))
            os._exit(0)
        except BaseException:
            traceback.print_exc()
            sys.stderr.flush()
            os._exit(1)
    finished = 0
    try:
        while not finished:
            finished, status = os.waitpid(pid, os.WNOHANG)
            if not finished:
                require(time.monotonic() < deadline, "production owner reached wall deadline")
                time.sleep(.05)
        require(finished == pid and status == 0, "production owner failed with status {}".format(status))
    finally:
        if not finished:
            try:
                os.kill(pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            os.waitpid(pid, 0)
    result = json.loads(read_pinned(core.pin(path)))
    require(result["PID"] == pid, "actual production owner PID differs")
    return result


def execute(root, scope, resume, prepared, load_library):
    node = os.uname().nodename.split(".")[0]
    job = os.environ.get("SLURM_JOB_ID", "")
    expected = {"SLURM_JOB_PARTITION":"comput", "SLURM_CPUS_PER_TASK":"16", "SLURM_MEM_PER_NODE":"24576",
                "SLURM_JOB_NUM_NODES":"1", "SLURM_NTASKS":"1"}
    require(re.fullmatch(r"[0-9]+", job) and node in NODES and len(os.sched_getaffinity(0)) == 16 and
            all(os.environ.get(k) == v for k,v in expected.items()),
            "run requires one bound 16-CPU/24GiB allocation on the comput whitelist")
    started = time.monotonic()
    for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[k] = "1"
    os.environ.update(OMP_NUM_THREADS="16", OMP_DYNAMIC="FALSE")
    lib = load_library()
    spec, table, palette, roster = prepared
    if not resume:
        root.parent.mkdir(mode=0o700, exist_ok=True)
        require(root.parent.resolve() == root.parent and root.parent.stat().st_uid == os.getuid(),
                "unowned v3 case root")
        root.mkdir(mode=0o700)
        sync(root.parent)
        core.publish(root/"CONTROL.json", dict(scope=scope))

    fd = os.open(str(root/".owner.lock"), os.O_RDWR|os.O_CREAT|os.O_NOFOLLOW, 0o600)
    try:
        lock = os.fstat(fd)
        require(stat.S_ISREG(lock.st_mode) and lock.st_uid == os.getuid() and lock.st_nlink == 1,
                "unowned production lock")
        fcntl.flock(fd, fcntl.LOCK_EX|fcntl.LOCK_NB)
        require(root.stat().st_uid == os.getuid() and root.resolve() == root
                and not (root/"TERMINAL.json").exists(), "case must be isolated and incomplete")
        control = core.pin(root/"CONTROL.json")
        require(json.loads(read_pinned(control)) == {"scope":scope}, "changed active case control")
        attempts = root/"attempts"
        attempts.mkdir(exist_ok=True)
        require(attempts.resolve() == attempts and attempts.stat().st_uid == os.getuid(),
                "unowned attempt directory")
        attempt = Path(tempfile.mkdtemp(prefix="owner_", dir=str(attempts)))
        sync(attempts)
        prefix = "p2c_v3_{}_".format(job)
        scratch = Path(tempfile.mkdtemp(prefix=prefix, dir="/tmp"))
        for k in ("TMPDIR", "TMP", "TEMP"):
            os.environ[k] = str(scratch)
        tempfile.tempdir = str(scratch)
        signal.signal(signal.SIGINT, stop)
        signal.signal(signal.SIGTERM, stop)
        dest = attempt/"ACTUAL_WORKER.json"
        try:
            result = child(lambda: worker(root, lib, spec, table, palette, roster, scope, scope["policy"],
                                          started, telemetry), dest, started+28200.)
            require(result["holdout"] == result["ood"] == 0, "native owner emitted holdout or OOD")
            if result["complete"]:
                require(result["native_physics"]["events"] == 80_000_000 and result["summary_rows"] == 2000
                        and result["single_donor_gap_count"] == 480_000_000, "production event denominator")
                recovery_pin(root, result["recovery_23"], 2.)
            else:
                require(result["cooperative_stop"] is True, "untyped production stop")
        finally:
            for k in ("TMPDIR", "TMP", "TEMP"):
                os.environ.pop(k, None)
            tempfile.tempdir = None
            require(scratch.resolve() == scratch and scratch.parent == Path("/tmp") and scratch.name.startswith(prefix)
                    and scratch.stat().st_uid == os.getuid() and shutil.rmtree.avoids_symlink_attacks,
                    "unowned private production scratch")
            shutil.rmtree(str(scratch))
            require(not scratch.exists(), "production scratch survived cleanup")
            cleanup = core.publish(attempt/"OWN_JOB_TMP_REMOVAL.json", dict(
                case=scope["trial_label"], job_id=job, node=node, path=str(scratch), removed=True, **core.CHECKS))
        path = root/"TERMINAL.json" if result["complete"] else attempt/"COOPERATIVE_STOP.json"
        receipt = core.publish(path, dict(result=result, control=control, worker=core.pin(dest), cleanup=cleanup,
                                          resumed=resume, wall_s=time.monotonic()-started, **core.CHECKS))
        print(json.dumps(dict(complete=result["complete"], cooperative_stop=result["cooperative_stop"],
                              receipt=receipt), sort_keys=True, allow_nan=False), flush=True)
    finally:
        os.close(fd)
