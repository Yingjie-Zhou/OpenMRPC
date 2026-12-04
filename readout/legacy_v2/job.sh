#!/bin/bash
set -eu
[ "${SLURM_JOB_PARTITION:-}" = comput ] && [ "${SLURM_CPUS_PER_TASK:-0}" -eq 1 ]
[ "${SLURM_RESTART_COUNT:-0}" -eq 0 ]
base=/public/home/zhouyingjie/software/macro/MRPCSim
run="$base/mrpcsim_runs/signals_v3_4stack_v3_1_verify/legacy"
group=${1:?group required}
gate=${2:?frozen preflight file required}
pin=${3:?preflight SHA256 required}
launch=${4:?sealed release launcher required}
case "$group" in 0|1|2|3) ;; *) exit 64;; esac
id=${SLURM_JOB_ID:?}
receipt="$run/execution/GROUP_${group}_NODE_CLEANUP_${id}.json"
[ ! -e "$receipt" ]
scratch=$(mktemp -d "/tmp/signals4_v2_$id.XXXXXX")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$scratch"
finish() {
    rc=$?
    trap - EXIT
    unset TMPDIR
    /usr/bin/python3 -E -S -B - "$receipt" "$scratch" "$rc" "$pin" "$group" <<'PY'
import json, os, shutil, socket, stat, sys
from pathlib import Path
target, root, rc, gate, group = sys.argv[1:]
scratch = Path(root)
job = os.environ["SLURM_JOB_ID"]
if (scratch.parent != Path("/tmp") or not scratch.name.startswith("signals4_v2_" + job + ".")
        or not stat.S_ISDIR(scratch.lstat().st_mode) or scratch.lstat().st_uid != os.getuid()):
    raise RuntimeError("refusing unsafe private scratch cleanup")
entries = len(list(scratch.iterdir()))
shutil.rmtree(str(scratch))
removed = not os.path.lexists(str(scratch))
with open(target, "x", encoding="utf-8") as out:
    json.dump(dict(job=job,node=socket.gethostname(),group=int(group),exit_code=int(rc),
              preflight_sha256=gate,tmp_cleanup=dict(path=root,entries_before_cleanup=entries,removed=removed),
              independent_audit_receipt=None,science_complete=False), out, indent=2, sort_keys=True)
    out.write("\n")
    out.flush()
    os.fsync(out.fileno())
if not removed:
    sys.exit(81)
PY
    exit "$rc"
}
trap finish EXIT
trap 'exit 143' TERM
trap 'exit 130' INT
srun --exact --ntasks=1 --cpus-per-task=1 --cpu-bind=threads /usr/bin/python3 -E -S -B \
    "$launch" run --group "$group" --gate "$gate" --gate-sha256 "$pin" --scratch "$scratch"
