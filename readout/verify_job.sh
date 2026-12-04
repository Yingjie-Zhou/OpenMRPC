#!/bin/bash
set -eu
dev=${1:?absolute release directory required}
root=${2:?exact v3 output directory required}
pin=${3:?preflight SHA256 required}
job=${SLURM_JOB_ID:?}
[ "${SLURM_JOB_PARTITION:-}" = comput ] && [ "${SLURM_CPUS_PER_TASK:-0}" -eq 1 ]
[ "${SLURM_RESTART_COUNT:-0}" -eq 0 ]
scratch=$(mktemp -d "/tmp/signals4_lu_v31_$job.XXXXXX")
export TMPDIR="$scratch"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
cleanup() {
    rc=$?
    trap - EXIT
    unset TMPDIR
    /usr/bin/python3 -E -S -B - "$root" "$scratch" "$pin" "$rc" <<'PY'
from pathlib import Path
import json, os, shutil, socket, stat, sys
root=Path(sys.argv[1]); scratch=Path(sys.argv[2]); sha=sys.argv[3]; rc=int(sys.argv[4])
jid=os.environ["SLURM_JOB_ID"]
s=scratch.lstat()
if (scratch.parent!=Path("/tmp") or not scratch.name.startswith("signals4_lu_v31_"+jid+".")
    or not stat.S_ISDIR(s.st_mode) or s.st_uid!=os.getuid()):
    raise RuntimeError("private scratch identity mismatch")
count=len(list(scratch.iterdir()))
shutil.rmtree(str(scratch))
removed=not scratch.exists()
with (root/"execution"/("CLEANUP_"+jid+".json")).open("x") as out:
    json.dump(dict(job=jid,node=socket.gethostname(),preflight_sha256=sha,exit_code=rc,
                   tmp_cleanup=dict(path=str(scratch),entries_before_cleanup=count,removed=removed)),
              out,indent=2,sort_keys=True)
    out.write("\n");out.flush();os.fsync(out.fileno())
if not removed:
    sys.exit(81)
PY
    exit "$rc"
}
trap cleanup EXIT
trap 'exit 143' TERM
trap 'exit 130' INT
srun --exact --ntasks=1 --cpus-per-task=1 --cpu-bind=threads /usr/bin/python3 -E -S -B \
  "$dev/launch.py" verify-v3 --release-sha256 "$pin"
