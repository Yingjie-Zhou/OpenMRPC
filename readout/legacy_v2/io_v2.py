"""File pins and exclusive publication for the isolated v2 run."""

import hashlib
import json
import os
from pathlib import Path
import tempfile


BASE = Path("/public/home/zhouyingjie/software/macro/MRPCSim")
DEV = Path(__file__).resolve().parent
RUN = BASE / "mrpcsim_runs/signals_v3_4stack_v3_1_verify/legacy"
OLD_RUN = BASE / "mrpcsim_runs/signals_v3_4stack_cosmic"
CAP = 4_000_000
LOADS = (("r_200", 200.), ("r_inf", float("inf")), ("r_100", 100.), ("r_43", 43.))
FLAGS = dict(independent_audit_receipt=None, science_complete=False,
             complete_four_canonical_body_reconstruction_qualified=False,
             physical_universal_accuracy_qualified=False,
             native_solver_reruns=0, holdout_waveform_reads=0)


def read(path, expected=None):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError("invalid pinned file " + str(path))
    blob = path.read_bytes()
    pin = dict(path=str(path), bytes=len(blob), sha256=hashlib.sha256(blob).hexdigest())
    if expected is not None and pin != expected:
        raise ValueError("file pin differs " + str(path))
    return blob, pin


def document(path, expected=None):
    blob, pin = read(path, expected)
    return json.loads(blob), pin


def publish(path, blob):
    path = Path(path)
    if RUN not in path.resolve().parents or not 0 < len(blob) <= CAP:
        raise ValueError("output outside isolated root or size bound " + str(path))
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(prefix=".publish-", dir=str(path.parent)) as f:
        f.write(blob)
        f.flush()
        os.fsync(f.fileno())
        os.link(f.name, str(path))
    actual, pin = read(path)
    if actual != blob:
        raise OSError("published byte readback differs")
    return pin


def publish_json(path, data):
    blob = (json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    return publish(path, blob)
