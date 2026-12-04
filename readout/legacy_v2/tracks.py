"""Deterministic paired 3D cosmic tracks for the four-stack copper study."""

import hashlib
import io
import json
import math
from pathlib import Path

BASE = Path(__file__).resolve().parents[3]
RUN = BASE/"mrpcsim_runs/signals_v3_4stack_v2_cosmic"
RULING_SHA = "e6c0f319c7936f258aa79b682b73f066889b9fb2d0339ef27bfc078a7d88064b"
GROUPS = 4
COUNTS = {"inclined": 20_000, "vertical": 5_000}
THETA_MAX = math.pi/6
X_MAX = .098
Z_MAX = .420
GAPS = 24
C_LIGHT = 299792458.
KEYS = ("id", "x", "z", "theta_rad", "phi_rad", "members")
FLAGS = {
    "independent_audit_receipt": None,
    "native_solver_reruns": 0,
    "holdout_waveform_reads": 0,
    "complete_four_canonical_body_reconstruction_qualified": False,
    "physical_universal_accuracy_qualified": False,
    "science_complete": False,
}


def _read(path, expected=None):
    path = Path(path)
    if path.is_symlink() or path.resolve() != path:
        raise ValueError("track artifact path redirects: "+str(path))
    content = path.read_bytes()
    pin = dict(path=str(path), bytes=len(content), sha256=hashlib.sha256(content).hexdigest())
    if not 0 < pin["bytes"] <= 4_000_000 or (expected is not None and expected != pin["sha256"]):
        raise ValueError("track artifact pin differs: "+str(path))
    return content, pin


def _npz(np, body):
    with np.load(io.BytesIO(body), allow_pickle=False) as data:
        return {k: data[k] for k in data.files}


def _sample_check(np, sample, n, name):
    if set(sample) != set(KEYS):
        raise ValueError("event columns differ")
    for key, dtype in zip(KEYS, ("<u8","<f8","<f8","<f8","<f8","<u4")):
        value = sample[key]
        if value.dtype != dtype or value.shape != ((n,GAPS) if key=="members" else (n,)):
            raise ValueError("event column shape/dtype differs: "+key)
        if dtype.endswith("f8") and not np.isfinite(value).all():
            raise ValueError("nonfinite event coordinate")
    for key, upper in (("x",X_MAX),("z",Z_MAX),("theta_rad",THETA_MAX),("phi_rad",2*math.pi)):
        if np.any((sample[key]<0.) | (sample[key]>upper)):
            raise ValueError("event coordinate outside allowed extent: "+key)
    if name=="vertical" and (sample["theta_rad"].view("<u8").any() or
                             sample["phi_rad"].view("<u8").any()):
        raise ValueError("vertical angles must be exact positive zero")


def intersections(np, sample, geometry):
    """Return per-gap coordinates, original graphites' flight time, and mask."""
    y = np.asarray(geometry.gap_y_m, dtype=np.float64)
    top = float(geometry.y_m[geometry.top])
    bottom = float(geometry.y_m[geometry.graphite[0]])
    if y.shape != (GAPS,) or not np.all(np.diff(y)>0.) or not bottom<y[0]<y[-1]<top:
        raise ValueError("incompatible bottom-to-top gas geometry")
    mid = .5*(top+bottom)
    depth = mid-y
    theta = sample["theta_rad"]
    phi = sample["phi_rad"]
    tangent = np.tan(theta)
    dx_dy = tangent*np.cos(phi)
    dz_dy = tangent*np.sin(phi)
    x = sample["x"][:,None] + dx_dy[:,None]*depth[None,:]
    z = sample["z"][:,None] + dz_dy[:,None]*depth[None,:]
    # Keep the original vertical pulse phase exactly. Division by cos(theta)
    # then supplies the path-length factor of a straight inclined muon.
    tof = np.asarray(geometry.tof_s,dtype=np.float64)[None,:]/np.cos(theta)[:,None]
    active = (x>=0.) & (x<=X_MAX) & (z>=0.) & (z<=Z_MAX)
    return dict(x=x, z=z, tof_s=tof, active=active, depth_m=depth, dz_dy=dz_dy,
                y_top_m=top, y_mid_m=mid, y_bottom_m=bottom)


def read_group(np, group, index_sha256=None):
    """Read one immutable slab pair. Production should supply its index pin."""
    if type(group) is not int or not 0<=group<GROUPS:
        raise ValueError("invalid track group")
    path = RUN/"tracks/TRACK_INDEX.json"
    body, index = _read(path,index_sha256)
    data = json.loads(body)
    if data["groups"]!=GROUPS or data["event_counts"]!=COUNTS or data["ruling"]["sha256"]!=RULING_SHA:
        raise ValueError("track group identity differs")
    found = {}
    pins = {"index":index}
    sources = np.asarray(data["source_members"],dtype="<u4")
    if len(sources)!=156 or not np.all(np.diff(sources.astype(np.int64))>0):
        raise ValueError("track member index differs")
    for name in COUNTS:
        block = data["blocks"][name][group]
        count = COUNTS[name]//GROUPS
        src = RUN/"tracks"/("%s_%d.npz"%(name,group))
        if str(src)!=block["pin"]["path"] or block["group"]!=group:
            raise ValueError("track group points away from immutable cohort")
        contents, shard = _read(src,block["pin"]["sha256"])
        if shard!=block["pin"]:
            raise ValueError("track group bytes differ")
        sample = _npz(np,contents)
        _sample_check(np,sample,count,name)
        start = group*count
        if not (np.array_equal(sample["id"],np.arange(start,start+count,dtype="<u8"))
                and np.isin(sample["members"],sources).all()):
            raise ValueError("track group identity or member IDs differ")
        found[name] = sample
        pins[name] = shard
    pins["source_members"] = sources.tolist()
    return found,pins


