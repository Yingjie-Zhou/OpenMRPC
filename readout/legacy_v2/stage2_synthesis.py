"""Bounded spectral synthesis of paired 4-stack readout voltages.

The Stage 1 complex Laplace/FFT grid and terminal matrices are unchanged.
Frequency-indexed weights at a compact transverse table are reused by all
event slabs. Build and synthesis run single-threaded under the parent job.
"""

import hashlib
import io
import json
import math
import os
import resource
import time
from pathlib import Path

from cosmic_gen import (DT, LAPLACE_SHIFT, N_FFT, attach_scipy, open_library)


FREQUENCIES = N_FFT//2 + 1
PORTS = 45
GAPS = 24
STRIPS = 9
MAX_SLAB = 384
RSS_LIMIT_B = 16_000_000_000
X_MAX = .098
Z_MAX = .420
ORDER = 12
COARSE_STEP_MM = .20
FINE_STEP_MM = .14
GATE_REL = 1.e-3
# Relative differences are ill-conditioned across zero/sign changes.
# Define a per-(frequency, gap, port) floor from the sampled x envelope.
WEAK_RELATIVE_FLOOR = 1.e-6
STAGE1_CODE_SHA = {
    "em4.py":"ceff019f99adc70016b8d2022257c4336515a1f934962ffe73877b0137a1a9cd",
    "mtl4.py":"ceb2c2b4bf2f68baf70d68cd588412b01aee4189041cadca2d8e402a1fad39f7",
    "cosmic_gen.py":"00a92356786f5a22dd5595efe3ab581343cf0f9bb01755f80d3b46e62549bde9",
}


def peak_rss_B():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024


def model_origins():
    """Refuse silent changes to any Stage 1 physics implementation."""
    here = Path(__file__).resolve().parent
    origins = {}
    for file, expected in sorted(STAGE1_CODE_SHA.items()):
        path = here/file
        blob = path.read_bytes()
        if path.is_symlink() or hashlib.sha256(blob).hexdigest() != expected:
            raise ValueError("frozen Stage 1 source differs: "+str(path))
        origins[file] = dict(path=str(path), bytes=len(blob), sha256=expected)
    return origins


def _bootstrap(lib):
    if any(os.environ.get(k) != "1" for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS",
                                             "MKL_NUM_THREADS","NUMEXPR_NUM_THREADS")):
        raise RuntimeError("four provider thread counts must all equal one")
    if len(os.sched_getaffinity(0)) != 1:
        raise RuntimeError("single-core affinity required")
    pins = model_origins()
    if lib is None:
        lib = open_library()
    scipy_ready = attach_scipy(lib)
    return lib.np, pins, scipy_ready


def _uniform_knots(np, step_mm, reflection):
    xmax = X_MAX*.5 if reflection else X_MAX
    count = int(round(xmax/(step_mm*1.e-3)))
    if count < ORDER or abs(xmax/count-step_mm*1.e-3)>2.e-15:
        raise ValueError("select a uniform mesh exactly dividing the table width")
    return np.linspace(0.,xmax,count+1)


def _x_map(np, nodes, x, reflection):
    if x.ndim != 1 or not np.isfinite(x).all() or np.any((x<0.) | (x>X_MAX)):
        raise ValueError("transverse position outside slab")
    mirror = x > .5*X_MAX if reflection else np.zeros(len(x),dtype=bool)
    folded = np.where(mirror,X_MAX-x,x)
    u = folded/(nodes[1]-nodes[0])
    start = np.clip(np.floor(u).astype(np.intp)-ORDER//2,0,len(nodes)-1-ORDER)
    local = u[:,None]-(start[:,None]+np.arange(ORDER+1))
    exact = np.abs(local)<1.e-12
    coeff = np.array([(-1.)**j*math.factorial(ORDER)/(math.factorial(j)*math.factorial(ORDER-j))
                      for j in range(ORDER+1)])
    numerator = coeff[None,:]/np.where(exact,1.,local)
    a = numerator/numerator.sum(axis=1,keepdims=True)
    if np.any(exact):
        at_node = np.any(exact,axis=1)
        a[at_node] = exact[at_node]
    from scipy.sparse import csr_matrix
    xmat = csr_matrix((a.astype(np.complex128).ravel(),
                      (start[:,None]+np.arange(ORDER+1)).ravel(),
                      np.arange(len(x)+1)*(ORDER+1)),
                     shape=(len(x),len(nodes)))
    return xmat, mirror


def _port_reverse(np):
    return np.arange(PORTS).reshape(5,STRIPS)[:,::-1].ravel()


def _weight_projection(np, w, xmat, mirror):
    flat = xmat @ w.reshape(len(w),GAPS*PORTS)
    view = flat.reshape(len(flat),GAPS,PORTS)
    if np.any(mirror):
        view[mirror] = view[mirror][..., _port_reverse(np)]
    return view


def _compare(np, exact, candidate):
    absolute = np.abs(candidate-exact)
    exact_abs = np.abs(exact)
    envelope = exact_abs.max(axis=0)
    floor = np.maximum(WEAK_RELATIVE_FLOOR*envelope, np.finfo(float).tiny)
    strong = exact_abs>=floor
    relative = absolute / np.maximum(exact_abs,floor)
    l2 = np.linalg.norm(absolute)/max(float(np.linalg.norm(exact)),np.finfo(float).tiny)
    return dict(max_relative_with_floor=float(relative.max()),
                max_relative_above_floor=float(np.max(relative[strong])) if strong.any() else 0.,
                max_relative_weak_envelope=float(np.max(relative[~strong])) if (~strong).any() else 0.,
                max_absolute=float(absolute.max()), l2_relative=float(l2),
                strong_count=int(np.sum(strong)), weak_count=int(np.sum(~strong)),
                max_absolute_weak=float(np.max(absolute[~strong])) if (~strong).any() else 0.)


def sample_points(np):
    """Uniform/strip-edge/random locations not aligned solely to table nodes."""
    transitions = (np.array([5.5,12.5])[None,:]+10.*np.arange(9)[:,None]).ravel()*1.e-3
    near = (transitions[:,None]+np.array([-1.e-7,1.e-7])).ravel()
    random = np.random.RandomState(208593).uniform(0.,X_MAX,75)
    return np.unique(np.r_[0.,X_MAX,near,random,np.linspace(.00037,.09777,39)])


def _prepare_base(lib):
    np, origins, scipy_ready = _bootstrap(lib)
    from em4 import Model
    from mtl4 import Line4
    model = Model()
    ref = model.reference()
    line = Line4(ref["C0"],ref["C_inf"],length_m=Z_MAX)
    contour = LAPLACE_SHIFT+2j*np.pi*np.fft.rfftfreq(N_FFT,d=DT)
    signs = np.repeat([1.,-1.,1.,-1.],6)
    if not np.array_equal(signs,ref["drift_sign"]):
        raise ValueError("frozen gas gap drift orientation differs")
    donor_phase = signs[None,:]*np.exp(-contour[:,None]*ref["tof_s"][None,:])
    return np, origins, scipy_ready, model, ref, line, contour, donor_phase


