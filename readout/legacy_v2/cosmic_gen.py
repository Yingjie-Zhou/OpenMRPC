"""Paired zero-background 4-stack cosmic-ray signal synthesis."""

import hashlib
import importlib.util
import io
import json
import math
from pathlib import Path
import sys

DEV = Path(__file__).resolve().parent
BASE = DEV.parents[2]
RULE = BASE / "orchestration/rulings/RULING_SIGNALS_V3_4STACK_COSMIC_9STRIP_420MM_20261203.md"
RULE_SHA = "467ab648318e202a02326e5da36013b5128cef5a9c110a48444e41bca5b98e07"
LIBRARY = DEV / "replay_inputs.py"
LIBRARY_SHA = "cf85cf6ae3af7362c495d160a6a3fb84b730f84cc2b78fbe42bded1b1a907c0d"
READY_SHA = "2068ad21ca66709264d1be040c33260615cf29f7872877102ba589dea4878901"
FLAGS = dict(independent_audit_receipt=None, native_solver_reruns=0, holdout_waveform_reads=0,
             physical_universal_accuracy_qualified=False, science_complete=False,
             complete_four_canonical_body_reconstruction_qualified=False)
DT = 10e-12
N_FFT = 8192
LAPLACE_SHIFT = 5e8
N_TIME = 2000
N_CACHE = 800
DT_CACHE_PS = 25.
PUBLIC_MAX = 4_000_000
SEED = 425713
N_EVENTS = 1000
MATCHES = (200., math.inf, 100., 43.)


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def artifact(path, expected=None):
    data = path.read_bytes()
    digest = sha(data)
    if path.is_symlink() or expected is not None and expected != digest:
        raise ValueError("input pin differs " + str(path))
    return data, dict(path=str(path),bytes=len(data),sha256=digest)


def open_library():
    artifact(RULE,RULE_SHA)
    artifact(LIBRARY,LIBRARY_SHA)
    spec = importlib.util.spec_from_file_location("frozen_cosmic_working_train_reader",str(LIBRARY))
    lib = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lib)
    return lib


def attach_scipy(lib):
    doc = json.loads(lib.read(lib.REGISTRY/"runtime.json",lib.RUNTIME_SHA))
    ready_pin = doc["scipy_runtime_ready"]
    if ready_pin["sha256"] != READY_SHA:
        raise ValueError("unqualified SciPy setup")
    ready = json.loads(lib.pinned(ready_pin))
    root = Path(ready["runtime_directory"])
    for row in ready["runtime_files"]:
        relative = Path(row["path"]).relative_to(root).as_posix()
        if relative in ("scipy/__init__.py","scipy/fftpack/__init__.py","scipy/linalg/__init__.py") or (
                relative.endswith(".so") and relative.startswith(("scipy/fftpack/","scipy/linalg/"))):
            lib.pinned(row)
    if str(root) not in sys.path:
        sys.path.append(str(root))
    import scipy
    if Path(scipy.__file__).resolve() != root/"scipy/__init__.py" or scipy.__version__ != "1.5.4":
        raise ValueError("SciPy module origin or version changed")
    return ready_pin


def donors(lib, read_waves):
    working, _, catalogue = lib.source_catalogue()
    rows = sorted((r for r in working.values() if r["voltage_V"]==1900),key=lambda p:p["member_id"])
    if len(rows)!=156 or not all(r["source_identity"]["fold"]=="train"
            and r["source_identity"]["voltage_V"]==1900 and r["arm"]=="REFINE02_WORKING"
            and type(r["known_zero"]) is bool for r in rows):
        raise ValueError("exact 156 certified 1900V WORKING TRAIN donor identities required")
    np = lib.np
    counts = dict(donors=156,known_zero=sum(r["known_zero"] for r in rows),verified_nonzero_waveforms=0,
                  open_support=0,rows_verified=0,highest_observed_end_time_s=0.)
    spectra = np.zeros((156,N_FFT//2+1),complex) if read_waves else None
    readbacks = []
    if read_waves:
        time_grid = np.arange(N_FFT)*DT
        damping = np.exp(-LAPLACE_SHIFT*time_grid)
        for j,r in enumerate(rows):
            if r["known_zero"]:
                continue
            t,current,closed = lib.read_waveform(r)
            member = r["member_id"]
            sampled = np.interp(time_grid,t,current,left=0.,right=0.)
            spectra[j] = np.fft.rfft(damping*sampled)
            counts["verified_nonzero_waveforms"] += 1
            counts["open_support"] += int(not closed)
            counts["rows_verified"] += len(t)
            counts["highest_observed_end_time_s"] = max(counts["highest_observed_end_time_s"],float(t[-1]))
            readbacks.append(dict(member_id=member,rows=len(t),closed=closed,
                                  times_sha256=sha(t.astype("<f8").tobytes()),
                                  planar_A_sha256=sha(current.astype("<f8").tobytes())))
    return spectra, dict(catalogue=catalogue,counts=counts,
                         library_planar_calibration=lib.calibration(),
                         voltage_V=1900,arm="REFINE02_WORKING",fold="train",
                         selected_member_ids=[r["member_id"] for r in rows],
                         zero_member_ids=[r["member_id"] for r in rows if r["known_zero"]],
                         waveform_region_readback=readbacks)


def encode_npz(np, **fields):
    payload = io.BytesIO()
    np.savez_compressed(payload,**fields)
    return payload.getvalue()


def terminal_label(r):
    return "r_inf" if math.isinf(r) else "r_%d"%r


def time_grid(np,spectrum):
    # Access by event slabs to avoid allocating multiple full raw traces.
    # Fourier conjugate symmetry requires real-valued DC and Nyquist bins.
    damp = np.exp(LAPLACE_SHIFT*np.arange(N_TIME)*DT)
    waveform=np.empty((spectrum.shape[1],9,2,N_TIME))
    rejected_nyquist=0.
    for start in range(0,len(waveform),40):
        stop=min(start+40,len(waveform))
        sub=np.ascontiguousarray(spectrum[:,start:stop].transpose(1,3,2,0))
        original_peak=float(np.max(np.abs(sub)))
        if original_peak:
            rejected_nyquist=max(rejected_nyquist,float(np.max(np.abs(sub[...,-1].imag)))/original_peak)
        sub[...,0]=sub[...,0].real
        sub[...,-1]=sub[...,-1].real
        waveform[start:stop]=np.fft.irfft(sub,n=N_FFT,axis=-1)[...,:N_TIME]*damp*1000.
    return waveform,rejected_nyquist


