"""Verified TRAIN-region reader vendored for compatible v2 execution."""
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import time

PROJECT = Path(__file__).resolve().parents[3]
REGISTRY = PROJECT / "mrpcsim_releases/p1_5_v1/registry"
RUNTIME_SHA = "870694a033cf8349d58d9b4701ec84ba6f0c9211b6e48c6c55b004ad1b94b0aa"
CELLS_SHA = "9307fe7a430b5c942934aebc66b43ec0abf6df3574da147d51fda6f04a872d80"
FACTS_SHA = "a72f45f1303db37fc184d1d3b2791b721e0131c3b2d3262a44a9fce6552bc251"
LIBRARY_REVIEW_SHA = "a832de2387e8b29f06bfbae13c1fefde3182416cad80cdb663a387e953f30bd6"
REFERENCE = PROJECT / "mrpcsim_releases/avalanche_3d_v2/source/planar_readout_reference_v01.hpp"
REFERENCE_SHA = "794ba86b41ce7965db77f26dff69daacde57f58cfc87b903b6c6769e1d430921"
CAPACITY = 6192
E_W_LIBRARY = 1. / (150e-6 + 2 * 570e-6 / 5.5)
E_W_PLANAR6 = 1. / (6 * 150e-6 + 7 * 570e-6 / 5.5 + 2 * 1200e-6 / 4.4)
ALPHA = E_W_PLANAR6 / E_W_LIBRARY

def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(body):
    return hashlib.sha256(body).hexdigest()


def read(path, expected):
    require(path.is_file() and path.resolve() == path, "regular absolute path required: " + str(path))
    body = path.read_bytes()
    require(sha(body) == expected, "content SHA changed: " + str(path))
    return body


def pinned(ref):
    body = read(Path(ref["path"]), ref["sha256"])
    require(len(body) == ref["bytes"], "pinned bytes changed: " + ref["path"])
    return body


def runtime():
    require(sys.executable == "/usr/bin/python3" and sys.version_info[:3] == (3, 6, 8) and
            sys.flags.ignore_environment and sys.flags.no_site and sys.dont_write_bytecode,
            "use CEE /usr/bin/python3 -E -S -B")
    doc = json.loads(read(REGISTRY / "runtime.json", RUNTIME_SHA))
    numpy_pins = {k: v for k, v in doc["runtime_required_members"].items() if k.startswith("numpy_")}
    require(set(numpy_pins) == {"numpy_init", "numpy_core", "numpy_blas", "numpy_version"},
            "frozen NumPy provider member set")
    for ref in numpy_pins.values():
        pinned(ref)
    if doc["numpy_site"] not in sys.path:
        sys.path.append(doc["numpy_site"])
    import numpy
    require(numpy.__version__ == "1.19.5" and
            all(Path(sys.modules[x["module"]].__file__).resolve() == Path(x["path"])
                for x in numpy_pins.values() if x["module"]), "frozen NumPy provider origin")
    return numpy



np = runtime()

def source_catalogue():
    cells = json.loads(read(REGISTRY / "cells.json", CELLS_SHA))
    ref = cells[0]["source_facts"]
    require(ref["sha256"] == FACTS_SHA and all(c["source_facts"] == ref for c in cells),
            "shared 6192 library fact catalogue")
    facts = json.loads(pinned(ref))
    require(facts["row_count"] == 5040 and facts["holdout_response_count"] == 0 and
            facts["F_actual6192_root"]["sha256"] == LIBRARY_REVIEW_SHA, "certified TRAIN-only source catalogue")
    members = set()
    working = {}
    for part in facts["parts"]:
        require(part["first_ordinal"] == len(members), "source part order")
        rows = json.loads(pinned(part["pin"]))["rows"]
        require(len(rows) == part["row_count"], "source part length")
        for row in rows:
            source = row["source_identity"]
            member = row["member_id"]
            require(type(member) is int and 0 <= member < CAPACITY and member not in members and
                    source["member_id"] == member and source["fold"] == "train" and
                    "/work_C/production_wpm4_refine02_v01/" in source["arrays"]["path"],
                    "expected unique certified TRAIN source")
            members.add(member)
            if row["arm"] == "REFINE02_WORKING":
                working[member] = row
    require(len(members) == 5040 and len(working) == 2520 and
            sum(row["known_zero"] for row in working.values()) == 829,
            "frozen 2520 WORKING TRAIN membership / zero support")
    contract = json.loads(pinned(cells[0]["original_contract"]))
    clocks = np.array([float(item["relative_s"]) for item in contract["receiver_gap_clock_sources"]])
    require(clocks.shape == (6,) and np.isfinite(clocks).all() and
            np.all(np.diff(clocks) > 0), "six sorted receiver-gap offsets")
    return working, clocks, ref


def read_waveform(row):
    source = row["source_identity"]
    require(source["fold"] == "train" and row["arm"] == "REFINE02_WORKING" and
            not row["known_zero"], "read only nonzero WORKING TRAIN waveforms")
    manifest = json.loads(pinned(source["manifest"]))
    arrays = source["arrays"]
    path = Path(arrays["path"])
    require(manifest["readout_basis"] == "planar_dielectric_reference" and
            manifest["payload_sha256"] == arrays["sha256"] and
            0 < arrays["bytes"] == path.stat().st_size and path.resolve() == path,
            "pinned planar-reference bundle")
    values = []
    with path.open("rb") as stream:
        for name in ("times_s", "induced_current_A"):
            spec = manifest["arrays"][name]
            start, length = spec["offset_B"], spec["bytes"]
            require(0 <= start < start + length <= arrays["bytes"], "waveform region bounds")
            stream.seek(start)
            body = stream.read(length)
            require(len(body) == length and sha(body) == spec["sha256"], "waveform region SHA: " + name)
            values.append(np.frombuffer(body, dtype="<f8").reshape(spec["shape"]))
    t, currents = values
    require(t.shape == (source["frames"],) and len(t) >= 2 and t[0] == 0. and
            currents.shape == (len(t), 2) and np.isfinite(t).all() and
            np.isfinite(currents).all() and np.all(np.diff(t) > 0.),
            "signed waveform/time extent or values")
    return t, currents[:, 1], bool(manifest["support"]["closed"])


def calibration():
    source = read(REFERENCE, REFERENCE_SHA)
    require(b"double gap=150e-6,double bottom=570e-6,double top=570e-6" in source and
            b"er_bottom=5.5,double er_top=5.5" in source and
            b"(channel==1?1.:-1.)/(f.d+f.Gb/f.erb+f.Gt/f.ert)" in source,
            "library planar reference expression changed")
    return dict(source=dict(path=str(REFERENCE), bytes=len(source), sha256=REFERENCE_SHA),
                library_planar_weight_m_inverse=E_W_LIBRARY,
                six_gap_planar_weight_m_inverse=E_W_PLANAR6,
                physical_over_normalized_alpha=ALPHA,
                missing_native_projection=("Compact input preserves planar terminal current and "
                    "depth-binned charge; lateral/vertical trajectory-resolved current is unavailable."),
                voltage_conversion_mV_per_A_diff=100000.)


