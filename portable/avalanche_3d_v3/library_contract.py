"""Canonical bounded checkpoints and a source library with per-cell contracts."""
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import math
import os
import re
import shutil
import stat
import statistics
from tempfile import NamedTemporaryFile, mkdtemp
import zipfile

ROOT = Path(__file__).resolve().parent
CAP = 4000000
WIRE_CHUNK = 1800000
FLAGS = dict(independent_audit_receipt=None, science_complete=False,
             physical_universal_accuracy_qualified=False,
             complete_four_canonical_body_reconstruction_qualified=False)
ADMITTED = ("COMPLETE", "TRUE_ZERO_PRIMARY")
REJECTED = ("OUT_OF_BOX_PRIMARY_REJECTED", "SOURCE_COUNT_CLOSURE_REJECTED", "NATIVE_TYPED_STOP_14",
            "NUMERIC_STOP_LIVE_ELECTRON_CAP")
STREAMS = {"induced_current.f64le": 32, "current_1ps.f64le": 24,
           "native_compact_current.f64le": 24}
REQUIRED_STREAMS = ("induced_current.f64le", "current_1ps.f64le")
SCHEMA = "AVALANCHE_3D_V3_LIBRARY_V1"
IDENTIFIER = re.compile(r"[A-Za-z0-9_.-]+")


def canonical(obj):
    return (json.dumps(obj, ensure_ascii=True, allow_nan=False, sort_keys=True,
                       separators=(",", ":"))+"\n").encode("ascii")


def digest(body):
    return hashlib.sha256(body).hexdigest()


def _path(path, under):
    path = Path(path)
    if not path.is_absolute() or path.resolve() != path or (under is not None and under not in path.parents):
        raise ValueError("unapproved or indirect path: "+str(path))
    return path


def _name(s):
    if type(s) is not str or s in (".", "..") or not IDENTIFIER.fullmatch(s):
        raise ValueError("unsafe archive/member ID")
    return s


def file_pin(path):
    path = Path(path)
    if path.is_symlink() or path.resolve() != path or not path.is_file():
        raise ValueError("invalid pin target "+str(path))
    v = path.read_bytes()
    return dict(path=str(path), bytes=len(v), sha256=digest(v))


def read_pin(ref, under=None, cap=None):
    path = Path(ref["path"])
    if not path.is_absolute():
        if under is None or any(k in (".","..") for k in path.parts):
            raise ValueError("unscoped or unsafe relative artifact")
        path = Path(under)/path
    if under is not None:
        _path(path, under)
    if path.is_symlink() or path.resolve() != path or not path.is_file():
        raise ValueError("invalid pinned file "+str(path))
    if cap is not None and not 0 < ref["bytes"] < cap:
        raise ValueError("pinned file exceeds bounded size")
    v = path.read_bytes()
    if len(v) != ref["bytes"] or digest(v) != ref["sha256"]:
        raise ValueError("file pin mismatch: "+str(path))
    return v


def syncdir(path):
    fd = os.open(str(path), os.O_DIRECTORY | os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def write_bytes(path, data, replace=False):
    path = _path(path, None)
    if not 0 < len(data) < CAP:
        raise ValueError("artifact cap: "+str(path))
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=str(path.parent), prefix=".pending.") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
        if replace:
            # Make an ordinary named file separate from the context-managed source.
            tmp = path.parent / (Path(f.name).name+".link")
            os.link(f.name, str(tmp))
            try:
                os.replace(str(tmp), str(path))
            finally:
                if tmp.exists():
                    tmp.unlink()
        else:
            os.link(f.name, str(path))
    if not replace:
        syncdir(path.parent)
    return dict(path=str(path), bytes=len(data), sha256=digest(data))


def write_json(path,obj,replace=False):
    return write_bytes(path,canonical(obj),replace)


def validate_classification(row):
    status = row["status"]
    if status not in ADMITTED+REJECTED:
        raise ValueError("unknown record classification "+status)
    streams = row["waveform"]
    if streams is not None and (set(REQUIRED_STREAMS)-set(streams) or set(streams)-set(STREAMS)):
        raise ValueError("invalid set of native/uniform streams")
    if ((status in ADMITTED) != row["admissible_for_downstream"] or
            (status == "TRUE_ZERO_PRIMARY") != row["is_true_zero"] or
            (status == "COMPLETE") != (streams is not None)):
        raise ValueError("outcome, waveforms and zero/reject flags disagree")
    if status == "NUMERIC_STOP_LIVE_ELECTRON_CAP":
        d = row["native_diagnostic"]
        if not (d["engine_status"]==12 and d["stop_reason"]==status and
                d["live_electron_n"]>=d["live_electron_cap"]>0 and d.get("waveform") is None):
            raise ValueError("invalid numeric population guard evidence")
    if status == "NATIVE_TYPED_STOP_14":
        detail = row["native_diagnostic"]
        if detail["engine_status"] != 14 or detail.get("waveform") is not None:
            raise ValueError("typed-stop evidence invalid")


def _zip_bytes(entries):
    b = io.BytesIO()
    with zipfile.ZipFile(b, "w", compression=zipfile.ZIP_DEFLATED, allowZip64=False) as z:
        for name, body in entries:
            f = zipfile.ZipInfo(name)
            f.compress_type = zipfile.ZIP_DEFLATED
            f.external_attr = 0o600 << 16
            z.writestr(f,body)
    return b.getvalue()


def _parts(read, stride):
    # An individual full-ion waveform may span many bounded public shards.
    packet = WIRE_CHUNK // stride * stride
    while True:
        data = read(packet)
        if not data:
            break
        if len(data)%stride:
            raise ValueError("partial binary waveform record")
        yield data


def commit_checkpoint(target, cases, batch_id, plan_sha, first, previous):
    """Publish a deterministic checkpoint directory. No attempt metadata enters its wire."""
    target = _path(target, None)
    target.parent.mkdir(parents=True, exist_ok=True)
    rows, archives, buffered = [], [], []
    stage = Path(mkdtemp(dir=str(target.parent), prefix=".incoming."))
    owned = stage.lstat()
    moved = False
    try:
        def flush():
            if not buffered:
                return
            name = "waveforms_{:05d}.zip".format(len(archives))
            result = write_bytes(stage/name, _zip_bytes(buffered))
            archives.append(dict(name=name,bytes=result["bytes"],sha256=result["sha256"]))
            buffered.clear()

        for public, files in cases:
            row = dict(public)
            row["waveform"] = None if not files else {}
            _name(row["id"])
            for name, path in sorted(files.items()):
                stride = STREAMS[name]
                parts, whole, position = [], hashlib.sha256(), 0
                with Path(path).open("rb") as fd:
                    for i,b in enumerate(_parts(fd.read, stride)):
                        if sum(len(v) for _,v in buffered)+len(b) >= 2*WIRE_CHUNK:
                            flush()
                        member = "{}.{}.{}".format(row["id"], name, i)
                        parts.append(dict(archive="waveforms_{:05d}.zip".format(len(archives)),
                                          member=member, bytes=len(b), sha256=digest(b)))
                        buffered.append((member,b))
                        whole.update(b)
                        position += len(b)
                if not parts:
                    raise ValueError("blank native binary stream")
                row["waveform"][name] = dict(parts=parts,bytes=position,
                                              rows=position//stride,sha256=whole.hexdigest())
            validate_classification(row)
            rows.append(row)
        flush()
        meta = dict(schema="AVALANCHE_3D_V3_CHECKPOINT_V1",batch_id=batch_id,plan_sha256=plan_sha,
                    first=first,end=first+len(rows),previous_sha256=previous,events=rows, archives=archives)
        write_json(stage/"CHECKPOINT.json",meta)
        syncdir(stage)
        # Caller holds the batch lock and can safely discard its stale .incoming directories.
        if target.exists():
            raise FileExistsError(str(target))
        os.rename(str(stage),str(target))
        moved = True
        syncdir(target.parent)
    finally:
        # An atomic same-parent rename transfers ownership to the committed path.
        # Only an unpublished stage still belongs to the temporary cleanup.
        if not moved:
            try:
                current = stage.lstat()
            except FileNotFoundError:
                pass
            else:
                if (stage.resolve()!=stage or not stat.S_ISDIR(current.st_mode) or
                        (current.st_dev,current.st_ino)!=(owned.st_dev,owned.st_ino)):
                    raise RuntimeError("checkpoint staging directory identity changed")
                shutil.rmtree(str(stage))
    return file_pin(target/"CHECKPOINT.json")


def read_checkpoint(directory, plan_sha, batch_id, first, ids, previous):
    pointer = file_pin(directory/"CHECKPOINT.json")
    meta = json.loads(read_pin(pointer,directory,CAP))
    if (meta["schema"],meta["batch_id"],meta["plan_sha256"],meta["first"],meta["end"],
          meta["previous_sha256"],[q["id"] for q in meta["events"]]) != (
          "AVALANCHE_3D_V3_CHECKPOINT_V1",batch_id,plan_sha,first,first+len(ids),previous,ids):
        raise ValueError("checkpoint identity, ordering or predecessor disagreed")
    unique = {}
    for item in meta["archives"]:
        n = _name(item["name"])
        if n in unique:
            raise ValueError("duplicate checkpoint archive")
        ref = {k:item[k] for k in ("sha256","bytes")}
        ref["path"] = str(directory/n)
        # A valid SHA256 covers exact archive bytes, CRC is validated on open.
        data = read_pin(ref,directory,CAP)
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            if z.testzip() is not None:
                raise ValueError("checkpoint ZIP CRC mismatch")
        unique[n] = ref
    if {p.name for p in directory.iterdir()} != {"CHECKPOINT.json"} | set(unique):
        raise ValueError("unexpected checkpoint file")
    members = set()
    for row in meta["events"]:
        validate_classification(row)
        for stream in (row["waveform"] or {}).values():
            for part in stream["parts"]:
                k = part["archive"],part["member"]
                if k in members or k[0] not in unique:
                    raise ValueError("duplicate or missing checkpoint member")
                members.add(k)
    return pointer,meta,unique


def _shards(path, basename, rows, root):
    refs, buf, size = [], [], 0
    def flush():
        name = "{}_{:05d}.jsonl".format(basename,len(refs))
        refs.append(dict(_relative(write_bytes(path/name,b"".join(buf)),root),records=len(buf)))
    for row in rows:
        wire = canonical(row)
        if len(wire)>=CAP:
            raise ValueError("single record consumes manifest cap")
        if buf and size+len(wire)>=CAP:
            flush()
            buf, size = [], 0
        buf.append(wire)
        size += len(wire)
    if buf:
        flush()
    return refs


def _relative(ref,root):
    return dict(ref,path=Path(ref["path"]).relative_to(root).as_posix())


def _source_contract(cell,wire_manifest,geometry,gas,engine,reference,admitted):
    g = geometry["gap_m"]
    bottom, top = geometry["bottom"],geometry["top"]
    normal = lambda p: 0. if p["kind"]=="metal_dirichlet" else p["thickness_m"]/p["er"]
    weight = 1./(g+normal(bottom)+normal(top))
    prompt = cell["run_mode"]=="prompt_electron_clear"
    boundary = dict(bottom_electrode=bottom,top_electrode=top)
    rel = lambda p: p["path"]
    common = dict(library_id="AVALANCHE_3D_V3_"+cell["id"],manifest_relpath=rel(wire_manifest),
              manifest_bytes=wire_manifest["bytes"],manifest_sha256=wire_manifest["sha256"],
              engine_sha256=engine["sha256"],reference_weight_header=rel(reference),
              reference_weight_header_sha256=reference["sha256"],reference_weighting_field_per_m=weight,
              reference_weighting_formula="1/(gap_m+bottom.thickness_m/bottom.er+top.thickness_m/top.er)",
              gap_m=g,gas_composition=dict(gas["composition"]),temperature_K=gas["temperature_K"],
              pressure_Pa=101325.*(gas["pressure_Torr"]/760.),field_model="uniform_gap_field_v1",
              magnetic_field_T=[0.,0.,0.],voltage_nodes_V=[cell["voltage_V"]],
              runtime_voltage_nodes_V=[cell["voltage_V"]],arm=cell["arm"],fold="train",
              train_runtime_count=admitted,voltage_lookup="exact_gap_voltage_node",
              source_representation="single_gap_planar_induced_current",source_units="A",
              source_axis="local_gap_normal_preserve_frozen_electron_direction",
              embedded_response="single_gap_reference_weight_only_no_mtl_no_electronics",
              spatial_charge_boundary=("symmetric_dielectric_v3" if bottom==top else "independent_electrode_v3"))
    if gas.get("penning_source_version") is not None:
        common["penning_metadata"] = dict(probability=gas["penning_probability"],
                                          source_version=gas["penning_source_version"], provenance_only=True)
    legacy = (dict(common,glass_m=bottom["thickness_m"],glass_er=bottom["er"])
              if bottom==top and bottom["kind"]!="metal_dirichlet" and admitted else None)
    return dict(common,**boundary,angles_deg=[cell["angle_deg"]],
                phase_scope="electron_clear_prompt_signal_only" if prompt else "full_ion_drift",
                ion_tail_simulated=not prompt,post_clear_ion_s=cell["post_clear_ion_s"],
                macro_count_rate_qualified=False,
                legacy_signals_schema=legacy,frozen_signals_consumer_direct_qualified=False)


def publish_library(out,cells,engine,reference,ledger=None):
    """Cells carry geometry, stable checkpoint tuples and the exact sweep coordinates."""
    out = _path(out,None)
    if out.exists():
        raise FileExistsError(str(out))
    out.mkdir(parents=True)
    engine = _relative(write_bytes(out/"provenance"/"engine.elf",read_pin(engine,cap=CAP)),out)
    reference = _relative(write_bytes(out/"provenance"/"weighting.hpp",read_pin(reference,cap=CAP)),out)
    if ledger is not None:
        ledger = _relative(write_bytes(out/"provenance"/"ledger.json",read_pin(ledger,cap=CAP)),out)
    manifest = []
    contracts = []
    summaries = []
    for cell in cells:
        seen, rows, archives = set(), [], {}
        label = _name(cell["id"])
        for _,cp,directory in cell["loaded_checkpoints"]:
            batch_name = _name(cp["batch_id"])
            slot = batch_name,directory.name
            for archive in cp["archives"]:
                name = archive["name"]
                previous = dict(path=str(directory/name),bytes=archive["bytes"],sha256=archive["sha256"])
                target = out/"waveforms"/label/batch_name/directory.name/name
                archives[(slot,name)] = _relative(write_bytes(target,read_pin(previous,directory,CAP)),out)
            for row in cp["events"]:
                if row["id"] in seen:
                    raise ValueError("duplicate event in same exact sweep cell")
                seen.add(row["id"])
                row = json.loads(canonical(row))
                if row["status"]=="COMPLETE":
                    native = row["native_metrics"]
                    if "physical_residual_induced_C_bound" in native:
                        native["native_retirement_only_induced_C_bound"] = native.pop("physical_residual_induced_C_bound")
                    if "physical_residual_ion_n" in native:
                        live = native["physical_residual_ion_n"]+native["tail_retired_electron_n"]
                        row["metrics"]["all_remaining_charge_absolute_bound_C"] = 1.602176634e-19*live
                for stream in (row["waveform"] or {}).values():
                    for part in stream["parts"]:
                        part["archive"] = archives[(slot,part["archive"])]
                rows.append(row)
        if len(seen)!=cell["events"]:
            raise ValueError("sweep cell denominator disagrees")
        classify = dict(Counter(row["status"] for row in rows))
        records = _shards(out/"rosters",label,rows,out)
        seal = write_json(out/"rosters"/(label+".json"),dict(records=records,states=classify,
                                                             denominator=len(rows),cell_id=label))
        seal = _relative(seal,out)
        primary = cell["primary_index"]
        manifest.append(dict(id=label,roster=seal,states=classify,denominator=len(rows),
                             primary_index_identity={k:primary[k] for k in ("sha256","bytes")},grid=cell["grid"]))
        accepted = sum(classify.get(k,0) for k in ADMITTED)
        contracts.append(dict(cell_id=label, source=_source_contract(cell,seal,cell["geometry"],cell["gas"],
                                                                      engine,reference,accepted)))
        observables = {}
        for name in ("Q_ind_e_C","Q_ind_total_C","I_pk_A","t_cf10_s","t_electron_clear_s",
                     "lateral_escape_e","gauss_residual","ion_mass_residual"):
            values = [q["metrics"][name] for q in rows if q["status"]=="COMPLETE"
                      and name in q["metrics"] and q["metrics"][name] is not None]
            if values:
                observables[name] = dict(n=len(values), mean=math.fsum(values)/len(values),
                                         median=statistics.median(values), min=min(values),max=max(values))
        summaries.append(dict(cell=label,voltage_V=cell["voltage_V"],angle_deg=cell["angle_deg"],
                              denominator=len(rows),accepted=accepted,states=classify,metrics=observables))
    m = write_json(out/"WAVEFORM_MANIFEST.json",dict(cells=_shards(out,"manifest",manifest,out),
                 cell_count=len(cells),denominator=sum(r["denominator"] for r in manifest),**FLAGS))
    metrics = write_json(out/"PHYSICS_SUMMARY.json",dict(cells=summaries,**FLAGS))
    stream = io.StringIO()
    names = sorted({k for s in summaries for k in s["metrics"]})
    table = csv.writer(stream)
    table.writerow(["cell","voltage_V","angle_deg","denominator","accepted"]+list(ADMITTED+REJECTED)+names)
    for s in summaries:
        table.writerow([s[k] for k in ("cell","voltage_V","angle_deg","denominator","accepted")]+
                       [s["states"].get(k,0) for k in ADMITTED+REJECTED]+
                       [s["metrics"].get(k,{}).get("median") for k in names])
    csvpin = write_bytes(out/"PHYSICS_SUMMARY.csv",stream.getvalue().encode("ascii"))
    return write_json(out/"LIBRARY_INDEX.json",dict(schema=SCHEMA,engine=engine,reference=reference,
            waveform_manifest=_relative(m,out),physics_summary=_relative(metrics,out),
            physics_csv=_relative(csvpin,out),ledger=ledger,
            waveform_wire=dict(native="little-endian f64 (t_right_s,total_A,electron_A,ion_A)",
                              uniform="little-endian f64 (total_A,electron_A,ion_A)",uniform_step_s=1.e-12),
            AvalancheSourceContract=_shards(out,"contracts",contracts,out),cell_count=len(cells),
            voltage_nodes_V=sorted({x["voltage_V"] for x in cells}),angle_nodes_deg=sorted({x["angle_deg"] for x in cells}),
            macro_count_rate_qualified=False,**FLAGS))
