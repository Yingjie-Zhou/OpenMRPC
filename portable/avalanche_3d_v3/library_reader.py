"""Read verified avalanche records and adapt their exact interval currents to Signals."""
from collections import Counter
from copy import deepcopy
import io
import json
import math
from pathlib import Path
import zipfile

from library_contract import CAP, SCHEMA, STREAMS, digest, file_pin, read_pin, validate_classification

DT = 1.e-12


def _read_ref(ref, root):
    if Path(ref["path"]).is_absolute():
        raise ValueError("Published portable library input must be relative")
    return read_pin(ref,root,CAP)


def _jsonl(refs, root):
    for q in refs:
        lines = _read_ref(q,root).splitlines()
        if len(lines)!=q["records"]:
            raise ValueError("manifest partition count mismatch")
        yield from (json.loads(line) for line in lines)


class AvalancheLibraryReader:
    """Index by explicit cell and exact voltage/angle; rejected events never expose a waveform."""

    def __init__(self,index,expected_sha256=None):
        index = Path(index).resolve()
        self.root = index.parent
        self.pin = file_pin(index)
        if expected_sha256 is not None and expected_sha256!=self.pin["sha256"]:
            raise ValueError("library index SHA256 mismatch")
        self.document = json.loads(read_pin(self.pin,self.root,CAP))
        if self.document["schema"]!=SCHEMA:
            raise ValueError("unexpected source index")
        for key in ("engine","reference"):
            _read_ref(self.document[key],self.root)
        manifest = json.loads(_read_ref(self.document["waveform_manifest"],self.root))
        contracts = list(_jsonl(self.document["AvalancheSourceContract"],self.root))
        self._cells = {}
        self._records = {}
        cells = list(_jsonl(manifest["cells"],self.root))
        if (len(cells)!=len(contracts) or len(cells)!=manifest["cell_count"] or
                len(cells)!=self.document["cell_count"] or not cells):
            raise ValueError("source contract and waveform manifest census disagrees")
        denominator = 0
        for cell,bind in zip(cells,contracts):
            name,src = cell["id"],bind["source"]
            if name in self._cells or bind["cell_id"]!=name:
                raise ValueError("nonunique source cell")
            self._validate_source(src,cell)
            document = json.loads(_read_ref(cell["roster"],self.root))
            rows = {}
            for row in _jsonl(document["records"],self.root):
                validate_classification(row)
                if row["id"] in rows:
                    raise ValueError("duplicate event ID within a source cell")
                rows[row["id"]] = row
            expected = dict(Counter(q["status"] for q in rows.values()))
            if (cell["denominator"]!=len(rows) or cell["states"]!=expected or
                    document["denominator"]!=len(rows) or document["states"]!=expected or
                    document["cell_id"]!=name or
                    src["train_runtime_count"]!=sum(x["admissible_for_downstream"] for x in rows.values())):
                raise ValueError("incomplete event roster or denominator")
            denominator += len(rows)
            self._cells[name],self._records[name] = src,rows
        for k in ("physics_summary","physics_csv","ledger"):
            if self.document.get(k) is not None:
                _read_ref(self.document[k],self.root)
        if manifest["denominator"]!=denominator:
            raise ValueError("overall denominator differs")
        if (self.document["voltage_nodes_V"]!=sorted({v for c in self._cells.values() for v in c["voltage_nodes_V"]})
                or self.document["angle_nodes_deg"]!=sorted({v for c in self._cells.values() for v in c["angles_deg"]})):
            raise ValueError("manifest sweep node mismatch")

    @property
    def cells(self):
        return deepcopy(self._cells)

    def _validate_source(self,src,cell):
        if (src["manifest_sha256"]!=cell["roster"]["sha256"] or src["manifest_bytes"]!=cell["roster"]["bytes"] or
                src["engine_sha256"]!=self.document["engine"]["sha256"] or
                src["reference_weight_header_sha256"]!=self.document["reference"]["sha256"]):
            raise ValueError("engine, weighting source or roster pin mismatch")
        low,high = src["bottom_electrode"],src["top_electrode"]
        terms = []
        for plate in (low,high):
            thick,er = plate["thickness_m"],plate["er"]
            if not math.isfinite(er) or er<=0:
                raise ValueError("invalid electrode permittivity")
            if plate["kind"]=="metal_dirichlet":
                if thick!=0.:
                    raise ValueError("metal cannot have a dielectric thickness term")
            elif plate["kind"]!="resistive_plate" or not math.isfinite(thick) or thick<=0.:
                raise ValueError("unsupported electrode category")
            terms.append(thick/er)
        gap = src["gap_m"]
        if not math.isfinite(gap) or gap<=0 or 1./(gap+terms[0]+terms[1])!=src["reference_weighting_field_per_m"]:
            raise ValueError("exact weighting-field contract did not verify")
        exists = low==high and low["kind"]!="metal_dirichlet" and src["train_runtime_count"]>0
        if (src["legacy_signals_schema"] is not None)!=exists or src["frozen_signals_consumer_direct_qualified"]:
            raise ValueError("legacy Signals geometry/direct-admission scope invalid")
        if len(src["voltage_nodes_V"])!=1 or src["voltage_nodes_V"]!=src["runtime_voltage_nodes_V"] or len(src["angles_deg"])!=1:
            raise ValueError("explicit source cell requires a single exact voltage/angle")
        if (src["phase_scope"] not in ("electron_clear_prompt_signal_only","full_ion_drift") or
                src["ion_tail_simulated"]!=(src["phase_scope"]=="full_ion_drift")):
            raise ValueError("unknown phase or tail status")

    def select(self,cell_id,voltage_V,angle_deg):
        src = self._cells[cell_id]
        if type(voltage_V) not in (float,int) or type(angle_deg) not in (float,int) or (
                voltage_V not in src["runtime_voltage_nodes_V"] or angle_deg not in src["angles_deg"]):
            raise ValueError("no exact source node at the requested voltage or angle")
        return deepcopy(src)

    def roster(self,cell_id,admitted_only=False):
        return tuple(deepcopy(row) for row in self._records[cell_id].values()
                     if row["admissible_for_downstream"] or not admitted_only)

    def waveform(self,cell_id,event_id,voltage_V,angle_deg,name="current_1ps.f64le"):
        self.select(cell_id,voltage_V,angle_deg)
        row = self._records[cell_id][event_id]
        if name not in STREAMS or not row["admissible_for_downstream"]:
            raise ValueError("rejected record or unsupported waveform stream")
        if row["is_true_zero"]:
            return deepcopy(row),b""
        stream = row["waveform"][name]
        if not stream["parts"] or stream["rows"]*STREAMS[name]!=stream["bytes"]:
            raise ValueError("invalid binary stream wire")
        data = io.BytesIO()
        for part in stream["parts"]:
            raw = _read_ref(part["archive"],self.root)
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                name = part["member"]
                if z.namelist().count(name)!=1 or z.getinfo(name).file_size!=part["bytes"] or part["bytes"]>=CAP:
                    raise ValueError("invalid ZIP member size or multiplicity")
                payload = z.read(name)
            if digest(payload)!=part["sha256"]:
                raise ValueError("waveform piece SHA mismatch")
            data.write(payload)
        wire = data.getvalue()
        if stream["bytes"]!=len(wire) or stream["sha256"]!=digest(wire):
            raise ValueError("whole waveform SHA mismatch")
        return deepcopy(row),wire


def contour_current(np, source, raw, row, s, *, timestamp="entry", max_support_s=None):
    """Analytic Laplace transform of interval averages, including the truncated last bin."""
    if timestamp not in ("entry","midgap"):
        raise ValueError("unknown time reference")
    s = np.asarray(s,dtype=np.complex128)
    if s.ndim!=1 or not np.isfinite(s).all() or np.any(s.real<0):
        raise ValueError("expected a finite nonnegative-real Laplace grid")
    if not raw:
        if row["is_true_zero"]:
            return np.zeros((len(s),3),dtype=np.complex128)
        raise ValueError("admitted nonzero source lost its uniform current")
    values = np.frombuffer(raw,dtype="<f8").reshape(-1,3)
    stop,tail = row["uniform_end_s"],row["last_truncated_bin_s"]
    width = np.full(len(values),DT)
    if tail is not None and tail>0:
        width[-1] = tail
    left = np.arange(len(values),dtype=float)*DT
    if not np.isfinite(values).all() or not 0.<width[-1]<=DT*(1.+1.e-7) or abs(left[-1]+width[-1]-stop)>1.e-18:
        raise ValueError("uniform source timing or sample invalid")
    if max_support_s is not None and stop>max_support_s:
        raise ValueError("waveform exceeds the admitted Signal contour time support")
    if timestamp=="midgap":
        angle = math.radians(source["angles_deg"][0])
        left -= .5*source["gap_m"]/(299792458.*math.cos(angle))
    out = np.empty((len(s),3),dtype=np.complex128)
    size = max(1,min(64,262144//len(values)))
    for i in range(0,len(s),size):
        freq = s[i:i+size,None]
        coef = np.broadcast_to(width,(len(freq),len(width))).astype(np.complex128,copy=True)
        np.divide(-np.expm1(-freq*width),freq,out=coef,where=freq!=0)
        coef *= np.exp(-freq*left)
        out[i:i+size] = coef@values
    return out


