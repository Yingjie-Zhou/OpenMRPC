"""Pinned TRAIN source identity and operation-level admission for the MRPC signal chain."""

import collections
import hashlib
import json
import math
import os
from pathlib import Path

from detector_config import _Record, _map, _nonnegative, _positive, _seq, _text, _vector


E_LIB=1. / (.00015 + 2. * .00057 / 5.5)
SOURCE_PLANAR_GAP_M=.00015
SOURCE_GLASS_M=.00057
SOURCE_GLASS_ER=5.5
SOURCE_GAS={"R134a":.90,"SF6":.05,"iC4H10":.05}
BASE=Path(os.environ.get("MRPCSIM_CEE_PROJECT", "."))
CATALOG_RELATIVE="orchestration/CEE_OPTIMIZATION_WORKER01/H35_P1_FAST_AVALANCHE_ENGINE_20261125/work_A/jobs/mac12ja_shared_cold_v01/source_facts/SOURCE_FACTS_ROOT_V01.json"
CATALOG_BYTES=13432
CATALOG_SHA="a72f45f1303db37fc184d1d3b2791b721e0131c3b2d3262a44a9fce6552bc251"
ENGINE_SHA="44c309143a4ca82003381560a11d2ecb4e9d465f341eb74c2d619e246c37373f"
REFERENCE_WEIGHT_HEADER="mrpcsim_releases/avalanche_3d_v2/source/planar_readout_reference_v01.hpp"
REFERENCE_WEIGHT_SHA="794ba86b41ce7965db77f26dff69daacde57f58cfc87b903b6c6769e1d430921"
# Frozen snapshot of actual 33 body-verified TRAIN source facts shards.
VOLTAGE_NODES=(1000.,1200.,1400.,1500.,1600.,1700.,1800.,1850.,1870.,1880.,1890.,1900.,1910.,
               1920.,1930.,1940.,1950.,2000.,2100.)
OPS=("solve_em","propagate_test_current","synthesize_avalanche_waveform")


def _nat(value):
    if type(value) is not int or value<=0:
        raise ValueError("byte or member count must be a positive integer")
    return value


def _hex_digest(value):
    if type(value) is not str or len(value)!=64 or any(c not in "0123456789abcdef" for c in value):
        raise ValueError("expected a lowercase SHA256 digest")
    return value


def _relative(value):
    _text(value)
    if value.startswith("/") or "/" not in value or "\\" in value or any(
            p in ("",".","..") for p in value.split("/")):
        raise ValueError("expected a portable repository-relative asset path")
    return value


class AvalancheSourceContract(_Record):
    __slots__=("library_id","manifest_relpath","manifest_sha256","manifest_bytes","engine_sha256",
               "reference_weight_header","reference_weight_header_sha256","reference_weighting_field_per_m",
               "reference_weighting_formula","gap_m","glass_m","glass_er","gas_composition","temperature_K",
               "pressure_Pa","field_model","magnetic_field_T","voltage_nodes_V","runtime_voltage_nodes_V",
               "arm","fold","train_runtime_count","voltage_lookup","source_representation","source_units",
               "source_axis","embedded_response","spatial_charge_boundary")
    _fields=dict(library_id=_text,manifest_relpath=_relative,manifest_sha256=_hex_digest,manifest_bytes=_nat,
                 engine_sha256=_hex_digest,reference_weight_header=_relative,reference_weight_header_sha256=_hex_digest,
                 reference_weighting_field_per_m=_positive,reference_weighting_formula=_text,
                 gap_m=_positive,glass_m=_positive,glass_er=_positive,gas_composition=_map(_positive),
                 temperature_K=_positive,pressure_Pa=_positive,field_model=_text,
                 magnetic_field_T=_vector(3),voltage_nodes_V=_seq(_positive),runtime_voltage_nodes_V=_seq(_positive),
                 arm=_text,fold=_text,train_runtime_count=_nat,voltage_lookup=_text,source_representation=_text,
                 source_units=_text,source_axis=_text,embedded_response=_text,spatial_charge_boundary=_text)

    def _check(self):
        if (not self.voltage_nodes_V or tuple(sorted(set(self.voltage_nodes_V)))!=self.voltage_nodes_V
                or not self.runtime_voltage_nodes_V
                or tuple(sorted(set(self.runtime_voltage_nodes_V)))!=self.runtime_voltage_nodes_V
                or not set(self.runtime_voltage_nodes_V)<=set(self.voltage_nodes_V)):
            raise ValueError("voltage nodes must be actual ordered unique catalogue values")
        if abs(math.fsum(self.gas_composition.values())-1.)>2.e-15:
            raise ValueError("invalid library gas mixture")
        if self.fold!="train" or self.voltage_lookup!="exact_gap_voltage_node":
            raise ValueError("no held-out source or voltage extrapolation in this backend")


def frozen6192():
    """Canonical, I/O-free descriptor of the frozen reference source.

    The signed metadata that anchors this portable value is verified separately
    before accessing a donor waveform. The current reader exposes only 1900 V.
    """
    return AvalancheSourceContract(
        library_id="WPM4_6192_FROZEN_TRAIN_V1",manifest_relpath=CATALOG_RELATIVE,manifest_sha256=CATALOG_SHA,
        manifest_bytes=CATALOG_BYTES,engine_sha256=ENGINE_SHA,reference_weight_header=REFERENCE_WEIGHT_HEADER,
        reference_weight_header_sha256=REFERENCE_WEIGHT_SHA,reference_weighting_field_per_m=E_LIB,
        reference_weighting_formula="1/(0.00015+2*0.00057/5.5)",
        gap_m=SOURCE_PLANAR_GAP_M,glass_m=SOURCE_GLASS_M,glass_er=SOURCE_GLASS_ER,
        gas_composition=SOURCE_GAS,temperature_K=293.15,pressure_Pa=101325.,field_model="uniform_gap_field_v1",
        magnetic_field_T=(0.,0.,0.),voltage_nodes_V=VOLTAGE_NODES,runtime_voltage_nodes_V=(1900.,),
        arm="REFINE02_WORKING",fold="train",train_runtime_count=156,voltage_lookup="exact_gap_voltage_node",
        source_representation="single_gap_planar_induced_current",source_units="A",
        source_axis="local_gap_normal_preserve_frozen_electron_direction",
        embedded_response="single_gap_reference_weight_only_no_mtl_no_electronics",
        spatial_charge_boundary="symmetric_570um_glass_er5p5")


def _body(path,sha,expected=None):
    p=Path(path)
    if p.is_symlink() or not p.is_file():
        raise OSError("missing regular source metadata file "+str(p))
    raw=p.read_bytes()
    if (expected is not None and len(raw)!=expected) or hashlib.sha256(raw).hexdigest()!=sha:
        raise ValueError("source metadata SHA256 or length mismatch "+str(p))
    return raw


def verify_source_manifest(contract,base=BASE):
    """Verify the exact named source and its metadata only; never read waveform bodies."""
    if type(contract) is not AvalancheSourceContract or contract!=frozen6192():
        raise ValueError("source contract does not match the available audited binding")
    base=Path(base).resolve()
    root=base/contract.manifest_relpath
    facts=json.loads(_body(root,contract.manifest_sha256,contract.manifest_bytes))
    header=_body(base/contract.reference_weight_header,contract.reference_weight_header_sha256)
    if not header or facts["source_fact_count"]!=5040 or facts["holdout_response_count"]!=0:
        raise ValueError("source library identity, fold or normalization header mismatch")
    arm_nodes=collections.Counter()
    seen=set()
    engines=collections.Counter()
    verified=0
    allowed_root=root.parent.resolve()
    for plan in facts["parts"]:
        pin=plan["pin"]
        p=Path(pin["path"])
        if allowed_root not in p.resolve().parents:
            raise ValueError("source facts region points outside the pinned source tree")
        part=json.loads(_body(p,pin["sha256"],pin["bytes"]))
        for row in part["rows"]:
            identity=row["source_identity"]
            if (identity["fold"]!=contract.fold or row["member_id"] in seen
                    or identity["voltage_V"]!=row["voltage_V"]
                    or identity["arm"]!=row["arm"]):
                raise ValueError("source identity or TRAIN domain mismatch in the frozen catalogue")
            seen.add(row["member_id"])
            engine=identity["actual_binary"]["sha256"]
            engines[engine]+=1
            if row["arm"]==contract.arm:
                v=row["voltage_V"]
                arm_nodes[v]+=1
                if v in contract.runtime_voltage_nodes_V and engine!=contract.engine_sha256:
                    raise ValueError("unexpected native producer for an eligible source")
            verified+=1
    if (verified!=5040 or tuple(sorted(arm_nodes))!=contract.voltage_nodes_V or
            any(arm_nodes[x]!=contract.train_runtime_count for x in contract.runtime_voltage_nodes_V)):
        raise ValueError("TRAIN denominator or actual voltage nodes disagree with the frozen contract")
    return dict(manifest_sha256=contract.manifest_sha256,train_facts=verified,verified_parts=len(facts["parts"]),
                runtime_nodes_V=contract.runtime_voltage_nodes_V,arm=contract.arm,fold=contract.fold,
                runtime_train_count=contract.train_runtime_count,metadata_engine_counts=dict(engines),
                holdout_waveform_reads=0,waveform_reads=0)


def _decision(status,code,missing=(),**facts):
    return dict(status=status,code=code,missing_capabilities=tuple(missing),**facts)


class CapabilityError(ValueError):
    def __init__(self,decision):
        self.decision=decision
        self.code=decision["code"]
        super().__init__(self.code)


def _gap_reasons(config,source):
    geo,op=config.geometry,config.operating
    tags=[]
    if (op.gas_composition!=source.gas_composition or op.temperature_K!=source.temperature_K
            or op.pressure_Pa!=source.pressure_Pa or op.magnetic_field_T!=source.magnetic_field_T
            or op.field_model!=source.field_model):
        tags.append("frozen_gas_temperature_pressure_and_field_model")
    layers=geo.bulk_layers
    valid_voltages=set(source.runtime_voltage_nodes_V)
    if not geo.gap_ids:
        tags.append("frozen_single_gap_avalanche_source")
    for i,layer in enumerate(layers):
        g=layer.gap_id
        if g is None:
            continue
        if layer.thickness_m!=source.gap_m:
            tags.append("gap:"+g+":frozen_gap_thickness")
        if (i==0 or i==len(layers)-1 or any(glass.kind!="glass" or glass.thickness_m!=source.glass_m
                or geo.materials[glass.material_id].er!=source.glass_er for glass in (layers[i-1],layers[i+1]))):
            tags.append("gap:"+g+":frozen_space_charge_dielectric_boundary")
        if not any(abs(op.gap_field_by_id[g])==v/source.gap_m for v in valid_voltages):
            tags.append("gap:"+g+":supported_runtime_gap_voltage_node")
    if source.reference_weighting_field_per_m.hex()!=E_LIB.hex():
        tags.append("frozen_weighting_field_normalization")
    return tags


def check_operation(config,operation,compiled_geometry=None,*,source_base=BASE,laplace_s=None,portable_library=None):
    """Return supported / unsupported / contract_unverified, without an override path."""
    if operation not in OPS:
        raise ValueError("unknown numerical operation")
    geo=config.geometry
    if config.simulation.backend!="quasi_tem_parallel_v1":
        return _decision("unsupported","UNSUPPORTED_BACKEND",("declared_parallel_strip_backend",))
    if laplace_s==0 and geo.dc_boundary_model not in ("legacy_itof_4stack_v1","insulating_equipotential_v1"):
        return _decision("unsupported","UNSUPPORTED_DC_BOUNDARY_MODEL",("defined_zero_frequency_boundary",))
    if compiled_geometry is None:
        from geometry_compile import compile_geometry
        compiled_geometry=compile_geometry(geo,config.operating)
    if compiled_geometry.source_geometry!=geo:
        raise ValueError("operation admission used different compiled geometry")
    cap=compiled_geometry.capability
    if not cap.supported:
        return _decision("unsupported",cap.code,("uniform_parallel_strip_capability",),geometry_diagnostic=cap.reason)
    if operation==OPS[0]:
        return _decision("supported","SUPPORTED")
    net=config.experiment.network
    itof_pins=("itof_4stack_radial_pins_v1","itof_4stack_twin_pins_v1")
    if net.pin_model not in itof_pins+("ideal_end_fuse",) or net.lead_model not in ("none","itof_4stack_lead_v1"):
        return _decision("unsupported","UNSUPPORTED_TERMINAL_MODEL",("named_pin_and_lead_model",))
    if (net.pin_model in itof_pins or net.lead_model=="itof_4stack_lead_v1") and (
            len(compiled_geometry.gaps)!=24 or len(compiled_geometry.conductors)!=45
            or len(compiled_geometry.readout_planes)!=5
            or any(p.pattern!="strip" or len(p.conductors)!=9 for p in compiled_geometry.readout_planes)):
        return _decision("unsupported","UNSUPPORTED_ITOF_INTERCONNECT_GEOMETRY",("qualified_four_stack_interconnect",))
    from port_topology import UnsupportedTopology, compile_topology
    try:
        topology=compile_topology(compiled_geometry,net)
    except UnsupportedTopology as exc:
        return _decision("unsupported",exc.code,("supported_endpoint_topology",),topology_diagnostic=str(exc))
    if operation==OPS[1]:
        return _decision("supported","SUPPORTED",source_category="test_current",basis_signature=topology.basis_signature)
    contract=config.simulation.source_contract
    if contract is None:
        return _decision("contract_unverified","SOURCE_CONTRACT_UNVERIFIED",("verified_avalanche_source_contract",))
    portable=type(contract) is PortableAvalancheSource
    tags=_portable_gap_reasons(config,contract) if portable else _gap_reasons(config,contract)
    if tags:
        mismatches=_source_mismatches(config,contract,tags,portable)
        diagnostic=dict.fromkeys("{}: {} != {}".format(row["field"],row["source"],row["target"])
                                 for row in mismatches)
        return _decision("unsupported","AVALANCHE_SOURCE_INCOMPATIBLE",tags,
                         source_mismatches=mismatches,source_diagnostic=". ".join(diagnostic) or ", ".join(tags),
                         archived_replay_is_separate=config.simulation.compatibility!="none")
    try:
        if portable:
            proof=_verify_portable_source(contract,portable_library)
        elif type(contract) is ObliquePromptSource:
            proof=verify_oblique_manifest(contract,source_base)
        else:
            proof=verify_source_manifest(contract,source_base)
    except (OSError,KeyError,TypeError,ValueError) as exc:
        return _decision("contract_unverified","SOURCE_CONTRACT_UNVERIFIED",("verified_source_manifest",),
                         source_diagnostic=str(exc))
    return _decision("supported","SUPPORTED",source_category="portable_avalanche_train" if portable else "frozen_avalanche_train",source_proof=proof,
                     basis_signature=topology.basis_signature)


def require_operation(config,operation,compiled_geometry=None,*,source_base=BASE,laplace_s=None,portable_library=None):
    result=check_operation(config,operation,compiled_geometry,source_base=source_base,laplace_s=laplace_s,portable_library=portable_library)
    if result["status"]!="supported":
        raise CapabilityError(result)
    return result


# The original 6192 descriptor and its verification above are unchanged.
OBLIQUE_REL="mrpcsim_runs/oblique_single_gap_1900v_v1"
OBLIQUE_INDEX=OBLIQUE_REL+"/OBLIQUE_LIBRARY_1900V_INDEX.json"
OBLIQUE_INDEX_SHA="bffe178f2da3b60c31f4218a5e968c57d7e6655f35ffc03d15bf0d24f4fd7ba2"
OBLIQUE_INDEX_BYTES=9266
OBLIQUE_MANIFEST=OBLIQUE_REL+"/OBLIQUE_WAVEFORM_MANIFEST.json"
OBLIQUE_MANIFEST_SHA="0144a4b3b83211a721353163c0c0c7f96e14c9ff79daa0024afd25cd130ffd65"
OBLIQUE_MANIFEST_BYTES=281342
OBLIQUE_ENGINE_SHA="02945842f966a5112dcb1509703772c6c5f43267bc0e246ff4d9e9b4a9d5c567"
ARCHIVED_NODES=(0,5,10,15,20,25,30)
ANGLE_NODES=ARCHIVED_NODES+(35,40,45)
EXACT_ANGLE="exact_angle_node"
NEAREST_ANGLE="nearest_angle_node_within_half_step"
PROMPT_PHASE="electron_clear_prompt_signal_only"
PROMPT_ID="OBLIQUE_SINGLE_GAP_1900V_PROMPT_V1"
ADMITTED_STATES=("COMPLETE","TRUE_ZERO_PRIMARY")
SOURCE_REJECTIONS=("OUT_OF_BOX_PRIMARY_REJECTED","SOURCE_COUNT_CLOSURE_REJECTED","NATIVE_TYPED_STOP_14")
PROMPT_COUNT=dict(COMPLETE=5136,TRUE_ZERO_PRIMARY=1844,OUT_OF_BOX_PRIMARY_REJECTED=5,
                  SOURCE_COUNT_CLOSURE_REJECTED=14,NATIVE_TYPED_STOP_14=1)


class ObliquePromptSource(_Record):
    from detector_config import _bool, _instance, _integer

    __slots__=("contract","index_relpath","index_sha256","index_bytes","angle_nodes_deg",
               "angle_lookup","phase_scope","ion_tail_simulated","macro_count_rate_qualified",
               "admissible_count")
    _fields=dict(contract=_instance(AvalancheSourceContract),index_relpath=_relative,index_sha256=_hex_digest,
                 index_bytes=_nat,angle_nodes_deg=_seq(_integer),angle_lookup=_text,phase_scope=_text,
                 ion_tail_simulated=_bool,macro_count_rate_qualified=_bool,admissible_count=_nat)

    def __getattr__(self,name):
        if name in AvalancheSourceContract._fields:
            return getattr(self.contract,name)
        raise AttributeError(name)

    def _check(self):
        if (self.angle_nodes_deg!=ARCHIVED_NODES or self.angle_lookup!=EXACT_ANGLE
                or self.phase_scope!=PROMPT_PHASE or self.ion_tail_simulated or self.macro_count_rate_qualified
                or self.admissible_count!=6980 or self.train_runtime_count!=self.admissible_count):
            raise ValueError("wrong prompt source physics or angle contract")


def oblique1900v_prompt():
    """Fixed 1900 V prompt library. Continuous-angle policy is a caller choice."""
    contract=frozen6192().with_updates(
        library_id=PROMPT_ID,manifest_relpath=OBLIQUE_MANIFEST,manifest_sha256=OBLIQUE_MANIFEST_SHA,
        manifest_bytes=OBLIQUE_MANIFEST_BYTES,engine_sha256=OBLIQUE_ENGINE_SHA,
        voltage_nodes_V=(1900.,),runtime_voltage_nodes_V=(1900.,),train_runtime_count=6980)
    return ObliquePromptSource(contract=contract,index_relpath=OBLIQUE_INDEX,index_sha256=OBLIQUE_INDEX_SHA,
        index_bytes=OBLIQUE_INDEX_BYTES,angle_nodes_deg=ARCHIVED_NODES,angle_lookup=EXACT_ANGLE,
        phase_scope=PROMPT_PHASE,ion_tail_simulated=False,macro_count_rate_qualified=False,admissible_count=6980)


def angle_node(value,lookup=EXACT_ANGLE,*,nodes=ANGLE_NODES):
    """Choose an exact declared node or an explicitly nearest node; ties downward."""
    from numbers import Real
    if isinstance(value,bool) or not isinstance(value,Real) or not math.isfinite(value) or not 0<=value<=45:
        raise ValueError("EXTRAPOLATION_REJECTED: inclination outside 0..45 degrees")
    if value>nodes[-1] or value<nodes[0]:
        raise ValueError("EXTRAPOLATION_REJECTED: outside library angle support")
    if lookup==EXACT_ANGLE:
        if value not in nodes:
            raise ValueError("a declared exact angle node is required")
        return int(value)
    if lookup==NEAREST_ANGLE:
        node=min(nodes,key=lambda n:(abs(value-n),n))
        if abs(value-node)<=2.5:
            return node
    raise ValueError("outside the explicitly supported angle lookup")


class IneligiblePrompt(ValueError):
    """A producer rejection, not a waveform or a known-zero donor."""


class ObliquePromptLibrary:
    """Read pinned waveforms without admitting a rejected source or rewriting clocks."""

    def __init__(self,base=BASE,binding=None):
        import csv
        import io
        self.base=Path(base).resolve()
        self.root=self.base/OBLIQUE_REL
        self.binding=oblique1900v_prompt() if binding is None else binding
        if type(self.binding) is not ObliquePromptSource or self.binding!=oblique1900v_prompt():
            raise ValueError("exact named prompt registry binding required")
        src=self.binding
        index=json.loads(_body(self.base/src.index_relpath,src.index_sha256,src.index_bytes))
        manifest=json.loads(_body(self.base/src.manifest_relpath,src.manifest_sha256,src.manifest_bytes))
        _body(self.base/src.reference_weight_header,src.reference_weight_header_sha256)
        waveform_pin=index["waveform_manifest"]
        if (AvalancheSourceContract(**index["AvalancheSourceContract"])!=src.contract
                or waveform_pin!=dict(path=str(self.base/src.manifest_relpath),bytes=src.manifest_bytes,sha256=src.manifest_sha256)
                or index["event_denominator"]!=manifest["n_events"] or index["event_denominator"]!=7000
                or index["admissible_count"]!=manifest["admitted_members"]
                or index["admissible_count"]!=src.admissible_count or index["rejection_count"]!=20
                or index["phase_scope"]!=manifest["phase_scope"] or index["phase_scope"]!=src.phase_scope
                or index["ion_tail_simulated"] is not False or manifest["ion_tail_simulated"] is not False
                or index["macro_count_rate_qualified"] is not False
                or manifest["macro_count_rate_qualified"] is not False
                or index["science_complete"] is not False
                or index["angle_nodes_deg"]!=list(src.angle_nodes_deg)
                or index["typed_native_stop_ids"]!=manifest["typed_native_stop_ids"]
                or index["typed_native_stop_ids"]!=["th20_i0523"]
                or index["source_clock_origin"]!="track entry at the z=0 gas surface"):
            raise ValueError("prompt index, contract, and pinned waveform manifest differ")
        self._angles={}
        self._status={}
        self._shard={}
        self._eligible={}
        total=collections.Counter()
        if [v["angle_deg"] for v in manifest["angles"]]!=list(src.angle_nodes_deg):
            raise ValueError("manifest angle list changed")
        for block,reference_counts in zip(manifest["angles"],index["angle_counts"]):
            theta=block["angle_deg"]
            records={}
            raw=self._read(block["scalar_table"])
            for row in csv.DictReader(io.StringIO(raw.decode("ascii"))):
                name=row["incident_id"]
                status=row["status"]
                if (name in records or int(row["angle_deg"])!=theta or status not in PROMPT_COUNT
                        or row["is_zero"]!=str(status=="TRUE_ZERO_PRIMARY")
                        or row["admissible_for_downstream"]!=str(status in ADMITTED_STATES)):
                    raise ValueError("invalid scalar admission record "+name)
                records[name]=status
            ordered=tuple("th{:02d}_i{:04d}".format(theta,i) for i in range(1000))
            if set(records)!=set(ordered) or set(records)&set(self._status):
                raise ValueError("wrong angle or run denominator")
            counts=collections.Counter(records.values())
            if any(counts[s]!=block["counts"].get(s) or counts[s]!=reference_counts.get(s)
                   for s in PROMPT_COUNT):
                raise ValueError("scalar and manifest admission counts differ")
            total.update(counts)
            self._status.update(records)
            self._eligible[theta]=tuple(name for name in ordered if records[name] in ADMITTED_STATES)
            self._angles[theta]=block["shards"]
            names=[]
            for shard in block["shards"]:
                self._path(shard)
                names.extend(shard["events"])
                for name in shard["events"]:
                    if name in self._shard:
                        raise ValueError("duplicate waveform identity "+name)
                    self._shard[name]=shard
            if set(names)!=set(ordered) or len(names)!=1000:
                raise ValueError("waveform shard roster differs from signed incidences")
        if dict(total)!=PROMPT_COUNT or self._status["th20_i0523"]!="NATIVE_TYPED_STOP_14":
            raise ValueError("wrong prompt admission census")
        self.proof=dict(library_id=src.library_id,index_sha256=src.index_sha256,
            manifest_sha256=src.manifest_sha256,event_denominator=7000,admissible_count=src.admissible_count,
            by_status=dict(total),angle_nodes_deg=list(src.angle_nodes_deg),
            admitted_by_angle={k:len(self._eligible[k]) for k in ARCHIVED_NODES},
            excluded_ids=sorted(name for name,state in self._status.items() if state in SOURCE_REJECTIONS),
            phase_scope=src.phase_scope,source_clock_origin=index["source_clock_origin"],
            ion_tail_simulated=False,macro_count_rate_qualified=False)

    def _path(self,pin):
        p=Path(pin["path"])
        if (not p.is_absolute() or self.root not in p.parents or p.resolve()!=p
                or type(pin["bytes"]) is not int or not 0<pin["bytes"]<4_000_000):
            raise ValueError("waveform evidence path or extent outside the pinned library")
        return p

    def _read(self,pin):
        return _body(self._path(pin),pin["sha256"],pin["bytes"])

    def members(self,theta,lookup=EXACT_ANGLE):
        return self._eligible[angle_node(theta,lookup,nodes=ARCHIVED_NODES)]

    def _shard_records(self,pin,include_native):
        import io
        import zipfile
        streams=("current_1ps.f64le","induced_current.f64le")
        with zipfile.ZipFile(io.BytesIO(self._read(pin))) as archive:
            kind=archive.namelist()
            if len(kind)!=len(set(kind)) or set(kind)-{"events.jsonl",*streams}:
                raise ValueError("wrong bounded waveform ZIP member set")
            rows=[json.loads(line) for line in archive.read("events.jsonl").splitlines()]
            if [r["event_id"] for r in rows]!=pin["events"]:
                raise ValueError("waveform archive order differs")
            payload={s:archive.read(s) if s in kind else b"" for s in streams if include_native or s==streams[0]}
            for key in streams:
                if key in kind and not 0<archive.getinfo(key).file_size<4_000_000:
                    raise ValueError("invalid expanded stream size")
            offsets={s:0 for s in streams}
            for row in rows:
                name=row["event_id"]
                status=self._status[name]
                if (row["status"]!=status or row["driver"]["status"]!=status
                        or row["is_zero"]!=(status=="TRUE_ZERO_PRIMARY")
                        or row["admissible_for_downstream"]!=(status in ADMITTED_STATES)):
                    raise ValueError("waveform row relabeled across the admission boundary")
                if status=="NATIVE_TYPED_STOP_14" and (row.get("waveform") is not None
                        or row["driver"].get("waveform") is not None or row.get("native_status_code")!=14):
                    raise ValueError("typed stop cannot carry waveform data")
                result={}
                for key,nbytes in zip(streams,(24,32)):
                    p=row["streams"][key]
                    start=offsets[key]
                    length=p["bytes"]
                    if (p["offset_B"]!=start or type(length) is not int or length<0
                            or length%nbytes or bool(length)!=(status=="COMPLETE")):
                        raise ValueError("invalid waveform offset/shape/admission")
                    offsets[key]+=length
                    if key in payload:
                        body=payload[key][start:start+length]
                        if len(body)!=length or hashlib.sha256(body).hexdigest()!=p["sha256"]:
                            raise ValueError("waveform byte pin mismatch "+name)
                        result[key]=body
                yield row,result[streams[0]],result.get(streams[1])
            for key,size in offsets.items():
                if size!=(archive.getinfo(key).file_size if key in kind else 0):
                    raise ValueError("unchecked waveform stream tail")

    def read(self,theta,member,lookup=EXACT_ANGLE,include_native=False):
        node=angle_node(theta,lookup,nodes=ARCHIVED_NODES)
        if member not in self._status or not member.startswith("th{:02d}_".format(node)):
            raise KeyError("exact angle and member identity required")
        if self._status[member] not in ADMITTED_STATES:
            raise IneligiblePrompt(self._status[member]+" "+member)
        return next(row for row in self._shard_records(self._shard[member],include_native)
                    if row[0]["event_id"]==member)

    def rows(self,theta,include_native=False,verify_rejected=False):
        """Yield admitted records in numeric ID order; optionally audit rejected bytes."""
        node=angle_node(theta,nodes=ARCHIVED_NODES)
        block=sorted(self._angles[node],key=lambda p:p["events"][0])
        seen=[]
        for shard in block:
            for item in self._shard_records(shard,include_native):
                if item[0]["admissible_for_downstream"]:
                    seen.append(item[0]["event_id"])
                    yield item
                elif verify_rejected:
                    yield item
        if tuple(seen)!=self._eligible[node]:
            raise ValueError("waveform shard iteration order differs from exact donor roster")


def verify_oblique_manifest(source,base=BASE):
    return ObliquePromptLibrary(base=base,binding=source).proof


def _electrode_value(value):
    return _text(value) if isinstance(value, str) else _nonnegative(value)


class PortableAvalancheSource(_Record):
    """Path-independent typed binding to one exact cell in a portable library."""

    __slots__ = ("index_name", "index_sha256", "cell_id", "angle_deg", "gap_m",
                 "voltage_V", "reference_weighting_field_per_m", "bottom", "top",
                 "gas_composition", "temperature_K", "pressure_Pa", "magnetic_field_T",
                 "field_model", "phase_scope", "train_runtime_count")
    _fields = dict(index_name=_text, index_sha256=_hex_digest, cell_id=_text,
                   angle_deg=_nonnegative, gap_m=_positive, voltage_V=_positive,
                   reference_weighting_field_per_m=_positive, bottom=_map(_electrode_value),
                   top=_map(_electrode_value), gas_composition=_map(_positive),
                   temperature_K=_positive, pressure_Pa=_positive, magnetic_field_T=_vector(3),
                   field_model=_text, phase_scope=_text, train_runtime_count=_nat)

    def _check(self):
        if self.angle_deg>45.:
            raise ValueError("EXTRAPOLATION_REJECTED: portable angle outside 0..45 degrees")
        if (Path(self.index_name).name != self.index_name or self.index_name in (".", "..")
                or "\\" in self.index_name or ":" in self.index_name
                or self.train_runtime_count < 1
                or self.phase_scope not in ("electron_clear_prompt_signal_only", "full_ion_drift")):
            raise ValueError("invalid portable library cell binding")
        if abs(math.fsum(self.gas_composition.values()) - 1.) > 2.e-15:
            raise ValueError("invalid portable library gas mixture")
        for plate in (self.bottom, self.top):
            if (set(plate) != {"kind", "thickness_m", "er"}
                    or plate["kind"] not in ("resistive_plate", "metal_dirichlet")
                    or type(plate["er"]) is not float or plate["er"] <= 0.
                    or type(plate["thickness_m"]) is not float or plate["thickness_m"] < 0.
                    or (plate["thickness_m"] == 0.) != (plate["kind"] == "metal_dirichlet")):
                raise ValueError("invalid exact electrode boundary")
        e_ref = 1. / (self.gap_m + self.bottom["thickness_m"] / self.bottom["er"]
                      + self.top["thickness_m"] / self.top["er"])
        if e_ref != self.reference_weighting_field_per_m:
            raise ValueError("portable weighting field does not equal the library definition")


class PortableAvalancheLibrary:
    def __init__(self, reader, interval_transform):
        self.reader = reader
        self._transform = interval_transform
        self.index_path = reader.root / Path(reader.pin["path"]).name

    def contract(self, cell_id):
        src = self.reader.cells[cell_id]
        for key, expected in (
                ("source_units", "A"),
                ("source_representation", "single_gap_planar_induced_current"),
                ("embedded_response", "single_gap_reference_weight_only_no_mtl_no_electronics"),
                ("source_axis", "local_gap_normal_preserve_frozen_electron_direction"),
                ("fold", "train")):
            if src[key] != expected:
                raise ValueError("unsupported source contract: " + key)
        return PortableAvalancheSource(
            index_name=self.index_path.name, index_sha256=self.reader.pin["sha256"],
            cell_id=cell_id, angle_deg=src["angles_deg"][0], gap_m=src["gap_m"],
            voltage_V=src["runtime_voltage_nodes_V"][0],
            reference_weighting_field_per_m=src["reference_weighting_field_per_m"],
            bottom=src["bottom_electrode"], top=src["top_electrode"],
            gas_composition=src["gas_composition"], temperature_K=src["temperature_K"],
            pressure_Pa=src["pressure_Pa"], magnetic_field_T=src["magnetic_field_T"],
            field_model=src["field_model"], phase_scope=src["phase_scope"],
            train_runtime_count=src["train_runtime_count"])

    def waveform_spectrum(self, np, cell_id, event_id, nodes, *, max_support_s):
        contract = self.contract(cell_id)
        src = self.reader.select(cell_id, contract.voltage_V, contract.angle_deg)
        row, raw = self.reader.waveform(cell_id, event_id, contract.voltage_V, contract.angle_deg)
        values = self._transform(np, src, raw, row, nodes, timestamp="midgap",
                                 max_support_s=max_support_s)
        return row, values


def avalanche_v3_library(index_path, *, expected_sha256=None):
    """Open the actual portable AvalancheLibraryReader; do not read rejected waveforms."""
    import sys

    provider = Path(__file__).resolve().parent.parent / "avalanche_3d_v3"
    # An import via source_contract is also usable without going through launch.py.
    sys.path.insert(0, str(provider))
    try:
        import library_reader
    finally:
        sys.path.pop(0)
    if Path(library_reader.__file__).resolve() != provider / "library_reader.py":
        raise ValueError("portable library reader resolved outside this release")
    reader = library_reader.AvalancheLibraryReader(index_path, expected_sha256)
    return PortableAvalancheLibrary(reader, library_reader.contour_current)


def _gas_species(composition):
    # The producer records the chemical formula; the established detector
    # presets use the conventional refrigerant name for the same isomer.
    result = {}
    for name, proportion in composition.items():
        species = "R134a" if name == "C2H2F4" else name
        if species in result:
            raise ValueError("duplicate gas species after applying the C2H2F4/R134a alias")
        result[species] = proportion
    return result


def _portable_gap_reasons(config, source):
    geo, op = config.geometry, config.operating
    tags = []
    if (_gas_species(op.gas_composition) != _gas_species(source.gas_composition)
            or op.temperature_K != source.temperature_K
            or op.pressure_Pa != source.pressure_Pa or op.magnetic_field_T != source.magnetic_field_T
            or op.field_model != source.field_model):
        tags.append("gas_temperature_pressure_and_field_model")
    if not geo.gap_ids:
        tags.append("detector_has_no_gas_gaps")
    layers = geo.bulk_layers
    for i, layer in enumerate(layers):
        gap = layer.gap_id
        if gap is None:
            continue
        if layer.thickness_m != source.gap_m:
            tags.append("gap:" + gap + ":source_gap_thickness")
        if abs(op.gap_field_by_id[gap]) != source.voltage_V / source.gap_m:
            tags.append("gap:" + gap + ":source_gap_voltage")
        # The library polarity is defined on a single gap. Exchange the two
        # boundaries wherever the stack's physical drift direction reverses.
        plates = ((source.bottom, source.top) if op.gap_field_by_id[gap] > 0.
                  else (source.top, source.bottom))
        for plate, j in zip(plates, (i - 1, i + 1)):
            if (j < 0 or j >= len(layers) or plate["kind"] != "resistive_plate"
                    or layers[j].kind != "glass" or layers[j].thickness_m != plate["thickness_m"]
                    or geo.materials[layers[j].material_id].er != plate["er"]):
                tags.append("gap:" + gap + ":source_electrode_boundary")
                break
    return tags



def _source_mismatches(config, source, tags, portable):
    """Describe only rejected contract checks, in the same physical orientation."""
    geo, op = config.geometry, config.operating
    tags=set(tags)
    result=[]

    def difference(field, source_value, target_value, **where):
        if source_value != target_value:
            result.append(dict(field=field,source=source_value,target=target_value,**where))

    if tags & {"gas_temperature_pressure_and_field_model",
               "frozen_gas_temperature_pressure_and_field_model"}:
        source_gas, target_gas = dict(source.gas_composition), dict(op.gas_composition)
        if not portable or _gas_species(source_gas) != _gas_species(target_gas):
            difference("gas_composition",source_gas,target_gas)
        for field in ("temperature_K","pressure_Pa","magnetic_field_T","field_model"):
            difference(field,getattr(source,field),getattr(op,field))
    if tags & {"detector_has_no_gas_gaps","frozen_single_gap_avalanche_source"}:
        difference("has_gas_gap",True,False)
    for i, layer in enumerate(geo.bulk_layers):
        gap=layer.gap_id
        if gap is None:
            continue
        prefix="gap:"+gap+":"
        field=op.gap_field_by_id[gap]
        if prefix+("source_gap_thickness" if portable else "frozen_gap_thickness") in tags:
            difference("gap_m",source.gap_m,layer.thickness_m,gap_id=gap)
        if prefix+("source_gap_voltage" if portable else "supported_runtime_gap_voltage_node") in tags:
            voltages=(source.voltage_V,) if portable else source.runtime_voltage_nodes_V
            expected=[v/source.gap_m for v in voltages]
            difference("gap_field_abs_V_m",expected[0] if len(expected)==1 else expected,abs(field),gap_id=gap)
        if prefix+("source_electrode_boundary" if portable else "frozen_space_charge_dielectric_boundary") not in tags:
            continue
        if portable:
            plates=(("bottom_electrode",source.bottom),("top_electrode",source.top))
            if field < 0.:
                plates=plates[::-1]
        else:
            plate=dict(kind="resistive_plate",thickness_m=source.glass_m,er=source.glass_er)
            plates=(("bottom_electrode",plate),("top_electrode",plate))
        for (name, plate), j, side in zip(plates,(i-1,i+1),("bottom","top")):
            adjacent=geo.bulk_layers[j] if 0<=j<len(geo.bulk_layers) else None
            target=dict(kind=None,thickness_m=None,er=None)
            if adjacent is not None:
                kind="resistive_plate" if adjacent.kind=="glass" else adjacent.kind
                target=dict(kind=kind,thickness_m=adjacent.thickness_m,
                            er=geo.materials[adjacent.material_id].er)
                if kind==plate["kind"] and adjacent.kind!="glass":
                    difference(name+".target_layer_kind","glass",adjacent.kind,gap_id=gap,target_side=side,
                               comparison="required_target_vs_actual")
            for key in ("kind","thickness_m","er"):
                difference(name+"."+key,plate[key],target[key],gap_id=gap,target_side=side)
    if "frozen_weighting_field_normalization" in tags:
        difference("reference_weighting_field_per_m",source.reference_weighting_field_per_m,E_LIB)
    return result


def _verify_portable_source(contract, library):
    if library is None or library.contract(contract.cell_id) != contract:
        raise ValueError("explicit portable library does not match the typed source binding")
    return dict(index_sha256=contract.index_sha256, cell_id=contract.cell_id,
                runtime_train_count=contract.train_runtime_count, holdout_waveform_reads=0)
