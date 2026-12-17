"""Immutable public configuration for the isolated one-gap avalanche engine."""
import csv
import hashlib
import json
import math
from pathlib import Path
import re


CONFIG_SCHEMA = "AVALANCHE_3D_V3_CONFIG_V1"
DEFAULT_COMPOSITION = (("C2H2F4",.9),("SF6",.05),("iC4H10",.05))
MODES = ("prompt_electron_clear","full_ion_drift")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def canonical_bytes(value):
    return (json.dumps(value, sort_keys=True, separators=(",",":"), allow_nan=False)+"\n").encode("ascii")


def digest(value):
    return hashlib.sha256(canonical_bytes(value)).hexdigest()


def number(value, label, low=0., *, inclusive=False):
    require(type(value) in (float,int) and math.isfinite(value) and
            (value >= low if inclusive else value > low), "Invalid "+label)
    return float(value)


def count(value, label, low, high=None):
    require(type(value) is int and value >= low and (high is None or value <= high), "Invalid "+label)
    return value


def _convert(value):
    if isinstance(value, _Spec):
        return value.to_dict()
    if isinstance(value, tuple):
        return [_convert(x) for x in value]
    return value


def sha256_text(value):
    require(isinstance(value,str) and re.fullmatch(r"[0-9a-f]{64}",value), "Expected a SHA256")
    return value


def absolute_text(value):
    require(isinstance(value,str) and Path(value).is_absolute() and ".." not in Path(value).parts,
            "Expected an absolute input directory")
    return value


class _Spec:
    __slots__ = ()

    def __setattr__(self, name, value):
        raise AttributeError("Avalanche configuration is immutable")

    def __delattr__(self, name):
        raise AttributeError("Avalanche configuration is immutable")

    def _initialize(self, *values):
        fields=type(self).__slots__
        if len(fields)!=len(values) or any(hasattr(self,key) for key in fields):
            raise AttributeError("Cannot reset an immutable avalanche configuration")
        for name,value in zip(fields,values):
            object.__setattr__(self,name,value)

    def to_dict(self):
        return {name:_convert(getattr(self,name)) for name in type(self).__slots__}

    @property
    def sha256(self):
        return digest(self.to_dict())

    def __eq__(self, other):
        return type(self) is type(other) and self.to_dict()==other.to_dict()

    def __hash__(self):
        return hash(self.sha256)


class ElectrodeSpec(_Spec):
    __slots__ = ("kind","thickness_m","er")

    def __init__(self, kind, thickness_m, er):
        require(kind in ("resistive_plate","metal_dirichlet"), "Unsupported electrode boundary")
        thickness = number(thickness_m,"electrode thickness",inclusive=True)
        eps = number(er,"relative permittivity")
        require(thickness == 0. if kind=="metal_dirichlet" else thickness > 0.,
                "Direct metal has zero thickness; a resistive plate has positive thickness")
        require(eps == 1. if kind=="metal_dirichlet" else eps >= 1.,
                "Metal has canonical er=1; dielectric permittivity must be at least 1")
        self._initialize(kind,thickness,eps)


class GapGeometrySpec(_Spec):
    __slots__ = ("gap_m","bottom","top")

    def __init__(self, gap_m, bottom, top):
        require(isinstance(bottom, ElectrodeSpec) and isinstance(top, ElectrodeSpec),
                "Bottom and top electrodes must be explicit")
        self._initialize(number(gap_m,"gap thickness"),bottom,top)

    @property
    def reference_weighting_field_per_m(self):
        return 1./(self.gap_m+self.bottom.thickness_m/self.bottom.er+self.top.thickness_m/self.top.er)

    @property
    def E_ref(self):
        return self.reference_weighting_field_per_m


class GridSpec(_Spec):
    __slots__ = ("nx","ny","nz","lx_m","ly_m")

    def __init__(self, nx, ny, nz, lx_m, ly_m):
        nx,ny,nz=count(nx,"nx",4,256),count(ny,"ny",4,256),count(nz,"nz",4,512)
        require(nx*ny*(nz+1) <= 4*1024*1024, "Native Field3D node budget exceeded")
        self._initialize(nx,ny,nz,number(lx_m,"Lx"),number(ly_m,"Ly"))


class GasSpec(_Spec):
    __slots__ = ("composition","temperature_K","pressure_Torr","collision_dir","collision_manifest_sha256",
                 "penning_probability","penning_source_version")

    def __init__(self, composition=DEFAULT_COMPOSITION, temperature_K=293.15, pressure_Torr=760.,
                 collision_dir=None, collision_manifest_sha256=None,
                 penning_probability=None, penning_source_version=None):
        if penning_probability is not None or penning_source_version is not None:
            require(number(penning_probability,"Penning probability",inclusive=True)<=1.
                    and isinstance(penning_source_version,str) and penning_source_version.strip(),
                    "Penning metadata needs a probability and source version")
        mixture = tuple((name,number(fraction,"gas mole fraction")) for name,fraction in composition)
        require(1<=len(mixture)<=6 and all(isinstance(n,str) and re.fullmatch(r"[A-Za-z0-9+_.-]{1,32}",n)
                                               for n,_ in mixture)
                and len({v[0] for v in mixture})==len(mixture)
                and abs(math.fsum(x[1] for x in mixture)-1.) <= 1.e-12, "Invalid gas composition")
        require((collision_dir is None)==(collision_manifest_sha256 is None), "Bind both collision path and SHA")
        if collision_dir is not None:
            absolute_text(collision_dir)
            sha256_text(collision_manifest_sha256)
        self._initialize(mixture,number(temperature_K,"gas temperature"),number(pressure_Torr,"gas pressure"),
                         collision_dir,collision_manifest_sha256,penning_probability,penning_source_version)

    def to_dict(self):
        return {k:v for k,v in super().to_dict().items()
                if not (k.startswith("penning_") and v is None)}

    def heed_dict(self):
        return {k:_convert(getattr(self,k)) for k in ("composition","temperature_K","pressure_Torr")}

    def verify_collision_binding(self, path=None, expected_sha=None):
        """Check the declared gas against the signed native collision catalogue."""
        path=Path(absolute_text(path or self.collision_dir))
        expected_sha=sha256_text(expected_sha or self.collision_manifest_sha256)
        source=path/"MANIFEST31.json"
        payload=source.read_bytes()
        require(hashlib.sha256(payload).hexdigest()==expected_sha,"Frozen collision manifest mismatch")
        document=json.loads(payload.decode("utf-8"))

        def signed_table(name):
            rows=[item for item in document["files"] if Path(item["path"]).name==name]
            require(len(rows)==1,"Collision catalogue does not uniquely bind "+name)
            raw=(path/name).read_bytes()
            ref=rows[0]
            require(len(raw)==ref["bytes"] and hashlib.sha256(raw).hexdigest()==ref.get("SHA256",ref.get("sha256")),
                    "Collision gas table byte pin mismatch for "+name)
            return raw.decode("ascii").splitlines()

        meta=dict(line.split("\t",1) for line in signed_table("meta.tsv"))
        require(float(meta["temperature_K"]) == self.temperature_K and float(meta["pressure_Torr"]) == self.pressure_Torr,
                "TrackHeed temperature/pressure differ from native collision data")
        species={row["name"]:float(row["fraction"])
                 for row in csv.DictReader(signed_table("gases.tsv"),delimiter="\t")}
        require(set(species)==set(name for name,_ in self.composition) and
                all(abs(species[name]-fraction) <= 2.e-15 for name,fraction in self.composition),
                "TrackHeed mixture differs from the signed collision table")
        return path, expected_sha, document


class SweepGridSpec(_Spec):
    __slots__ = ("voltage_nodes_V","angle_nodes_deg","events_per_cell")

    def __init__(self, voltage_nodes_V, angle_nodes_deg, events_per_cell):
        voltages=tuple(number(v,"voltage node") for v in voltage_nodes_V)
        angles=tuple(number(q,"angle node",inclusive=True) for q in angle_nodes_deg)
        require(voltages and voltages==tuple(sorted(set(voltages))), "Voltage nodes must increase strictly")
        require(angles and angles[-1]<90. and angles==tuple(sorted(set(angles))),
                "Angle nodes must increase strictly in [0,90) degrees")
        self._initialize(voltages,angles,count(events_per_cell,"events per cell",1))


class RunPolicySpec(_Spec):
    __slots__ = ("run_mode","post_clear_ion_s","max_time_s","checkpoint_events","lateral_guard_m",
                 "rep_cap","live_electron_cap")

    def __init__(self, run_mode="prompt_electron_clear", post_clear_ion_s=10.e-12, max_time_s=5.e-9,
                 checkpoint_events=10, lateral_guard_m=200.e-6, rep_cap=1024, live_electron_cap=50000000):
        require(run_mode in MODES,"Unknown avalanche run mode")
        tail=number(post_clear_ion_s,"post-clear ion time",inclusive=True)
        end=number(max_time_s,"maximum time")
        require((0.<=tail<end) if run_mode==MODES[0] else tail==0.,
                "Prompt window must fit within max_time; full ion drift has no post-clear stop")
        self._initialize(run_mode,tail,end,count(checkpoint_events,"checkpoint events",1),
                         number(lateral_guard_m,"lateral guard",inclusive=True),
                         count(rep_cap,"rep_cap",2,65536),
                         count(live_electron_cap,"live_electron_cap",0,2**53))

    def to_dict(self):
        result=super().to_dict()
        for k,v in (("rep_cap",1024),("live_electron_cap",50000000)):
            if result[k]==v:
                del result[k]  # retain the v2 default config hash
        return result

    @property
    def phase_scope(self):
        return "electron_clear_prompt_signal_only" if self.run_mode==MODES[0] else "full_ion_drift"


class AvalancheLibraryConfig(_Spec):
    __slots__ = ("name","geometry","grid","gas","sweep","run")

    def __init__(self, name,geometry,grid,gas,sweep,run):
        require(isinstance(name,str) and re.fullmatch(r"[A-Za-z0-9_-]+",name) is not None, "Invalid config name")
        for value,cls in zip((geometry,grid,gas,sweep,run),
                             (GapGeometrySpec,GridSpec,GasSpec,SweepGridSpec,RunPolicySpec)):
            require(isinstance(value,cls),"Invalid typed "+cls.__name__)
        require(check_box(geometry.gap_m,sweep.angle_nodes_deg[-1],grid,run.lateral_guard_m)["qualified"],
                "Transverse box is too narrow for the centred track and declared guard")
        self._initialize(name,geometry,grid,gas,sweep,run)

    def to_dict(self):
        return dict(super().to_dict(), schema=CONFIG_SCHEMA)

    @classmethod
    def from_dict(cls, raw):
        data=dict(raw)
        require(data.pop("schema",CONFIG_SCHEMA)==CONFIG_SCHEMA, "Unknown avalanche config schema")
        geometry=dict(data["geometry"])
        for k in ("bottom","top"):
            geometry[k]=ElectrodeSpec(**geometry[k])
        data["geometry"]=GapGeometrySpec(**geometry)
        for key,parse in (("grid",GridSpec),("gas",GasSpec),("sweep",SweepGridSpec),("run",RunPolicySpec)):
            data[key]=parse(**data[key])
        return cls(**data)

    def native_dict(self, voltage_V, collision_dir=None, collision_manifest_sha256=None, *,
                    ion_scenario=None, axial_interpolation=None):
        require(type(voltage_V) in (float,int) and voltage_V in self.sweep.voltage_nodes_V,
                "Voltage not in the configured exact sweep")
        require((collision_dir is None)==(collision_manifest_sha256 is None),
                "A collision override requires both path and SHA")
        path=absolute_text(collision_dir or self.gas.collision_dir)
        sha=sha256_text(collision_manifest_sha256 or self.gas.collision_manifest_sha256)
        def native_electrode(e):
            return dict(e.to_dict(),kind="resistive" if e.kind=="resistive_plate" else e.kind)
        data=dict(nx=self.grid.nx, ny=self.grid.ny, nz=self.grid.nz,
                  Lx_m=self.grid.lx_m,Ly_m=self.grid.ly_m,gap_m=self.geometry.gap_m,
                  voltage_V=float(voltage_V),bottom=native_electrode(self.geometry.bottom),top=native_electrode(self.geometry.top),
                  collision_dir=path,collision_manifest_sha256=sha,
                  run_mode=self.run.run_mode,post_clear_ion_s=self.run.post_clear_ion_s,
                  max_time_s=self.run.max_time_s,rep_cap=self.run.rep_cap,
                  live_electron_cap=self.run.live_electron_cap)
        if ion_scenario is not None:
            data["ion_scenario"]=ion_scenario
        if axial_interpolation is not None:
            data["axial_interpolation"]=axial_interpolation
        return data


def box_requirements(gap_m, theta_max_deg, lateral_guard_m=200.e-6):
    gap_m=number(gap_m,"gap thickness")
    theta=number(theta_max_deg,"largest angle",inclusive=True)
    guard=number(lateral_guard_m,"lateral guard",inclusive=True)
    require(theta < 90., "Largest angle must be below 90 degrees")
    track_x=gap_m*math.tan(math.radians(theta))
    return dict(track_transverse_span_x_m=track_x,minimum_lx_m=track_x+2.*guard,minimum_ly_m=2.*guard,
                lateral_guard_m=guard,theta_max_deg=theta)


def check_box(gap_m, theta_max_deg, grid, lateral_guard_m=200.e-6):
    bounds=box_requirements(gap_m,theta_max_deg,lateral_guard_m)
    bounds.update(configured_lx_m=grid.lx_m,configured_ly_m=grid.ly_m,
                  edge_clearance_x_m=(grid.lx_m-bounds["track_transverse_span_x_m"])/2.,
                  edge_clearance_y_m=grid.ly_m/2.,
                  qualified=grid.lx_m+2.e-18>=bounds["minimum_lx_m"] and
                            grid.ly_m+2.e-18>=bounds["minimum_ly_m"],
                  scope="Geometric track clearance. TrackHeed delta rays still get individual spatial admission.")
    return bounds


def recommend_grid(gap_m, theta_max_deg, lateral_guard_m=200.e-6, hx_m=.0004/48,
                   hy_m=.0004/48, hz_m=.00015/96, xy_multiple=8):
    bounds=box_requirements(gap_m,theta_max_deg,lateral_guard_m)
    hx,hy,hz=[number(x,"grid spacing") for x in (hx_m,hy_m,hz_m)]
    multiple=count(xy_multiple,"xy alignment",1,64)
    intervals=lambda width,h:max(multiple,math.ceil(width/(h*multiple)-1.e-13)*multiple)
    nx,ny=intervals(bounds["minimum_lx_m"],hx),intervals(bounds["minimum_ly_m"],hy)
    return GridSpec(max(4,nx),max(4,ny),max(4,math.ceil(gap_m/hz-1.e-13)),
                    max(4,nx)*hx,max(4,ny)*hy)


def load_config(path):
    def no_duplicate(pairs):
        data=dict(pairs)
        require(len(data)==len(pairs),"Duplicate config key")
        return data
    return AvalancheLibraryConfig.from_dict(json.loads(Path(path).read_bytes().decode("utf-8"),
                                                        object_pairs_hook=no_duplicate))


def preset(name, voltages=None, angles=None, events=None):
    glass=ElectrodeSpec("resistive_plate",570.e-6,5.5)
    tall=ElectrodeSpec("resistive_plate",1100.e-6,5.5)
    mixed=ElectrodeSpec("resistive_plate",1100.e-6,4.8)
    metal=ElectrodeSpec("metal_dirichlet",0.,1.)
    bakelite=ElectrodeSpec("resistive_plate",1000.e-6,4.8)
    specifications={
        "itof_150um_symmetric_oblique": (150.e-6,glass,glass,96,(1800.,1900.),(0.,20.)),
        "asymmetric_glass_mrpc": (150.e-6,glass,tall,96,(1900.,),(0.,)),
        "asymmetric_epsilon_glass_mrpc": (150.e-6,glass,mixed,96,(1900.,),(0.,)),
        "single_gap_metal_bakelite_rpc": (250.e-6,metal,bakelite,160,(1900.,),(20.,)),
        "single_gap_double_metal_rpc": (250.e-6,metal,metal,160,(1900.,),(0.,)),
        "thick_250um_v_theta_grid": (250.e-6,glass,tall,160,(1800.,1900.),(0.,20.)),
    }
    require(name in specifications,"Unknown avalanche preset: "+str(name))
    gap,bottom,top,nz,default_v,default_t=specifications[name]
    geometry=GapGeometrySpec(gap,bottom,top)
    sweep=SweepGridSpec(default_v if voltages is None else voltages,default_t if angles is None else angles,
                        10 if events is None else events)
    run=RunPolicySpec()
    minimum=recommend_grid(gap,sweep.angle_nodes_deg[-1],run.lateral_guard_m)
    grid=GridSpec(max(72,minimum.nx),max(48,minimum.ny),nz,
                  max(.0006,minimum.lx_m),max(.0004,minimum.ly_m))
    gas=GasSpec()
    return AvalancheLibraryConfig(name,geometry,grid,gas,sweep,run)
