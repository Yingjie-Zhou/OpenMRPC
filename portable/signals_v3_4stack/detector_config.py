"""Immutable SI inputs and canonical, layered identities for the RPC signal stack."""

from collections.abc import Mapping
import hashlib
import json
import math
from types import MappingProxyType


_TYPES = {}
_TAGS = frozenset(("$type","$f64"))
SCHEMA_VERSION = 1


def _real(x):
    if type(x) not in (int,float) or not math.isfinite(x):
        raise ValueError("expected a finite binary64-compatible number")
    return float(x)


def _positive(x):
    x = _real(x)
    if x <= 0.:
        raise ValueError("number must be positive")
    return x


def _nonnegative(x):
    x = _real(x)
    if x < 0.:
        raise ValueError("number must be nonnegative")
    return x


def _integer(x):
    if type(x) is not int or x < 0:
        raise ValueError("expected a nonnegative integer")
    return x


def _text(x):
    if type(x) is not str or not x or x != x.strip():
        raise ValueError("expected a nonempty identifier")
    return x


def _bool(x):
    if type(x) is not bool:
        raise ValueError("expected a boolean")
    return x


def _enum(*names):
    def check(value):
        if value not in names:
            raise ValueError("expected one of {}".format(names))
        return value
    return check


def _optional(converter):
    return lambda x: None if x is None else converter(x)


def _instance(cls):
    def check(value):
        if type(value) is not cls:
            raise ValueError("expected {}".format(cls.__name__))
        return value
    return check


def _seq(converter):
    def check(values):
        if not isinstance(values,(tuple,list)):
            raise ValueError("expected an ordered list")
        return tuple(converter(x) for x in values)
    return check


def _vector(n,converter=_real):
    def check(values):
        out = _seq(converter)(values)
        if len(out)!=n:
            raise ValueError("expected {} coordinates".format(n))
        return out
    return check


def _map(converter):
    def check(values):
        if not isinstance(values,Mapping):
            raise ValueError("expected a named mapping")
        return {_text(k):converter(v) for k,v in values.items()}
    return check


def _freeze(value):
    if value is None or type(value) in (str,bool,int):
        return value
    if type(value) is float:
        return _real(value)
    if isinstance(value,_Record):
        return value
    if isinstance(value,Mapping):
        if _TAGS & set(value):
            raise ValueError("reserved JSON tag in mapping")
        return MappingProxyType({_text(k):_freeze(v) for k,v in value.items()})
    if isinstance(value,(list,tuple)):
        return tuple(_freeze(x) for x in value)
    raise ValueError("unsupported configuration value type")


def _encode(v):
    if isinstance(v,_Record):
        fields={k:_encode(getattr(v,k)) for k in v.__slots__}
        if isinstance(v,DetectorGeometry) and v.glass_length_m is None:
            del fields["glass_length_m"]
        if isinstance(v,FrontendSpec) and v.model=="lu_nino":
            for k in ("model","diagnostic_only","low_charge_below_200fC_uncalibrated"):
                del fields[k]  # canonical v2 wire
        return {"$type":type(v).__name__,"fields":fields}
    if type(v) is float:
        return {"$f64":v.hex()}
    if isinstance(v,Mapping):
        return {k:_encode(x) for k,x in v.items()}
    if isinstance(v,(list,tuple)):
        return [_encode(x) for x in v]
    return v


def _decode(v):
    if isinstance(v,list):
        return tuple(_decode(x) for x in v)
    if not isinstance(v,dict):
        return v
    if "$f64" in v:
        if set(v)!={"$f64"} or type(v["$f64"]) is not str:
            raise ValueError("invalid binary64 tag")
        try:
            value=float.fromhex(v["$f64"])
        except (OverflowError,ValueError) as exc:
            raise ValueError("invalid binary64 value") from exc
        if not math.isfinite(value) or value.hex()!=v["$f64"]:
            raise ValueError("float must have canonical finite binary64 encoding")
        return value
    if "$type" in v:
        if (set(v)!={"$type","fields"} or type(v["$type"]) is not str
                or v["$type"] not in _TYPES or type(v["fields"]) is not dict):
            raise ValueError("unrecognized configuration type")
        cls=_TYPES[v["$type"]]
        keys=set(cls.__slots__)
        if cls is DetectorGeometry and "glass_length_m" not in v["fields"]:
            keys.remove("glass_length_m")
        if cls is FrontendSpec and "model" not in v["fields"]:
            keys.difference_update(("model","diagnostic_only","low_charge_below_200fC_uncalibrated"))
        if set(v["fields"])!=keys:
            raise ValueError("missing or unknown fields for {}".format(v["$type"]))
        return cls(**{k:_decode(x) for k,x in v["fields"].items()})
    return {k:_decode(x) for k,x in v.items()}


def _json(v):
    return json.dumps(v,sort_keys=True,separators=(",",":"),ensure_ascii=True,allow_nan=False)


def _pairs(pairs):
    out={}
    for k,v in pairs:
        if k in out:
            raise ValueError("duplicate JSON key: "+k)
        out[k]=v
    return out


def _untyped(number):
    raise ValueError("binary64 fields require the canonical float tag: "+number)


def _sha(value):
    return hashlib.sha256(_json(_encode(value)).encode("ascii")).hexdigest()


class _Record:
    """Immutable keyword record. Each subclass explicitly declares its fields."""
    __slots__=()
    _fields={}
    _defaults={}

    def __init_subclass__(cls):
        super().__init_subclass__()
        if cls.__name__ in _TYPES or set(cls.__slots__)!=set(cls._fields):
            raise TypeError("duplicate or incomplete configuration record")
        _TYPES[cls.__name__]=cls

    def __init__(self, **kwargs):
        unknown=set(kwargs)-set(self.__slots__)
        missing=set(self.__slots__)-set(kwargs)-set(self._defaults)
        if unknown or missing:
            raise TypeError("{} unknown={} missing={}".format(type(self).__name__,sorted(unknown),sorted(missing)))
        for k in self.__slots__:
            raw=kwargs[k] if k in kwargs else self._defaults[k]
            try:
                value=_freeze(self._fields[k](raw))
            except (TypeError,ValueError,OverflowError) as exc:
                raise ValueError("{}.{}: {}".format(type(self).__name__,k,exc)) from exc
            object.__setattr__(self,k,value)
        self._check()

    def _check(self):
        pass

    def __setattr__(self,name,value):
        raise AttributeError("configuration values are immutable")

    def __delattr__(self,name):
        raise AttributeError("configuration values are immutable")

    def with_updates(self, **updates):
        values={k:getattr(self,k) for k in self.__slots__}
        values.update(updates)
        return type(self)(**values)

    def to_dict(self):
        """Return a detached typed JSON object; binary64 values use exact hex."""
        return {"config_schema":SCHEMA_VERSION,"value":_encode(self)}

    def canonical_json(self):
        return _json(self.to_dict())

    def __eq__(self,other):
        return type(self) is type(other) and self.canonical_json()==other.canonical_json()

    @classmethod
    def from_dict(cls,doc):
        import source_contract  # Register the optional source record, with no file IO.
        if (not isinstance(doc,dict) or set(doc)!={"config_schema","value"}
                or type(doc["config_schema"]) is not int or doc["config_schema"]!=SCHEMA_VERSION):
            raise ValueError("unsupported typed configuration schema")
        value=_decode(doc["value"])
        if type(value) is not cls or value.to_dict()!=doc:
            raise ValueError("noncanonical typed configuration or wrong object type")
        return value

    @classmethod
    def from_json(cls,text):
        if type(text) is bytes:
            text=text.decode("utf-8")
        return cls.from_dict(json.loads(text,object_pairs_hook=_pairs,parse_float=_untyped,parse_constant=_untyped))


def _unique(values,name):
    if len(values)!=len(set(values)):
        raise ValueError("duplicate "+name)


def _polygon(v):
    a=_seq(_vector(2))(v)
    if len(a)<3 or len(a)!=len(set(a)):
        raise ValueError("expected unique vertices of a convex outline")
    crosses=[]
    for i,current in enumerate(a):
        following=a[(i+1)%len(a)]
        edge=(following[0]-current[0],following[1]-current[1])
        crosses.extend(edge[0]*(p[1]-current[1])-edge[1]*(p[0]-current[0])
                       for j,p in enumerate(a) if j not in (i,(i+1)%len(a)))
    if not (all(x>0. for x in crosses) or all(x<0. for x in crosses)):
        raise ValueError("outline must be nondegenerate and strictly convex in vertex order")
    return a


class MaterialSpec(_Record):
    __slots__=("id","er","material_model_id","loss_model","loss_definition","frequency_band_hz",
               "sigma_S_m","tan_delta","reference_frequency_hz")
    _fields = dict(id=_text,er=_positive,material_model_id=_text,
                   loss_model=_enum("lossless","conductivity","legacy_fr4_relaxation","v12_glass_debye"),loss_definition=_text,
                   frequency_band_hz=_vector(2,_nonnegative),sigma_S_m=_nonnegative,
                   tan_delta=_nonnegative,reference_frequency_hz=_optional(_positive))
    _defaults=dict(material_model_id="isotropic_dielectric_v1",loss_model="lossless",loss_definition="none",
                   frequency_band_hz=(0.,50.e9),sigma_S_m=0.,tan_delta=0.,reference_frequency_hz=None)

    def _check(self):
        lo,hi=self.frequency_band_hz
        if lo>=hi:
            raise ValueError("material frequency band is empty")
        if self.loss_model=="lossless":
            ok=self.sigma_S_m==0. and self.tan_delta==0. and self.reference_frequency_hz is None
        elif self.loss_model=="conductivity":
            ok=self.tan_delta==0. and self.reference_frequency_hz is None and self.loss_definition!="none"
        else:
            ok=((self.sigma_S_m>0. if self.loss_model=="v12_glass_debye" else self.sigma_S_m==0.)
                and self.tan_delta>0. and self.reference_frequency_hz is not None
                and lo<=self.reference_frequency_hz<=hi and self.loss_definition!="none")
        if not ok:
            raise ValueError("loss terms contradict declared model or count the same mechanism twice")

    @property
    def frequency_range_hz(self):
        return self.frequency_band_hz


class MaterialLibrary(_Record):
    __slots__=("materials",)
    _fields=dict(materials=_map(_instance(MaterialSpec)))

    def _check(self):
        if not self.materials or any(k!=m.id for k,m in self.materials.items()):
            raise ValueError("materials are named by their snapshot IDs")

    def __getitem__(self,key):
        return self.materials[key]

    def with_material(self,material):
        m=_instance(MaterialSpec)(material)
        values=dict(self.materials)
        values[m.id]=m
        return self.with_updates(materials=values)


class BulkLayer(_Record):
    __slots__=("id","material_id","thickness_m","kind","gap_id","normal_y","bias_nodes")
    _fields=dict(id=_text,material_id=_text,thickness_m=_positive,kind=_text,gap_id=_optional(_text),
                 normal_y=_real,bias_nodes=_seq(_text))
    _defaults=dict(gap_id=None,normal_y=1.,bias_nodes=())

    def _check(self):
        if ((self.kind=="gas")!=(self.gap_id is not None) or self.normal_y not in (-1.,1.)
                or len(self.bias_nodes) not in (0,2) or len(set(self.bias_nodes))!=len(self.bias_nodes)):
            raise ValueError("invalid gas identity, local normal or bias-node pair")
        if self.bias_nodes and self.gap_id is None:
            raise ValueError("bias-node pairs apply to gas layers")


class SheetSpec(_Record):
    __slots__=("id","interface_index","sheet_resistance_ohm","bias_node","boundary_model")
    _fields=dict(id=_text,interface_index=_integer,sheet_resistance_ohm=_positive,bias_node=_optional(_text),
                 boundary_model=_enum("floating","fixed_bias","unspecified"))
    _defaults=dict(bias_node=None,boundary_model="unspecified")

    def _check(self):
        if self.boundary_model=="fixed_bias" and self.bias_node is None:
            raise ValueError("a fixed-bias sheet needs a named bias node")


    @property
    def sheet_resistance_ohm_sq(self):
        return self.sheet_resistance_ohm

    @property
    def connection(self):
        return self.bias_node if self.bias_node is not None else self.boundary_model


GraphiteSheetSpec=SheetSpec


class StripArraySpec(_Record):
    __slots__=("id","angle_rad","width_m","pitch_m","count","normal_offset_m","origin_m","index_order")
    _fields=dict(id=_text,angle_rad=_real,width_m=_positive,pitch_m=_positive,count=_integer,
                 normal_offset_m=_real,origin_m=_vector(2),index_order=_seq(_integer))
    _defaults=dict(id="strips",normal_offset_m=0.,origin_m=(0.,0.),index_order=())

    def _check(self):
        if self.count<1 or self.width_m>self.pitch_m:
            raise ValueError("empty strip array or overlapping generated strips")
        if self.index_order and (len(self.index_order)!=self.count or set(self.index_order)!=set(range(self.count))):
            raise ValueError("strip index order must be a permutation")


class PadSpec(_Record):
    __slots__=("id","outline","contact_m")
    _fields=dict(id=_text,outline=_polygon,contact_m=_vector(2))

    def _check(self):
        p=self.contact_m
        v=self.outline
        c=[(v[(i+1)%len(v)][0]-a[0])*(p[1]-a[1])-(v[(i+1)%len(v)][1]-a[1])*(p[0]-a[0])
           for i,a in enumerate(v)]
        if min(c)<0.<max(c):
            raise ValueError("pad contact lies outside its copper polygon")


class PadArraySpec(_Record):
    __slots__=("id","pads")
    _fields=dict(id=_text,pads=_seq(_instance(PadSpec)))
    _defaults=dict(id="pads")

    def _check(self):
        if not self.pads:
            raise ValueError("empty pad array")
        _unique([x.id for x in self.pads],"pad IDs")


def _patterns(cls):
    def check(value):
        if type(value) is cls:
            return (value,)
        return _seq(_instance(cls))(value)
    return check


class ReadoutPlaneSpec(_Record):
    __slots__=("id","interface_index","pattern","strips","pads","reference_node")
    _fields=dict(id=_text,interface_index=_integer,pattern=_enum("strip","solid","pad"),
                 strips=_patterns(StripArraySpec),pads=_patterns(PadArraySpec),
                 reference_node=_optional(_text))
    _defaults=dict(strips=(),pads=(),reference_node=None)

    def _check(self):
        if (self.pattern=="strip")!=bool(self.strips) or (self.pattern=="pad")!=bool(self.pads):
            raise ValueError("plane pattern disagrees with its copper specification")
        _unique([x.id for x in self.strips+self.pads],"pattern IDs")
        _unique([p.id for group in self.pads for p in group.pads],"pad IDs within plane")
        if self.pattern=="solid" and self.reference_node is None:
            raise ValueError("solid reference plane requires an explicit node")


class FixedConnection(_Record):
    __slots__=("terminal_a","terminal_b","kind")
    _fields=dict(terminal_a=_text,terminal_b=_text,kind=_enum("ideal","finite"))
    _defaults=dict(kind="ideal")

    def _check(self):
        if self.terminal_a==self.terminal_b:
            raise ValueError("fixed connection must join two terminals")


class DetectorGeometry(_Record):
    __slots__=("id","materials","bulk_layers","graphite","readout_planes","active_area","readout_outline",
               "mechanical_outline","fixed_connections","dc_boundary_model","glass_length_m")
    _fields=dict(id=_text,materials=_instance(MaterialLibrary),bulk_layers=_seq(_instance(BulkLayer)),
                 graphite=_seq(_instance(SheetSpec)),readout_planes=_seq(_instance(ReadoutPlaneSpec)),
                 active_area=_polygon,readout_outline=_polygon,mechanical_outline=_polygon,
                 fixed_connections=_seq(_instance(FixedConnection)),dc_boundary_model=_text,
                 glass_length_m=_optional(_positive))
    _defaults=dict(id="detector",graphite=(),fixed_connections=(),dc_boundary_model="unspecified",glass_length_m=None)

    def _check(self):
        if not self.bulk_layers or not self.readout_planes:
            raise ValueError("empty physical geometry")
        _unique([x.id for x in self.bulk_layers],"layer IDs")
        _unique([x.id for x in self.graphite+self.readout_planes],"interface object IDs")
        _unique(self.gap_ids,"gas gap IDs")
        if any(l.material_id not in self.materials.materials for l in self.bulk_layers):
            raise ValueError("unbound bulk material")
        if any(p.interface_index>len(self.bulk_layers) for p in self.graphite+self.readout_planes):
            raise ValueError("interface outside the explicit bulk stack")

    @property
    def layers(self):
        return self.bulk_layers

    @property
    def gap_ids(self):
        return tuple(l.gap_id for l in self.bulk_layers if l.gap_id is not None)

    @property
    def geometry_sha(self):
        return _sha(self)


class OperatingPoint(_Record):
    __slots__=("bias_voltage_by_node","gap_field_by_id","gas_composition","temperature_K","pressure_Pa",
               "field_model","magnetic_field_T")
    _fields=dict(bias_voltage_by_node=_map(_real),gap_field_by_id=_map(_real),gas_composition=_map(_nonnegative),
                 temperature_K=_positive,pressure_Pa=_positive,field_model=_text,magnetic_field_T=_vector(3))
    _defaults=dict(bias_voltage_by_node={},field_model="uniform_gap_field_v1",magnetic_field_T=(0.,0.,0.))

    def _check(self):
        if not self.gas_composition or abs(math.fsum(self.gas_composition.values())-1.)>2.e-15:
            raise ValueError("gas molar fractions must sum to one")
        if any(e==0. for e in self.gap_field_by_id.values()):
            raise ValueError("a readout gas gap must have a nonzero signed field")

    def gap_voltage_by_id(self,geometry):
        return MappingProxyType({l.gap_id:self.gap_field_by_id[l.gap_id]*l.thickness_m
                                 for l in geometry.bulk_layers if l.gap_id is not None})

    def validate_for(self,geometry):
        if set(self.gap_field_by_id)!=set(geometry.gap_ids):
            raise ValueError("operating fields must match the physical gap IDs")
        biases=self.bias_voltage_by_node
        for l in geometry.bulk_layers:
            if l.bias_nodes:
                a,b=l.bias_nodes
                if not (a in biases and b in biases):
                    raise ValueError("missing bias voltage for an assigned gap reference")
                attained=self.gap_field_by_id[l.gap_id]*l.thickness_m*l.normal_y
                if not math.isclose(attained,biases[a]-biases[b],rel_tol=1.e-12,abs_tol=1.e-12):
                    raise ValueError("explicit gas field contradicts the gap bias voltage")
        if any(p.bias_node is not None and p.bias_node not in biases for p in geometry.graphite):
            raise ValueError("missing bias voltage for an assigned sheet")


class RigidTransform(_Record):
    __slots__=("rotation","translation_m")
    _fields=dict(rotation=_vector(3,_vector(3)),translation_m=_vector(3))
    _defaults=dict(rotation=((1.,0.,0.),(0.,1.,0.),(0.,0.,1.)),translation_m=(0.,0.,0.))

    def _check(self):
        r=self.rotation
        for i in range(3):
            for j in range(i,3):
                if abs(math.fsum(x*y for x,y in zip(r[i],r[j]))-float(i==j))>1.e-12:
                    raise ValueError("rotation must be orthonormal")
        a,b,c=r
        det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
        if abs(det-1.)>1.e-12:
            raise ValueError("rigid placement must preserve handedness")


class DetectorInstance(_Record):
    __slots__=("id","geometry","rigid_transform","anchor_plane")
    _fields=dict(id=_text,geometry=_instance(DetectorGeometry),rigid_transform=_instance(RigidTransform),
                 anchor_plane=_text)
    _defaults=dict(anchor_plane="stack_center",rigid_transform=RigidTransform())


class ChannelPlan(_Record):
    __slots__=("id","plus_node","minus_node")
    _fields=dict(id=_text,plus_node=_text,minus_node=_text)

    def _check(self):
        if self.plus_node==self.minus_node:
            raise ValueError("observation terminals must be distinct")


class ResistiveTermination(_Record):
    __slots__=("id","node_a","node_b","resistance_ohm")
    _fields=dict(id=_text,node_a=_text,node_b=_text,resistance_ohm=_optional(_positive))

    def _check(self):
        if self.node_a==self.node_b:
            raise ValueError("termination must connect two nodes")


class ReadoutNetwork(_Record):
    __slots__=("reference_node","terminal_bindings","node_order","node_states","channels","terminations",
               "pin_model","lead_model","pin_parameters","lead_parameters","frontend_input_impedance_ohm")
    _fields=dict(reference_node=_text,terminal_bindings=_map(_text),node_order=_seq(_text),
                 node_states=_map(_enum("open","floating","ground","circuit")),
                 channels=_seq(_instance(ChannelPlan)),terminations=_seq(_instance(ResistiveTermination)),
                 pin_model=_text,lead_model=_text,pin_parameters=_map(_freeze),lead_parameters=_map(_freeze),
                 frontend_input_impedance_ohm=_optional(_positive))
    _defaults=dict(node_order=(),node_states={},channels=(),terminations=(),pin_model="ideal_endpoint_v1",
                   lead_model="none",pin_parameters={},lead_parameters={},frontend_input_impedance_ohm=None)

    def _check(self):
        _unique(self.node_order,"circuit node order")
        _unique([x.id for x in self.channels],"observation ID")
        _unique([x.id for x in self.terminations],"termination ID")
        actual={self.reference_node}|set(self.terminal_bindings.values())
        if set(self.node_order)-actual or set(self.node_states)-actual:
            raise ValueError("declared node has no terminal or reference connection")
        if self.reference_node in self.node_states and self.node_states[self.reference_node]!="ground":
            raise ValueError("the reference node cannot be open, floating or a circuit node")
        observed={n for c in self.channels for n in (c.plus_node,c.minus_node)}
        terminated={n for t in self.terminations for n in (t.node_a,t.node_b)}
        if (observed|terminated)-actual:
            raise ValueError("observation or termination refers to an unknown node")

    @property
    def r_match_ohm(self):
        values={x.resistance_ohm for x in self.terminations if x.id.startswith("Rmatch_")}
        if len(values)>1:
            raise ValueError("node-specific terminations have no single R_match value")
        return next(iter(values)) if values else None


class FrontendSpec(_Record):
    """Post-load signal processing. Convenience input aliases convert to SI."""
    __slots__=("model","diagnostic_only","low_charge_below_200fC_uncalibrated","tau_s","threshold_A","noise_A","jitter_s","gm_exponent","noise_gm_exponent","rext_ohm",
               "amp_scale","tot_mode","strip_select","allow_analog_right_touch")
    _fields=dict(model=_enum("lu_nino","usenko2018_u18","itof055_bench_diag"),tau_s=_positive,
                 diagnostic_only=_bool,low_charge_below_200fC_uncalibrated=_bool,threshold_A=_optional(_positive),noise_A=_nonnegative,jitter_s=_nonnegative,
                 gm_exponent=_nonnegative,noise_gm_exponent=_real,rext_ohm=_positive,amp_scale=_positive,
                 tot_mode=_text,strip_select=_enum("max_tot","earliest"),allow_analog_right_touch=_bool)
    _defaults=dict(model="lu_nino",diagnostic_only=False,low_charge_below_200fC_uncalibrated=False,tau_s=.28*1.e-9,threshold_A=18.*1.e-6,noise_A=4.5*1.e-6,jitter_s=6.5*1.e-12,
                   gm_exponent=.5,noise_gm_exponent=.5,rext_ohm=28.,amp_scale=20.,
                   tot_mode="retrigger_union",strip_select="max_tot",allow_analog_right_touch=False)
    _unit_aliases=(("tau_ns","tau_s",1.e-9),("threshold_uA","threshold_A",1.e-6),
                   ("noise_uA","noise_A",1.e-6),("jitter_ps","jitter_s",1.e-12))

    @classmethod
    def _si(cls,kwargs):
        if "charge_gain" in kwargs:
            if "amp_scale" in kwargs:
                raise TypeError("declare only one of charge_gain or amp_scale")
            kwargs["amp_scale"]=kwargs.pop("charge_gain")
        for alias,si,scale in cls._unit_aliases:
            if alias in kwargs:
                if si in kwargs:
                    raise TypeError("declare only one of {} or {}".format(alias,si))
                kwargs[si]=_real(kwargs.pop(alias))*scale
        return kwargs

    def __init__(self,**kwargs):
        kwargs=self._si(kwargs)
        if kwargs.get("model")=="itof055_bench_diag":
            kwargs.setdefault("diagnostic_only",True)
            kwargs.setdefault("low_charge_below_200fC_uncalibrated",True)
        if kwargs.get("model","lu_nino")!="lu_nino":
            # LP2 controls have no meaning for the locked charge-state chain.
            for key,value in self._unity().items():
                kwargs.setdefault(key,value)
        super().__init__(**kwargs)

    @staticmethod
    def _unity():
        return dict(amp_scale=1.,rext_ohm=28.,tau_s=.16e-9,threshold_A=None,
                    noise_A=0.,jitter_s=0.,gm_exponent=0.,noise_gm_exponent=0.,
                    tot_mode="retrigger_union",allow_analog_right_touch=False)

    def _check(self):
        if self.model!="lu_nino" and any(getattr(self,k)!=v for k,v in self._unity().items()):
            raise ValueError("locked unit-gain frontend, use FrontendSpec(model=...)")

        diag=self.model=="itof055_bench_diag"
        if self.diagnostic_only!=diag or self.low_charge_below_200fC_uncalibrated!=diag:
            raise ValueError("inconsistent diagnostic classification")
        if self.model=="lu_nino" and self.threshold_A is None:
            raise ValueError("LP2 needs a positive threshold")

    def with_updates(self,**kwargs):
        if "model" in kwargs and kwargs["model"]!=self.model:
            kwargs.setdefault("strip_select",self.strip_select)
            return type(self)(**kwargs)
        return super().with_updates(**self._si(kwargs))

    @property
    def charge_gain(self):
        return self.amp_scale

    @property
    def tau_ns(self):
        return self.tau_s/1.e-9

    @property
    def threshold_uA(self):
        return None if self.threshold_A is None else self.threshold_A/1.e-6

    @property
    def noise_uA(self):
        return self.noise_A/1.e-6

    @property
    def jitter_ps(self):
        return self.jitter_s/1.e-12

class ReadoutExperiment(_Record):
    __slots__=("instances","network","frontend")
    _fields=dict(instances=_seq(_instance(DetectorInstance)),network=_instance(ReadoutNetwork),
                 frontend=_instance(FrontendSpec))
    _defaults=dict(frontend=FrontendSpec())

    def _check(self):
        if not self.instances:
            raise ValueError("an experiment needs a placed detector")
        _unique([x.id for x in self.instances],"detector instance IDs")


class NumericalPolicy(_Record):
    __slots__=("em_nodes","transverse_box_m","sample_period_s","fft_length","laplace_shift_per_s",
               "metal_residual_rtol","edge_integral_grid_m")
    _fields=dict(em_nodes=_integer,transverse_box_m=_positive,sample_period_s=_positive,fft_length=_integer,
                 laplace_shift_per_s=_nonnegative,metal_residual_rtol=_positive,
                 edge_integral_grid_m=_optional(_positive))
    _defaults=dict(em_nodes=1024,transverse_box_m=.158,sample_period_s=1.e-11,fft_length=8192,
                   laplace_shift_per_s=5.4e8,metal_residual_rtol=1.e-11,edge_integral_grid_m=None)

    def _check(self):
        if self.em_nodes<4 or self.fft_length<4 or self.fft_length%2:
            raise ValueError("need adequate EM samples and even FFT length")

    @property
    def n(self):
        return self.em_nodes

    @property
    def box_m(self):
        return self.transverse_box_m


def _source(value):
    if value is not None:
        from source_contract import AvalancheSourceContract, ObliquePromptSource, PortableAvalancheSource
        if type(value) not in (AvalancheSourceContract,ObliquePromptSource,PortableAvalancheSource):
            raise ValueError("expected a registered avalanche source contract")
    return value


class SimulationSpec(_Record):
    __slots__=("backend","numerical","source_contract","compatibility")
    _fields=dict(backend=_text,numerical=_instance(NumericalPolicy),source_contract=_source,compatibility=_text)
    _defaults=dict(backend="quasi_tem_parallel_v1",numerical=NumericalPolicy(),source_contract=None,
                   compatibility="none")

    @property
    def numerics(self):
        return self.numerical


class RunConfig(_Record):
    __slots__=("geometry","operating","experiment","simulation","preset_id","revision","qualification")
    _fields=dict(geometry=_instance(DetectorGeometry),operating=_instance(OperatingPoint),
                 experiment=_instance(ReadoutExperiment),simulation=_instance(SimulationSpec),
                 preset_id=_text,revision=_integer,qualification=_enum("production","parallel_validation",
                                                                       "geometry_only","user_config"))
    _defaults=dict(preset_id="custom",revision=1,qualification="user_config")

    def _check(self):
        self.operating.validate_for(self.geometry)
        if self.experiment.instances[0].geometry!=self.geometry:
            raise ValueError("RunConfig geometry must match the primary instance")
        for instance in self.experiment.instances[1:]:
            self.operating.validate_for(instance.geometry)

    @property
    def operating_point(self):
        return self.operating

    @property
    def compatibility(self):
        return self.simulation.compatibility

    @property
    def geometry_sha(self):
        return self.geometry.geometry_sha

    @property
    def em_key_sha(self):
        return _sha((self.geometry,self.simulation.backend,self.simulation.numerical,self.simulation.compatibility))

    @property
    def network_sha(self):
        return _sha(self.experiment.network)

    @property
    def source_sha(self):
        return _sha(self.simulation.source_contract)

    @property
    def run_sha(self):
        return hashlib.sha256(self.canonical_json().encode("ascii")).hexdigest()

    @property
    def hashes(self):
        return MappingProxyType({k:getattr(self,k) for k in
                    ("geometry_sha","em_key_sha","network_sha","source_sha","run_sha")})


DetectorConfig=RunConfig
