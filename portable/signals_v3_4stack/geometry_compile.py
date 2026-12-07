"""Compile centered RPC geometry into explicit bulk, copper and terminal records."""

from collections import namedtuple
import math
import sys
from types import MappingProxyType
from urllib.parse import quote

Layer = namedtuple("Layer", "id material thickness_m y_lo_m y_hi_m kind")
Gap = namedtuple("Gap", "id layer_index y_lo_m y_hi_m y_center_m thickness_m normal_y "
                        "field_V_m voltage_V drift_sign")
Sheet = namedtuple("Sheet", "id interface_index y_m sheet_resistance_ohm_sq footprint "
                            "connection boundary_model bias_node")
Terminal = namedtuple("Terminal", "id conductor_id role xz_m y_m nominal_endpoint")
Conductor = namedtuple("Conductor", "id plane_id interface_index y_m pattern boundary footprint "
                                  "tangent normal end_minus end_plus length_m terminals grid_index")
Plane = namedtuple("Plane", "id interface_index y_m pattern reference_node conductors")
UniformFrame = namedtuple("UniformFrame", "axis normal longitudinal_m transverse_m intervals_by_id "
                                          "active_transverse_m mechanical_transverse_m")
Capability = namedtuple("Capability", "supported code reason")


class UnsupportedGeometry(ValueError):
    def __init__(self, capability):
        self.code = capability.code
        super().__init__("{}: {}".format(capability.code, capability.reason))


_BaseGeometry = namedtuple("_BaseGeometry", "layers y_m gaps readout_planes conductors solids sheets "
                                            "active_area readout_outline mechanical_outline "
                                            "fixed_connections uniform_mtl capability source_geometry")


class CompiledGeometry(_BaseGeometry):
    __slots__ = ()

    @property
    def uniform_frame(self):
        return self.uniform_mtl

    def require_uniform_mtl(self):
        if not self.capability.supported:
            raise UnsupportedGeometry(self.capability)
        return self.uniform_mtl

    @property
    def gas(self):
        return tuple(g.layer_index for g in self.gaps)

    @property
    def gap_y_m(self):
        return tuple(g.y_center_m for g in self.gaps)

    @property
    def drift_sign(self):
        return tuple(g.drift_sign for g in self.gaps)

    @property
    def graphite(self):
        return tuple(s.interface_index for s in self.sheets)

    @property
    def copper(self):
        return tuple(p.interface_index for p in self.readout_planes)

    @property
    def conductor_ids(self):
        return tuple(c.id for c in self.conductors)

    @property
    def terminals(self):
        return tuple(t for c in self.conductors+self.solids for t in c.terminals)

    @property
    def copper_center_y_m(self):
        planes = self.readout_planes
        if not planes:
            raise ValueError("copper center requires at least one copper plane")
        return .5*(min(p.y_m for p in planes)+max(p.y_m for p in planes))

    @property
    def dc_boundary_model(self):
        return self.source_geometry.dc_boundary_model

    def hit_to_strip(self, plane_id, xz_m):
        return hit_to_strip(self, plane_id, xz_m)


def _token(value):
    if not isinstance(value,str) or not value:
        raise ValueError("expected a nonempty geometry identifier")
    return quote(value,safe="")


def strip_conductor_id(plane_id, pattern_id, grid_index):
    if type(grid_index) is not int:
        raise ValueError("strip grid index must be an integer")
    return "p/{}/s/{}/{}".format(_token(plane_id),_token(pattern_id),grid_index)


def pad_conductor_id(plane_id,pad_id):
    return "p/{}/p/{}".format(_token(plane_id),_token(pad_id))


def solid_conductor_id(plane_id):
    return "p/{}/solid".format(_token(plane_id))


def terminal_id(conductor_id, role):
    return conductor_id+"/"+_token(role)


def _xy(value):
    if len(value)!=2:
        raise ValueError("expected two SI board coordinates")
    result=tuple(map(float,value))
    if not all(map(math.isfinite,result)):
        raise ValueError("nonfinite board coordinate")
    return result


def _sub(a,b):
    return (a[0]-b[0],a[1]-b[1])


def _dot(a,b):
    return a[0]*b[0]+a[1]*b[1]


def _cross(a,b):
    return a[0]*b[1]-a[1]*b[0]


def _area2(points):
    base=points[0]
    return math.fsum(_cross(_sub(a,base),_sub(b,base)) for a,b in zip(points[1:],points[2:]))


def _edges(points):
    return zip(points,points[1:]+points[:1])


def _tol(*values):
    # Floating-point predicate tolerance only. Geometry values are never rounded.
    return 32.*sys.float_info.epsilon*max((abs(v) for v in values),default=0.)


def _polygon(points):
    vertices=tuple(_xy(p) for p in points)
    if len(vertices)<3 or len(vertices)!=len(set(vertices)):
        raise ValueError("outline needs at least three distinct convex vertices")
    area=_area2(vertices)
    if area==0.:
        raise ValueError("outline has zero area")
    if area<0.:
        vertices=vertices[::-1]
    for a,b in _edges(vertices):
        e=_sub(b,a)
        for p in vertices:
            d=_sub(p,a)
            if _cross(e,d)<-_tol(e[0]*d[1],e[1]*d[0]):
                raise ValueError("outline must be a simple convex polygon")
    return vertices


def _inside(points,p):
    for a,b in _edges(points):
        e,d=_sub(b,a),_sub(p,a)
        if _cross(e,d)<-_tol(e[0]*d[1],e[1]*d[0]):
            return False
    return True


def _clip(points, signed_distance):
    if not points:
        return ()
    output=[]
    for start,end in _edges(points):
        f,g=signed_distance(start),signed_distance(end)
        if (f>=0.) != (g>=0.):
            a=f/(f-g)
            hit=tuple(x+a*(y-x) for x,y in zip(start,end))
            if not output or output[-1]!=hit:
                output.append(hit)
        if g>=0. and (not output or output[-1]!=end):
            output.append(end)
    if len(output)>1 and output[0]==output[-1]:
        output.pop()
    return tuple(output)


def _intersection(subject, clip):
    for a,b in _edges(clip):
        e=_sub(b,a)
        subject=_clip(subject,lambda p: _cross(e,_sub(p,a)))
    return subject


def _centerline(poly,base,axis):
    lo,hi=-math.inf,math.inf
    for a,b in _edges(poly):
        edge=_sub(b,a)
        offset=_cross(edge,_sub(base,a))
        slope=_cross(edge,axis)
        if slope>0.:
            lo=max(lo,-offset/slope)
        elif slope<0.:
            hi=min(hi,-offset/slope)
        elif offset<0.:
            return None,None,None
    if not lo<hi:
        return None,None,None
    return (tuple(x+lo*t for x,t in zip(base,axis)),
            tuple(x+hi*t for x,t in zip(base,axis)),hi-lo)


def _frame(angle):
    unit=angle%(2.*math.pi)
    cardinal={0.:(1.,0.), math.pi/2.:(0.,1.), math.pi:(-1.,0.), 3.*math.pi/2.:(0.,-1.)}
    axis=cardinal.get(unit)
    if axis is None:
        axis=(math.cos(angle),math.sin(angle))
    return axis,(-axis[1],axis[0])


def _strip_array(plane, spec, outline, height):
    axis,n=_frame(spec.angle_rad)
    origin=_xy(spec.origin_m)
    order=getattr(spec,"index_order",()) or range(spec.count)
    pieces=[]
    for k in order:
        center=spec.normal_offset_m+k*spec.pitch_m
        half=spec.width_m/2.
        copper=_clip(outline,lambda p: _dot(n,_sub(p,origin))-(center-half))
        copper=_clip(copper,lambda p: (center+half)-_dot(n,_sub(p,origin)))
        if len(copper)<3 or _area2(copper)<=0.:
            continue
        base=tuple(x+center*v for x,v in zip(origin,n))
        e0,e1,length=_centerline(outline,base,axis)
        identifier=strip_conductor_id(plane.id,spec.id,k)
        contacts=() if e0 is None else tuple(
            Terminal(terminal_id(identifier,side),identifier,side,p,height,True)
            for side,p in (("minus",e0),("plus",e1)))
        pieces.append(Conductor(identifier,plane.id,plane.interface_index,height,"strip",None,
                               copper,axis,n,e0,e1,length,contacts,k))
    return pieces


def _pads(plane, outline, height):
    conductors=[]
    for group in plane.pads:
        for spec in group.pads:
            copper=_intersection(_polygon(spec.outline),outline)
            if len(copper)<3 or _area2(copper)<=0.:
                continue
            identifier=pad_conductor_id(plane.id,spec.id)
            location=_xy(spec.contact_m)
            if not _inside(copper,location):
                raise ValueError("pad contact outside its clipped copper footprint: "+identifier)
            contact=Terminal(terminal_id(identifier,"contact"),identifier,"contact",location,height,False)
            conductors.append(Conductor(identifier,plane.id,plane.interface_index,height,"pad",None,
                                         copper,None,None,None,None,None,(contact,),None))
    return conductors


def _span(poly, axis):
    values=[_dot(axis,p) for p in poly]
    return min(values),max(values)


def _require_separate_footprints(conductors):
    # Convex polygon separation. Distinct conductors sharing metal even at
    # an edge cannot carry independent Dirichlet values in this backend.
    for i,a in enumerate(conductors):
        for b in conductors[i+1:]:
            separate=False
            for polygon in (a.footprint,b.footprint):
                for lo,hi in _edges(polygon):
                    edge=_sub(hi,lo)
                    n=(-edge[1],edge[0])
                    x,y=_span(a.footprint,n),_span(b.footprint,n)
                    if max(y[0]-x[1],x[0]-y[1])>_tol(*(x+y)):
                        separate=True
                        break
                if separate:
                    break
            if not separate:
                raise ValueError("distinct copper footprints overlap or touch: {} and {}".format(a.id,b.id))


def _rectangle_spans(poly,t,n):
    a,b=_span(poly,t),_span(poly,n)
    transformed=[(_dot(t,p),_dot(n,p)) for p in poly]
    er=_tol(*(a+b+(a[1]-a[0],b[1]-b[0])))
    if not all(any(abs(x-u)<=er and abs(y-v)<=er for x,y in transformed) for u in a for v in b):
        return None
    return a,b


def _uniform(conductors,solids,sheets,active,outline,mechanical):
    code="UNSUPPORTED_STAGGERED_OR_NONUNIFORM_MTL"
    if any(c.pattern=="pad" for c in conductors):
        return None,Capability(False,"UNSUPPORTED_PAD_MTL","pad propagation requires a separate backend")
    if not conductors:
        return None,Capability(False,code,"no longitudinal signal conductors")
    t,n=conductors[0].tangent,conductors[0].normal
    if any(abs(_cross(t,c.tangent))>_tol(1.) for c in conductors):
        return None,Capability(False,"UNSUPPORTED_CROSSED_STRIP_MTL","readout conductors lack one propagation axis")
    if any(c.end_minus is None for c in conductors):
        return None,Capability(False,code,"clipped copper with no centerline endpoint")
    ref=tuple(sorted(_dot(t,p) for p in (conductors[0].end_minus,conductors[0].end_plus)))
    intervals={}
    for c in conductors+solids:
        spans=_rectangle_spans(c.footprint,t,n)
        if spans is None or any(abs(a-b)>_tol(*(spans[0]+ref)) for a,b in zip(spans[0],ref)):
            return None,Capability(False,code,"nonuniform copper footprint or staggered endpoints: "+c.id)
        if c.end_minus is not None:
            ends=tuple(sorted(_dot(t,p) for p in (c.end_minus,c.end_plus)))
            if any(abs(a-b)>_tol(*(ends+ref)) for a,b in zip(ends,ref)):
                return None,Capability(False,code,"centerline terminals not on common end faces: "+c.id)
        intervals[c.id]=spans[1]
    for poly in (outline,mechanical)+tuple(s.footprint for s in sheets):
        spans=_rectangle_spans(poly,t,n)
        if spans is None or spans[0][0]-ref[0]>_tol(*(spans[0]+ref)) or ref[1]-spans[0][1]>_tol(*(spans[0]+ref)):
            return None,Capability(False,code,"outline or sheet is not an axial extrusion over the line")
    return (UniformFrame(t,n,ref,_span(outline,n),MappingProxyType(intervals),
                         _span(active,n),_span(mechanical,n)),Capability(True,None,None))


def _layers(geometry, operating):
    layers,gaps,y=[],[],[0.]
    for j,s in enumerate(geometry.bulk_layers):
        lo=y[-1]
        hi=lo+s.thickness_m
        y.append(hi)
        if not lo<hi:
            raise ValueError("configured bulk layer thickness not resolvable in binary64")
        material=geometry.materials[s.material_id]
        layers.append(Layer(s.id,material,s.thickness_m,lo,hi,s.kind))
        if s.gap_id is None:
            continue
        field=None
        if operating is not None:
            field=operating.gap_field_by_id.get(s.gap_id)
        voltage=None if field is None else field*s.thickness_m
        sign=None if field is None or field==0. else -math.copysign(1.,field*s.normal_y)
        gaps.append(Gap(s.gap_id,j,lo,hi,.5*(lo+hi),s.thickness_m,s.normal_y,field,voltage,sign))
    return tuple(layers),tuple(gaps),tuple(y)


def compile_geometry(geometry, operating_point=None):
    """Compile geometry and optional gap-field signs without solver dependencies."""
    active=_polygon(geometry.active_area)
    outline=_polygon(geometry.readout_outline)
    mechanical=_polygon(geometry.mechanical_outline)
    layers,gaps,y=_layers(geometry,operating_point)
    readout,conductors,solids=[],[],[]
    for plane in geometry.readout_planes:
        height=y[plane.interface_index]
        if plane.pattern=="strip":
            items=tuple(c for spec in plane.strips for c in _strip_array(plane,spec,outline,height))
        elif plane.pattern=="pad":
            items=tuple(_pads(plane,outline,height))
        elif plane.pattern=="solid":
            identifier=solid_conductor_id(plane.id)
            items=(Conductor(identifier,plane.id,plane.interface_index,height,"solid",plane.reference_node,
                            outline,None,None,None,None,None,(),None),)
        else:
            raise ValueError("unknown readout plane pattern "+str(plane.pattern))
        readout.append(Plane(plane.id,plane.interface_index,height,plane.pattern,plane.reference_node,items))
        (solids if plane.pattern=="solid" else conductors).extend(items)
    conductors,solids=tuple(conductors),tuple(solids)
    surfaces={}
    for c in conductors+solids:
        surfaces.setdefault(c.interface_index,[]).append(c)
    for pieces in surfaces.values():
        _require_separate_footprints(pieces)
    ids=tuple(c.id for c in conductors+solids)
    if len(set(ids))!=len(ids):
        raise ValueError("compiled conductor IDs collide")
    sheets=tuple(Sheet(g.id,g.interface_index,y[g.interface_index],g.sheet_resistance_ohm,
                       outline,(g.boundary_model,g.bias_node),g.boundary_model,g.bias_node)
                 for g in geometry.graphite)
    frame,capability=_uniform(conductors,solids,sheets,active,outline,mechanical)
    return CompiledGeometry(layers,y,gaps,tuple(readout),conductors,solids,sheets,active,
                            outline,mechanical,geometry.fixed_connections,frame,capability,geometry)


def hit_to_strip(geometry, plane_id, xz_m):
    """Return one stable copper-strip ID or None for gap/outside active area."""
    point=_xy(xz_m)
    if not _inside(geometry.active_area,point):
        return None
    for plane in geometry.readout_planes:
        if plane.id==plane_id:
            hits=[c.id for c in plane.conductors if c.pattern=="strip" and _inside(c.footprint,point)]
            if len(hits)>1:
                raise ValueError("overlapping copper strips at queried point")
            return hits[0] if hits else None
    raise KeyError(plane_id)

def instance_anchor_y_m(geometry, anchor_plane):
    """Map a detector instance's named anchor to the compiled local y."""
    if anchor_plane=="stack_center":
        return geometry.copper_center_y_m
    for p in geometry.readout_planes:
        if p.id==anchor_plane:
            return p.y_m
    raise ValueError("unknown detector anchor plane: "+str(anchor_plane))


def gap_centers_world(geometry, instance, xz_m=(0.,0.)):
    """World points on the named gap faces' center planes at an in-board x,z."""
    if instance.geometry!=geometry.source_geometry:
        raise ValueError("compiled and instantiated detector geometry differ")
    x,z=_xy(xz_m)
    anchor=instance_anchor_y_m(geometry,instance.anchor_plane)
    transform=instance.rigid_transform
    result=[]
    for gap in geometry.gaps:
        point=(x,gap.y_center_m-anchor,z)
        xyz=tuple(origin+sum(a*b for a,b in zip(row,point))
                  for row,origin in zip(transform.rotation,transform.translation_m))
        result.append((gap.id,xyz))
    return tuple(result)
