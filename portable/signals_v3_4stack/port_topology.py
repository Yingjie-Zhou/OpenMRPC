"""Explicit terminal incidence and signed observation basis for compiled geometry."""

from collections import namedtuple
import hashlib
import json
import math
from types import MappingProxyType


Node = namedtuple("Node", "id state")
Channel = namedtuple("Channel", "id plus_node minus_node")
Resistor = namedtuple("Resistor", "id node_a node_b resistance_ohm")
MatrixSet = namedtuple("MatrixSet", "S D load_Siemens")


class UnsupportedTopology(ValueError):
    def __init__(self, code, reason):
        self.code = code
        super().__init__("{}: {}".format(code,reason))


_Endpoint = namedtuple("_Endpoint", "side conductor_ids terminal_ids node_ids channel_ids S D "
                                   "ground_indices open_indices floating_indices load_Siemens axis_current_sign")


class EndpointTopology(_Endpoint):
    __slots__ = ()

    def arrays(self,np):
        """Build contiguous endpoint matrices once outside the sweep."""
        n=len(self.node_ids)
        return MatrixSet(np.asarray(self.S,dtype=float).reshape(len(self.terminal_ids),n),
                         np.asarray(self.D,dtype=float).reshape(len(self.channel_ids),n),
                         np.asarray(self.load_Siemens,dtype=float).reshape(n,n))


_Topology = namedtuple("_Topology", "conductor_ids terminal_ids node_ids channel_ids conductor_index "
                                   "terminal_index node_index channel_index conductor_terminals "
                                   "terminal_to_node nodes channels resistors S D "
                                   "reference_node basis_signature endpoints geometry_capability "
                                   "pin_model lead_model")


class PortTopology(_Topology):
    __slots__ = ()

    def endpoint(self,role):
        if not self.geometry_capability.supported:
            raise UnsupportedTopology(self.geometry_capability.code,self.geometry_capability.reason)
        return self.endpoints[role]

    def check_basis_signature(self,signature):
        if signature!=self.basis_signature:
            raise UnsupportedTopology("INCOMPATIBLE_PORT_BASIS","ordered conductor or voltage reference differs")
        return signature


def _indices(ids):
    out={k:i for i,k in enumerate(ids)}
    if len(out)!=len(ids):
        raise ValueError("duplicate ordered port identity")
    return MappingProxyType(out)


def _name(value):
    if not isinstance(value,str) or not value:
        raise ValueError("expected a nonempty port identity")
    return value


def _ordered(values):
    return tuple(dict.fromkeys(values))


def _incidence(terminal_ids, nodes, binding):
    return tuple(tuple(int(n==binding[t]) for n in nodes) for t in terminal_ids)


def _observe(channels, nodes):
    return tuple(tuple(int(n==c.plus_node)-int(n==c.minus_node) for n in nodes) for c in channels)


def _nodal_load(resistors, nodes):
    pos=_indices(nodes)
    rows=[[0.]*len(nodes) for _ in nodes]
    for r in resistors:
        if r.resistance_ohm is None or r.node_a not in pos or r.node_b not in pos:
            continue
        a,b=pos[r.node_a],pos[r.node_b]
        add=1./r.resistance_ohm
        rows[a][a]+=add
        rows[b][b]+=add
        rows[a][b]-=add
        rows[b][a]-=add
    return tuple(tuple(r) for r in rows)


def _state_indices(nodes,states,name):
    return tuple(i for i,n in enumerate(nodes) if states[n]==name)


def _end_set(geometry, conductor_ids, binding, nodes, states, channels, resistors):
    if not geometry.capability.supported:
        return MappingProxyType({})
    t=geometry.uniform_mtl.axis
    terminals=[[],[]]
    for c in geometry.conductors:
        if (len(c.terminals)!=2 or any(not q.nominal_endpoint for q in c.terminals)
                or set(q.role for q in c.terminals)!={"minus","plus"}):
            raise UnsupportedTopology("UNSUPPORTED_INTERNAL_TAP","simple line needs exactly two end-face contacts")
        flip=sum(a*b for a,b in zip(t,c.tangent))<0.
        terms=c.terminals[::-1] if flip else c.terminals
        for j,q in enumerate(terms):
            terminals[j].append(q.id)
    adj={n:set() for n in nodes}
    for r in resistors:
        if r.resistance_ohm is not None:
            adj[r.node_a].add(r.node_b)
            adj[r.node_b].add(r.node_a)
    ends=[]
    for ts in terminals:
        found={binding[q] for q in ts}
        frontier=list(found)
        while frontier:
            n=frontier.pop()
            # Shared ideal references do not connect physical end signals.
            if states[n]=="ground":
                continue
            new=adj[n]-found
            found.update(new)
            frontier.extend(new)
        # A single-ended observer can use the fixed voltage reference even
        # when the physical port has an open (unloaded) termination.
        for channel in channels:
            a,b=channel.plus_node,channel.minus_node
            if a in found and states[b]=="ground":
                found.add(b)
            if b in found and states[a]=="ground":
                found.add(a)
        ends.append(found)
    if any(states[n]!="ground" for n in ends[0]&ends[1]):
        raise UnsupportedTopology("UNSUPPORTED_CROSS_END_CONNECTION",
                                  "single-section termination model requires separate ends")
    endpoints={}
    attached_channels=set()
    for side,ts,found in zip(("minus","plus"),terminals,ends):
        node_ids=tuple(n for n in nodes if n in found)
        observed=tuple(c for c in channels if c.plus_node in found and c.minus_node in found)
        attached_channels.update(c.id for c in observed)
        endpoints[side]=EndpointTopology(
            side,conductor_ids,tuple(ts),node_ids,tuple(c.id for c in observed),
            _incidence(ts,node_ids,binding),_observe(observed,node_ids),
            _state_indices(node_ids,states,"ground"),_state_indices(node_ids,states,"open"),
            _state_indices(node_ids,states,"floating"),_nodal_load(resistors,node_ids),
            1 if side=="minus" else -1)
    if attached_channels!={c.id for c in channels}:
        raise UnsupportedTopology("UNSUPPORTED_CROSS_END_CHANNEL",
                                  "each supported observation must terminate on one end")
    return MappingProxyType(endpoints)


def _signature(geometry, reference, states):
    frame=geometry.uniform_mtl
    data=dict(schema="rpc-ordered-voltage-basis-1", conductor_ids=geometry.conductor_ids,
              reference_node=reference,
              solid_reference=[(s.id,s.boundary,states.get(s.boundary)) for s in geometry.solids],
              basis_coordinate_frame=(None if frame is None else [
                  tuple(v.hex() for v in row) for row in (frame.axis,frame.normal)]),
              current_reference="current into the line at either end; along-axis vector I at minus, -I at plus")
    raw=json.dumps(data,sort_keys=True,separators=(",",":"),ensure_ascii=True,allow_nan=False).encode("ascii")
    return hashlib.sha256(raw).hexdigest()


def compile_topology(geometry,network):
    """Compile explicit endpoint membership S and signed observation D.

    Endpoint elimination uses S.T Y_terminal S for admittance only.
    Specialized pin/lead models still connect through their own finite
    impedance network. S never compresses longitudinal propagation modes.
    """
    conductor_ids=geometry.conductor_ids
    terminal_ids=tuple(t.id for t in geometry.terminals)
    terminal_index=_indices(terminal_ids)
    reference=_name(network.reference_node)
    binding={_name(t):_name(n) for t,n in network.terminal_bindings.items()}
    if any(t not in terminal_index for t in binding):
        raise UnsupportedTopology("UNSUPPORTED_INTERNAL_TAP",
                                  "binding refers to an undeclared physical terminal")
    specified=dict(network.node_states)
    if specified.get(reference,"ground")!="ground":
        raise ValueError("voltage reference must be a grounded node")
    specified[reference]="ground"
    requested=tuple(_name(n) for n in network.node_order)
    _indices(requested)
    channels=tuple(Channel(_name(c.id),_name(c.plus_node),_name(c.minus_node)) for c in network.channels)
    channel_ids=tuple(c.id for c in channels)
    channel_index=_indices(channel_ids)
    resistors=[]
    for r in network.terminations:
        ohm=r.resistance_ohm
        if ohm is not None and (not math.isfinite(ohm) or ohm<=0.):
            raise ValueError("a termination requires positive finite ohms or an explicit open")
        resistors.append(Resistor(_name(r.id),_name(r.node_a),_name(r.node_b),ohm))
    _indices(tuple(r.id for r in resistors))
    parent={t:t for t in terminal_ids}

    def find(t):
        while parent[t]!=t:
            t=parent[t]
        return t

    for link in geometry.fixed_connections:
        if link.terminal_a not in parent or link.terminal_b not in parent:
            raise UnsupportedTopology("UNSUPPORTED_INTERNAL_TAP",
                                      "fixed connector refers to an undeclared physical terminal")
        if link.kind=="ideal":
            a,b=find(link.terminal_a),find(link.terminal_b)
            parent[max(a,b)]=min(a,b)
        elif link.kind!="finite" or network.pin_model in (
                None,"none","ideal","ideal_end_fuse","ideal_endpoint_v1"):
            raise UnsupportedTopology("UNSUPPORTED_FIXED_CONNECTION","finite connector needs a named pin model")
    known=set(requested)|set(binding.values())|set(specified)
    groups={}
    for t in terminal_ids:
        groups.setdefault(find(t),[]).append(t)
    for members in groups.values():
        if len(members)==1:
            continue
        nodes={binding[t] for t in members if t in binding}
        if len(nodes)>1:
            raise UnsupportedTopology("FIXED_IDEAL_BINDING_MISMATCH",
                                      "an ideal connection cannot have two circuit node names")
        if nodes:
            node=next(iter(nodes))
        else:
            node="bond/"+min(members)
            if node in known:
                raise ValueError("automatic fixed-wire node competes with a declared node name")
        known.add(node)
        binding.update((t,node) for t in members)
    ordered=_ordered(requested+tuple(binding[t] for t in terminal_ids if t in binding)+tuple(sorted(specified)))
    declared=set(ordered)
    if any(a not in declared for c in channels for a in (c.plus_node,c.minus_node)) or any(
            a not in declared for r in resistors for a in (r.node_a,r.node_b)):
        raise ValueError("network channel or termination references an undeclared node")
    if any(c.plus_node==c.minus_node for c in channels) or any(r.node_a==r.node_b for r in resistors):
        raise ValueError("electrical connection endpoints must be distinct")
    for t in terminal_ids:
        if t not in binding:
            node="open/"+t
            if node in declared:
                raise ValueError("automatic open node competes with a declared node name")
            binding[t]=node
            specified[node]="open"
            declared.add(node)
            ordered+=(node,)
    states={n:specified.get(n,"circuit") for n in ordered}
    if any(s not in ("open","floating","ground","circuit") for s in states.values()):
        raise ValueError("unknown node state")
    if any(states[n]=="open" for r in resistors if r.resistance_ohm is not None for n in (r.node_a,r.node_b)):
        raise ValueError("open nodes cannot have a finite external termination")
    for solid in geometry.solids:
        if solid.boundary is not None and solid.boundary not in declared:
            raise ValueError("solid electrode uses an undeclared reference connection")
    ends=_end_set(geometry,conductor_ids,binding,ordered,states,channels,resistors)
    by_conductor=MappingProxyType({c.id:tuple(t.id for t in c.terminals) for c in geometry.conductors+geometry.solids})
    return PortTopology(
        conductor_ids,terminal_ids,ordered,channel_ids,_indices(conductor_ids),terminal_index,
        _indices(ordered),channel_index,by_conductor,MappingProxyType(binding),
        tuple(Node(n,states[n]) for n in ordered),channels,tuple(resistors),
        _incidence(terminal_ids,ordered,binding),_observe(channels,ordered),
        reference,_signature(geometry,reference,states),ends,geometry.capability,network.pin_model,network.lead_model)
