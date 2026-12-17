"""Named physical presets. Values are explicit SI snapshots, independent of solver imports."""

import math

from detector_config import (BulkLayer, ChannelPlan, DetectorGeometry, DetectorInstance, FrontendSpec,
    MaterialLibrary, MaterialSpec, NumericalPolicy, OperatingPoint, PadArraySpec, PadSpec,
    ReadoutExperiment, ReadoutNetwork, ReadoutPlaneSpec, ResistiveTermination, RigidTransform,
    RunConfig, SheetSpec, SimulationSpec, StripArraySpec)
from geometry_compile import pad_conductor_id, strip_conductor_id, terminal_id
from source_contract import SOURCE_GAS, frozen6192


OLD_055="legacy_v31_055mm"
PAIR_055="itof_4stack_phase1e_055mm"
ITOF_057="itof_4stack_v32"
V12=("itof_4stack_v12_em6","itof_4stack_v12_qc")
# Stage 13 EQ, BOT -> TOP in mm. No continuous return foil on the active line.
# board, total laminated thickness, distance from BOT to pickup centre, net level
FASTPRINT=(("B",3.9539926,3.3032827,"L2"),("M1",1.072007,.5711571,"L2"),
           ("M2",1.1709908,.6101334,"L2"),("M3",1.0700004,.6090666,"L2"),
           ("T",3.9649908,.6555740,"L3"))
PRESET_NAMES=(ITOF_057,OLD_055,PAIR_055,"single_stack_6gap_mrpc","double_stack_12gap_mrpc",
              "single_gap_bakelite_rpc","crossed_xy_rpc_template","stereo_60deg_mrpc_template","pad_mrpc_template")+V12
REF_NODE="shield_ref"


def _rectangle(width_m,length_m):
    x,z=.5*width_m,.5*length_m
    return ((-x,-z),(x,-z),(x,z),(-x,z))


def _materials(itof):
    values={k:MaterialSpec(id=k,er=v) for k,v in
            (("air",1.),("honeycomb",1.1),("kapton",3.4),("gas",1.),("bakelite",4.8))}
    if itof:
        values["glass"]=MaterialSpec(id="glass",er=5.5,material_model_id="resistive_glass_reference_v1",
            loss_model="conductivity",loss_definition="dc_conduction_only",sigma_S_m=1./1.e10)
        values["fr4"]=MaterialSpec(id="fr4",er=4.4,material_model_id="itof_fr4_reference_v1",
            loss_model="legacy_fr4_relaxation",loss_definition="intrinsic_dielectric_relaxation",
            tan_delta=.02,reference_frequency_hz=1.e9)
    else:
        # Explicit lossless two-dimensional validation material snapshots.
        values["glass"]=MaterialSpec(id="glass",er=5.5,material_model_id="lossless_glass_validation_v1")
        values["fr4"]=MaterialSpec(id="fr4",er=4.4,material_model_id="lossless_fr4_validation_v1")
    return MaterialLibrary(materials=values)


def _strips(angle,count,width,pitch):
    def order():
        # At theta=+pi/2 the positive transverse normal points toward -x.
        # Put the physical low-x strip first to reproduce historical domains.
        if angle==math.pi/2.:
            return tuple(range(count-1,-1,-1))
        return ()
    return StripArraySpec(id="main",angle_rad=angle,width_m=width,pitch_m=pitch,count=count,
                          normal_offset_m=-.5*(count-1)*pitch,index_order=order())


def _make_stack(name,n_stack,glass,*,itof=False,count=9,width=.007,pitch=.010,variant=None):
    layers=[]
    sheets=[]
    planes=[]
    fields={}
    biases={}
    # Explicit per-stack electrode voltages and per-plane electrical signs.
    # Stack 0 has upward electron drift; the signed physical field is negative.
    v12=name in V12
    qc=name==V12[1]
    gap=.000151 if qc else .00015
    film=.000125 if v12 else .00005
    def below(k):
        return FASTPRINT[k][2]*.001
    def above(k):
        return (FASTPRINT[k][1]-FASTPRINT[k][2])*.001
    low_hv=(-5700.,5700.,-5700.,5700.)[:n_stack]

    def bulk(kind,d,gap_id=None):
        layers.append(BulkLayer(id="bulk{:03d}".format(len(layers)),kind=kind,material_id=kind,
                                thickness_m=d,gap_id=gap_id))

    def face(k):
        interface=len(layers)
        common=dict(id="pcb{}".format(k),interface_index=interface)
        if variant=="pad":
            xz=[(-.027,-.04),(0.,-.04),(.027,-.04),(-.027,.04),(0.,.04),(.027,.04)]
            pads=[PadSpec(id="tile{}".format(i),
                          outline=tuple((x+a,z+b) for a,b in _rectangle(.018,.035)),
                          contact_m=(x,z)) for i,(x,z) in enumerate(xz)]
            return ReadoutPlaneSpec(pattern="pad",pads=PadArraySpec(pads=pads),**common)
        angle=math.pi/2.
        if variant in ("crossed","stereo"):
            angles=(0.,math.pi/2. if variant=="crossed" else math.pi/3.)
            angle=angles[k]
        return ReadoutPlaneSpec(pattern="strip",strips=_strips(angle,count,width,pitch),**common)

    def sheet(stack,side,volts):
        node="hv{}/{}".format(stack,side)
        biases[node]=volts
        sheets.append(SheetSpec(id="graphite{}/{}".format(stack,side),interface_index=len(layers),
                      sheet_resistance_ohm=1.e6,bias_node=node,boundary_model="fixed_bias"))

    bulk("air",.005)
    if itof:
        bulk("honeycomb",.006)
        bulk("fr4",below(0) if v12 else .0034)
    else:
        bulk("fr4",.0006)
    planes.append(face(0))
    for j,lower in enumerate(low_hv):
        bulk("fr4",above(j) if v12 else .0006)
        if qc:
            bulk("air",.00003)
        bulk("kapton",film)
        if itof:
            sheet(j,"bottom",lower)
        for g in range(7):
            bulk("glass",glass)
            if g<6:
                gid="g{:02d}".format(6*j+g)
                bulk("gas",gap,gid)
                fields[gid]=math.copysign(1900./gap,lower)
        if itof:
            sheet(j,"top",-lower)
        bulk("kapton",film)
        if qc:
            bulk("air",.00003)
        bulk("fr4",below(j+1) if v12 else .0006)
        planes.append(face(j+1))
    bulk("fr4",above(4) if v12 else (.0034 if itof else .0006))
    bulk("air",.005)
    box=_rectangle(.098,.425 if v12 else .42)
    materials=_materials(itof)
    if v12:
        materials=materials.with_material(materials["fr4"].with_updates(
            er=4.39,material_model_id="IT180A_fastprint"))
        materials=materials.with_material(materials["glass"].with_updates(
            er=6.348 if qc else 6.589,sigma_S_m=1./3.e9,loss_model="v12_glass_debye",
            tan_delta=.02,reference_frequency_hz=1.e9,loss_definition="assumed_log_uniform_debye_plus_dc",
            material_model_id="v12_conditional_qc_no_broadband_measurement" if qc else "v12_edx_reference_only"))
    geo=DetectorGeometry(id=name,materials=materials,glass_length_m=.420 if v12 else None,bulk_layers=layers,readout_planes=planes,
                        graphite=sheets,active_area=_rectangle(.098,.416) if v12 else box,readout_outline=box,mechanical_outline=box,
                        dc_boundary_model="legacy_itof_4stack_v1" if itof else "insulating_equipotential_v1")
    op=OperatingPoint(bias_voltage_by_node=biases,gap_field_by_id=fields,gas_composition=SOURCE_GAS,
                       temperature_K=293.15,pressure_Pa=101325.)
    return geo,op


def _bakelite():
    plan=(("air",.005),("fr4",.0006),("bakelite",.002),("gas",.002),
          ("bakelite",.002),("fr4",.0006),("air",.005))
    layers=[BulkLayer(id="bulk{:03d}".format(i),kind=kind,material_id=kind,thickness_m=t,
                      gap_id="g00" if kind=="gas" else None) for i,(kind,t) in enumerate(plan)]
    planes=(ReadoutPlaneSpec(id="ground",interface_index=1,pattern="solid",reference_node=REF_NODE),
            ReadoutPlaneSpec(id="pcb0",interface_index=6,pattern="strip",
                             strips=_strips(math.pi/2.,7,.0065,.0095)))
    box=_rectangle(.098,.42)
    geo=DetectorGeometry(id="single_gap_bakelite_rpc",materials=_materials(False),bulk_layers=layers,
                        readout_planes=planes,active_area=box,readout_outline=box,mechanical_outline=box,
                        dc_boundary_model="insulating_equipotential_v1")
    op=OperatingPoint(gap_field_by_id={"g00":-.5e7},gas_composition=SOURCE_GAS,
                      temperature_K=293.15,pressure_Pa=101325.)
    return geo,op


def _labels(plane):
    if plane.pattern=="strip":
        return tuple((strip_conductor_id(plane.id,g.id,k),m)
                     for g in plane.strips for m,k in enumerate(g.index_order or range(g.count)))
    return ()


def _network(geo,r_match_ohm,itof,legacy):
    bindings={}
    channels=[]
    terms=[]
    order=[]
    states={REF_NODE:"ground"}
    signals=[p for p in geo.readout_planes if p.pattern!="solid"]
    aligned=(signals[0].pattern=="strip" and all(
        p.pattern=="strip" and p.strips[0].angle_rad==signals[0].strips[0].angle_rad for p in signals))
    if aligned:
        # Only this named wiring recipe declares alternating Board nodes.
        # Solvers see the resulting explicit terminal→node binding.
        wires=("+","-","+","-","+")[:len(signals)]
        for end in ("minus","plus"):
            groups={}
            for plane,wire in zip(signals,wires):
                for conductor,m in _labels(plane):
                    node="{}/{}/{}".format(end,m,wire)
                    groups.setdefault(m,{})[wire]=node
                    bindings[terminal_id(conductor,end)]=node
            for m,ports in sorted(groups.items()):
                a,b=ports["+"],ports.get("-",REF_NODE)
                order.extend(ports[x] for x in ("+","-") if x in ports)
                channels.append(ChannelPlan(id="{}/strip{}".format(end,m),plus_node=a,minus_node=b))
                terms.append(ResistiveTermination(id="Rmatch_{}_{}".format(end,m),node_a=a,node_b=b,
                                                    resistance_ohm=r_match_ohm))
    else:
        for plane in signals:
            if plane.pattern=="pad":
                electrodes=[pad_conductor_id(plane.id,pad.id) for a in plane.pads for pad in a.pads]
                roles=("contact",)
            else:
                electrodes=[c for c,_ in _labels(plane)]
                roles=("minus","plus")
            for c in electrodes:
                for role in roles:
                    tid=terminal_id(c,role)
                    n="copper/"+tid
                    bindings[tid]=n
                    order.append(n)
                    channels.append(ChannelPlan(id="inspect/"+tid,plus_node=n,minus_node=REF_NODE))
    if legacy:
        pin_model="itof_4stack_radial_pins_v1"
        pin_parameters=dict(tau_pin_ps=24.,z_pin_ohm=50.)
        lead_model="none"
        lead_parameters={}
        zin=100.
    elif itof:
        pin_model="itof_4stack_twin_pins_v1"
        pin_parameters=dict(diameter_m=.0007554,spacing_m=.0034,eps_eff=1.4,
                            shield_distance_m=.003,negative_stub=True,coupling="two_wire",image_exact_odd=True)
        lead_model="itof_4stack_lead_v1"
        lead_parameters=dict(length_m=.03381,velocity_m_s=1.65e8,z0_diff_ohm=100.,
                             loss_model="fr4_copper",copper_width_m=.000254,series_ohm=0.,
                             pad_capacitance_F=0.,pin_inductance_H=0.)
        zin=99.2
    else:
        pin_model="ideal_end_fuse"
        pin_parameters={}
        lead_model="none"
        lead_parameters={}
        zin=100.
    return ReadoutNetwork(reference_node=REF_NODE,terminal_bindings=bindings,node_order=order,node_states=states,
                          channels=channels,terminations=terms,pin_model=pin_model,
                          pin_parameters=pin_parameters,lead_model=lead_model,lead_parameters=lead_parameters,
                          frontend_input_impedance_ohm=zin)


def _placed(geo,boards,inverted):
    if type(boards) is not int or boards not in (1,2):
        raise ValueError("preset placement expects one or two detector instances")
    rotation=((-1.,0.,0.),(0.,-1.,0.),(0.,0.,1.)) if inverted else ((1.,0.,0.),(0.,1.,0.),(0.,0.,1.))
    # Explicit detector-center anchor; 100 mm can only be derived from placements.
    return tuple(DetectorInstance(id="board{}".format(i+1),geometry=geo,anchor_plane="stack_center",
                   rigid_transform=RigidTransform(rotation=rotation,translation_m=(0.,-.1*i,0.)))
                 for i in range(boards))


def _preset(name,geo,op,r_match_ohm,boards,category,compatibility="none",itof=False):
    legacy=name==OLD_055
    net=_network(geo,r_match_ohm,itof,legacy)
    front=FrontendSpec(tau_ns=.75,threshold_uA=22.,tot_mode="lu_saturation",
                        noise_gm_exponent=-.5) if legacy else FrontendSpec()
    if name in V12:
        pins=dict(net.pin_parameters,coupling="coupled_18")
        lead=dict(net.lead_parameters,pad_capacitance_F=3.e-12,pin_inductance_H=1.5e-9)
        net=net.with_updates(pin_parameters=pins,lead_parameters=lead)
        front=FrontendSpec(model="usenko2018_u18")
    experiment=ReadoutExperiment(instances=_placed(geo,boards,itof and not legacy),network=net,frontend=front)
    policy=NumericalPolicy(edge_integral_grid_m=None if itof else .0005)
    sim=SimulationSpec(numerical=policy,source_contract=None if name in V12 else frozen6192(),compatibility=compatibility)
    return RunConfig(geometry=geo,operating=op,experiment=experiment,simulation=sim,
                     preset_id=name,revision=1,qualification=category)


def get_preset(name, *, r_match_ohm=200., boards=None):
    """Create one of the named inputs. Use None to declare an open match."""
    if name not in PRESET_NAMES:
        raise ValueError("unknown detector preset: "+str(name))
    if r_match_ohm is not None and (type(r_match_ohm) not in (int,float)
            or not math.isfinite(r_match_ohm) or r_match_ohm<=0.):
        raise ValueError("R_match must be finite positive ohms; use None for an open")
    itof=name in (ITOF_057,OLD_055,PAIR_055)
    boards=(2 if name in (ITOF_057,PAIR_055) else 1) if boards is None else boards
    if name in V12:
        geo,op=_make_stack(name,4,.00057,itof=True)
        return _preset(name,geo,op,r_match_ohm,boards,"parallel_validation",name,True)
    if itof:
        d=.00057 if name==ITOF_057 else .00055
        geo,op=_make_stack(name,4,d,itof=True)
        return _preset(name,geo,op,r_match_ohm,boards,"production",name,True)
    if name=="single_gap_bakelite_rpc":
        geo,op=_bakelite()
    elif name=="single_stack_6gap_mrpc":
        geo,op=_make_stack(name,1,.00057,count=7,width=.0065,pitch=.0095)
    elif name=="double_stack_12gap_mrpc":
        geo,op=_make_stack(name,2,.00057)
    else:
        kind={"crossed_xy_rpc_template":"crossed","stereo_60deg_mrpc_template":"stereo","pad_mrpc_template":"pad"}[name]
        geo,op=_make_stack(name,1,.00057,variant=kind)
        return _preset(name,geo,op,r_match_ohm,boards,"geometry_only")
    return _preset(name,geo,op,r_match_ohm,boards,"parallel_validation")


def itof_4stack_v32(**overrides):
    return get_preset(ITOF_057,**overrides)


def legacy_v31_055mm(**overrides):
    return get_preset(OLD_055,**overrides)


def itof_4stack_phase1e_055mm(**overrides):
    return get_preset(PAIR_055,**overrides)


def single_stack_6gap_mrpc(**overrides):
    return get_preset("single_stack_6gap_mrpc",**overrides)


def double_stack_12gap_mrpc(**overrides):
    return get_preset("double_stack_12gap_mrpc",**overrides)


def single_gap_bakelite_rpc(**overrides):
    return get_preset("single_gap_bakelite_rpc",**overrides)


def crossed_xy_rpc_template(**overrides):
    return get_preset("crossed_xy_rpc_template",**overrides)


def stereo_60deg_mrpc_template(**overrides):
    return get_preset("stereo_60deg_mrpc_template",**overrides)


def pad_mrpc_template(**overrides):
    return get_preset("pad_mrpc_template",**overrides)


def itof_4stack_v12_em6(**overrides):
    return get_preset(V12[0],**overrides)


def itof_4stack_v12_qc(**overrides):
    return get_preset(V12[1],**overrides)
