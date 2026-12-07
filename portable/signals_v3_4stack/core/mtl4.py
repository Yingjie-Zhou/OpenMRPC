"""Finite 45-conductor line and five-plane passive differential pin fusion."""
import math

import numpy as np


C_LIGHT = 299792458.0
PLANES, STRIPS = 5, 9
PORTS, FUSED = PLANES * STRIPS, 2 * STRIPS
LENGTH_M = .420
OUTER_LOADS_OHM = (200., math.inf, 100., 43.)

# Physical source/line order is p*9+m. Anchor order is 2*m + {0:+, 1:-}.
STRIP = np.tile(np.arange(STRIPS), PLANES)
PLANE = np.repeat(np.arange(PLANES), STRIPS)
GROUP = 2 * STRIP + PLANE % 2
BIND = np.eye(FUSED)[GROUP]
DIFF = np.eye(FUSED)[0::2] - np.eye(FUSED)[1::2]


def _reciprocal(value, name, real=False, ports=PORTS):
    a = np.asarray(value, dtype=np.float64 if real else np.complex128)
    if a.shape != (ports, ports) or not np.isfinite(a).all():
        raise ValueError("expected finite %d-conductor matrix %s" % (ports, name))
    limit = 1.e-10 * np.max(np.abs(a))
    if np.max(np.abs(a-a.T)) > limit:
        raise ValueError("nonreciprocal input " + name)
    return a


def _maximum_error(actual, expected):
    actual, expected = np.asarray(actual), np.asarray(expected)
    scale = np.max(np.abs(expected))
    return float(np.max(np.abs(actual-expected)) / (scale if scale else 1.))


class Pins:
    """Exact lossless line segment into each matching fused plus/minus node."""

    def __init__(self, r_match_ohm, tau_pin_ps=24., z_pin_ohm=50., topology=None):
        if (not 0. < r_match_ohm <= np.inf or not 0. <= tau_pin_ps < np.inf
                or not 0. < z_pin_ohm < np.inf):
            raise ValueError("invalid passive termination coefficient")
        from lead_line import itof_endpoints
        self.bind,self.diff = itof_endpoints(topology)
        self.r_match_ohm = float(r_match_ohm)
        self.tau_pin_ps = float(tau_pin_ps)
        self.delay_s = 1.e-12 * self.tau_pin_ps * PLANE
        self.z_pin = float(z_pin_ohm)
        self.load_siemens = np.eye(FUSED)/50. + (self.diff.T @ self.diff)/self.r_match_ohm
        self.effective_diff_load_ohm = 1./(.01+1./self.r_match_ohm)

    def propagation(self, s):
        argument = s * self.delay_s
        return np.cosh(argument)[:, None], np.sinh(argument)[:, None]

    def admittance(self, s):
        """Finite physical driving admittance (nondirect domains only).

        At ideal pins/DC, arbitrary independent conductor voltages are
        disallowed. Admittance there is a descriptor on the fused subspace,
        so this method raises rather than misstate a finite Y_L matrix.
        """
        if s == 0 or self.tau_pin_ps == 0:
            raise ValueError("ideal pin constraints require fused-space admittance")
        co, si = self.propagation(s)
        system = np.block([
            [np.diag(si[:,0]), self.bind],
            [self.bind.T * co[:,0], -self.z_pin*self.load_siemens],
        ])
        rhs = np.concatenate((np.diag(co[:,0]), self.bind.T*si[:,0]), axis=0)
        # At exact Dirichlet resonances, use scattering for finite-line work.
        # The rational driving-admittance description genuinely has a pole.
        if np.linalg.cond(system) > 1.e13:
            raise ValueError("singular or ill-conditioned terminal driving admittance")
        answer = np.linalg.solve(system,rhs)
        return answer[:PORTS]/self.z_pin, answer[PORTS:]

    def scattering(self, s, voltage_modes, current_modes):
        """Return outgoing-mode and fused-anchor maps for unit incident modes.

        C V - S Z I = B V_f, B^T(C Z I-S V) = Z G_f V_f. Expressing
        both constraints directly avoids division by sin(w*tau), including
        p=0, ideal shorts and exact electrical half-wavelengths.
        """
        co,si = self.propagation(s)
        up = voltage_modes*co
        down = (self.z_pin*current_modes)*si
        kc = (self.z_pin*current_modes)*co
        kv = voltage_modes*si
        matrix = np.block([[up+down,-self.bind],
                           [-self.bind.T@(kc+kv),-self.z_pin*self.load_siemens]])
        rhs = np.concatenate((-up+down,-self.bind.T@(kc-kv)),axis=0)
        solve = np.linalg.solve(matrix,rhs)
        return solve[:PORTS], solve[PORTS:]


class Line4:
    """Quasi-TEM line in the ordered conductor basis, with legacy defaults."""

    def __init__(self,C0,C_inf,length_m=LENGTH_M, *, topology=None, basis_signature=None):
        if not 0. < length_m < np.inf:
            raise ValueError("invalid line length")
        if topology is None:
            if basis_signature is not None:
                raise ValueError("a tagged basis requires its compiled topology")
            ports = PORTS
        else:
            if basis_signature != topology.basis_signature:
                raise ValueError("PORT_BASIS_MISMATCH: C, C0 and endpoint topology")
            ports = len(topology.conductor_ids)
        self.length_m = float(length_m)
        self.port_count = ports
        self.topology = topology
        self.basis_signature = basis_signature
        self.C0 = _reciprocal(C0,"vacuum C0",real=True,ports=ports)
        self.C_inf = _reciprocal(C_inf,"instantaneous C",real=True,ports=ports)
        e0,q0 = np.linalg.eigh(self.C0)
        if e0.min() <= 0 or np.linalg.eigvalsh(self.C_inf).min() <= 0:
            raise ValueError("nonpositive capacitance")
        self.sqrt_ind = (q0/(C_LIGHT*np.sqrt(e0)))@q0.T
        self.L = self.sqrt_ind @ self.sqrt_ind
        q,m = np.linalg.eigh(self.sqrt_ind@self.C_inf@self.sqrt_ind)
        self.static_slowness = np.sqrt(q)
        self.static_basis = m
        self.mode_velocities_m_s = 1./self.static_slowness
        self.unit = np.eye(ports)

    def frequency(self,s,shunt_per_m=None,series_per_m=None):
        return Mode4(self,s,shunt_per_m,series_per_m)


class Mode4:
    """Common propagation basis, shared across all four terminations."""

    def __init__(self,line,s,shunt_per_m,series_per_m):
        s = complex(s)
        if not np.isfinite(s) or s.real<0 or s.imag<0:
            raise ValueError("expected nonnegative Laplace shift and frequency")
        self.line = line
        self.s = s
        self.shunt = s*line.C_inf if shunt_per_m is None else _reciprocal(shunt_per_m,"Y",ports=line.port_count)
        self.series = s*line.L if series_per_m is None else _reciprocal(series_per_m,"Z",ports=line.port_count)
        if not s:
            if np.any(self.shunt) or np.any(self.series):
                raise ValueError("DC limit only supports insulated shunts and zero wire R")
            # Limiting static characteristic impedance is used for the
            # separate semi-infinite TDR comparison, not finite-line DC.
            v = line.sqrt_ind@line.static_basis
            i = np.linalg.solve(line.sqrt_ind,line.static_basis)*line.static_slowness
            gamma = None
        elif series_per_m is None:
            if shunt_per_m is None:
                slow,basis = line.static_slowness,line.static_basis
            else:
                squared,basis = np.linalg.eig(line.sqrt_ind@(self.shunt/s)@line.sqrt_ind)
                slow = np.sqrt(squared)
            gamma = s*slow
            v = line.sqrt_ind@basis
            i = np.linalg.solve(line.sqrt_ind,basis)*slow
        else:
            squared,v = np.linalg.eig((self.series/s)@(self.shunt/s))
            gamma = s*np.sqrt(squared)
            i = np.linalg.solve(self.series,v*gamma)
        if gamma is not None:
            allowed = 1.e-12*np.max(np.abs(gamma))
            if gamma.real.min() < -allowed or gamma.imag.min() < -allowed:
                raise ValueError("nonpassive or invalid propagation branch")
        self.voltage_modes = v
        self.current_modes = i
        self.gamma_per_m = gamma
        self.characteristic_siemens = np.linalg.solve(v.T,i.T).T
        if gamma is not None:
            self.to_modes = .5*np.linalg.solve(i,line.unit)

    def detector_impedance(self,tau_pin_ps=24.,z_pin_ohm=50.,r_match_ohm=None):
        """Zdiff of the semi-infinite line viewed from the fused bottom hubs.

        The primary comparison drives one differential port, injects no
        common-mode current, and leaves other fused nodes open. Supplying
        r_match_ohm includes the external NINO network on all fused nodes.
        """
        pins = Pins(math.inf if r_match_ohm is None else r_match_ohm,
                    tau_pin_ps,z_pin_ohm)
        y = self.characteristic_siemens
        co,si = pins.propagation(self.s)
        entry = np.linalg.solve(np.diag(co[:,0])+pins.z_pin*si*y,BIND)
        admittance = BIND.T@((si/pins.z_pin)*entry+co*(y@entry))
        if r_match_ohm is not None:
            admittance = admittance+pins.load_siemens
        return DIFF@np.linalg.solve(admittance,DIFF.T)

    def terminate(self,r_match_ohm,tau_pin_ps=24.,z_pin_ohm=50.):
        if (self.line.topology is not None and
                self.line.topology.pin_model!="itof_4stack_radial_pins_v1"):
            raise ValueError("configured MTL requires an explicit endpoint network")
        return Terminated4(self,Pins(r_match_ohm,tau_pin_ps,z_pin_ohm,self.line.topology))


class Terminated4:
    """Exact symmetric two-end boundary solution including every reflection."""

    def __init__(self,mode,pins):
        self.mode = mode
        self.pins = pins
        self.gamma_per_m = mode.gamma_per_m
        self.length_m = mode.line.length_m
        if self.gamma_per_m is None:
            self.to_modes = None
            self.return_path = None
            self.to_diff_V = None
            self._dc = .5*np.linalg.solve(pins.load_siemens,pins.bind.T)
            return
        self.to_modes = mode.to_modes
        reflection,anchor = pins.scattering(mode.s,mode.voltage_modes,mode.current_modes)
        self.return_path = np.exp(-self.gamma_per_m*self.length_m)[:,None]*reflection
        self.direct_to_diff_V = self.pins.diff@anchor
        round_trip = mode.line.unit-self.return_path@self.return_path
        fused = np.linalg.solve(round_trip.T,anchor.T).T
        self.to_fuse_V = fused
        self.to_diff_V = self.pins.diff@fused

    def _z(self,z):
        z = np.asarray(z,dtype=np.float64)
        if not np.isfinite(z).all() or (z<0).any() or (z>self.length_m).any():
            raise ValueError("source position outside line")
        return z

    def transfer(self,z_m,fused=False):
        """Return left/right maps, (..., fused/differential port, source port)."""
        z = self._z(z_m)
        if self.gamma_per_m is None:
            direct = self._dc if fused else self.pins.diff@self._dc
            v = np.broadcast_to(direct,z.shape+direct.shape)
            return v,v
        a = np.exp(-z[...,None]*self.gamma_per_m)[..., :, None]*self.to_modes
        b = np.exp(-(self.length_m-z[...,None])*self.gamma_per_m)[..., :, None]*self.to_modes
        out = self.to_fuse_V if fused else self.to_diff_V
        return out@(a+self.return_path@b), out@(b+self.return_path@a)

    def apply(self,z_m,source_current_A):
        """Return differential terminal volts for arbitrary source/event shape."""
        z = self._z(z_m)
        source = np.asarray(source_current_A)
        if source.ndim<1 or source.shape[-1]!=PORTS:
            raise ValueError("source must end in the 45-conductor dimension")
        if self.gamma_per_m is None:
            both = source@(self.pins.diff@self._dc).T
            both = np.broadcast_to(both,np.broadcast(z[...,None],both).shape)
            return both,both
        initial = source@self.to_modes.T
        a = np.exp(-z[...,None]*self.gamma_per_m)*initial
        b = np.exp(-(self.length_m-z[...,None])*self.gamma_per_m)*initial
        return ((a+b@self.return_path.T)@self.to_diff_V.T,
                (b+a@self.return_path.T)@self.to_diff_V.T)


DT_S = 10.e-12
N_FFT = 8192
TRACE_S = 20.e-9
PRETRIGGER_S = 4.e-9
PULSE_TAU_S = 45.e-12
PULSE_ORDER = 12
PULSE_CHARGE_C = 1.e-15


def _load_key(match):
    return "inf" if np.isinf(match) else str(int(match))


def terminal_invariants(line):
    """DC conservation and passive/reciprocal real-frequency terminal checks."""
    freqs = (1.e6,1.e8,1.e9,5.e9,13.e9,31.e9,49.8e9)
    values = {}
    for match in OUTER_LOADS_OHM:
        pins = Pins(match)
        dc = line.frequency(0.).terminate(match)
        vl,vr = dc.transfer(.21,fused=True)
        charge = pins.load_siemens@(vl+vr)
        report = dict(dc_gain_error_relative=_maximum_error(charge,BIND.T),
                      dc_midpoint_error_relative=_maximum_error(vl,vr),
                      effective_differential_load_ohm=pins.effective_diff_load_ohm)
        reciprocity, negative, minimum = 0., 0., 0.
        for f in freqs:
            y,_ = pins.admittance(2j*np.pi*f)
            reciprocity = max(reciprocity,_maximum_error(y,y.T))
            h = np.linalg.eigvalsh((y+y.T.conj())/2.)
            negative = max(negative,float(-h.min()/h.max()))
            minimum = min(minimum,float(h.min()))
        report.update(reciprocity_error_relative=reciprocity,
                      largest_negative_passivity_eigenvalue_relative=negative,
                      minimum_sampled_eigenvalue_siemens_allowing_roundoff=minimum)
        values[_load_key(match)] = report
    ideal = Pins(200.,0.)
    ideal_values = np.linalg.eigvalsh(ideal.load_siemens)
    names = ("dc_gain_error_relative","dc_midpoint_error_relative",
             "reciprocity_error_relative","largest_negative_passivity_eigenvalue_relative")
    passed = max(x[name] for x in values.values() for name in names)<=1.e-12
    return dict(gate_passed=bool(passed and ideal_values.min()>0),
                frequencies_hz=list(freqs),by_r_match=values,
                ideal_pin_fused_space_min_eigenvalue_siemens=float(ideal_values.min()),
                ideal_or_dc_admittance="45 independent voltages constrained to 18 fused nodes")


def _threshold_crossing(x,t,peak,fraction):
    below = np.flatnonzero(x[:peak] < fraction*x[peak])
    if not len(below):
        return None
    k = below[-1]
    v = (fraction*x[peak]-x[k])/(x[k+1]-x[k])
    return float(t[k]+v*(t[k+1]-t[k]))


def _observe_impulse(raw,shift,n):
    """Invert analytically normalized smooth, causal 1-fC input on one grid."""
    stride = N_FFT//n
    s = shift+2j*np.pi*np.fft.rfftfreq(n,DT_S)
    source = (PULSE_CHARGE_C/DT_S)*np.exp(-s*PRETRIGGER_S)/(1.+s*PULSE_TAU_S)**(PULSE_ORDER+1)
    product = raw[:,::stride,:,:]*source[None,:,None,None]
    nyquist = float(np.max(np.abs(product[:,-1].imag))/np.max(np.abs(product)))
    product[:,-1] = product[:,-1].real
    steps = np.arange(n,dtype=np.float64)
    t0 = steps*DT_S
    exact_numerical_samples = np.fft.irfft(product,n=n,axis=1)*np.exp(shift*t0)[None,:,None,None]
    return (steps-round(PRETRIGGER_S/DT_S))*DT_S,exact_numerical_samples,nyquist


def _impulse_metrics(raw,shift,front,z_source):
    t,big,nyq = _observe_impulse(raw,shift,N_FFT)
    t_s,small,nyq_s = _observe_impulse(raw,shift,N_FFT//2)
    first_clock = int(round(PRETRIGGER_S/DT_S))
    last_clock = first_clock+int(round(TRACE_S/DT_S))
    view = (np.arange(len(t))>=first_clock)&(np.arange(len(t))<last_clock)
    scope = np.arange(len(t_s))<last_clock
    actual = big[0]
    peak_scale = np.max(np.abs(actual[view]))
    # Check both ends and all channels before even the vacuum travel time.
    early = np.max(np.abs(actual[t<front]))/peak_scale
    relation = _maximum_error(actual[view,0],actual[view,1])
    delta = np.max(np.abs(actual[:len(t_s)][scope]-small[0,scope]))/peak_scale
    first, reflection = big[1,:,0,4],big[2,:,0,4]
    window = np.flatnonzero(view)
    p0 = int(window[np.argmax(np.abs(first[window]))])
    p1 = int(window[np.argmax(np.abs(reflection[window]))])
    sense = np.sign(first[p0])
    # Read actual first peak in a window that precedes every optical
    # round-trip contribution, using the conservative c front.
    lead = np.flatnonzero(view & (t < 3.*front))
    peak = int(lead[np.argmax(np.abs(actual[lead,0,4]))])
    signed = actual[:,0,4] * sense
    find10,find90 = (_threshold_crossing(signed,t,peak,f) for f in (.1,.9))
    rise = (find90-find10)*1.e12 if find10 is not None and find90 is not None else None
    first_amp = float(1.e3*actual[peak,0,4])
    row = dict(first_peak_signed_mV=first_amp,first_peak_mV=abs(first_amp),
               first_peak_time_s=float(t[peak]),rise_10_90_ps=rise,
               direct_component_peak_signed_mV=float(first[p0]*1.e3),
               first_round_trip_component_peak_signed_mV=float(reflection[p1]*1.e3),
               first_round_trip_peak_to_peak_ns=float((t[p1]-t[p0])*1.e9),
               first_reflection_to_direct_peak_ratio=float(abs(reflection[p1]/first[p0])),
               strict_prefront_relative=float(early),midpoint_relative=relation,
               comparative_4096_to_8192_relative_on_pretrigger_through_20ns=float(delta),
               nyquist_imag_projection_relative=max(nyq,nyq_s),
               source_z_m=z_source)
    wave = actual[view].transpose(1,0,2).copy()
    return row,t[view],wave


class ImpulseChecks:
    """Record the actual 8192-point midpoint gate during a shared EM/MTL bank."""

    def __init__(self,line,shift_s_inv=5.e8,front_speed_m_s=C_LIGHT):
        if not 0.<shift_s_inv<np.inf or not 0.<front_speed_m_s<=C_LIGHT:
            raise ValueError("causal contour or front uses an invalid value")
        self.line = line
        self.shift = float(shift_s_inv)
        self.z_source = line.length_m/2
        self.front = self.z_source/float(front_speed_m_s)
        self.front_speed_m_s = float(front_speed_m_s)
        self.raw = np.empty((len(OUTER_LOADS_OHM)+1,3,N_FFT//2+1,2,STRIPS),np.complex128)
        self.ready = np.zeros((self.raw.shape[0],self.raw.shape[2]),dtype=bool)
        self.signed_traces = {}
        self.trace_time_s = None

    def record(self,k,mode,terminations,center_source,zero_pin=None):
        if (type(k) not in (int,np.int64,np.int32) or not 0<=k<self.raw.shape[2]
                or mode.line is not self.line or self.ready[:,k].any()):
            raise ValueError("invalid or repeated impulse FFT bin")
        expected = self.shift+2j*np.pi*k/(N_FFT*DT_S)
        src = np.asarray(center_source)
        if abs(mode.s-expected)>2.e-15*abs(expected) or src.shape!=(PORTS,) or not np.isfinite(src).all():
            raise ValueError("invalid actual midpoint spectrum input")
        terms = [terminations[q] for q in OUTER_LOADS_OHM]
        if zero_pin is not None:
            if zero_pin.pins.tau_pin_ps!=0 or zero_pin.pins.r_match_ohm!=200.:
                raise ValueError("zero-pin control changes another parameter")
            terms.append(zero_pin)
        for n,term in enumerate(terms):
            if term.mode is not mode:
                raise ValueError("mixed propagation modes in pin-frequency comparison")
            self.raw[n,0,k] = term.apply(self.z_source,src)
            incident = np.exp(-mode.gamma_per_m*self.z_source)*(mode.to_modes@src)
            self.raw[n,1,k] = term.direct_to_diff_V@incident
            self.raw[n,2,k] = term.direct_to_diff_V@(term.return_path@incident)
            self.ready[n,k] = True

    def finish(self):
        if not self.ready[:len(OUTER_LOADS_OHM)].all():
            raise ValueError("missing nominal causal FFT bins")
        if self.ready[-1].any() and not self.ready[-1].all():
            raise ValueError("incomplete zero-pin ablation")
        labels = [_load_key(x) for x in OUTER_LOADS_OHM]
        if self.ready[-1].all():
            labels.append("200_zero_pin")
        out = {}
        for n,key in enumerate(labels):
            row,self.trace_time_s,self.signed_traces[key] = _impulse_metrics(
                self.raw[n],self.shift,self.front,self.z_source)
            out[key] = row
        pre = max(x["strict_prefront_relative"] for x in out.values())
        asymmetry = max(x["midpoint_relative"] for x in out.values())
        invariant = terminal_invariants(self.line)
        return dict(fft_gate_passed=bool(pre<=1.e-12 and asymmetry<=1.e-12 and invariant["gate_passed"]),
                    maximum_relative_prefront=pre,maximum_relative_midpoint_asymmetry=asymmetry,
                    front_speed_bound_m_s=self.front_speed_m_s,earliest_front_s=self.front,
                    loads=out,terminal_invariants=invariant,
                    diagnostic_waveform=dict(fft=N_FFT,dt_s=DT_S,pretrigger_s=PRETRIGGER_S,
                        fft_period_s=N_FFT*DT_S,laplace_shift_s_inv=self.shift,
                        first_wrap_attenuation_factor=float(np.exp(-self.shift*N_FFT*DT_S)),
                        input_charge_C=PULSE_CHARGE_C, gamma_pulse_order=PULSE_ORDER,
                        gamma_time_constant_s=PULSE_TAU_S, prefront_manually_zeroed=False,
                        zero_pin_ablation_included="200_zero_pin" in out,
                        scope="smooth manufactured midpoint pulse, sampled causal front and nested finite-window check"))


def _endpoint_scatter(mode, endpoint, receiver_ohm):
    """Translate incoming conductor modes to outgoing modes at one endpoint.

    Grounded node voltages are fixed. An open node remains a free voltage
    with a zero imposed external current. A finite resistor stamps node Y.
    """
    S = np.asarray(endpoint.S, dtype=np.float64)
    D = np.asarray(endpoint.D, dtype=np.float64)
    Y = np.asarray(endpoint.load_Siemens, dtype=np.complex128)
    if D.size == 0:
        D = D.reshape(0,S.shape[1])
    n,nodes = S.shape
    if (n != mode.line.port_count or D.shape[1] != nodes or Y.shape != (nodes,nodes)
            or not np.isfinite(Y).all() or np.any(S.sum(axis=1)!=1.)
            or np.any((S!=0.)&(S!=1.))):
        raise ValueError("invalid compiled 0/1 endpoint incidence or load")
    if receiver_ohm is not None:
        if not 0.<receiver_ohm<np.inf:
            raise ValueError("invalid finite observation load")
        Y=Y+D.T@D/receiver_ohm
    unknown = np.ones(nodes,dtype=bool)
    unknown[list(endpoint.ground_indices)] = False
    U = S[:,unknown]
    V,I = mode.voltage_modes,mode.current_modes
    branch = U.T@I
    left = np.block([[V,-U],[branch,Y[np.ix_(unknown,unknown)]]])
    right = np.vstack((-V,branch))
    result = np.linalg.solve(left,right)
    scale = max(float(np.max(np.abs(right))),np.finfo(float).tiny)
    error = float(np.max(np.abs(left@result-right))/scale)
    if error > 1.e-11:
        raise ArithmeticError("modal endpoint KCL or voltage residual")
    f = np.zeros((nodes,n),dtype=np.complex128)
    f[unknown] = result[n:]
    return result[:n],f,D@f,error


class TopologyTermination:
    """Unequal end networks and a full ordered conductor line."""

    def __init__(self, mode, topology, receiver_ohm=None):
        if mode.line.basis_signature != topology.basis_signature:
            raise ValueError("PORT_BASIS_MISMATCH: mode and endpoints")
        if mode.gamma_per_m is None:
            raise ValueError("UNSUPPORTED_DC_BOUNDARY_MODEL: configured finite-line DC")
        self.mode = mode
        self.basis_signature = topology.basis_signature
        self.length_m = mode.line.length_m
        decay = np.exp(-self.length_m*mode.gamma_per_m)[:,None]
        L = _endpoint_scatter(mode,topology.endpoint("minus"),receiver_ohm)
        R = _endpoint_scatter(mode,topology.endpoint("plus"),receiver_ohm)
        self.left_return = decay*L[0]
        self.right_return = decay*R[0]
        self.left_fused,self.right_fused = L[1],R[1]
        self.left_channels,self.right_channels = L[2],R[2]
        self.kcl_residual = max(L[3],R[3])
        self.round_inv = np.linalg.solve(mode.line.unit-self.right_return@self.left_return,mode.line.unit)

    def arrivals(self, left, right):
        a = (left+right@self.right_return.T)@self.round_inv.T
        b = right+a@self.left_return.T
        return a,b

    def observe(self, left, right, fused=False):
        a,b = self.arrivals(left,right)
        outputs = ((self.left_fused,self.right_fused) if fused else
                   (self.left_channels,self.right_channels))
        return a@outputs[0].T,b@outputs[1].T

    def apply(self,z_m,source_current_A,basis_signature,*,fused=False):
        if basis_signature != self.basis_signature:
            raise ValueError("PORT_BASIS_MISMATCH: test current and detector line")
        z = np.asarray(z_m,dtype=float)
        source = np.asarray(source_current_A)
        if (source.ndim<1 or source.shape[-1]!=self.mode.line.port_count
                or not np.isfinite(source).all() or not np.isfinite(z).all()
                or np.any(z<0.) or np.any(z>self.length_m)):
            raise ValueError("invalid current array or position on finite line")
        # A current source at a point launches its modal amplitudes to both ends.
        travel = self.mode.gamma_per_m
        injected = source@self.mode.to_modes.T
        return self.observe(np.exp(-z[...,None]*travel)*injected,
                            np.exp(-(self.length_m-z[...,None])*travel)*injected,
                            fused=fused)
