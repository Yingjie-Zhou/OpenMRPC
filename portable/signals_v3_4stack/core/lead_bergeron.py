"""Lossless scalar Bergeron line with a causal resistive detector source and Lu terminal."""

import math

from electronics_lu_nino import (DT_NS, V_SE_GRID_MV, Z_SE_CAP_OHM, ZDET_OHM,
                                  _finite, _impedance_row, _match_admittance, np)


def open_circuit_from_reference(v_ref_mV,r_match_ohm,reference_nino_ohm=100.,
                                z_det_ohm=ZDET_OHM,source_scale=1.):
    """Approximate source reconstruction only for a resistive reference load.

    This inversion is exact for the scalar Thevenin reference; it cannot undo
    reflections in a loaded 45-conductor detector trace.
    """
    zr = _finite(reference_nino_ohm,"reference terminal resistance")
    zd = _finite(z_det_ohm,"detector resistance")
    scale = _finite(source_scale,"source gain")
    if min(zr,zd,scale)<=0.:
        raise ValueError("reference impedances and source gain must be positive")
    v = np.asarray(v_ref_mV,dtype=np.float64)
    if not np.isfinite(v).all():
        raise ValueError("nonfinite reference waveform")
    return v*(scale*(1.+zd*(_match_admittance(r_match_ohm)+1./zr)))


class _Terminal:
    """Invert the monotone local linear-capacitor/nonlinear-resistor equation."""

    def __init__(self,rext,series,gc,linear_nino_ohm):
        row = _impedance_row(rext)
        self.a = 1.+series*gc
        self.series = series
        self.z_linear = linear_nino_ohm
        if self.z_linear is not None:
            self.z_linear = _finite(self.z_linear,"linear NINO impedance")
            if self.z_linear<=0.:
                raise ValueError("linear NINO impedance must be positive")
            self.conductance = 1./self.z_linear
            self.denom = self.a+series*self.conductance
            return
        edge_slope = (row[-1]-row[-2])/(V_SE_GRID_MV[-1]-V_SE_GRID_MV[-2])
        vmax = 2.*(V_SE_GRID_MV[-1]+(Z_SE_CAP_OHM-row[-1])/edge_slope)
        v = np.r_[2.*np.asarray(V_SE_GRID_MV),vmax]
        z = np.r_[2.*row,2.*Z_SE_CAP_OHM]
        self.q_edges = v*(self.a+series/z)
        self.slope = np.r_[np.diff(z)/np.diff(v),0.]
        self.intercept = z-v*self.slope
        if not (np.all(np.diff(self.q_edges)>0.) and np.all(self.intercept>0.)):
            raise ValueError("nonmonotone load equation")

    def solve(self,rhs):
        if self.z_linear is not None:
            v = rhs/self.denom
            return v,v*self.conductance
        q = np.abs(rhs)
        segment = np.searchsorted(self.q_edges,q,side="right")-1
        m,o = self.slope[segment],self.intercept[segment]
        # q = a*u + K*u/(o+m*u). Calculate the nonnegative quadratic root
        # with the cancellation-safe expression in either sign of B.
        B = self.a*o+self.series-q*m
        A = self.a*m
        C = q*o
        D = np.hypot(B,2.*np.sqrt(A*C))
        denom = D+B
        u = np.empty_like(q)
        positive_b = B>=0.
        np.divide(2.*C,denom,out=u,where=positive_b)
        np.divide(D-B,2.*A,out=u,where=~positive_b)
        v = np.copysign(u,rhs)
        return v,v/(o+m*u)


def _delay(delay_ns,dt_ns):
    f = delay_ns/dt_ns
    step = math.floor(f)
    fraction = f-step
    if fraction<1.e-12:
        fraction = 0.
    elif 1.-fraction<1.e-12:
        step += 1
        fraction = 0.
    if step<1:
        raise ValueError("a positive lead needs at least one sample of flight time")
    return int(step),fraction


def _past(history,t,step,fraction,zero):
    newest = t-step
    if newest<0:
        return zero
    value = history[...,newest]
    if not fraction:
        return value
    previous = zero if newest==0 else history[...,newest-1]
    return (1.-fraction)*value+fraction*previous


def solve_bergeron(open_circuit_mV,r_match_ohm,z_det_ohm=ZDET_OHM,
                   lead_length_m=.035,lead_z_diff_ohm=100.,lead_v_m_s=1.65e8,
                   dt_ns=DT_NS,rext_ohm=28.,L_pin_nH=0.,C_pad_pF=0.,
                   linear_nino_ohm=None):
    """Solve a scalar causal detector -> Rmatch -> line -> series L/shunt C/NINO.

    The input is the detector's open-circuit fusion voltage excluding Rmatch.
    A lossless line uses a passive two-tap interpolation of already-computed
    wave histories. The interpolation represents linear paths between past
    samples and can spread a discontinuity over the two neighboring samples.
    L and C use trapezoidal companion states. There is no lookahead and a
    zero-length line reduces to the directly loaded detector circuit.
    """
    source = np.asarray(open_circuit_mV,dtype=np.float64)
    if source.ndim<1 or not source.size or not np.isfinite(source).all():
        raise ValueError("expected a finite open-circuit waveform")
    gmatch = _match_admittance(r_match_ohm)
    zd = _finite(z_det_ohm,"detector source resistance")
    length = _finite(lead_length_m,"lead length")
    z0 = _finite(lead_z_diff_ohm,"lead differential impedance")
    velocity = _finite(lead_v_m_s,"lead wave speed")
    dt = _finite(dt_ns,"sample step")
    L = _finite(L_pin_nH,"L_pin")
    C = _finite(C_pad_pF,"C_pad")
    if min(zd,z0,velocity,dt)<=0.:
        raise ValueError("source impedance, propagation and sample step must be positive")
    if length:
        delay_ns = 1.e9*length/velocity
        step,fraction = _delay(delay_ns,dt)
        near_out = np.empty_like(source,order="C")
        far_out = np.empty_like(source,order="C")
    else:
        delay_ns = 0.
        step,fraction = 0,0.
    # KCL at the fusion node: Rmatch is part of the near-end source, not
    # a shunt on the NINO side of the transmission line.
    rf = 1./(1./zd+gmatch)
    fusion_scale = rf/zd
    launch = z0/(z0+rf)
    gamma = (rf-z0)/(rf+z0)
    rl,gc = 2.*L/dt,2.e-3*C/dt
    series = (z0 if length else rf)+rl
    terminal = _Terminal(rext_ohm,series,gc,linear_nino_ohm)
    zero = np.zeros(source.shape[:-1])
    hL,hC = zero,zero
    vf = np.empty_like(source,order="C")
    vn = np.empty_like(source,order="C")
    branch = np.empty_like(source,order="C")
    residual = 0.
    absolute_residual = 0.
    subnormal_drives = 0
    normal_min = np.finfo(np.float64).tiny
    for n in range(source.shape[-1]):
        generator = fusion_scale*source[...,n]
        if length:
            returned = _past(far_out,n,step,fraction,zero)
            near_out[...,n] = launch*generator+gamma*returned
            arriving = _past(near_out,n,step,fraction,zero)
            drive = 2.*arriving
            vf[...,n] = near_out[...,n]+returned
        else:
            drive = generator
        rhs = drive-hL-series*hC
        v,i_nino = terminal.solve(rhs)
        iC = gc*v+hC
        current = i_nino+iC
        vl = rl*current+hL
        vport = v+vl
        vn[...,n] = v
        branch[...,n] = 1000.*i_nino
        if length:
            far_out[...,n] = vport-arriving
        else:
            vf[...,n] = vport
        if C:
            hC = -gc*v-iC
        if L:
            hL = -rl*current-vl
        error = np.abs(v+series*(gc*v+i_nino)-rhs)
        magnitude = np.abs(rhs)
        # The absolute spacing is fixed in the subnormal range. Keep the
        # physical state intact and use an absolute-roundoff gate there.
        normalized = error/np.maximum(magnitude,normal_min)
        residual = max(residual,float(normalized.max()))
        absolute_residual = max(absolute_residual,float(error.max()))
        subnormal_drives += int(np.count_nonzero((magnitude>0.) & (magnitude<normal_min)))
    if not (np.isfinite(vn).all() and np.isfinite(branch).all() and residual<1.e-10):
        raise ArithmeticError("Bergeron terminal solution failed its residual gate")
    return dict(v_fusion_mV=vf,v_nino_mV=vn,i_nino_uA=branch,metadata=dict(
        source="causal scalar open-circuit Thevenin fusion voltage; Rmatch at detector end",
        model="lossless Bergeron, past-sample passive fractional delay, trapezoidal L/C",
        lead_length_m=length,lead_z_diff_ohm=z0,lead_v_m_s=velocity,dt_ns=dt,
        one_way_delay_ns=delay_ns,whole_delay_steps=step,fractional_delay_steps=fraction,
        near_reflection_coefficient=gamma,near_source_resistance_ohm=rf,
        rext_ohm=float(rext_ohm),L_pin_nH=L,C_pad_pF=C,linear_nino_ohm=linear_nino_ohm,
        max_relative_residual=residual,max_absolute_residual_mV=absolute_residual,
        residual_relative_denominator_floor_mV=normal_min,subnormal_drive_samples=subnormal_drives,
        max_abs_v_nino_mV=float(abs(vn).max()),
        samples=int(vn.size),se_above_100mV_samples=int(np.count_nonzero(abs(vn)>200.)) if linear_nino_ohm is None else 0))
