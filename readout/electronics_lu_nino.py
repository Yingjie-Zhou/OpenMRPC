"""Measured Lu NINO input loading and causal front-end response for 4-stack signals."""

import bisect
import math

from electronics_lp2 import lp2, lp2_unit_noise
from electronics_reference import DT_NS, SAMPLES, np


REXT_GRID_OHM = (1., 10., 20., 30., 40., 50.)
V_SE_GRID_MV = (0., 10., 20., 30., 40., 50., 60., 100.)
Z_IN_SE_GRID_OHM = (
    (34., 35., 36.5, 38., 39.5, 41., 42.5, 44.),
    (35.5, 36.5, 38., 39.5, 41.5, 43., 45., 48.),
    (40., 41.7, 44.5, 47., 49.5, 52., 55., 63.6),
    (52., 55., 60., 63., 66., 70., 75., 104.),
    (61., 65., 73., 80., 85., 92., 98., 145.),
    (70., 75., 85., 95., 105., 112., 120., 186.),
)
Q_TOT_GRID_FC = (15., 50., 100., 200., 400., 800., 1200., 1600., 2000., 4000.)
TOT_LU_NS = (5., 7.2, 8.5, 9.5, 12.5, 13.6, 14.2, 14.5, 14.8, 15.5)

ZDET_OHM = 30.8
NINO_REFERENCE_DIFF_OHM = 100.
Z_SE_CAP_OHM = 300.
LOAD_RELATIVE_RESIDUAL = 1.e-10
LOAD_MAX_ITERATIONS = 32
MAX_BATCH_EVENTS = 256
THRESHOLD_UA = 22.
NOISE_UA = 4.5
TAU_NS = .75
JITTER_PS = 6.5
STRETCH_NS = 9.25
SEED = 20261204


def _finite(value, name, minimum=0., maximum=math.inf):
    value = float(value)
    if not math.isfinite(value) or not minimum <= value <= maximum:
        raise ValueError("invalid {}".format(name))
    return value


def _match_admittance(r_match_ohm):
    r = float(r_match_ohm)
    if not r > 0.:
        raise ValueError("R_match must be positive or open (+inf)")
    return 1. / r


def _impedance_row(rext_ohm):
    x = _finite(rext_ohm, "R_ext [ohm]", REXT_GRID_OHM[0], REXT_GRID_OHM[-1])
    lower = bisect.bisect_right(REXT_GRID_OHM, x) - 1
    left = np.asarray(Z_IN_SE_GRID_OHM[lower])
    if x == REXT_GRID_OHM[lower]:
        return left
    fraction = (x - REXT_GRID_OHM[lower]) / (REXT_GRID_OHM[lower+1] - REXT_GRID_OHM[lower])
    return left + fraction*(np.asarray(Z_IN_SE_GRID_OHM[lower+1]) - left)


def _zin_single(amplitude, row):
    sampled = np.clip(amplitude, V_SE_GRID_MV[0], V_SE_GRID_MV[-1])
    y = np.interp(sampled, V_SE_GRID_MV, row)
    slope = (row[-1] - row[-2]) / (V_SE_GRID_MV[-1] - V_SE_GRID_MV[-2])
    extra = np.maximum(amplitude-V_SE_GRID_MV[-1],0.)
    cap_span = (Z_SE_CAP_OHM-row[-1])/slope
    return np.where(extra>=cap_span,Z_SE_CAP_OHM,y+slope*np.minimum(extra,cap_span))


def zin_single_ohm(v_se_mV, rext_ohm):
    """Figure 3.23 bilinear impedance, last slope above 100 mV up to 300 ohm."""
    y = np.asarray(v_se_mV, dtype=np.float64)
    if not np.isfinite(y).all() or np.any(y < 0.):
        raise ValueError("single-ended amplitude must be finite and nonnegative")
    return _zin_single(y, _impedance_row(rext_ohm))


def zin_diff_ohm(v_diff_mV, rext_ohm):
    """Differential impedance at a signed terminal voltage."""
    return 2. * zin_single_ohm(.5*np.abs(v_diff_mV), rext_ohm)


def q_th_fC(v_th_mV):
    """Figure 6.4 mapping for the explicit threshold-control voltage."""
    v = np.asarray(v_th_mV, dtype=np.float64)
    if not np.isfinite(v).all() or np.any(v < 0.):
        raise ValueError("threshold-control voltage must be finite and nonnegative")
    return 6.5 + .095*v


def base_tot_ns(charge_fC):
    """Interpolate Figure 6.14 on log charge, clamping to the measured endpoints."""
    q = np.asarray(charge_fC, dtype=np.float64)
    if not np.isfinite(q).all():
        raise ValueError("nonfinite injected charge")
    return np.interp(np.log(np.clip(q, Q_TOT_GRID_FC[0], Q_TOT_GRID_FC[-1])),
                     np.log(Q_TOT_GRID_FC), TOT_LU_NS)


def reflection_tot_ns(charge_fC, width_above_ns, w_1pulse_ref_ns=2.):
    """Continuous reflection widening relative to the single-pulse analog width."""
    ref = _finite(w_1pulse_ref_ns, "single-pulse reference width")
    w = np.asarray(width_above_ns, dtype=np.float64)
    if np.any(w < 0.) or not np.isfinite(w).all():
        raise ValueError("comparator width must be finite and nonnegative")
    return base_tot_ns(charge_fC) + np.maximum(0., w-ref)


def parasitic_coefficients(L_pin_nH, C_pad_pF, z_eq_nom_ohm, z_det_ohm=ZDET_OHM, dt_ns=DT_NS):
    """Bilinear image of the normalized passive L-series/C-shunt transfer."""
    L = _finite(L_pin_nH, "L_pin [nH]")
    C = _finite(C_pad_pF, "C_pad [pF]")
    ze = _finite(z_eq_nom_ohm, "nominal termination [ohm]")
    zs = _finite(z_det_ohm, "Z_det [ohm]")
    dt = _finite(dt_ns, "sample step [ns]")
    if min(ze,zs,dt) <= 0.:
        raise ValueError("terminations and step must be positive")
    split = ze/(zs+ze)
    a = L/(zs+ze) + C*1.e-3*zs*split
    b = L*C*1.e-3*split
    k = 2./dt
    u = a*k
    v = b*k*k
    if not math.isfinite(u) or not math.isfinite(v):
        raise ValueError("parasitics outside representable bilinear coefficients")
    if L == 0. and C == 0.:
        return (1., 0., 0.), (1., 0., 0.)
    if b == 0.:
        d = 1. + u
        num = (1./d, 1./d, 0.)
        den = (1., (1.-u)/d, 0.)
        stable = abs(den[1]) < 1.
    else:
        d = 1. + u + v
        num = (1./d, 2./d, 1./d)
        den = (1., (2.-2.*v)/d, (1.-u+v)/d)
        stable = (abs(den[2]) < 1. and 1.+den[1]+den[2] > 0. and 1.-den[1]+den[2] > 0.)
    if not stable or abs(math.fsum(num)/math.fsum(den)-1.) >= 1.e-10:
        raise ValueError("finite precision cannot resolve stable unity-DC parasitics")
    return num,den


def filter_parasitic(wave, L_pin_nH, C_pad_pF, z_eq_nom_ohm, z_det_ohm=ZDET_OHM, dt_ns=DT_NS):
    """Zero initial conditions with no circular convolution or lookahead."""
    x = np.asarray(wave, dtype=np.float64)
    if x.ndim < 1 or x.shape[-1] < 1 or not np.isfinite(x).all():
        raise ValueError("invalid trace for the L/C filter")
    num,den = parasitic_coefficients(L_pin_nH,C_pad_pF,z_eq_nom_ohm,z_det_ohm,dt_ns)
    if num == (1., 0., 0.) and den == (1., 0., 0.):
        return x
    y = np.empty_like(x, order="C")
    s1 = np.zeros(x.shape[:-1])
    s2 = np.zeros_like(s1)
    for i in range(x.shape[-1]):
        xi = x[...,i]
        yi = num[0]*xi+s1
        s1 = num[1]*xi-den[1]*yi+s2
        s2 = num[2]*xi-den[2]*yi
        y[...,i] = yi
    return y


def solve_loading(v_ref_mV, r_match_ohm, rext_ohm=28., amp_scale=20., L_pin_nH=0., C_pad_pF=0.,
                  z_det_ohm=ZDET_OHM):
    """Recover Vth at the reference load. Return nonlinear Vport and NINO branch I."""
    v = np.asarray(v_ref_mV, dtype=np.float64)
    if not v.size or not np.isfinite(v).all():
        raise ValueError("cached differential voltage must be finite and nonempty")
    gain = _finite(amp_scale, "amp_scale")
    zs = _finite(z_det_ohm, "Z_det [ohm]")
    if gain <= 0. or zs <= 0.:
        raise ValueError("amp_scale and Z_det must be positive")
    gm = _match_admittance(r_match_ohm)
    row = _impedance_row(rext_ohm)
    g_ref = gm + 1./NINO_REFERENCE_DIFF_OHM
    g_nom = gm + .5/row[0]
    nominal = 1./g_nom
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        vth = v*(gain*(1.+zs*g_ref))
        vth = filter_parasitic(vth,L_pin_nH,C_pad_pF,nominal,zs)
        open_abs = np.abs(vth)
        port_abs = open_abs/(1.+zs*g_nom)
        # The measured Zin is nondecreasing and u/Zin(u) is increasing.
        # Iteration starts from the small-signal lower bound on |Vport|.
        positive = open_abs>0.
        normalized = np.ones_like(port_abs)
        for steps in range(LOAD_MAX_ITERATIONS+1):
            zin = 2.*_zin_single(.5*port_abs,row)
            den = 1.+zs*(gm+1./zin)
            np.divide(port_abs*den,open_abs,out=normalized,where=positive)
            error = np.abs(normalized-1.)
            residual = float(error.max())
            if residual < LOAD_RELATIVE_RESIDUAL:
                break
            # Retain each converged coordinate to keep bytes invariant under
            # repartitioning even if harder coordinates need further steps.
            np.copyto(port_abs,open_abs/den,where=error>=LOAD_RELATIVE_RESIDUAL)
        else:
            raise ArithmeticError("Lu NINO loading fixed point failed: {:.6g}".format(residual))
        v_port = np.copysign(port_abs,vth)
        i_nino = 1000.*v_port/zin
    vmax = float(np.max(port_abs))
    return dict(v_port_mV=v_port, i_nino_uA=i_nino, iterations=steps,
                max_relative_residual=residual, nominal_z_eq_ohm=nominal, reference_z_eq_ohm=1./g_ref,
                max_abs_v_port_mV=vmax, samples=int(port_abs.size),
                se_above_100mV_samples=int(np.count_nonzero(port_abs>2.*V_SE_GRID_MV[-1])),
                se_capped_samples=int(np.count_nonzero(zin>=2.*Z_SE_CAP_OHM)))


def _crossings(trace, threshold, stretch, dt_ns=DT_NS):
    """Extract the first comparator/retrigger cluster without making up edges."""
    count,steps = trace.shape
    above = trace >= threshold
    earlier = np.empty_like(above)
    earlier[:,0] = False
    earlier[:,1:] = above[:,:-1]
    row,rise = np.nonzero(above & ~earlier)
    del earlier
    next_above = np.empty_like(above)
    next_above[:,-1] = False
    next_above[:,:-1] = above[:,1:]
    fall_row,fall = np.nonzero(above & ~next_above)
    if not np.array_equal(row,fall_row):
        raise ArithmeticError("paired comparator edge indices differ")
    lead = np.full(count,np.nan)
    analog_width = lead.copy()
    digital_width = lead.copy()
    hit,left,right,analog_right = (np.zeros(count,dtype=bool) for _ in range(4))
    if not len(row):
        return hit,lead,analog_width,digital_width,left,right,analog_right
    tr = rise.astype(np.float64)*dt_ns
    tf = fall.astype(np.float64)*dt_ns
    inside = rise > 0
    rr,cc = row[inside],rise[inside]
    p = trace[rr,cc-1]
    tr[inside] = (cc-1.+(threshold-p)/(trace[rr,cc]-p))*dt_ns
    inside = fall < steps-1
    rr,cc = row[inside],fall[inside]
    p = trace[rr,cc]
    tf[inside] = (cc+(p-threshold)/(p-trace[rr,cc+1]))*dt_ns
    extended = np.maximum(tf,tr+stretch)
    first_on_strip = np.r_[True,row[1:]!=row[:-1]]
    first_in_pulse = np.flatnonzero(np.r_[True,first_on_strip[1:] | (tr[1:]>extended[:-1])])
    last_in_pulse = np.r_[first_in_pulse[1:]-1,len(row)-1]
    owners = row[first_in_pulse]
    first_pulse = np.r_[True,owners[1:]!=owners[:-1]]
    first = first_in_pulse[first_pulse]
    last = last_in_pulse[first_pulse]
    channel = owners[first_pulse]
    hit[channel] = True
    left[channel] = rise[first] == 0
    analog_right[channel] = fall[last] == steps-1
    right[channel] = analog_right[channel] | (extended[last] >= (steps-1)*dt_ns)
    lead[channel] = np.where(left[channel],np.nan,tr[first])
    # At a right touch tf is already the last sampled time. Keep the
    # resulting width and any analytic extension whenever the lead is known.
    live = ~left[channel]
    analog_width[channel[live]] = tf[last[live]]-tr[first[live]]
    digital_width[channel[live]] = extended[last[live]]-tr[first[live]]
    return hit,lead,analog_width,digital_width,left,right,analog_right


def _electronics_draws(event_ids, noise, jitter, seed):
    """Event-keyed independent physical channels with common draws across sweeps."""
    n = len(event_ids)
    jitter_ns = np.zeros((n,9,2))
    source = np.empty((n,9,2,SAMPLES),dtype=np.float64) if noise else None
    prior = np.empty((n,9,2,2),dtype=np.float64) if noise else None
    for i,event_id in enumerate(event_ids):
        rng = np.random.default_rng(np.random.SeedSequence([seed,int(event_id)]))
        lag = rng.standard_normal((9,2))
        jitter_ns[i] = .001*jitter*lag
        if noise:
            source[i] = rng.standard_normal((9,2,SAMPLES))
            prior[i] = rng.standard_normal((9,2,2))
    return jitter_ns,source,prior


def frontend(array_module, wave_mV, r_match_ohm, event_ids, rext_ohm=28., amp_scale=20.,
             L_pin_nH=0., C_pad_pF=0., threshold_uA=THRESHOLD_UA, noise_uA=NOISE_UA,
             tau_ns=TAU_NS, jitter_ps=JITTER_PS, gm_exponent=.5, tot_mode="lu_saturation",
             w_1pulse_ref_ns=2., stretch_ns=STRETCH_NS, v_th_mV=None, seed=SEED, polarity=1):
    """Produce per-strip/end hits and Lu NINO observables for a bounded waveform slab.

    The caller chooses a strip. Returned leads include exactly one independent
    jitter draw per end. Amplitude and Q_in refer to the noiseless injected
    NINO branch; Q_in is the finite-window signed trapezoidal integral.
    """
    if array_module is not np:
        raise ValueError("Lu NINO requires the pinned NumPy provider")
    wave = np.asarray(wave_mV)
    ids = np.asarray(event_ids)
    if (ids.ndim != 1 or not 1 <= len(ids) <= MAX_BATCH_EVENTS or wave.shape != (len(ids),9,2,SAMPLES) or
            ids.dtype.kind not in "iu" or np.any(ids < 0) or
            np.any(ids[1:] <= ids[:-1])):
        raise ValueError("expected ordered event IDs and their 9×2×800 waveform slab")
    if not isinstance(seed,int) or seed < 0 or polarity not in (-1,1):
        raise ValueError("invalid deterministic seed or pickup polarity")
    threshold = _finite(threshold_uA, "current threshold [uA]")
    noise = _finite(noise_uA, "nominal postfilter noise [uA]")
    jitter = _finite(jitter_ps, "end timing jitter [ps]")
    exponent = _finite(gm_exponent, "gm exponent")
    rext = _finite(rext_ohm, "R_ext [ohm]", REXT_GRID_OHM[0], REXT_GRID_OHM[-1])
    nominal_tau = _finite(tau_ns, "nominal lp2 tau [ns]")
    stretch = _finite(stretch_ns, "NINO retrigger gate [ns]")
    reference_width = _finite(w_1pulse_ref_ns, "single-pulse reference width [ns]")
    if threshold <= 0. or nominal_tau <= 0. or tot_mode not in ("lu_saturation","linear_stretch"):
        raise ValueError("nonpositive comparator setting or unsupported TOT mode")
    charge_threshold = None if v_th_mV is None else float(q_th_fC(v_th_mV))
    gm = math.exp(exponent*math.log(28./rext))
    tau = nominal_tau/gm
    effective_noise = noise/math.sqrt(gm)
    loaded = solve_loading(wave,r_match_ohm,rext,amp_scale,L_pin_nH,C_pad_pF)
    branch = loaded.pop("i_nino_uA")
    del loaded["v_port_mV"]
    if polarity < 0:
        branch *= -1.
    peak = branch.max(axis=-1)
    charge = np.trapz(branch,dx=DT_NS,axis=-1)
    signal = lp2(branch,tau)
    lag,source,prior = _electronics_draws(ids,effective_noise,jitter,seed)
    if source is not None:
        signal += effective_noise*lp2_unit_noise(source,prior,tau)
        del source,prior
    shape = wave.shape[:-1]
    pulse = _crossings(signal.reshape(-1,SAMPLES),threshold,stretch)
    hit,lead,analog_width,digital_width,left,right,analog_right = (x.reshape(shape) for x in pulse)
    current_hit = hit.copy()
    if charge_threshold is not None:
        hit &= charge >= charge_threshold
        lead[~hit] = np.nan
        analog_width[~hit] = np.nan
        digital_width[~hit] = np.nan
        left &= hit
        right &= hit
    tot = np.full(shape,np.nan)
    seen = np.isfinite(analog_width)
    if tot_mode == "lu_saturation":
        tot[seen] = reflection_tot_ns(charge[seen],analog_width[seen],reference_width)
    else:
        tot[seen] = digital_width[seen]
    digital_over_window = seen & (lead+tot >= (SAMPLES-1)*DT_NS)
    # Keep the legacy right-boundary mask for diagnostics only. A valid TOT
    # may extend past the analog waveform window.
    right |= digital_over_window
    loaded["analog_right_touch_n"] = int(np.count_nonzero(analog_right))
    loaded["digital_tot_over_window_n"] = int(np.count_nonzero(digital_over_window))
    lead += lag
    match = float(r_match_ohm)
    metadata = dict(amp_scale=float(amp_scale),rext_ohm=rext,tot_mode=tot_mode,polarity=int(polarity),
        r_match_ohm=None if math.isinf(match) else match, L_pin_nH=float(L_pin_nH), C_pad_pF=float(C_pad_pF),
        nominal_tau_ns=nominal_tau,tau_eff_ns=tau,noise_uA=noise,noise_eff_uA=effective_noise,
        threshold_uA=threshold,jitter_ps=jitter,seed=seed,gm_rel=gm,gm_exponent=exponent,
        stretch_ns=stretch,w_1pulse_ref_ns=reference_width,
        threshold_control_mV=None if v_th_mV is None else float(v_th_mV),
        charge_threshold_fC=charge_threshold,threshold_mapping="6.5 + 0.095 * v_th_mV",
        charge_threshold_applied=charge_threshold is not None,
        charge_integral="Signed noiseless NINO branch over retained 25-ps window; uA*ns=fC.",
        impedance_interpolation="Rext and single-ended amplitude bilinear; terminal slope to 300 ohm.",
        tot_interpolation="Log-charge piecewise linear between measured knots and clamped endpoints.",
        pulse_width="First interpolated rise to the last analog fall, or the final sample for a right touch.",
        tot_window_policy="Retain right-touch and extended TOT. Count first retrigger clusters that remain "
                          "high at the final analog sample, and finite digital lead + TOT at/after that sample "
                          "before jitter. The legacy right_censored mask is diagnostic only.",
        parasitic_transfer="Unity-DC bilinear L/C at nominal small-signal parallel load before nonlinear branch update.",
        jitter_convention="Independent end jitter on leads only, with no additional TDC term.",
        loading=loaded)
    return dict(leading_ns=lead,tot_ns=tot,I_pk_uA=peak,Q_in_fC=charge,
                threshold_hit=hit,current_threshold_hit=current_hit,tot_valid=np.isfinite(tot),
                left_censored=left,right_censored=right,analog_width_ns=analog_width,
                analog_right_touch=analog_right,digital_tot_over_window=digital_over_window,
                metadata=metadata)
