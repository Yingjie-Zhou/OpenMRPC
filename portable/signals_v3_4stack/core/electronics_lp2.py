"""Exact sampled two-pole NINO transfer and stationary input-noise calibration."""

import math

from electronics_reference import DT_NS, np, v1


def coefficients(tau_ns):
    if not math.isfinite(tau_ns) or not 1.e-4 <= tau_ns <= 1000.:
        raise ValueError("tau must be in [0.0001,1000] ns")
    r = DT_NS / tau_ns
    a = math.exp(-r)
    b = -math.expm1(-r)
    # c = integral_0^r u exp(-u) du. For tiny r use its positive leading term
    # with a short Taylor correction so that subtraction does not lose digits.
    if r < .001:
        c = r*r*(.5 + r*(-1./3. + r*(.125 + r*(-1./30. + r/144.))))
    else:
        c = b - a*r
    return a,b,c,r


def lp2(trace, tau_ns, initial=None):
    """H(s)=(1+s*tau)^-2 exact held-bin update, sampled at each bin end.

    For stages X,Y and input U, X'=aX+bU and Y'=aY+arX+cU.
    Two one-pole kernels implement the triangular recurrence without any
    circular convolution or lookahead. A cache sample labels its held bin.
    """
    a,b,c,r = coefficients(tau_ns)
    if DT_NS/tau_ns >= 36.:
        return trace
    first = trace.copy()
    x0 = None if initial is None else initial[..., 0]
    y0 = None if initial is None else initial[..., 1]
    v1._rc_inplace(first, tau_ns, x0)
    trace *= c/b
    trace[..., 1:] += (a*r/b) * first[..., :-1]
    if x0 is not None:
        trace[..., 0] += (a*r/b) * x0
    v1._rc_inplace(trace, tau_ns, y0)
    return trace


def noise_rms(tau_ns):
    """Stationary prior coefficients and postfilter RMS for unit input RMS."""
    a,b,c,r = coefficients(tau_ns)
    if DT_NS/tau_ns >= 36.:
        return 0.,0.,1.,1.
    d = -math.expm1(-2.*r)
    p11 = b*b/d
    p12 = (a*a*r*p11+b*c)/d
    p22 = (a*a*r*(r*p11+2.*p12)+c*c)/d
    sx = math.sqrt(p11)
    response = p12/sx
    return sx,response,math.sqrt(max(0.,p22-response*response)),math.sqrt(p22)


def lp2_unit_noise(noise, normals, tau_ns):
    """Stationary band-limited trace at unit theoretical postfilter RMS."""
    sx,xy,sy,power = noise_rms(tau_ns)
    if DT_NS/tau_ns >= 36.:
        return noise
    initial = np.empty_like(normals)
    initial[..., 0] = sx * normals[..., 0]
    initial[..., 1] = xy * normals[..., 0] + sy * normals[..., 1]
    return lp2(noise.copy(), tau_ns, initial) / power

