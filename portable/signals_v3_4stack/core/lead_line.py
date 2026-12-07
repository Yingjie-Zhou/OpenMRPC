"""One 100-ohm differential lead per fused pair of the 45-port detector."""

import math

import numpy as np

from mtl4 import BIND, DIFF, FUSED, PORTS, Pins


_DIFF_GRAM = DIFF.T @ DIFF
_DIFF_PROJ = 0.5 * _DIFF_GRAM
_COMMON_LOAD = (np.eye(FUSED) - _DIFF_PROJ) / 50.0
_BIND_GRAM = BIND.T @ BIND
ITOF_LEAD_MODEL = "itof_4stack_lead_v1"


def itof_endpoints(topology):
    """The measured twin-pin and lead models use symmetric five-PCB endpoints."""
    if topology is None:
        return BIND,DIFF
    ends = [topology.endpoint(end) for end in ("minus","plus")]
    S,D = (np.asarray(getattr(ends[0],key),dtype=float) for key in ("S","D"))
    if (S.shape!=BIND.shape or D.shape!=DIFF.shape or
            not np.array_equal(S,BIND) or not np.array_equal(D,DIFF) or
            any(e.ground_indices or not np.array_equal(e.S,S) or not np.array_equal(e.D,D) for e in ends)):
        raise ValueError("UNSUPPORTED_ITOF_PIN_LEAD_BASIS: require five PCB planes, nine symmetric pairs")
    return S,D


class LeadLine4:
    """Linear differential feed-to-NINO network, shared by all nine strips.

    The reported NINO voltage is after the series pin inductance, across
    the input resistance and parallel pad capacitance. L_pin, C_pad and
    Zin are differential quantities. The inherited common mode is two
    symmetrical 50-ohm shunts. Distinct pairs share only the detector
    coupling. R_match is a shunt at the detector fuse, before the lead.
    """

    def __init__(self, lead_length_m=.035, lead_z_diff_ohm=100., lead_v_m_s=1.65e8,
                 lead_loss_model="lossless", zin_diff_ohm=100.,
                 l_pin_h=0., c_pad_f=0., lead_copper_width_m=.00035, *, topology=None):
        p = tuple(map(float, (lead_length_m, lead_z_diff_ohm, lead_v_m_s,
                              zin_diff_ohm, l_pin_h, c_pad_f, lead_copper_width_m)))
        length, impedance, velocity, zin, inductance, capacitance, width = p
        if (not 0. <= length < math.inf or not 0. < impedance < math.inf
                or not 0. < velocity <= 299792458.0 or not 0. < zin <= math.inf
                or not 0. <= inductance < math.inf or not 0. <= capacitance < math.inf
                or not 0. < width < math.inf or lead_loss_model not in ("lossless", "fr4_copper")):
            raise ValueError("invalid passive lead or NINO parameters")
        self.lead_length_m = length
        self.lead_z_diff_ohm = impedance
        self.lead_v_m_s = velocity
        self.lead_loss_model = lead_loss_model
        self.zin_diff_ohm = zin
        self.l_pin_h = inductance
        self.c_pad_f = capacitance
        self.lead_copper_width_m = width
        self.delay_s = length / velocity
        self._l_per_m = impedance / (2.0 * velocity)
        self._c_per_m = 2.0 / (impedance * velocity)
        self.basis_signature = topology.basis_signature if topology is not None else None
        self.bind,self.diff = itof_endpoints(topology)
        self._gram = self.diff.T@self.diff
        self._proj = .5*self._gram
        self._unit = np.eye(self.diff.shape[1])
        self._common_load = (self._unit-self._proj)/50.0

    @classmethod
    def from_network(cls, network, topology):
        if network.lead_model != ITOF_LEAD_MODEL:
            raise ValueError("UNSUPPORTED_LEAD_MODEL: explicit iTOF lead required")
        p = network.lead_parameters
        supported = {"length_m","velocity_m_s","z0_diff_ohm","loss_model","series_ohm",
                     "pad_capacitance_F","pin_inductance_H","copper_width_m"}
        if set(p)-supported or p["series_ohm"]!=0.:
            raise ValueError("UNSUPPORTED_LEAD_PARAMETERS: iTOF zero series reference")
        return cls(lead_length_m=p["length_m"],lead_v_m_s=p["velocity_m_s"],
                   lead_z_diff_ohm=p["z0_diff_ohm"],lead_loss_model=p["loss_model"],
                   zin_diff_ohm=network.frontend_input_impedance_ohm, l_pin_h=p["pin_inductance_H"],
                   c_pad_f=p["pad_capacitance_F"],lead_copper_width_m=p.get("copper_width_m",.000254),
                   topology=topology)

    def _line_parameters(self, s):
        if self.lead_loss_model == "lossless":
            return s * self._l_per_m, s * self._c_per_m
        # Uniform Debye relaxation density per log pole frequency,
        # analytically integrated between 1 MHz and 200 GHz. Positive
        # capacitance/polarization terms guarantee a passive, causal shunt.
        # Nominal velocity and tan(delta)=.02 anchor the 1 GHz real C.
        from copper import WIDTH_M, z_strip_ohm_per_m
        low, high = 2.e6 * math.pi, 4.e11 * math.pi
        point = 2.e9j * math.pi
        ref = np.log((point + high) / (point + low))
        span = -0.02 * self._c_per_m / ref.imag
        cap_inf = self._c_per_m - span * ref.real
        cap = cap_inf + span * np.log((s + high) / (s + low))
        resistance = z_strip_ohm_per_m(s) * WIDTH_M / self.lead_copper_width_m
        return s * self._l_per_m + resistance, s * cap

    def feed_factors(self, s):
        """Maps V_nino to (V_feed, I_into_lead), in the 18-node basis.

        The ABCD entries use their entire cosh/sinhc form so no division
        by sin or cos is needed even at DC or a half/quarter wavelength.
        """
        s = complex(s)
        if not np.isfinite(s) or s.real < 0.0:
            raise ValueError("invalid lead frequency")
        load = self._common_load + (1.0 / self.zin_diff_ohm + s * self.c_pad_f) * self._gram
        far_voltage = self._unit + (0.5 * s * self.l_pin_h) * (self._proj @ load)
        if self.lead_length_m == 0.0:
            return far_voltage, load
        z, y = self._line_parameters(s)
        a = np.sqrt(z * y) * self.lead_length_m
        a2 = a * a
        sinhc = 1.0 + a2 / 6.0 + a2 * a2 / 120.0 if abs(a) < 1.0e-4 else np.sinh(a) / a
        distance_factor = self.lead_length_m * sinhc
        diag = np.cosh(a)
        return (diag * far_voltage + (z * distance_factor) * load,
                (y * distance_factor) * far_voltage + diag * load)

    def terminate(self, mode, r_match_ohm, tau_pin_ps=24., z_pin_ohm=50., contact=None):
        """Whole detector and both identical lead terminations at one s."""
        if not 0.0 < r_match_ohm <= math.inf:
            raise ValueError("R_match must be positive or open")
        if self.basis_signature != mode.line.basis_signature:
            raise ValueError("PORT_BASIS_MISMATCH: lead and detector")
        if self.basis_signature is not None:
            raise ValueError("configured iTOF lead must use its declared physical pin network")
        pins = Pins(r_match_ohm, tau_pin_ps, z_pin_ohm)
        match = _DIFF_GRAM / r_match_ohm
        f, h = self.feed_factors(mode.s)
        if mode.gamma_per_m is None:
            return _LeadDC(mode, match, f, h)
        if contact is None:
            contact = LeadContact4(mode, tau_pin_ps, z_pin_ohm)
        if (contact.mode is not mode or contact.pins.z_pin != pins.z_pin
                or contact.pins.tau_pin_ps != pins.tau_pin_ps):
            raise ValueError("lead contact was factored for another detector, frequency or pin")
        return _LeadTerminated4(mode, pins, match, f, h, contact)


class LeadContact4:
    """Shared factor for all lead/loading variants at one detector frequency."""

    def __init__(self, mode, tau_pin_ps=24., z_pin_ohm=50.):
        if mode.gamma_per_m is None:
            raise ValueError("DC uses the resistive node limit")
        self.mode = mode
        self.pins = Pins(math.inf, tau_pin_ps, z_pin_ohm)
        co, si = self.pins.propagation(mode.s)
        mv, mi = mode.voltage_modes, mode.current_modes * z_pin_ohm
        up, down = co * mv, si * mi
        kc, kv = co * mi, si * mv
        right_hand = np.concatenate((-up + down, BIND), axis=1)
        factors = np.linalg.solve(up + down, right_hand)
        self.short_reflection = factors[:, :PORTS]
        self.from_feed = factors[:, PORTS:]
        current = BIND.T @ (kc + kv)
        self.feed_admittance = current @ self.from_feed / z_pin_ohm
        self.feed_drive = (BIND.T @ (kc - kv) - current @ self.short_reflection) / z_pin_ohm

    def scatter(self, match, f, h):
        nino = np.linalg.solve((self.feed_admittance + match) @ f + h, self.feed_drive)
        feed = f @ nino
        reflect = self.short_reflection + self.from_feed @ feed
        return reflect, feed, nino


class _LeadTerminated4:
    def __init__(self, mode, pins, match, f, h, contact):
        reflect, feed, nino = contact.scatter(match, f, h)
        self.mode = mode
        self.pins = pins
        self.length_m = mode.line.length_m
        self.gamma_per_m = mode.gamma_per_m
        self.to_modes = mode.to_modes
        self.return_path = np.exp(-self.gamma_per_m*self.length_m)[:, None] * reflect
        trip = mode.line.unit - self.return_path @ self.return_path
        outgoing = np.linalg.solve(trip.T, np.concatenate((feed, nino), axis=0).T).T
        _, self.diff = itof_endpoints(mode.line.topology)
        endpoints = self.diff.shape[1]
        self.basis_signature = mode.line.basis_signature
        self.to_feed_fuse_V = outgoing[:endpoints]
        self.to_fuse_V = outgoing[endpoints:]
        self.to_feed_diff_V = self.diff @ self.to_feed_fuse_V
        self.to_diff_V = self.diff @ self.to_fuse_V

    def _positions(self, z_m):
        z = np.asarray(z_m, dtype=np.float64)
        if not np.isfinite(z).all() or np.any(z < 0.0) or np.any(z > self.length_m):
            raise ValueError("source position outside detector line")
        return z

    def _output(self, fused, at):
        if at == "nino":
            return self.to_fuse_V if fused else self.to_diff_V
        if at == "feed":
            return self.to_feed_fuse_V if fused else self.to_feed_diff_V
        raise ValueError("choose nino or feed voltage")

    def transfer(self, z_m, fused=False, at="nino"):
        z = self._positions(z_m)
        a = np.exp(-z[..., None]*self.gamma_per_m)[..., :, None] * self.to_modes
        b = np.exp(-(self.length_m-z[..., None])*self.gamma_per_m)[..., :, None] * self.to_modes
        out = self._output(fused, at)
        return out @ (a + self.return_path @ b), out @ (b + self.return_path @ a)

    def apply(self, z_m, source_current_A, fused=False, at="nino"):
        z = self._positions(z_m)
        source = np.asarray(source_current_A)
        if source.ndim == 0 or source.shape[-1] != self.mode.line.port_count:
            raise ValueError("source does not match the detector conductor basis")
        injected = source @ self.to_modes.T
        a = np.exp(-z[..., None] * self.gamma_per_m) * injected
        b = np.exp(-(self.length_m-z[..., None]) * self.gamma_per_m) * injected
        out = self._output(fused, at)
        return ((a+b @ self.return_path.T) @ out.T,
                (b+a @ self.return_path.T) @ out.T)


class _LeadDC:
    def __init__(self, mode, match, f, h):
        self.length_m = mode.line.length_m
        self.gamma_per_m = None
        # I_lead,dc=H*V_nino. A short ideal lead is included exactly.
        load = match @ f + h
        per_m = getattr(mode.line, "dc_strip_ohm_per_m", 0.0)
        r = per_m * self.length_m
        # Node equations in end-sum and end-difference coordinates. No
        # singular 1/R term when the 45 detector wires are perfect shorts.
        self._sum = np.linalg.solve(load, BIND.T)
        self._difference = np.linalg.solve(r*load + 2.0*_BIND_GRAM@f, r*BIND.T)
        self._f = f

    def transfer(self, z_m, fused=False, at="nino"):
        z = np.asarray(z_m, dtype=np.float64)
        if not np.isfinite(z).all() or np.any(z < 0.0) or np.any(z > self.length_m):
            raise ValueError("source position outside detector line")
        if at not in ("nino", "feed"):
            raise ValueError("choose nino or feed voltage")
        transform = self._f if at == "feed" else np.eye(FUSED)
        if not fused:
            transform = DIFF @ transform
        a = transform @ self._sum
        b = (1.0-2.0*z[..., None,None]/self.length_m) * (transform @ self._difference)
        return .5*(a+b), .5*(a-b)

    def apply(self, z_m, source_current_A, fused=False, at="nino"):
        current = np.asarray(source_current_A)
        if current.ndim == 0 or current.shape[-1] != PORTS:
            raise ValueError("expected a 45-conductor source vector")
        left, right = self.transfer(z_m, fused=fused, at=at)
        return (left @ current[..., None])[..., 0], (right @ current[..., None])[..., 0]
