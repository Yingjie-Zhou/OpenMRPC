"""Pole-free vertical twin-pin contacts for the five PCB detector line."""

from functools import lru_cache
import math

import numpy as np

from lead_line import _LeadDC, _LeadTerminated4, itof_endpoints
from mtl4 import BIND, C_LIGHT, DIFF, FUSED, PORTS, STRIPS

_EPS0 = 8.8541878128e-12
_ETA0 = 1.0/(_EPS0*C_LIGHT)
_PITCH_M = .010
_PLUS = np.arange(0,FUSED,2)
_ALL = np.arange(FUSED)
_CURRENT_SCALE_OHM = 120.0
ITOF_TWIN_MODEL = "itof_4stack_twin_pins_v1"


@lru_cache(maxsize=64)
def cylinder_capacitance(lengthwise_x, radius_m, height_m, samples=32):
    """Per-metre vacuum C of circular wires over one grounded image plane.

    Interior charge rings and image rings enforce the finite cylinder
    boundary. Validate off-grid, matrix reciprocity and SPD before use.
    """
    x = np.asarray(lengthwise_x)
    n = len(x)
    angle = 2.0*np.pi*np.arange(samples)/samples
    a, b = np.cos(angle), np.sin(angle)
    src_x = (x[:,None] + .62*radius_m*a).ravel()
    src_y = np.tile(height_m + .62*radius_m*b,n)

    def green(at):
        observe_x = (x[:,None] + radius_m*np.cos(at)).ravel()
        observe_y = np.tile(height_m + radius_m*np.sin(at),n)
        dx = observe_x[:,None] - src_x[None,:]
        top = dx**2 + (observe_y[:,None] + src_y[None,:])**2
        bottom = dx**2 + (observe_y[:,None] - src_y[None,:])**2
        return .5*np.log(top/bottom)

    unit = np.repeat(np.eye(n),samples,axis=0)
    line_charges = np.linalg.solve(green(angle),unit)
    raw = (2.0*np.pi*_EPS0)*np.sum(line_charges.reshape(n,samples,n),axis=1)
    scale = np.max(np.abs(raw))
    reciprocity = float(np.max(np.abs(raw-raw.T))/scale)
    offgrid = float(np.max(np.abs(green(angle+np.pi/samples) @ line_charges-unit)))
    cap = .5*(raw+raw.T)
    if reciprocity>1.e-12 or offgrid>1.e-7 or np.linalg.eigvalsh(cap)[0]<=0.0:
        raise ArithmeticError("finite-cylinder image collocation failed boundary or reciprocity")
    cap.setflags(write=False)
    return cap, dict(reciprocity_relative=reciprocity,offgrid_voltage_error=offgrid,
                      samples_per_cylinder=samples)


def _mode_matrix(z_diff, z_common):
    """Two conductor voltage/current matrix with power-dual pair variables.

    Vdiff=V+−V−, Idiff=(I+−I−)/2. Vcm=(V++V−)/2, Icm=I++I−.
    """
    return np.array([[z_common+.25*z_diff, z_common-.25*z_diff],
                     [z_common-.25*z_diff, z_common+.25*z_diff]])


class VerticalTwinPins4:
    """Four physical segments, one signed detector tap per layer and strip."""

    def __init__(self, geometry, diameter_m=.00075, eps_eff=1.0,
                 negative_stub=False, coupling="two_wire", shield_distance_m=.030,
                 spacing_m=.0034, cylinder_samples=32, *, topology=None, image_exact_odd=False):
        diameter, eps, shield, spacing = map(float,(diameter_m,eps_eff,shield_distance_m,spacing_m))
        if (not 0.0<diameter<spacing<_PITCH_M-diameter or not 1.0<=eps<math.inf
                or not .5*diameter<shield<math.inf or type(negative_stub) is not bool
                or coupling not in ("two_wire","coupled_18")):
            raise ValueError("invalid twin pin geometry")
        taps = np.asarray(geometry.y_m,dtype=np.float64)[geometry.copper]
        if taps.shape != (5,) or not np.isfinite(taps).all() or not (np.diff(taps)>0.0).all():
            raise ValueError("expected five increasing PCB copper plane coordinates")
        self.bind,self.diff = itof_endpoints(topology)
        self.basis_signature = topology.basis_signature if topology is not None else None
        self.n_planes,self.n_strips = len(taps),self.diff.shape[0]
        self.tap_y_m = taps
        self.segment_lengths_m = np.diff(taps)
        self.diameter_m = diameter
        self.eps_eff = eps
        self.negative_stub = negative_stub
        self.coupling = coupling
        self.shield_distance_m = shield
        self.spacing_m = spacing
        self.velocity_m_s = C_LIGHT/np.sqrt(eps)
        self.layer_delay_s = self.segment_lengths_m/self.velocity_m_s
        self.isolated_Z_diff_ohm = 120.0*np.arccosh(spacing/diameter)/np.sqrt(eps)
        x = _PITCH_M*np.arange(STRIPS)[:,None] + .5*spacing*np.array([-1.0,1.0])
        image_checks = {}
        if coupling == "two_wire":
            twin_c,image_checks["pair"] = cylinder_capacitance(tuple(x[0]),.5*diameter,shield,cylinder_samples)
            twin_y = self.velocity_m_s*eps*twin_c
            eig_common = np.sum(twin_y)/2.0
            z_common = .5/eig_common
            if image_exact_odd:
                if not negative_stub:
                    raise ValueError("Phase 1D image-parity calibration requires the T-board stub")
                z_pair = np.linalg.solve(twin_y,np.eye(2))
                diff = np.array([1.,-1.])
                self.isolated_Z_diff_ohm = float(diff@z_pair@diff)
                z_common = float(np.sum(z_pair)/4.)
            self.characteristic_ohm = np.kron(np.eye(STRIPS),_mode_matrix(self.isolated_Z_diff_ohm,z_common))
            z_up = _ETA0*np.arccosh(2.0*shield/diameter)/(2.0*np.pi*np.sqrt(eps))
            z_last = z_up*np.eye(STRIPS)
        else:
            cap,image_checks["array"] = cylinder_capacitance(tuple(x.ravel()),.5*diameter,shield,cylinder_samples)
            cap_top,image_checks["array_plus_only"] = cylinder_capacitance(tuple(x[:,0]),.5*diameter,shield,cylinder_samples)
            self.characteristic_ohm = np.linalg.solve(self.velocity_m_s*eps*cap,np.eye(FUSED))
            z_last = np.linalg.solve(self.velocity_m_s*eps*cap_top,np.eye(STRIPS))
        self.top_characteristic_ohm = self.characteristic_ohm if negative_stub else z_last
        self.image_checks = image_checks
        self.inductance_h_per_m = self.characteristic_ohm / self.velocity_m_s
        self.capacitance_f_per_m = np.linalg.inv(self.characteristic_ohm) / self.velocity_m_s
        lower = (self.characteristic_ohm, np.linalg.inv(self.characteristic_ohm))
        top = (self.top_characteristic_ohm, np.linalg.inv(self.top_characteristic_ohm))
        self._pairs = (lower, lower, lower, top)
        self._connected = (_ALL, _ALL, _ALL, _ALL if negative_stub else _PLUS)
        self._sections = [_ALL] + list(self._connected)
        self._slots = list(np.argmax(self.bind,axis=1).reshape(self.n_planes,self.n_strips))
        if not negative_stub:
            self._slots[-1] = np.arange(STRIPS)
        p = PORTS
        self._v_slots = []
        for section in self._sections[1:]:
            self._v_slots.append(np.arange(p,p+len(section)))
            p += len(section)
        self._i_slots = []
        for section in self._connected:
            self._i_slots.append(np.arange(p,p+len(section)))
            p += len(section)
        self._dimension = p

    @classmethod
    def from_network(cls, em_geometry, network, topology):
        if network.pin_model!=ITOF_TWIN_MODEL:
            raise ValueError("UNSUPPORTED_PIN_MODEL: explicit five-PCB twin network required")
        return cls(em_geometry, topology=topology,**dict(network.pin_parameters))

    def contact(self, mode):
        if mode.line.basis_signature != self.basis_signature:
            raise ValueError("PORT_BASIS_MISMATCH: vertical pins and detector")
        return TwinPinContact4(mode,self)

    def terminate(self, mode, lead, r_match_ohm, contact=None):
        r_match_ohm = float(r_match_ohm)
        if not 0.0<r_match_ohm<=math.inf:
            raise ValueError("termination requires passive resistance or an open circuit")
        if self.basis_signature != lead.basis_signature or self.basis_signature != mode.line.basis_signature:
            raise ValueError("PORT_BASIS_MISMATCH: pins, lead and detector")
        match = self.diff.T @ self.diff / r_match_ohm
        f,h = lead.feed_factors(mode.s)
        if mode.gamma_per_m is None:
            if self.basis_signature is not None:
                raise ValueError("UNSUPPORTED_DC_BOUNDARY_MODEL: configured iTOF DC not certified")
            return _LeadDC(mode,match,f,h)
        if contact is None:
            contact = self.contact(mode)
        if contact.mode is not mode or contact.network is not self:
            raise ValueError("contact belongs to a different detector mode or pin geometry")
        terminal = _LeadTerminated4(mode,self,match,f,h,contact)
        terminal.r_match_ohm = r_match_ohm
        return terminal

    def detector_impedance(self,mode,contact=None):
        """Semi-infinite detector Z in the nine differential feed ports."""
        if contact is None:
            contact = self.contact(mode)
        if contact.mode is not mode or contact.network is not self:
            raise ValueError("contact belongs to a different detector mode or pin geometry")
        return self.diff @ np.linalg.solve(contact.feed_admittance,self.diff.T)


class TwinPinContact4:
    """Dirichlet feed maps without inverting any sine/cosine of a segment."""

    def __init__(self,mode,network):
        if mode.gamma_per_m is None:
            raise ValueError("use the exact ideal-wire KCL limit at DC")
        self.mode = mode
        self.network = network
        matrix = np.zeros((network._dimension,network._dimension),dtype=np.complex128)
        rhs = np.zeros((network._dimension,PORTS+FUSED),dtype=np.complex128)
        shape = network._sections
        slot = network._slots
        mv = mode.voltage_modes
        mi = mode.current_modes * _CURRENT_SCALE_OHM
        # Contact voltages are fixed by physical signed PCB taps.
        matrix[:PORTS,:PORTS] = mv
        rhs[:PORTS,:PORTS] = -mv
        base_ports = np.arange(STRIPS)
        rhs[base_ports, PORTS+slot[0]] = 1.0
        for level in range(1,5):
            rows = level*STRIPS+base_ports
            matrix[rows,network._v_slots[level-1][slot[level]]] = -1.0
        row = PORTS
        end_rows = []
        for wires in network._connected:
            end_rows.append(np.arange(row,row+len(wires)))
            row += len(wires)
        node_rows = []
        for section in shape[1:]:
            node_rows.append(np.arange(row,row+len(section)))
            row += len(section)
        for j,(len_delay,(impedance, admittance),wires) in enumerate(zip(
                network.layer_delay_s,network._pairs,network._connected)):
            arg = mode.s * len_delay
            co, si = np.cosh(arg), np.sinh(arg)
            rr = end_rows[j]
            i_low = network._i_slots[j]
            v_top = network._v_slots[j]
            matrix[np.ix_(rr,i_low)] = -(si/_CURRENT_SCALE_OHM)*impedance
            matrix[rr,v_top] = -1.0
            if j == 0:
                rhs[rr,PORTS+wires] = -co
                rhs[np.ix_(node_rows[j],PORTS+wires)] = -(_CURRENT_SCALE_OHM*si)*admittance
            else:
                v_low = network._v_slots[j-1][wires]
                matrix[rr,v_low] = co
                matrix[np.ix_(node_rows[j],v_low)] = (_CURRENT_SCALE_OHM*si)*admittance
                matrix[node_rows[j-1][wires],i_low] = 1.0
            matrix[node_rows[j],i_low] = -co
        for j in range(1,5):
            rows = node_rows[j-1][slot[j]]
            taps = j*STRIPS+base_ports
            matrix[rows,:PORTS] = mi[taps]
            rhs[rows,:PORTS] = mi[taps]
        solved = np.linalg.solve(matrix,rhs)
        self.short_reflection = solved[:PORTS,:PORTS]
        self.from_feed = solved[:PORTS,PORTS:]
        pin_current = network.bind[:network.n_strips].T @ mi[:network.n_strips]
        bottom = solved[network._i_slots[0]]
        self.feed_drive = (pin_current-pin_current@self.short_reflection-bottom[:,:PORTS])/_CURRENT_SCALE_OHM
        self.feed_admittance = (pin_current@self.from_feed+bottom[:,PORTS:])/_CURRENT_SCALE_OHM

    def scatter(self,match,f,h):
        nino = np.linalg.solve((self.feed_admittance+match)@f+h,self.feed_drive)
        feed = f@nino
        return self.short_reflection+self.from_feed@feed,feed,nino
