"""Causal copper strip impedance and the exact resistive 45-port DC limit."""
from pathlib import Path

import numpy as np

import mtl4
if Path(mtl4.__file__).resolve()!=Path(__file__).resolve().with_name("mtl4.py"):
    raise ImportError("MTL provider must be the release-local solver")


MU0_H_M = 4.0 * np.pi * 1.0e-7
CONDUCTIVITY_S_M = 5.80e7
WIDTH_M = .007
THICKNESS_M = 35.0e-6
ED_RQ_M = 1.50e-6
R_DC_OHM_M = 1.0 / (CONDUCTIVITY_S_M * WIDTH_M * THICKNESS_M)
COTH_TAU_S = MU0_H_M * CONDUCTIVITY_S_M * THICKNESS_M**2 / 4.0
SKIN_FACTOR_OHM_SQRT_S_M = np.sqrt(MU0_H_M / CONDUCTIVITY_S_M) / (2.0 * WIDTH_M)
ROUGH_MODELS = ("smooth", "causal_ed", "none")


def z_strip_ohm_per_m(s, roughness="smooth"):
    """Exact symmetric field slab plus optional causal ED roughness excess.

    Both broad faces carry current. The slab is the thickness-only model,
    so it makes no approximation to its coth response. It keeps the
    stipulated uniform per-width geometry and omits edge/proximity terms.
    The optional correction is Eq. 17 of Dmitriev-Zdorov et al., 2018,
    scaled by the two-face high-frequency skin impedance. Using an additive
    correction preserves the exact slab DC and the Hammerstad real excess.
    """
    a = np.asarray(s, dtype=np.complex128)
    if not np.isfinite(a).all() or np.any(a.real < 0.0):
        raise ValueError("copper impedance requires the closed right half-plane")
    if roughness not in ROUGH_MODELS:
        raise ValueError("unknown copper roughness model")
    if roughness == "none":
        return np.zeros_like(a)
    y = a * COTH_TAU_S
    u = np.sqrt(y)
    tiny = np.abs(y) < 1.0e-4
    # Avoid division by zero at DC. The omitted Taylor term is O(y^4).
    safe_u = np.where(tiny, 1.0, u)
    small = np.where(tiny, y, 0.0)
    series = 1.0 + small / 3.0 - small**2 / 45.0 + 2.0*small**3 / 945.0
    smooth = R_DC_OHM_M * np.where(tiny, series, safe_u / np.tanh(safe_u))
    if roughness == "smooth":
        return smooth
    v = 0.7 * MU0_H_M * CONDUCTIVITY_S_M * ED_RQ_M**2 * a
    w = np.sqrt(v)
    correction = (np.log1p(2.0*w/(1.0+v)) + 2.0*np.arctan(w)) / np.pi
    return smooth + SKIN_FACTOR_OHM_SQRT_S_M * np.sqrt(a) * correction


class CopperLine4(mtl4.Line4):
    """Fixed v1 shunt and pins with uniform causal copper series addition."""

    def __init__(self, C0, C_inf, length_m=mtl4.LENGTH_M, roughness="smooth", *,
                 topology=None, basis_signature=None, strip_widths_m=None):
        super().__init__(C0, C_inf, length_m=length_m, topology=topology,basis_signature=basis_signature)
        if roughness not in ROUGH_MODELS:
            raise ValueError("unknown copper roughness model")
        self.roughness = roughness
        self.dc_strip_ohm_per_m = 0.0 if roughness == "none" else R_DC_OHM_M
        self.copper_scale = self.unit
        if topology is not None:
            widths = np.asarray(strip_widths_m,dtype=float)
            if widths.shape!=(self.port_count,) or not np.isfinite(widths).all() or np.any(widths <= 0.):
                raise ValueError("compiled copper width is missing or invalid")
            self.copper_scale = np.diag(WIDTH_M/widths)

    @classmethod
    def from_compiled(cls, geometry, topology, reference, roughness="smooth"):
        frame = geometry.require_uniform_mtl()
        sizes = tuple(frame.intervals_by_id[k] for k in topology.conductor_ids)
        if tuple(reference["conductor_ids"])!=tuple(topology.conductor_ids):
            raise ValueError("PORT_BASIS_MISMATCH: physical copper and EM")
        lo,hi = frame.longitudinal_m
        return cls(reference["C0"],reference["C_inf"],length_m=hi-lo,roughness=roughness,
                   topology=topology,basis_signature=reference["basis_signature"],
                   strip_widths_m=tuple(b-a for a,b in sizes))

    def frequency(self, s, shunt_per_m=None):
        root = complex(s)
        if self.roughness == "none":
            return super().frequency(root, shunt_per_m=shunt_per_m)
        series = root*self.L + z_strip_ohm_per_m(root, self.roughness)*self.copper_scale
        if root == 0.0:
            if self.topology is not None:
                raise ValueError("UNSUPPORTED_DC_BOUNDARY_MODEL: finite configured copper network")
            if shunt_per_m is not None and np.any(mtl4._reciprocal(shunt_per_m, "DC shunt")):
                raise ValueError("resistive DC divider requires insulated, open DC shunts")
            return DCMode4(self, series)
        return super().frequency(root, shunt_per_m=shunt_per_m, series_per_m=series)


class DCMode4:
    """Finite-line DC limit. Pin delays are ideal short connections here."""

    gamma_per_m = None
    s = 0j

    def __init__(self, line, series):
        self.line = line
        self.series = series
        self.shunt = np.zeros_like(series)

    def terminate(self, r_match_ohm, tau_pin_ps=24., z_pin_ohm=50.):
        return DCTerminal4(self, mtl4.Pins(r_match_ohm, tau_pin_ps, z_pin_ohm))


class DCTerminal4:
    """Voltage divider with one equal resistance path per strip conductor.

    Solving in end-node sum/difference coordinates keeps the low resistance
    limit stable and exactly conserves DC charge across the fused load nodes.
    """

    gamma_per_m = None

    def __init__(self, mode, pins):
        self.mode = mode
        self.pins = pins
        self.length_m = mode.line.length_m
        wire = mode.line.dc_strip_ohm_per_m * self.length_m
        bind = mtl4.BIND
        load = pins.load_siemens
        self.sum_fuse_V = np.linalg.solve(load, bind.T)
        self.diff_fuse_V = np.linalg.solve(wire*load + 2.0*(bind.T @ bind), wire*bind.T)

    def transfer(self, z_m, fused=False):
        z = np.asarray(z_m, dtype=np.float64)
        if not np.isfinite(z).all() or np.any(z<0.0) or np.any(z>self.length_m):
            raise ValueError("source position outside line")
        even = self.sum_fuse_V if fused else mtl4.DIFF @ self.sum_fuse_V
        odd = self.diff_fuse_V if fused else mtl4.DIFF @ self.diff_fuse_V
        imbalance = (1.0 - 2.0*z[...,None,None]/self.length_m)*odd
        return 0.5*(even + imbalance), 0.5*(even - imbalance)

    def apply(self, z_m, source_current_A):
        source = np.asarray(source_current_A)
        if source.ndim < 1 or source.shape[-1] != mtl4.PORTS:
            raise ValueError("source must end in the 45-conductor dimension")
        left, right = self.transfer(z_m)
        return (left @ source[...,None])[...,0], (right @ source[...,None])[...,0]
