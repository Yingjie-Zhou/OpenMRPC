"""Five-plane, edge-aligned spectral Galerkin cross-section of the 4-stack MRPC."""

from collections import deque, namedtuple
from functools import lru_cache
import hashlib
import json
import math
from time import perf_counter
from pathlib import Path
import sys


import numpy as np
import scipy
from scipy.fftpack import dct, idct
from scipy.linalg import cho_factor, cho_solve, lu_factor, lu_solve
from scipy.sparse import csr_matrix

EPS0 = 8.8541878128e-12
C_LIGHT = 299792458.
E_LIB = 1. / (.00015 + 2. * .00057 / 5.5)
GLASS_WIDTH_M = .098
STRIP_LENGTH_M = .42
PORT_COUNT = 45
GAP_COUNT = 24
STRIP_COUNT = 9
FR4_E_R = 4.4
FR4_TAN_DELTA = .02
FR4_REF_FREQ_HZ = 1e9
CUTS = np.arange(STRIP_COUNT) * .01 + .0055
Layer = namedtuple("Layer", "kind thickness_m")
Solution = namedtuple("Solution", "c_eff shunt weights stats")


class StackGeometry:
    """Bottom-to-top geometric layers, with exact interface role indices."""

    def __init__(self, shield_m=.005, honeycomb=True, outer_fr4_m=.0034, _glass_m=.00055):
        if not (0 < shield_m < np.inf and 0 <= outer_fr4_m < np.inf):
            raise ValueError("positive shield clearance and nonnegative outer FR4 required")
        if _glass_m not in (.00055, .00057):
            raise ValueError("unqualified iTOF glass thickness")
        self.layers = []
        self.copper = []
        self.gas = []
        self.graphite = []
        self._add("air", shield_m)
        if honeycomb:
            self._add("honeycomb", .006)
        self._add("fr4", outer_fr4_m)
        self.copper.append(len(self.layers))
        for s in range(4):
            self._add("fr4", .0006)
            self._add("kapton", .00005)
            self.graphite.append(len(self.layers))
            for g in range(7):
                self._add("glass", _glass_m)
                if g < 6:
                    self.gas.append(len(self.layers))
                    self._add("gas", .00015)
            self.graphite.append(len(self.layers))
            if s == 3:
                self.top = len(self.layers)
            self._add("kapton", .00005)
            self._add("fr4", .0006)
            self.copper.append(len(self.layers))
        self._add("fr4", outer_fr4_m)
        self._add("air", shield_m)
        self.y_m = np.r_[0., np.cumsum([v.thickness_m for v in self.layers])]
        self.gap_y_m = .5 * (self.y_m[self.gas] + self.y_m[np.asarray(self.gas) + 1])
        self.tof_s = (self.y_m[self.top] - self.gap_y_m) / C_LIGHT
        self.drift_sign = np.repeat(np.array([1., -1., 1., -1.]), 6)

    def _add(self, kind, thickness_m):
        if thickness_m:
            self.layers.append(Layer(kind, thickness_m))


def _coefficients(k, widths, eps):
    kd = k[:, None] * widths
    kd_safe = np.where(kd == 0., 1., kd)
    atten = np.exp(-kd_safe)
    scale = kd_safe / (-np.expm1(-2. * kd_safe)) / widths
    diagonal = np.where(kd == 0., 1. / widths, scale * (1. + atten * atten))
    cross = np.where(kd == 0., 1. / widths, 2. * scale * atten)
    return diagonal * eps, cross * eps


def _branch(k, widths, eps, graphite, sheet_term):
    """End-to-end DtN and internal face solutions of one tridiagonal branch."""
    diagonal, cross = _coefficients(k, widths, eps)
    inner_size = len(widths) - 1
    dtype = np.result_type(diagonal, sheet_term)
    boundary = np.zeros((len(k), 2, 2), dtype=dtype)
    if inner_size == 0:
        boundary[:, 0, 0] = boundary[:, 1, 1] = diagonal[:, 0]
        boundary[:, 0, 1] = boundary[:, 1, 0] = -cross[:, 0]
        return boundary, np.zeros((len(k), 0, 2), dtype=dtype)
    inner = (diagonal[:, :-1] + diagonal[:, 1:]).astype(dtype)
    if graphite:
        if np.ndim(sheet_term) == 0:
            inner[:, np.array(graphite) - 1] += (sheet_term * k * k)[:, None]
        else:
            inner[:, np.array(graphite) - 1] += k[:, None]**2 * sheet_term
    off = -cross[:, 1:-1]
    rhs = np.zeros((len(k), inner_size, 2), dtype=dtype)
    rhs[:, 0, 0] = cross[:, 0]
    rhs[:, -1, 1] = cross[:, -1]
    for i in range(1, inner_size):
        ratio = off[:, i - 1] / inner[:, i - 1]
        inner[:, i] -= ratio * off[:, i - 1]
        rhs[:, i] -= ratio[:, None] * rhs[:, i - 1]
    rhs[:, -1] /= inner[:, -1, None]
    for i in range(inner_size - 2, -1, -1):
        rhs[:, i] = (rhs[:, i] - off[:, i, None] * rhs[:, i + 1]) / inner[:, i, None]
    boundary[:, 0, 0] = diagonal[:, 0] - cross[:, 0] * rhs[:, 0, 0]
    boundary[:, 1, 1] = diagonal[:, -1] - cross[:, -1] * rhs[:, -1, 1]
    boundary[:, 0, 1] = -cross[:, 0] * rhs[:, 0, 1]
    boundary[:, 1, 0] = boundary[:, 0, 1]
    return boundary, rhs


class Model:
    """Exact physical-cell cosine-sinc weak constraints in the chosen modal grid.

    The dual unknown is supported only on metal intervals. We construct the
    Galerkin dual block using the circulant+mirror cosine kernel. For a
    positively shifted FFT, Neumann corrections reuse the real reference
    Cholesky factor and are accepted only after an actual metal residual test.
    """

    port_count = PORT_COUNT
    gap_count = GAP_COUNT
    probe_bounds_m = (0., GLASS_WIDTH_M)

    @classmethod
    def from_compiled(cls, geometry, topology, operating, numerical, source_contract=None,
                      compatibility=None):
        """Construct one EM solve in the compiled conductor and coordinate basis."""
        return _configured_model(cls, geometry, topology, operating, numerical,
                                 source_contract, compatibility)

    def __init__(self, n=1024, box_m=.158, shield_m=.005, honeycomb=True,
                 outer_fr4_m=.0034, rho=1.e10, rs=1.e6,
                 fr4_ref_hz=FR4_REF_FREQ_HZ, fr4_tan_delta=FR4_TAN_DELTA, _glass_m=.00055):
        if int(n) != n or n < 256 or box_m < GLASS_WIDTH_M or not 0 < rho < np.inf or not 0 < rs < np.inf:
            raise ValueError("invalid spectral size, box or conductivity")
        if not (0 < fr4_ref_hz < np.inf and 0 <= fr4_tan_delta < .2):
            raise ValueError("invalid FR4 relaxation specification")
        # Aligned auxiliary DCT lattice. Its strips are exact 7 mm intervals,
        # with endpoints between auxiliary cell centres and no metal-mask shift.
        if abs(1000 * box_m - round(1000 * box_m)) > 1e-10:
            raise ValueError("integral millimetre transverse box required")
        self.geometry = StackGeometry(shield_m, honeycomb, outer_fr4_m, _glass_m)
        self.n = int(n)
        self.box_m = float(box_m)
        self.shift_x_m = .5 * (self.box_m - GLASS_WIDTH_M)
        self.k = np.arange(self.n) * np.pi / self.box_m
        self.q = int(2 * np.floor(self.n / (2 * round(1000 * self.box_m))))
        if self.q < 2:
            raise ValueError("too few modes for aligned metal cells at this box width")
        self.dx_m = .001 / self.q
        self.nb = round(self.box_m / self.dx_m)
        self.cps = 7 * self.q
        self.m = STRIP_COUNT * self.cps
        starts = np.rint((CUTS + self.shift_x_m) / self.dx_m).astype(int)
        if np.max(np.abs(starts * self.dx_m - CUTS - self.shift_x_m)) > 2e-15:
            raise ValueError("auxiliary grid does not align to physical metal edges")
        self.mask = (starts[:, None] + np.arange(self.cps)[None, :]).ravel()
        self.strip = np.repeat(np.eye(STRIP_COUNT), self.cps, axis=0)
        self.unit = np.kron(np.eye(5), self.strip)
        # The auxiliary cell averages have a known DCT-II sign/alias for
        # modal indices beyond Nb. Keeping these aliases retains all n modes
        # without oversampling strip constraints into near linear dependence.
        if self.n >= 2 * self.nb:
            raise ValueError("raise modal size for this physical-cell lattice")
        mode = np.arange(self.n)
        self.alias = np.where(mode >= self.nb, 2*self.nb-mode, mode)
        self.alias[self.nb:self.nb+1] = 0
        self.sinc = np.sinc(.5 * mode / self.nb)
        self.sinc[self.nb:self.nb+1] = 0.
        self.sinc[self.nb+1:] *= -1.
        self.theta_ref = 2 * np.pi * fr4_ref_hz
        self.fr4_delta = fr4_tan_delta
        self.source_field = E_LIB
        self.fr4_infty = FR4_E_R * (1. - fr4_tan_delta)
        self.rho = float(rho)
        self.rs = float(rs)
        self._cache = {}

    def _material(self, s, vacuum, nominal_lossless=False):
        er = {
            "air": 1., "honeycomb": 1.1, "fr4": self.fr4_infty,
            "kapton": 3.4, "glass": 5.5, "gas": 1.,
        }
        if nominal_lossless:
            er["fr4"] = FR4_E_R
        elif s is not None:
            er["fr4"] += (2. * FR4_E_R * self.fr4_delta) / (1. + s / self.theta_ref)
        if vacuum:
            return np.full(len(self.geometry.layers), EPS0)
        eps = np.asarray([EPS0 * er[v.kind] for v in self.geometry.layers])
        if s is not None and s != 0j:
            eps += np.asarray([v.kind == "glass" for v in self.geometry.layers]) / (self.rho * s)
        return eps

    def _spectral(self, s, vacuum=False, nominal_lossless=False):
        eps = self._material(s, vacuum, nominal_lossless=nominal_lossless)
        widths = np.asarray([x.thickness_m for x in self.geometry.layers])
        c = self.geometry.copper
        dtype = np.result_type(eps, complex if s is not None and s != 0j else float)
        dtn = np.zeros((self.n, 5, 5), dtype=dtype)
        gap_fields = np.zeros((self.n, GAP_COUNT, 5), dtype=dtype)
        sheet_term = 1. / (self.rs * s) if s is not None and s != 0j else 0.
        bottom, _ = _branch(self.k, widths[:c[0]], eps[:c[0]], [], 0.)
        top, _ = _branch(self.k, widths[c[-1]:], eps[c[-1]:], [], 0.)
        dtn[:, 0, 0] += bottom[:, 1, 1]
        dtn[:, 4, 4] += top[:, 0, 0]
        for i in range(4):
            lo, hi = c[i:i + 2]
            sheets = [j - lo for j in self.geometry.graphite if lo < j < hi]
            gaps = np.asarray(self.geometry.gas[6 * i:6 * (i + 1)])
            if s == 0j:
                # Exact static-conductor limit. Nonzero k is screened by an
                # equipotential graphite plane. At k=0, glass is a short in
                # the vertical series dielectric stack and carries no drop.
                left, _ = _branch(self.k[1:], widths[lo:lo + sheets[0]], eps[lo:lo + sheets[0]], [], 0.)
                right, _ = _branch(self.k[1:], widths[lo + sheets[1]:hi], eps[lo + sheets[1]:hi], [], 0.)
                dtn[1:, i, i] += left[:, 0, 0]
                dtn[1:, i + 1, i + 1] += right[:, 1, 1]
                dielectric = [j for j in range(lo, hi) if self.geometry.layers[j].kind != "glass"]
                series = 1. / np.sum(widths[dielectric] / eps[dielectric])
                dtn[0, i, i] += series
                dtn[0, i+1, i+1] += series
                dtn[0, i, i+1] = dtn[0, i+1, i] = -series
                e = series / EPS0 / self.source_field
                gap_fields[0, 6*i:6*(i+1), i] = e
                gap_fields[0, 6*i:6*(i+1), i+1] = -e
                continue
            local, v = _branch(self.k, widths[lo:hi], eps[lo:hi], sheets, sheet_term)
            dtn[:, i:i + 2, i:i + 2] += local
            factor = 1. / (widths[gaps] * self.source_field)
            gap_fields[:, 6*i:6*(i+1), i:i+2] = ((v[:, gaps-lo-1] - v[:, gaps-lo]) *
                                                factor[None, :, None])
        return dtn, gap_fields

    def _dual_matrix(self, response):
        diff = (self.mask[:, None] - self.mask[None, :]) % (2 * self.nb)
        flip = self.mask[:, None] + self.mask[None, :] + 1
        spec = np.zeros((2 * self.nb, 5, 5), dtype=response.dtype)
        weighted = response * self.sinc[:, None, None]**2
        spec[:self.nb] = weighted[:self.nb]
        spec[self.alias[self.nb+1:]] += weighted[self.nb+1:]
        spec[-self.nb+1:] = spec[self.nb-1:0:-1]
        kernel = np.fft.ifft(spec, axis=0)
        if not np.iscomplexobj(response):
            kernel = kernel.real
        d = np.empty((5, self.m, 5, self.m), dtype=kernel.dtype)
        for i in range(5):
            for j in range(5):
                k = kernel[:, i, j]
                d[i, :, j, :] = k[diff] + k[flip]
        return d.reshape(5*self.m, 5*self.m)

    def _spectral_potential(self, inv, multipliers):
        ports = multipliers.shape[1]
        charge = np.zeros((self.nb, 5, ports), dtype=multipliers.dtype)
        charge[self.mask] = multipliers.reshape(5, self.m, ports).transpose(1, 0, 2)
        modes = dct(charge, norm="ortho", axis=0, overwrite_x=True)[self.alias]
        return inv @ (modes * self.sinc[:, None, None])

    def _project(self, potential):
        weighted = potential * self.sinc[:, None, None]
        compressed = weighted[:self.nb].copy()
        compressed[self.alias[self.nb+1:]] += weighted[self.nb+1:]
        projection = idct(compressed, norm="ortho", axis=0, overwrite_x=True)
        return projection[self.mask].transpose(1, 0, 2).reshape(5*self.m, potential.shape[2])

    def _apply(self, inv, multipliers):
        return self._project(self._spectral_potential(inv, multipliers))

    def _static(self, vacuum=False, nominal_lossless=False):
        key = (vacuum, nominal_lossless)
        if key not in self._cache:
            dtn, fields = self._spectral(None, vacuum, nominal_lossless)
            inv = np.linalg.inv(dtn)
            dual = self._dual_matrix(inv)
            fact = cho_factor(dual, check_finite=False, overwrite_a=True)
            multipliers = cho_solve(fact, self.unit, check_finite=False)
            potential = self._spectral_potential(inv, multipliers)
            cap = self.dx_m * (self.unit.T @ multipliers)
            del dual
            self._cache[key] = cap, potential, inv, fact, multipliers, fields
        return self._cache[key]

    def _solve(self, s, exact_direct, predictor=None):
        dtn, fields = self._spectral(s)
        inv = np.linalg.inv(dtn)
        fast = s.real >= 1.e7 and not exact_direct
        if fast:
            _, _, old, fact, baseline, _ = self._static()
            perturbation = inv - old
            if predictor is None:
                multipliers = baseline.astype(complex)
                rhs = -self._apply(perturbation, multipliers)
                method = "static_preconditioner"
            else:
                multipliers = predictor.copy()
                phi = self._spectral_potential(inv, multipliers)
                rhs = self.unit - self._project(phi)
                residual = np.max(np.abs(rhs))
                if residual <= 2.e-13:
                    return phi, multipliers, fields, float(residual), 0, "warm_projection_verified"
                method = "warm_preconditioner"
            for iteration in range(1, 19):
                update = cho_solve(fact, np.concatenate((rhs.real, rhs.imag), axis=1),
                                   check_finite=False)
                update = update[:, :self.port_count] + 1j * update[:, self.port_count:]
                multipliers += update
                rhs = -self._apply(perturbation, update)
                if np.max(np.abs(rhs)) < 2.e-14:
                    phi = self._spectral_potential(inv, multipliers)
                    residual = np.max(np.abs(self._project(phi) - self.unit))
                    if residual <= 6.e-13:
                        return phi, multipliers, fields, float(residual), iteration, method
                    break
        dual = self._dual_matrix(inv)
        if np.iscomplexobj(dual):
            fact = lu_factor(dual, check_finite=False, overwrite_a=True)
            multipliers = lu_solve(fact, self.unit, check_finite=False)
        else:
            fact = cho_factor(dual, check_finite=False, overwrite_a=True)
            multipliers = cho_solve(fact, self.unit, check_finite=False)
        phi = self._spectral_potential(inv, multipliers)
        residual = np.max(np.abs(self._project(phi) - self.unit))
        return phi, multipliers, fields, float(residual), 0, "direct_dual_schur"

    @lru_cache(maxsize=1)
    def _probe(self, x):
        nodes = (np.asarray(x) + self.shift_x_m) * np.pi / self.box_m
        projected = np.cos(np.outer(nodes, np.arange(self.n))) * np.sqrt(2. / self.nb)
        projected[:, 0] /= np.sqrt(2.)
        return projected

    @lru_cache(maxsize=2)
    def _interpolator(self, x, factor):
        m = factor * self.n
        xr = (np.asarray(x) + self.shift_x_m) * (m / self.box_m) - .5
        center = np.rint(xr).astype(np.intp)
        offsets = np.arange(-8, 9)
        distances = (xr - center)[:, None] - offsets
        on_node = distances == 0.
        valid = ~np.any(on_node, axis=1)
        barycentric = np.asarray([(-1.)**j * math.factorial(16)
                                  / (math.factorial(j) * math.factorial(16-j))
                                  for j in range(17)])
        coefficients = on_node.astype(float)
        terms = barycentric / distances[valid]
        coefficients[valid] = terms / np.sum(terms, axis=1)[:, None]
        extended = (center[:, None] + offsets) % (2*m)
        mirror = np.where(extended < m, extended, 2*m-1-extended)
        row = np.repeat(np.arange(len(x)), len(offsets))
        evaluate = csr_matrix((coefficients.ravel(), (row, mirror.ravel())), shape=(len(x), m))
        max_product = np.max(np.prod(np.abs(distances), axis=1))
        derivatives = ((np.pi / m) * np.arange(self.n))**17
        remainder_coefficient = max_product * np.sqrt(2. / self.nb) / math.factorial(17)
        return m, evaluate, derivatives, remainder_coefficient

    def _weights(self, x, mode, use_interpolation):
        flat = mode.reshape(self.n, -1)
        if use_interpolation and len(x) >= 32:
            magnitude = np.abs(flat)
            for factor in (2, 4):
                m, evaluate, derivatives, coefficient = self._interpolator(tuple(x), factor)
                bound = coefficient * np.max(derivatives @ magnitude)
                # Bound the exact-polynomial remainder before accepting the
                # optional projection. Direct cosine evaluation is the fallback.
                if bound <= 1e-12:
                    scaled = np.zeros((flat.shape[1], m), dtype=flat.dtype)
                    scaled[:, :self.n] = np.sqrt(m / self.nb) * flat.T
                    grid = idct(scaled, norm="ortho", axis=-1, overwrite_x=True)
                    return evaluate @ grid.T, float(bound), "dct{}_barycentric17".format(factor)
            return self._probe(tuple(x)) @ flat, float(bound), "direct_cosine_fallback"
        return self._probe(tuple(x)) @ flat, None, "direct_cosine"

    def solve(self, s=None, x_m=None, exact_direct=False, interpolate=False):
        """Laplace cross-section. At zero use the analytic conductive DC limit.

        The gap response is an average vertical weighting field divided by the
        frozen single-gap library weighting field, not particle trajectories.
        Drivers apply the stack drift sign and independently handle the MTL.
        """
        return self._solution(s, x_m, exact_direct, interpolate=interpolate)[0]

    def _solution(self, s, x_m, exact_direct, predictor=None, interpolate=False):
        start = perf_counter()
        if s is None:
            cap, phi, _, _, lam, fields = self._static()
            residual = float(np.max(np.abs(self._project(phi) - self.unit)))
            iterations, method = 0, "cached_static_dual_schur"
            shunt = None
        else:
            s = complex(s)
            if s.real < 0. or s.imag < 0. or not np.isfinite(s):
                raise ValueError("use the nonnegative-real, nonnegative-frequency Laplace quadrant")
            phi, lam, fields, residual, iterations, method = self._solve(s, exact_direct, predictor)
            if residual > 6.e-12:
                raise RuntimeError("metal cell-average constraint exceeded tolerance")
            cap = self.dx_m * (self.unit.T @ lam)
            shunt = s * cap
        stat = dict(metal_constraint_max_abs=float(residual), accelerated_iterations=int(iterations),
                    method=method,
                    reciprocity_rel=float(np.max(np.abs(cap - cap.T)) / np.max(np.abs(cap))))
        stat["em_solver_wall_s"] = perf_counter() - start
        stat["position_projection_wall_s"] = 0.
        stat["position_projection_method"] = None
        stat["position_projection_remainder_bound"] = None
        if x_m is None:
            weights = None
        else:
            start = perf_counter()
            x = np.atleast_1d(np.asarray(x_m, dtype=float))
            lo, hi = self.probe_bounds_m
            if x.ndim != 1 or not np.isfinite(x).all() or np.any((x < lo) | (x > hi)):
                raise ValueError("weighting probes outside instrumented glass")
            mode = fields @ phi
            flat, bound, projection = self._weights(x, mode, interpolate)
            weights = flat.reshape(len(x), self.gap_count, self.port_count)
            stat["position_projection_wall_s"] = perf_counter() - start
            stat["position_projection_method"] = projection
            stat["position_projection_remainder_bound"] = bound
        return Solution(cap, shunt, weights, stat), lam

    def sweep(self, arguments, x_m=None, interpolate=False):
        """Yield exact residual-verified solutions at successive Laplace samples.

        Extrapolation is a numeric initial guess only. It never changes the
        actual material, modal, or boundary operator evaluated for a sample.
        """
        recent = deque(maxlen=4)
        for s in arguments:
            s = complex(s)
            guess = None
            if recent:
                guess = recent[-1][1]
            if len(recent) >= 2:
                nodes = np.asarray([x[0] for x in recent])
                h = s - nodes[-1]
                if h != 0j and np.max(np.abs(np.diff(nodes) / h - 1)) < 2e-10:
                    coefficients = {2: (-1., 2.), 3: (1., -3., 3.), 4: (-1., 4., -6., 4.)}
                    w = coefficients[len(recent)]
                    guess = sum(v*a[1] for v, a in zip(w, recent))
            row, lam = self._solution(s, x_m, False, guess, interpolate=interpolate)
            recent.append((s, lam))
            yield row

    def reference(self):
        c0 = self._static(vacuum=True)[0]
        c_inf = self._static()[0]
        c_nominal = self._static(nominal_lossless=True)[0]
        l = np.linalg.solve(c0, np.eye(self.port_count)) / C_LIGHT**2
        d, q = np.linalg.eigh(.5 * (l + l.T))
        sqrt_l = (q * np.sqrt(d)) @ q.T
        lam, v = np.linalg.eigh(sqrt_l @ c_inf @ sqrt_l)
        waves = sqrt_l @ v
        zc = (waves * (1. / np.sqrt(lam))) @ waves.T
        return dict(C0=c0, C_inf=c_inf, C_nominal=c_nominal, L=l, characteristic_ohm=zc,
                    velocities_m_s=1. / np.sqrt(lam), mode_voltage=waves,
                    gap_y_m=self.geometry.gap_y_m.copy(), tof_s=self.geometry.tof_s.copy(),
                    drift_sign=self.geometry.drift_sign.copy())


class _GeometryView:
    """Compiled geometry plus the array-valued attributes used by EM consumers."""

    def __init__(self, compiled):
        self.compiled = compiled
        self.gap_y_m = np.asarray([g.y_center_m for g in compiled.gaps])
        self.drift_sign = np.asarray([g.drift_sign for g in compiled.gaps])
        self.tof_s = (compiled.y_m[-1] - self.gap_y_m) / C_LIGHT

    def __getattr__(self, name):
        return getattr(self.compiled, name)


class _ConfiguredModel(Model):
    """Cell-average spectral solve in the compiled conductor and geometry basis."""

    def __init__(self, geometry, topology, n, box_m, cell_m, materials, dc_model, e_reference):
        frame = geometry.require_uniform_mtl()
        self._frame = frame
        self.geometry = _GeometryView(geometry)
        self.conductor_ids = tuple(topology.conductor_ids)
        self.basis_signature = topology.basis_signature
        signals = {c.id: c for c in geometry.conductors}
        if len(set(self.conductor_ids)) != len(signals) or set(self.conductor_ids) != set(signals):
            raise ValueError("EM_CONDUCTOR_BASIS_MISMATCH")
        self.port_count = len(signals)
        self.gap_count = len(geometry.gaps)
        self.n, self.box_m = n, box_m
        self.probe_bounds_m = (min(frame.transverse_m), max(frame.transverse_m))
        center = .5 * sum(self.probe_bounds_m)
        self.shift_x_m = .5 * self.box_m - center
        if self.box_m < self.probe_bounds_m[1] - self.probe_bounds_m[0] - 1.e-14:
            raise ValueError("EM_BOX_DOES_NOT_COVER_TRANSVERSE_GEOMETRY")
        self.k = np.arange(self.n) * np.pi / self.box_m
        self.e_reference = e_reference
        self.reference_weighting_field_per_m = e_reference
        self._materials = materials
        self._dc_model = dc_model
        self._widths = np.asarray([layer.thickness_m for layer in geometry.layers])
        self._sheet = {s.interface_index: 1. / s.sheet_resistance_ohm_sq for s in geometry.sheets}
        if len(self._sheet) != len(geometry.sheets):
            raise ValueError("UNSUPPORTED_MULTIPLE_SHEETS_AT_ONE_INTERFACE")
        for sheet in geometry.sheets:
            if (sheet.interface_index in (0,len(self._widths)) or
                    sheet.boundary_model != "floating"):
                raise ValueError("UNSUPPORTED_RESISTIVE_SHEET_CONTACT_MODEL")
            u = np.asarray(sheet.footprint) @ np.asarray(frame.normal) + self.shift_x_m
            if abs(np.min(u)) > 1.e-14 or abs(np.max(u)-box_m) > 1.e-14:
                raise ValueError("UNSUPPORTED_FINITE_TRANSVERSE_SHEET_MODEL")
        self._gas = {g.layer_index: i for i, g in enumerate(geometry.gaps)}

        # Each finite grounded copper face adds fixed-zero metal rows, never
        # an observation port. A full-box reference is a Dirichlet boundary.
        limits = {c.id: frame.intervals_by_id[c.id] for c in signals.values()}
        grouped = {}
        grounded = {0, len(self._widths)}
        for port, c in enumerate(signals[v] for v in self.conductor_ids):
            grouped.setdefault(c.interface_index, []).append((limits[c.id], port))
        for solid in geometry.solids:
            if solid.boundary != topology.reference_node or solid.boundary is None:
                raise ValueError("UNSUPPORTED_FLOATING_OR_CONNECTED_SOLID")
            u0, u1 = frame.intervals_by_id[solid.id]
            limit = (u0 + self.shift_x_m, u1 + self.shift_x_m)
            if abs(limit[0]) <= 1.e-14 and abs(limit[1] - self.box_m) <= 1.e-14:
                grounded.add(solid.interface_index)
            elif solid.interface_index not in grounded:
                grouped.setdefault(solid.interface_index, []).append(((u0, u1), None))
            else:
                raise ValueError("UNSUPPORTED_FINITE_SOLID_ON_OUTER_REFERENCE_PLANE")
        if not self.port_count or grounded.intersection(grouped):
            raise ValueError("UNSUPPORTED_EXTERIOR_BOUNDARY_MODEL")
        self._surfaces = tuple(sorted(grouped))
        self._branch_faces = tuple(sorted(set(self._surfaces).union(grounded)))
        self._surface_index = {v: i for i, v in enumerate(self._surfaces)}
        self._cells(grouped, cell_m)
        self._cache = {}

    def probe_coordinate(self, position_xz):
        xy = np.asarray(position_xz, dtype=float)
        if xy.ndim == 0 or xy.shape[-1] != 2 or not np.isfinite(xy).all():
            raise ValueError("EM_PROBE_REQUIRES_FINITE_XZ")
        return xy @ np.asarray(self._frame.normal)

    def _cells(self, grouped, cell_m):
        all_intervals = [[(np.asarray(pair, dtype=float) + self.shift_x_m, index)
                          for pair, index in grouped[face]] for face in self._surfaces]
        ranges = np.asarray([pair for rows in all_intervals for pair, _ in rows])
        if (np.any(ranges[:, 0] < -1.e-14) or np.any(ranges[:, 1] > self.box_m + 1.e-14)
                or np.any(ranges[:, 1] <= ranges[:, 0])):
            raise ValueError("INVALID_PHYSICAL_METAL_INTERVAL")
        # If true physical edges coincide with an auxiliary DCT grid, its
        # cosine kernel gives the same cell integrals faster. Exact endpoint
        # fit is checked first. Arbitrary boundaries use analytic sinc cells.
        self.nb = self.n
        self._fft_cells = False
        if cell_m is None:
            for bins in range(self.n, self.n // 2, -1):
                grid = self.box_m / bins
                residue = np.max(abs(ranges - np.rint(ranges / grid) * grid))
                if residue <= 2.e-15:
                    self.nb = bins
                    self._fft_cells = True
                    break
        self.dx_m = self.box_m / self.nb
        self._maps, self._positions, self._ranges = [], [], []
        cursor = 0
        for rows in all_intervals:
            ordered = sorted((a,b) for (a,b),_ in rows)
            if any(a[1]-b[0]>2.e-15 for a,b in zip(ordered[:-1],ordered[1:])):
                raise ValueError("OVERLAPPING_CONDUCTORS_IN_EM_PLANE")
            reps = [(max(1, int(round((b-a)/self.dx_m))) if self._fft_cells else
                     max(1, int(math.ceil((b-a)/(cell_m or (1.20*self.dx_m))))))
                    for (a,b), _ in rows]
            if sum(reps) > self.n:
                raise ValueError("EM_METAL_CONSTRAINTS_EXCEED_MODAL_RANK")
            ends = [np.linspace(a,b,num=m+1) for ((a,b), _),m in zip(rows,reps)]
            mid = np.concatenate([.5*(v[:-1]+v[1:]) for v in ends])
            widths = np.concatenate([np.diff(v) for v in ends])
            indices = np.repeat([self.port_count if p is None else p for _,p in rows], reps)
            self._maps.extend(indices)
            self._ranges.append(slice(cursor, cursor+len(mid)))
            cursor += len(mid)
            if self._fft_cells:
                self._positions.append(np.rint(mid/self.dx_m-.5).astype(np.intp))
            else:
                projection = np.cos(np.outer(mid,self.k)) * np.sinc(np.outer(widths,self.k)/(2*np.pi))
                projection *= np.sqrt(2./self.nb)
                projection[:,0] /= np.sqrt(2.)
                self._positions.append(projection)
        self.unit = np.eye(self.port_count+1)[:-1].T[np.asarray(self._maps, dtype=np.intp)]
        if self._fft_cells:
            mode = np.arange(self.n)
            self.alias = np.where(mode >= self.nb, 2*self.nb-mode, mode)
            self.alias[self.nb:self.nb+1] = 0
            self.sinc = np.sinc(.5 * mode / self.nb)
            self.sinc[self.nb:self.nb+1] = 0.
            self.sinc[self.nb+1:] *= -1.

    def _material(self, s, vacuum, nominal_lossless=False):
        if vacuum:
            return np.full(len(self._materials), EPS0)
        return np.asarray([_dielectric(m, s, nominal_lossless) for m in self._materials])

    def _spectral(self, s, vacuum=False, nominal_lossless=False):
        eps = self._material(s, vacuum, nominal_lossless)
        count = len(self._surfaces)
        dtn = np.zeros((self.n,count,count), dtype=eps.dtype)
        fields = np.zeros((self.n,self.gap_count,count), dtype=eps.dtype)
        if s == 0j and (self._dc_model != "insulating_equipotential_v1" or self._sheet
                       or any(m.sigma_S_m > 0. for m in self._materials)):
            raise ValueError("UNSUPPORTED_DC_BOUNDARY_MODEL")

        for lo,hi in zip(self._branch_faces[:-1],self._branch_faces[1:]):
            span = self._widths[lo:hi]
            branch_eps = eps[lo:hi]
            mapping = [(col,self._surface_index[face]) for col,face in enumerate((lo,hi))
                       if face in self._surface_index]
            if not mapping:
                continue
            sheets = [j for j in sorted(self._sheet) if lo < j < hi]
            gas = [(j-lo,g) for j,g in self._gas.items() if lo <= j < hi]
            sheet_term = np.asarray([self._sheet[j]/s for j in sheets]) if s else 0.
            d, inner = _branch(self.k, span, branch_eps, [j-lo for j in sheets], sheet_term)
            for col,i in mapping:
                for other,j in mapping:
                    dtn[:,i,j] += d[:,col,other]
                for offset,g in gas:
                    a = float(col==0) if offset==0 else inner[:,offset-1,col]
                    b = float(col==1) if offset+1==len(span) else inner[:,offset,col]
                    fields[:,g,i] = (a-b)/(span[offset]*self.e_reference)
        if s:
            for face in self._surfaces:
                if face in self._sheet:
                    i = self._surface_index[face]
                    dtn[:,i,i] += self.k*self.k*(self._sheet[face]/s)
        return dtn, fields

    def _dual_matrix(self, response):
        axis = len(self._surfaces)
        d = np.empty((len(self.unit),len(self.unit)), dtype=response.dtype)
        if self._fft_cells:
            spec = np.zeros((2*self.nb,axis,axis), dtype=response.dtype)
            weighted = response * self.sinc[:,None,None]**2
            spec[:self.nb] = weighted[:self.nb]
            spec[self.alias[self.nb+1:]] += weighted[self.nb+1:]
            spec[-self.nb+1:] = spec[self.nb-1:0:-1]
            kernel = np.fft.ifft(spec,axis=0)
            if not np.iscomplexobj(response):
                kernel = kernel.real
        for i,(p,a) in enumerate(zip(self._positions,self._ranges)):
            for j,(q,b) in enumerate(zip(self._positions,self._ranges)):
                if self._fft_cells:
                    d[a,b] = kernel[(p[:,None]-q)%(2*self.nb),i,j] + kernel[p[:,None]+q+1,i,j]
                else:
                    d[a,b] = (p*response[:,i,j]) @ q.T
        return d

    def _spectral_potential(self, inverse, multipliers):
        count = multipliers.shape[1]
        if self._fft_cells:
            charge = np.zeros((self.nb,len(self._surfaces),count),dtype=multipliers.dtype)
            for i,(p,a) in enumerate(zip(self._positions,self._ranges)):
                charge[p,i] = multipliers[a]
            spectrum = dct(charge,norm="ortho",axis=0,overwrite_x=True)[self.alias]
            spectrum *= self.sinc[:,None,None]
        else:
            spectrum = np.stack([p.T @ multipliers[a] for p,a in zip(self._positions,self._ranges)],axis=1)
        return inverse @ spectrum

    def _project(self, potential):
        if self._fft_cells:
            weighted = potential * self.sinc[:,None,None]
            compressed = weighted[:self.nb].copy()
            compressed[self.alias[self.nb+1:]] += weighted[self.nb+1:]
            full = idct(compressed,norm="ortho",axis=0,overwrite_x=True)
            return np.concatenate([full[p,i] for i,p in enumerate(self._positions)])
        return np.concatenate([p @ potential[:,i] for i,p in enumerate(self._positions)])

    def _solution(self, *args, **kw):
        row, multipliers = super()._solution(*args, **kw)
        if row.stats["metal_constraint_max_abs"] >= self.metal_residual_rtol:
            raise RuntimeError("EM_METAL_CELL_RESIDUAL_EXCEEDS_POLICY")
        if row.stats["reciprocity_rel"] >= 1.e-11:
            raise RuntimeError("EM_RECIPROCITY_EXCEEDS_POLICY")
        row.stats.update(basis_signature=self.basis_signature,
                         reference_weighting_field_per_m=self.e_reference)
        return row, multipliers

    def reference(self):
        result = super().reference()
        result.update(conductor_ids=self.conductor_ids, basis_signature=self.basis_signature,
                      reference_weighting_field_per_m=self.e_reference,
                      em_backend="spectral_cell_average_quasistatic_v1")
        return result


def _dielectric(material, s, nominal_lossless):
    # Reject double-counting even if a caller bypasses the value-objects.
    er = material.er
    model = material.loss_model
    sigma = material.sigma_S_m
    tan = material.tan_delta
    if (model not in ("lossless","conductivity","legacy_fr4_relaxation")
            or sigma < 0. or tan < 0. or (sigma and model != "conductivity")
            or (tan and model != "legacy_fr4_relaxation")
            or (model == "legacy_fr4_relaxation" and not 0.<tan<.2)):
        raise ValueError("CONTRADICTORY_MATERIAL_LOSS_MODEL")
    if s is not None:
        low, high = material.frequency_band_hz
        f = s.imag/(2*np.pi)
        if not low <= f <= high*(1.+1.e-14):
            raise ValueError("UNSUPPORTED_FREQUENCY_OUTSIDE_MATERIAL_BAND")
    if nominal_lossless:
        return EPS0*er
    if model == "legacy_fr4_relaxation":
        er *= 1.-tan
        if s is not None:
            er += (2.*material.er*tan)/(1.+s/(2*np.pi*material.reference_frequency_hz))
    eps = EPS0*er
    if s is not None and s != 0j:
        return eps + sigma/s
    return eps


class _LegacyAffine:
    """Use the archived 0.55 mm arithmetic, with a verified public basis."""

    def __init__(self, original, geometry, topology, permutation):
        self._original = original
        self._permutation = np.asarray(permutation)
        self.basis_signature = topology.basis_signature
        self.conductor_ids = tuple(topology.conductor_ids)
        self.compiled_geometry = geometry
        self._identity = np.array_equal(self._permutation,np.arange(original.port_count))
        self.e_reference = original.source_field
        self.reference_weighting_field_per_m = original.source_field

    def __getattr__(self,name):
        return getattr(self._original,name)

    def probe_coordinate(self,position_xz):
        xy = np.asarray(position_xz,dtype=float)
        if xy.ndim==0 or xy.shape[-1]!=2 or not np.isfinite(xy).all():
            raise ValueError("EM_PROBE_REQUIRES_FINITE_XZ")
        return xy[...,0]+.5*GLASS_WIDTH_M

    def _mapped(self,row):
        p = self._permutation
        if self._identity:
            return row
        selectors = np.ix_(p,p)
        return Solution(row.c_eff[selectors], None if row.shunt is None else row.shunt[selectors],
                        None if row.weights is None else row.weights[...,p],row.stats)

    def solve(self,*args,**kw):
        return self._mapped(self._original.solve(*args,**kw))

    def sweep(self,*args,**kw):
        for row in self._original.sweep(*args,**kw):
            yield self._mapped(row)

    def reference(self):
        result = self._original.reference()
        if not self._identity:
            p = self._permutation
            for key in ("C0","C_inf","C_nominal","L","characteristic_ohm"):
                result[key] = result[key][np.ix_(p,p)]
            result["mode_voltage"] = result["mode_voltage"][p]
        result.update(conductor_ids=self.conductor_ids,basis_signature=self.basis_signature,
                      reference_weighting_field_per_m=self.e_reference,
                      em_backend="fastprint_v12" if isinstance(self._original,_FastPrint) else "itof_4stack_aligned_dual_v1")
        return result


class _FastPrint(Model):
    """Same Galerkin lattice, with the measured PCB cuts and causal glass band."""
    def _material(self, s, vacuum, nominal_lossless=False):
        if vacuum:
            return np.full(len(self.geometry.layers), EPS0)
        import cmath
        er=dict(self.permittivity)
        if not nominal_lossless:
            pole=1.-self.fr4_delta
            if s is not None:
                pole+=2.*self.fr4_delta/(1.+s/self.theta_ref)
            er["fr4"]*=pole
            lo,hi=2.*np.pi*1.e6,2.*np.pi*2.e11
            anchor=cmath.log((1j*self.theta_ref+hi)/(1j*self.theta_ref+lo))
            strength=-er["glass"]*.02/anchor.imag
            er["glass"]-=strength*anchor.real
            if s is not None:
                value=strength*cmath.log((s+hi)/(s+lo))
                er["glass"]+=value if s else value.real
                if s:
                    er["glass"]+=1./(EPS0*self.rho*s)
        return np.asarray([EPS0*er[layer.kind] for layer in self.geometry.layers])


def _legacy_compatibility(legacy_class, geometry, topology, numerical, e_reference, glass_m, profile=None):
    frame = geometry.require_uniform_mtl()
    layers = geometry.layers
    kinds = tuple(layer.kind for layer in layers)
    honeycomb = "honeycomb" in kinds
    lo = 2 if honeycomb else 1
    outer_fr4 = layers[lo].thickness_m if kinds[lo:lo+2]==("fr4","fr4") else 0.
    shield = layers[0].thickness_m
    original = StackGeometry(shield,honeycomb,outer_fr4,glass_m)
    if profile:
        from presets import get_preset
        expected=get_preset(profile).geometry
        if geometry.source_geometry!=expected:
            raise ValueError("FASTPRINT_PROFILE_GEOMETRY_MISMATCH")
        original.layers=[Layer(v.kind,v.thickness_m) for v in expected.bulk_layers]
        original.copper=[v.interface_index for v in expected.readout_planes]
        original.graphite=[v.interface_index for v in expected.graphite]
        original.gas=[i for i,v in enumerate(original.layers) if v.kind=="gas"]
        original.top=original.graphite[-1]
        y=original.y_m=np.r_[0.,np.cumsum([v.thickness_m for v in original.layers])]
        original.gap_y_m=.5*(y[original.gas]+y[np.asarray(original.gas)+1])
        original.tof_s=(y[original.top]-original.gap_y_m)/C_LIGHT
    length=.425 if profile else STRIP_LENGTH_M
    fr4 = [lay.material for lay in layers if lay.kind=="fr4"]
    glass = [lay.material for lay in layers if lay.kind=="glass"]
    sheet_r = {sheet.sheet_resistance_ohm_sq for sheet in geometry.sheets}
    if (not fr4 or not glass or len(sheet_r)!=1 or geometry.solids
            or any(a!=b for a,b in zip(kinds, (v.kind for v in original.layers)))
            or not np.array_equal([v.thickness_m for v in layers],[v.thickness_m for v in original.layers])
            or not np.array_equal([g.drift_sign for g in geometry.gaps],original.drift_sign)
            or not np.array_equal([s.interface_index for s in geometry.sheets],original.graphite)
            or not np.array_equal([g.layer_index for g in geometry.gaps],original.gas)
            or not np.allclose(frame.axis,(0.,1.),rtol=0.,atol=2.e-14)
            or not np.allclose(frame.transverse_m,(-.5*GLASS_WIDTH_M,.5*GLASS_WIDTH_M),rtol=0.,atol=2.e-14)
            or not np.allclose(frame.longitudinal_m,(-.5*length,.5*length),rtol=0.,atol=2.e-14)
            or (not profile and not abs(e_reference/E_LIB-1.)<=1.e-15)
            or numerical.edge_integral_grid_m is not None):
        raise ValueError("ITOF_4STACK_GEOMETRY_OR_NORMALIZATION_MISMATCH")
    constants = {"air":1.,"honeycomb":1.1,"fr4":4.4,"kapton":3.4,"glass":5.5,"gas":1.}
    if profile:
        constants={l.kind:l.material.er for l in layers}
        legacy_class=_FastPrint
    if any(l.material.er!=constants.get(l.kind) for l in layers):
        raise ValueError("ITOF_4STACK_MATERIAL_MISMATCH")
    if (any(x.loss_model!="legacy_fr4_relaxation" or x.tan_delta!=fr4[0].tan_delta
            or x.reference_frequency_hz!=fr4[0].reference_frequency_hz or x.sigma_S_m!=0. for x in fr4)
            or any(x.loss_model!=("v12_glass_debye" if profile else "conductivity") or x.sigma_S_m!=glass[0].sigma_S_m
                   or x.sigma_S_m<=0. or x.tan_delta!=(.02 if profile else 0.) for x in glass)
            or any(l.kind not in ("fr4","glass") and l.material.loss_model!="lossless" for l in layers)):
        raise ValueError("ITOF_4STACK_MATERIAL_MISMATCH")
    conductors = {c.id:c for c in geometry.conductors}
    ids = tuple(topology.conductor_ids)
    if len(ids)!=PORT_COUNT or set(ids)!=set(conductors):
        raise ValueError("EM_CONDUCTOR_BASIS_MISMATCH")
    permutation = []
    for ident in ids:
        c = conductors[ident]
        try:
            plane = original.copper.index(c.interface_index)
        except ValueError:
            raise ValueError("ITOF_4STACK_COPPER_PLANE_MISMATCH")
        a,b = sorted(.5*GLASS_WIDTH_M-u for u in frame.intervals_by_id[ident])
        slot = int(np.argmin(abs(CUTS-a)))
        if max(abs(a-CUTS[slot]),abs(b-(CUTS[slot]+.007)))>2.e-14:
            raise ValueError("ITOF_4STACK_STRIP_INTERVAL_MISMATCH")
        permutation.append(plane*STRIP_COUNT+slot)
    if sorted(permutation)!=list(range(PORT_COUNT)):
        raise ValueError("ITOF_4STACK_COPPER_BASIS_MISMATCH")
    solver = legacy_class(n=numerical.em_nodes,box_m=numerical.transverse_box_m,shield_m=shield,
        honeycomb=honeycomb,outer_fr4_m=outer_fr4,rho=1./glass[0].sigma_S_m,rs=next(iter(sheet_r)),
        fr4_ref_hz=fr4[0].reference_frequency_hz,fr4_tan_delta=fr4[0].tan_delta,_glass_m=glass_m)
    if profile:
        solver.geometry=original
        solver.permittivity=constants
        solver.source_field=e_reference
    return _LegacyAffine(solver,geometry,topology,permutation)


def _configured_model(legacy_class, geometry, topology, operating, numerical, source_contract,
                      compatibility):
    geometry.require_uniform_mtl()
    operating.validate_for(geometry.source_geometry)
    if any(g.field_V_m!=operating.gap_field_by_id[g.id] for g in geometry.gaps):
        raise ValueError("EM_COMPILED_OPERATING_POINT_MISMATCH")
    e_reference = 1. if source_contract is None else source_contract.reference_weighting_field_per_m
    if (len(topology.basis_signature) != 64 or
            any(x not in "0123456789abcdef" for x in topology.basis_signature)):
        raise ValueError("EM_CONDUCTOR_BASIS_SIGNATURE_REQUIRED")
    if not 0.< e_reference < np.inf:
        raise ValueError("INVALID_SOURCE_WEIGHTING_REFERENCE")
    legacy = compatibility in ("legacy_v31_055mm","itof_4stack_phase1e_055mm")
    # Both paired 4-stack glass thicknesses use the same qualified analytic
    # DC and exact-lattice Galerkin path. Selecting this explicitly named
    # geometry family never changes the frozen microscopic normalization.
    itof = geometry.source_geometry.dc_boundary_model=="legacy_itof_4stack_v1"
    if compatibility in ("itof_4stack_v12_em6","itof_4stack_v12_qc"):
        if source_contract is None:
            layers=geometry.source_geometry
            gap=next(v.thickness_m for v in layers.bulk_layers if v.gap_id)
            er=layers.materials["glass"].er
            e_reference=1./(gap+.00057/er+.00057/er)
        return _legacy_compatibility(legacy_class,geometry,topology,numerical,e_reference,.00057,compatibility)
    if legacy or itof or compatibility=="itof_4stack_v32":
        if not itof or compatibility not in (None,"none","itof_4stack_v32",
                "legacy_v31_055mm","itof_4stack_phase1e_055mm"):
            raise ValueError("UNSUPPORTED_EM_COMPATIBILITY_PROFILE")
        if source_contract is None:
            e_reference = E_LIB
        glass_m = .00055 if legacy else .00057
        return _legacy_compatibility(legacy_class,geometry,topology,numerical,e_reference,glass_m)
    if compatibility not in (None,"none"):
        raise ValueError("UNSUPPORTED_EM_COMPATIBILITY_PROFILE")
    if numerical.em_nodes<8:
        raise ValueError("EM_MODAL_GRID_TOO_SMALL")
    materials = [layer.material for layer in geometry.layers]
    model = _ConfiguredModel(geometry,topology,numerical.em_nodes,numerical.transverse_box_m,
        numerical.edge_integral_grid_m,materials,geometry.source_geometry.dc_boundary_model,e_reference)
    model.metal_residual_rtol = min(1.e-11,numerical.metal_residual_rtol)
    return model
