"""Five-plane, edge-aligned spectral Galerkin cross-section of the 4-stack MRPC."""

from collections import deque, namedtuple
from functools import lru_cache
import hashlib
import json
import math
from time import perf_counter
from pathlib import Path
import sys


def _provider():
    root = Path(__file__).resolve().parents[3]
    registry = root / "mrpcsim_releases/p1_5_v1/registry/runtime.json"
    body = registry.read_bytes()
    if hashlib.sha256(body).hexdigest() != "870694a033cf8349d58d9b4701ec84ba6f0c9211b6e48c6c55b004ad1b94b0aa":
        raise RuntimeError("frozen runtime registry changed")
    registry = json.loads(body)
    ready = registry["scipy_runtime_ready"]
    raw = Path(ready["path"]).read_bytes()
    if len(raw) != ready["bytes"] or hashlib.sha256(raw).hexdigest() != ready["sha256"]:
        raise RuntimeError("frozen private SciPy pin changed")
    return registry["numpy_site"], json.loads(raw)["runtime_directory"]


_NUMPY_SITE, _SCIPY_SITE = _provider()
for _path in (_NUMPY_SITE, _SCIPY_SITE):
    if _path not in sys.path:
        sys.path.append(_path)

import numpy as np
import scipy
from scipy.fftpack import dct, idct
from scipy.linalg import cho_factor, cho_solve, lu_factor, lu_solve
from scipy.sparse import csr_matrix

if (np.__version__ != "1.19.5" or scipy.__version__ != "1.5.4" or
        Path(np.__file__).resolve() != Path(_NUMPY_SITE) / "numpy/__init__.py" or
        Path(scipy.__file__).resolve() != Path(_SCIPY_SITE) / "scipy/__init__.py"):
    raise RuntimeError("unqualified NumPy or SciPy provider")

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

    def __init__(self, shield_m=.005, honeycomb=True, outer_fr4_m=.0034):
        if not (0 < shield_m < np.inf and 0 <= outer_fr4_m < np.inf):
            raise ValueError("positive shield clearance and nonnegative outer FR4 required")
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
                self._add("glass", .00055)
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
        inner[:, np.array(graphite) - 1] += (sheet_term * k * k)[:, None]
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

    def __init__(self, n=1024, box_m=.158, shield_m=.005, honeycomb=True,
                 outer_fr4_m=.0034, rho=1.e10, rs=1.e6,
                 fr4_ref_hz=FR4_REF_FREQ_HZ, fr4_tan_delta=FR4_TAN_DELTA):
        if int(n) != n or n < 256 or box_m < GLASS_WIDTH_M or not 0 < rho < np.inf or not 0 < rs < np.inf:
            raise ValueError("invalid spectral size, box or conductivity")
        if not (0 < fr4_ref_hz < np.inf and 0 <= fr4_tan_delta < .2):
            raise ValueError("invalid FR4 relaxation specification")
        # Aligned auxiliary DCT lattice. Its strips are exact 7 mm intervals,
        # with endpoints between auxiliary cell centres and no metal-mask shift.
        if abs(1000 * box_m - round(1000 * box_m)) > 1e-10:
            raise ValueError("integral millimetre transverse box required")
        self.geometry = StackGeometry(shield_m, honeycomb, outer_fr4_m)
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
                e = series / EPS0 / E_LIB
                gap_fields[0, 6*i:6*(i+1), i] = e
                gap_fields[0, 6*i:6*(i+1), i+1] = -e
                continue
            local, v = _branch(self.k, widths[lo:hi], eps[lo:hi], sheets, sheet_term)
            dtn[:, i:i + 2, i:i + 2] += local
            factor = 1. / (widths[gaps] * E_LIB)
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
                update = update[:, :PORT_COUNT] + 1j * update[:, PORT_COUNT:]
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
            if x.ndim != 1 or not np.isfinite(x).all() or np.any((x < 0.) | (x > GLASS_WIDTH_M)):
                raise ValueError("weighting probes outside instrumented glass")
            mode = fields @ phi
            flat, bound, projection = self._weights(x, mode, interpolate)
            weights = flat.reshape(len(x), GAP_COUNT, PORT_COUNT)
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
        l = np.linalg.solve(c0, np.eye(PORT_COUNT)) / C_LIGHT**2
        d, q = np.linalg.eigh(.5 * (l + l.T))
        sqrt_l = (q * np.sqrt(d)) @ q.T
        lam, v = np.linalg.eigh(sqrt_l @ c_inf @ sqrt_l)
        waves = sqrt_l @ v
        zc = (waves * (1. / np.sqrt(lam))) @ waves.T
        return dict(C0=c0, C_inf=c_inf, C_nominal=c_nominal, L=l, characteristic_ohm=zc,
                    velocities_m_s=1. / np.sqrt(lam), mode_voltage=waves,
                    gap_y_m=self.geometry.gap_y_m.copy(), tof_s=self.geometry.tof_s.copy(),
                    drift_sign=self.geometry.drift_sign.copy())
