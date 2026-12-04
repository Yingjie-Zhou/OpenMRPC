"""Synthesis on exact gas-gap intersections using a shared transverse EM bank."""

import time
from types import SimpleNamespace

from cosmic_gen import (DT, DT_CACHE_PS, MATCHES, N_CACHE, N_FFT,
                        terminal_label, time_grid)
from stage2_synthesis import (_port_reverse, _weight_projection, _x_map,
                              peak_rss_B, RSS_LIMIT_B)
from tracks import GAPS, X_MAX, Z_MAX, intersections

PORTS = 45
STRIPS = 9
MAX_SLAB = 144
FREQUENCIES = N_FFT//2+1


def _paired_map(np, knots, x):
    """Map each (track, gap) to only that gap's table coefficients."""
    from scipy.sparse import csr_matrix
    base, mirror = _x_map(np, knots, x.clip(0., X_MAX).ravel(), True)
    gaps = np.repeat(np.tile(np.arange(GAPS, dtype=np.int32), len(x)), np.diff(base.indptr))
    indices = base.indices*GAPS+gaps
    grouped = csr_matrix((base.data, indices, base.indptr),
                         shape=(x.size,len(knots)*GAPS))
    return grouped, mirror


def prepare(bank, sample, donor_indices):
    """Take one bounded event slab, calculate intersections and map its x points."""
    np = bank.np
    x = np.asarray(sample["x"])
    z = np.asarray(sample["z"])
    n = len(x)
    donors = np.asarray(donor_indices)
    if not 1<=n<=MAX_SLAB or x.shape!=(n,) or z.shape!=(n,):
        raise ValueError("invalid bounded track slab")
    if (not np.isfinite(x).all() or not np.isfinite(z).all() or
            np.any((x<0.)|(x>X_MAX)|(z<0.)|(z>Z_MAX))):
        raise ValueError("track midpoint outside detector slab")
    for angle in ("theta_rad","phi_rad"):
        if np.asarray(sample[angle]).shape!=(n,) or not np.isfinite(sample[angle]).all():
            raise ValueError("invalid track angle")
    if (donors.shape!=(n,GAPS) or donors.dtype.kind not in "iu" or
            np.any(donors<0) or np.any(donors>=156)):
        raise ValueError("every gas gap requires an approved donor index")

    model_geometry = bank.model.geometry
    geometry = intersections(np, sample, model_geometry)
    active = geometry["active"]
    vertical = bool(np.all(sample["theta_rad"]==0.))
    if vertical and not active.all():
        raise ValueError("vertical accepted midpoint must cross all 24 gases")
    make_map = (_x_map if vertical else _paired_map)
    points = x if vertical else geometry["x"]
    if vertical:
        coarse = make_map(np, bank.coarse_knots, points, True)
        fine = make_map(np, bank.fine_knots, points, True) if bank.fine else None
    else:
        coarse = make_map(np, bank.coarse_knots, points)
        fine = make_map(np, bank.fine_knots, points) if bank.fine else None

    return SimpleNamespace(n=n,x=x,z=z,active=active,geometry=geometry,vertical=vertical,
                           signs=np.asarray(model_geometry.drift_sign), donors=donors,
                           coarse=coarse,fine=fine)


def _project(bank, prepared, f):
    np = bank.np
    if f in bank.exact_bins:
        if prepared.vertical:
            return bank.model.solve(bank.contour[f], x_m=prepared.x, interpolate=True).weights
        exact_x = prepared.geometry["x"].clip(0.,X_MAX).ravel()
        out = np.empty((len(exact_x), PORTS), dtype=np.complex128)
        gaps = np.arange(len(exact_x)) % GAPS
        for start in range(0, len(exact_x), 160):
            cut = slice(start,min(start+160,len(exact_x)))
            field = bank.model.solve(bank.contour[f],x_m=exact_x[cut],interpolate=True).weights
            out[cut] = field[np.arange(len(field)),gaps[cut]]
        return out.reshape(prepared.n,GAPS,PORTS)
    if f in bank.fine:
        table = bank.fine[f]
        xmap, mirror = prepared.fine
    else:
        table = bank.field[f]
        xmap, mirror = prepared.coarse
    if prepared.vertical:
        return _weight_projection(np,table,xmap,mirror)
    field = xmap @ table.reshape(len(table)*GAPS,PORTS)
    if mirror.any():
        field[mirror] = field[mirror][:,_port_reverse(np)]
    return field.reshape(prepared.n,GAPS,PORTS)


def _propagate(np, transfers, prepared, f, weights, injected):
    gamma = transfers.gamma[f]
    may_share_mode = prepared.vertical
    if may_share_mode:
        mode = np.einsum("egm,eg->em",weights,injected) @ transfers.to_modes[f]
        plus = np.exp(-prepared.z[:,None]*gamma)*mode
        minus = np.exp(-(Z_MAX-prepared.z[:,None])*gamma)*mode
    else:
        # Gap coordinates differ in z. Propagate each modal injection to
        # both endpoints before summation and terminal reflection.
        modal = (weights.reshape(-1,PORTS) @ transfers.to_modes[f]).reshape(weights.shape)
        modal *= injected[...,None]
        z = prepared.geometry["z"].clip(0.,Z_MAX)
        arg = z[...,None]*gamma
        plus = np.sum(np.exp(-arg)*modal,axis=1)
        minus = np.sum(np.exp(arg-Z_MAX*gamma)*modal,axis=1)
    direct = transfers.to_direct[f]
    cross = transfers.to_cross[f]
    return (plus@direct+minus@cross, minus@direct+plus@cross)


def spectrum_slab(bank, prepared, donor_spectra, rough_bank=None, bins=None):
    """Run a bounded FP64 spectral contraction for one or two transfer banks."""
    np = bank.np
    source = np.asarray(donor_spectra)
    if source.shape!=(156,FREQUENCIES) or not np.isfinite(source).all():
        raise ValueError("invalid frozen donor spectra")
    indices = range(len(bank.contour)) if bins is None else bins
    layout = (len(indices),prepared.n,2,STRIPS*len(MATCHES))
    packed = np.empty(layout,dtype=np.complex128)
    rough = np.empty(layout,dtype=np.complex128) if rough_bank is not None else None
    if rough_bank is not None and not np.array_equal(bank.contour,rough_bank.contour):
        raise ValueError("roughness control must have the exact same contour")
    tof = prepared.geometry["tof_s"]
    for k, f in enumerate(indices):
        field = _project(bank,prepared,f)
        source_at_gap = source[prepared.donors,f]*prepared.signs*np.exp(-bank.contour[f]*tof)
        source_at_gap *= prepared.active
        packed[k,:,0],packed[k,:,1] = _propagate(np,bank,prepared,f,field,source_at_gap)
        if rough is not None:
            rough[k,:,0],rough[k,:,1] = _propagate(np,rough_bank,prepared,f,field,source_at_gap)
    return packed,rough


def _waveforms(np, packed, overlay_count, prefix=""):
    age = np.arange(N_CACHE)*(DT_CACHE_PS*1.e-12/DT)
    lower = np.floor(age).astype(np.intp)
    blend = age-lower
    result = {}
    for i, value in enumerate(MATCHES):
        wave, nyquist = time_grid(np,packed[...,i*STRIPS:(i+1)*STRIPS])
        sampled = wave[...,lower]*(1.-blend)+wave[...,lower+1]*blend
        row = {prefix+"sampled_mV":sampled,
               prefix+"discarded_nyquist_imag_relative":float(nyquist)}
        if overlay_count:
            row[prefix+"overlay_mV"] = wave[:overlay_count].copy()
        result[terminal_label(value)] = row
    return result


def synthesize(bank, sample, donor_indices, donor_spectra, overlay_count=0, rough_bank=None):
    """Return all nine strips by end, with optional paired roughness traces."""
    started = time.monotonic()
    prepared = prepare(bank,sample,donor_indices)
    n = prepared.n
    if type(overlay_count) is not int or not 0<=overlay_count<=n:
        raise ValueError("unqualified oscilloscope extent")
    if len(bank.contour)!=FREQUENCIES:
        raise ValueError("synthesis requires full 8192-point Laplace grid")
    packed,rough = spectrum_slab(bank,prepared,donor_spectra,rough_bank=rough_bank)
    results = _waveforms(bank.np,packed,overlay_count)
    del packed
    if rough is not None:
        for label, data in _waveforms(bank.np,rough,0,"rough_").items():
            results[label].update(data)
    resident = peak_rss_B()
    if resident>RSS_LIMIT_B:
        raise MemoryError("bounded inclined slab exceeds decimal 16 GB RSS")
    proof = bank.proof
    proof["peak_synthesis_rss_B"] = max(resident,proof.get("peak_synthesis_rss_B",0))
    proof["n_synthesis_slabs"] = proof.get("n_synthesis_slabs",0)+1
    proof["n_synthesis_events"] = proof.get("n_synthesis_events",0)+n
    proof["n_synthesis_clipped_gaps"] = proof.get("n_synthesis_clipped_gaps",0)+int(n*GAPS-prepared.active.sum())
    proof["total_synthesis_wall_s"] = proof.get("total_synthesis_wall_s",0.)+time.monotonic()-started
    return results
