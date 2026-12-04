"""Apply the validated contour consistently to donors, propagation, and inversion."""

import time

from cosmic_gen import (DT, DT_CACHE_PS, LAPLACE_SHIFT as OLD_SHIFT, MATCHES, N_CACHE, N_FFT,
                       N_TIME, donors as donor_catalogue, sha, terminal_label, time_grid)
from inclined import GAPS, STRIPS, prepare, spectrum_slab


def donors_on_contour(lib, shift):
    _, source = donor_catalogue(lib, False)
    working, _, catalogue = lib.source_catalogue()
    if source["catalogue"] != catalogue:
        raise ValueError("frozen catalogue changed between reads")
    by_id = {p["member_id"]:p for p in working.values()
             if p["voltage_V"] == 1900 and p["source_identity"]["fold"] == "train"}
    roster = source["selected_member_ids"]
    if sorted(by_id) != roster:
        raise ValueError("exact 1900 V TRAIN roster required")
    np = lib.np
    t_grid = np.arange(N_FFT)*DT
    damping = np.exp(-shift*t_grid)
    spectra = np.zeros((len(roster), N_FFT//2+1), dtype=np.complex128)
    counts = source["counts"]
    for j, member in enumerate(roster):
        row=by_id[member]
        if row["known_zero"]:
            continue
        t,current,closed = lib.read_waveform(row)
        spectra[j] = np.fft.rfft(damping*np.interp(t_grid,t,current,left=0.,right=0.))
        counts["verified_nonzero_waveforms"] += 1
        counts["open_support"] += int(not closed)
        counts["rows_verified"] += len(t)
        counts["highest_observed_end_time_s"] = max(counts["highest_observed_end_time_s"],float(t[-1]))
        source["waveform_region_readback"].append(dict(
            member_id=member, rows=len(t), closed=closed,
            times_sha256=sha(t.astype("<f8").tobytes()), planar_A_sha256=sha(current.astype("<f8").tobytes())))
    if counts["known_zero"] != 51 or counts["verified_nonzero_waveforms"] != 105:
        raise ValueError("selected waveform readbacks disagree with frozen member counts")
    source["laplace_shift_per_s"] = shift
    return spectra, source


def sample_waveforms(np, packed, shift, overlay_count=0):
    # The frozen FFT stage supplies exp(OLD_SHIFT*t). Correct that factor
    # on the native 10 ps grid before either archival sampling or overlay.
    delta = np.exp((shift-OLD_SHIFT)*np.arange(N_TIME)*DT)
    coordinates = np.arange(N_CACHE)*(DT_CACHE_PS*1.e-12/DT)
    lo = np.floor(coordinates).astype(np.intp)
    frac = coordinates - lo
    result = {}
    for i, load in enumerate(MATCHES):
        begin = i*STRIPS
        wave, nyquist = time_grid(np, packed[...,begin:begin+STRIPS])
        wave *= delta
        row = dict(sampled_mV=wave[...,lo]*(1.-frac)+wave[...,lo+1]*frac,
                   discarded_nyquist_imag_relative=nyquist)
        if overlay_count:
            row["overlay_mV"] = wave[:overlay_count].copy()
        result[terminal_label(load)] = row
    return result


def synthesize(bank, sample, indices, spectra, overlay_count=0, rough_bank=None):
    start = time.monotonic()
    prepared=prepare(bank,sample,indices)
    n=prepared.n
    if not 0 <= overlay_count <= n or len(bank.contour) != N_FFT//2+1:
        raise ValueError("invalid bounded waveform synthesis request")
    packed,rough=spectrum_slab(bank,prepared,spectra,rough_bank=rough_bank)
    result=sample_waveforms(bank.np,packed,bank.shift,overlay_count)
    if rough is not None:
        for label, view in sample_waveforms(bank.np,rough,bank.shift).items():
            result[label]["rough_sampled_mV"]=view["sampled_mV"]
    proof=bank.proof
    proof["n_synthesis_slabs"]+=1
    proof["n_synthesis_events"]+=n
    proof["n_synthesis_clipped_gaps"]=proof.get("n_synthesis_clipped_gaps",0)+int(n*GAPS-prepared.active.sum())
    proof["total_synthesis_wall_s"]+=time.monotonic()-start
    return result
