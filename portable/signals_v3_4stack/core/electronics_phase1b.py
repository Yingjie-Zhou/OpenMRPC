"""Phase 1B NINO retrigger model for an already loaded, sampled current trace."""

import math

import electronics_lu_nino as phase1
from electronics_lp2 import lp2, lp2_unit_noise
from electronics_reference import DT_NS, SAMPLES, np


NEW_MODES = ("retrigger_union", "first_pulse_only", "cluster_pos_charge")
OLD_MODES = ("lu_saturation", "linear_stretch")


def _comparator_edges(trace, threshold):
    """Matching rise/fall edges in channel-major order, with linear interpolation."""
    above = trace >= threshold
    neighbour = np.empty_like(above)
    neighbour[:, 0] = False
    neighbour[:, 1:] = above[:, :-1]
    channel, rise = np.nonzero(above & ~neighbour)
    neighbour[:, -1] = False
    neighbour[:, :-1] = above[:, 1:]
    fall_channel, fall = np.nonzero(above & ~neighbour)
    if not np.array_equal(channel, fall_channel):
        raise ArithmeticError("mispaired comparator edges")
    tr = rise.astype(np.float64) * DT_NS
    tf = fall.astype(np.float64) * DT_NS
    interior = rise > 0
    rr, cc = channel[interior], rise[interior]
    prev = trace[rr, cc - 1]
    tr[interior] = (cc - 1. + (threshold - prev) / (trace[rr, cc] - prev)) * DT_NS
    interior = fall < SAMPLES - 1
    rr, cc = channel[interior], fall[interior]
    curr = trace[rr, cc]
    tf[interior] = (cc + (curr - threshold) / (curr - trace[rr, cc + 1])) * DT_NS
    return channel, rise, fall, tr, tf


def _later_positive_charge(current, channel, rise, stop, previous_fall):
    """Integrate the positive raw lobe at each later comparator rise without reusing charge.

    Clip its start at the preceding comparator fall and its end at its own fall.
    For a comparator fluctuation after the raw pulse has ended, this obtains zero
    overlap and hence no calibrated digital extension.
    """
    charge = np.zeros(len(channel))
    samples = np.arange(current.shape[-1], dtype=np.intp)
    for lo in range(0, len(channel), 64):
        sl = slice(lo, lo + 64)
        branch = current[channel[sl]]
        anchor = np.max(np.where((branch > 0.) & (samples <= rise[sl, None]), samples, -1), axis=1)
        exists = anchor >= 0
        if not exists.any():
            continue
        branch, anchor = branch[exists], anchor[exists]
        row = np.arange(len(anchor))
        start = np.max(np.where((samples < anchor[:, None]) & (branch <= 0.), samples, -1), axis=1)
        end = np.min(np.where((samples > anchor[:, None]) & (branch <= 0.), samples, len(samples)), axis=1)
        begin = np.maximum(start, 0).astype(np.float64)
        finish = np.minimum(end, len(samples) - 1).astype(np.float64)
        before = start >= 0
        j = start[before]
        raw = branch[row[before], j]
        begin[before] -= raw / (branch[row[before], j + 1] - raw)
        after = end < len(samples)
        j = end[after]
        raw = branch[row[after], j - 1]
        finish[after] = j - 1 + raw / (raw - branch[row[after], j])
        begin = np.maximum(begin, previous_fall[sl][exists] / DT_NS)
        finish = np.minimum(finish, stop[sl][exists] / DT_NS)
        left = np.clip(begin[:, None] - samples[:-1], 0., 1.)
        right = np.clip(finish[:, None] - samples[:-1], 0., 1.)
        width = np.maximum(right - left, 0.)
        slope = branch[:, 1:] - branch[:, :-1]
        area = .5 * width * (2. * branch[:, :-1] + slope * (left + right))
        charge[lo + np.flatnonzero(exists)] = DT_NS * np.maximum(area, 0.).sum(axis=1)
    return charge


def _join_first_cluster(channel, tr, tf, first, q, count, steps_right=None):
    """Running union of first digital high interval plus overlapping retriggers."""
    base = phase1.base_tot_ns(q)
    end = np.fmax(tf, tr + base)
    final = np.full(count, np.nan)
    final_analog_fall = np.full(count, np.nan)
    qsum = np.zeros(count)
    joined = np.zeros(count, dtype=np.intp)
    touched = np.zeros(count, dtype=bool)
    if steps_right is None:
        steps_right = np.zeros(len(channel), dtype=bool)
    closed = np.zeros(count, dtype=bool)
    index = channel[first]
    final[index] = end[first]
    final_analog_fall[index] = tf[first]
    qsum[index] = q[first]
    joined[index] = 1
    touched[index] = steps_right[first]
    for k in np.flatnonzero(~first):
        c = channel[k]
        if closed[c]:
            continue
        if tr[k] > final[c]:
            closed[c] = True
            continue
        final[c] = max(final[c], end[k])
        final_analog_fall[c] = tf[k]
        qsum[c] += q[k]
        joined[c] += 1
        touched[c] |= steps_right[k]
    return final, final_analog_fall, qsum, joined, touched


def _pulse_quantities(trace, branch, threshold):
    channel, rise, fall, tr, tf = _comparator_edges(trace, threshold)
    first = np.r_[True, channel[1:] != channel[:-1]][:len(channel)]
    index = channel[first]
    count = len(trace)
    lead = np.full(count, np.nan)
    first_fall = lead.copy()
    first_rise_sample = np.full(count, -1, dtype=np.intp)
    hit, left = np.zeros(count, dtype=bool), np.zeros(count, dtype=bool)
    hit[index] = True
    left[index] = rise[first] == 0
    live = first & (rise > 0)
    lead[channel[live]] = tr[live]
    first_fall[channel[live]] = tf[live]
    first_rise_sample[channel[live]] = rise[live]
    first_charge = phase1._first_positive_charge(branch, first_rise_sample, first_fall)
    q = np.empty(len(channel))
    q[first] = first_charge[index]
    j = np.flatnonzero(~first)
    q[j] = _later_positive_charge(branch, channel[j], rise[j], tf[j], tf[j - 1])
    end, last_fall, qsum, joined, right = _join_first_cluster(
        channel, tr, tf, first, q, count, steps_right=fall == SAMPLES - 1)
    return hit, left, right, lead, first_fall, last_fall, first_charge, end, qsum, joined


def frontend(array_module, wave_mV, r_match_ohm, event_ids, rext_ohm=28., amp_scale=20.,
             L_pin_nH=0., C_pad_pF=0., threshold_uA=phase1.THRESHOLD_UA, noise_uA=phase1.NOISE_UA,
             tau_ns=phase1.TAU_NS, jitter_ps=phase1.JITTER_PS, gm_exponent=.5, tot_mode="retrigger_union",
             w_1pulse_ref_ns=2., stretch_ns=phase1.STRETCH_NS, v_th_mV=None, seed=phase1.SEED,
             polarity=1, noise_gm_exponent=.5, allow_analog_right_touch=False):
    """Reference-loaded voltage -> audited scalar loading -> chosen discriminator."""
    wave, ids = phase1._slab(array_module, wave_mV, event_ids)
    loaded = phase1.solve_loading(wave, r_match_ohm, rext_ohm, amp_scale, L_pin_nH, C_pad_pF)
    branch = loaded.pop("i_nino_uA")
    del loaded["v_port_mV"]
    return _select_discriminator(branch, r_match_ohm, ids, rext_ohm, amp_scale, L_pin_nH, C_pad_pF,
                                 threshold_uA, noise_uA, tau_ns, jitter_ps, gm_exponent, tot_mode,
                                 w_1pulse_ref_ns, stretch_ns, v_th_mV, seed, polarity, noise_gm_exponent,
                                 allow_analog_right_touch, loaded, "scalar_thevenin")


def from_frontend_current(array_module, i_nino_uA, event_ids, r_match_ohm, rext_ohm=28., amp_scale=1.,
                          L_pin_nH=0., C_pad_pF=0., threshold_uA=phase1.THRESHOLD_UA, noise_uA=phase1.NOISE_UA,
                          tau_ns=phase1.TAU_NS, jitter_ps=phase1.JITTER_PS, gm_exponent=.5,
                          tot_mode="retrigger_union", w_1pulse_ref_ns=2., stretch_ns=phase1.STRETCH_NS,
                          v_th_mV=None, seed=phase1.SEED, polarity=1, noise_gm_exponent=.5,
                          allow_analog_right_touch=False, loading=None):
    """Apply the same discriminator to a supplied detector-plus-NINO branch current."""
    branch, ids = phase1._slab(array_module, i_nino_uA, event_ids)
    phase1._match_admittance(r_match_ohm)
    diagnostic = {} if loading is None else dict(loading)
    diagnostic.setdefault("samples", int(branch.size))
    return _select_discriminator(branch, r_match_ohm, ids, rext_ohm, amp_scale, L_pin_nH, C_pad_pF,
                                 threshold_uA, noise_uA, tau_ns, jitter_ps, gm_exponent, tot_mode,
                                 w_1pulse_ref_ns, stretch_ns, v_th_mV, seed, polarity, noise_gm_exponent,
                                 allow_analog_right_touch, diagnostic, "supplied_nino_current")


def _select_discriminator(current, r_match_ohm, ids, rext_ohm, amp_scale, L_pin_nH, C_pad_pF,
                          threshold_uA, noise_uA, tau_ns, jitter_ps, gm_exponent, tot_mode,
                          w_1pulse_ref_ns, stretch_ns, v_th_mV, seed, polarity, noise_gm_exponent,
                          allow_analog_right_touch, loaded, terminal_model):
    if tot_mode in OLD_MODES:
        return phase1._discriminate(current, r_match_ohm, ids, rext_ohm, amp_scale, L_pin_nH, C_pad_pF,
                                    threshold_uA, noise_uA, tau_ns, jitter_ps, gm_exponent, tot_mode,
                                    w_1pulse_ref_ns, stretch_ns, v_th_mV, seed, polarity, noise_gm_exponent,
                                    allow_analog_right_touch, loaded, terminal_model)
    if (tot_mode not in NEW_MODES or type(allow_analog_right_touch) is not bool or
            not isinstance(seed, int) or seed < 0 or polarity not in (-1, 1)):
        raise ValueError("unsupported TOT mode, touch policy, seed or polarity")
    finite = phase1._finite
    threshold = finite(threshold_uA, "current threshold [uA]")
    noise = finite(noise_uA, "nominal postfilter noise [uA]")
    jitter = finite(jitter_ps, "end timing jitter [ps]")
    exponent = finite(gm_exponent, "gm exponent")
    noise_exp = finite(noise_gm_exponent, "noise gm exponent", minimum=-math.inf)
    rext = finite(rext_ohm, "R_ext [ohm]", phase1.REXT_GRID_OHM[0], phase1.REXT_GRID_OHM[-1])
    nominal_tau = finite(tau_ns, "nominal lp2 tau [ns]")
    if threshold <= 0. or nominal_tau <= 0.:
        raise ValueError("nonpositive comparator setting")
    charge_threshold = None if v_th_mV is None else float(phase1.q_th_fC(v_th_mV))
    gm = math.exp(exponent * math.log(28. / rext))
    tau = nominal_tau / gm
    effective_noise = noise * math.exp(noise_exp * math.log(gm))
    branch = current if polarity > 0 else -current
    peak = branch.max(axis=-1)
    charge = DT_NS * (branch.sum(axis=-1) - .5 * (branch[..., 0] + branch[..., -1]))
    signal = lp2(branch.copy(), tau)
    lag, source, prior = phase1._electronics_draws(ids, effective_noise, jitter, seed)
    if source is not None:
        signal += effective_noise * lp2_unit_noise(source, prior, tau)
        del source, prior
    shape = branch.shape[:-1]
    pulse = _pulse_quantities(signal.reshape(-1, SAMPLES), branch.reshape(-1, SAMPLES), threshold)
    hit, left, analog_right, lead, first_fall, last_fall, first_charge, end, qsum, joined = (
        item.reshape(shape) for item in pulse)
    current_hit = hit.copy()
    if charge_threshold is not None:
        hit &= first_charge >= charge_threshold
        lead[~hit] = np.nan
        left &= hit
        analog_right &= hit
    seen = hit & np.isfinite(lead) & (first_charge > 0.)
    tot = np.full(shape, np.nan)
    if tot_mode == "retrigger_union":
        tot[seen] = end[seen] - lead[seen]
    else:
        charges = first_charge if tot_mode == "first_pulse_only" else qsum
        tot[seen] = phase1.base_tot_ns(charges[seen])
    digital_over = seen & ~analog_right & (lead + tot >= (SAMPLES - 1) * DT_NS)
    valid = seen & np.isfinite(tot) & (tot > 0.)
    if not allow_analog_right_touch:
        valid &= ~analog_right
    first_width = first_fall - lead
    analog_width = last_fall - lead
    loaded.update(analog_right_touch_n=int(np.count_nonzero(analog_right)),
                  digital_tot_over_window_n=int(np.count_nonzero(digital_over)),
                  positive_charge_below_table_n=int(np.count_nonzero(seen & (first_charge < phase1.Q_TOT_GRID_FC[0]))),
                  nonpositive_first_charge_hit_n=int(np.count_nonzero(hit & (first_charge <= 0.))),
                  joined_retrigger_segments_n=int(np.maximum(joined[hit] - 1, 0).sum()),
                  channels_with_joined_retrigger_n=int(np.count_nonzero(hit & (joined > 1))))
    lead += lag
    match = float(r_match_ohm)
    metadata = dict(
        terminal_model=terminal_model, amp_scale=float(amp_scale), rext_ohm=rext, tot_mode=tot_mode,
        polarity=int(polarity), r_match_ohm=None if math.isinf(match) else match,
        L_pin_nH=float(L_pin_nH), C_pad_pF=float(C_pad_pF), nominal_tau_ns=nominal_tau,
        tau_eff_ns=tau, noise_uA=noise, noise_eff_uA=effective_noise, noise_gm_exponent=noise_exp,
        threshold_uA=threshold, jitter_ps=jitter, seed=seed, gm_rel=gm, gm_exponent=exponent,
        stretch_ns=None, w_1pulse_ref_ns=None, allow_analog_right_touch=allow_analog_right_touch,
        threshold_control_mV=None if v_th_mV is None else float(v_th_mV),
        charge_threshold_fC=charge_threshold, charge_threshold_applied=charge_threshold is not None,
        charge_integral=("Q_in: signed full-window area. Q_first: noiseless positive lobe, through first "
                         "comparator fall. Later lobes begin no earlier than the prior comparator fall."),
        tot_window_policy=("Membership from the running union of max(analog fall, rise + own Lu width). "
                           "Q<=0 adds no calibrated width. Last-sample analog touch of a joined segment "
                           "vetoes TOT by default. A closed analog cluster can extend digitally beyond "
                           "the sampled window. No extrapolation of an unresolved analog edge."),
        tot_comparator_mode=("Connected first digital interval" if tot_mode == "retrigger_union" else
                             "Diagnostic Lu width using first or joined positive charge, with union membership"),
        jitter_convention="Independent lag applied to leading time only, after edge and TOT calculations.",
        loading=loaded)
    return dict(leading_ns=lead, tot_ns=tot, I_pk_uA=peak, Q_in_fC=charge, Q_first_fC=first_charge,
                threshold_hit=hit, current_threshold_hit=current_hit, tot_valid=valid,
                left_censored=left, right_censored=analog_right | digital_over, analog_width_ns=analog_width,
                first_analog_width_ns=first_width, analog_right_touch=analog_right,
                digital_tot_over_window=digital_over, Q_cluster_pos_fC=qsum, joined_segment_n=joined,
                metadata=metadata)
