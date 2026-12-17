"""Piecewise-constant avalanche current to propagated, sampled readout voltages."""

import math
import time

from electronics_phase1b import frontend
from stage2_synthesis import ConfiguredSynthesis
from tracks import configured_intersections
from wave_opt import _factor_arrivals, _propagate

OPERATION = "synthesize_avalanche_waveform"
CAP = 4_000_000
WAVEFORM_APERTURE_S = 20.e-9
DESHIFT_BUDGET = 10.8
NINO_STEP_S = 25.e-12
NINO_SAMPLES = 800


def _era(np, ctx, theta, phi, x, z):
    body = ctx.config.experiment.instances[0]
    pose = body.rigid_transform
    rotation = np.asarray(pose.rotation)
    translation = np.asarray(pose.translation_m)
    local = np.array([x, 0., z])
    omega = np.asarray([math.sin(theta)*math.cos(phi), -math.cos(theta),
                        math.sin(theta)*math.sin(phi)])
    local_y = (omega @ rotation)[1]
    if abs(abs(local_y) - math.cos(theta)) > 1.e-13:
        raise ValueError("source angle is relative to the gas-gap normal; this beam and board disagree")
    bounds = ctx.model.geometry.y_m
    entry = bounds[-1 if local_y < 0. else 0]
    return configured_intersections(
        np, dict(world_origin_m=[local @ rotation.T + translation],
                 theta_rad=[theta], phi_rad=[phi]), ctx.geometry, ctx.topology,
        body_to_world=rotation, center_world_m=translation,
        gap_y_m=ctx.model.geometry.gap_y_m, clock_origin_y_m=entry)


def _inverse_window(policy):
    """The half-open physical and numerical support of the de-shifted waveform."""
    dt, n, shift = policy.sample_period_s, policy.fft_length, policy.laplace_shift_per_s
    if not (math.isfinite(dt) and dt > 0. and math.isfinite(shift) and shift > 0.
            and math.isfinite(n*dt) and n >= 4):
        raise ValueError("the inverse contour requires positive finite sample and shift scales")
    stop = min(n*dt, WAVEFORM_APERTURE_S, DESHIFT_BUDGET/shift)
    count = min(n, math.ceil(stop/dt))
    # The ratio may round just above or below an integral endpoint. Check
    # the exact binary64 time grid used for publication instead.
    while count > 0 and (count-1)*dt >= stop:
        count -= 1
    while count < n and count*dt < stop:
        count += 1
    if count < 1:
        raise ValueError("the inverse contour has no valid sample")
    return dict(start_s=0., stop_exclusive_s=stop, sample_count=count,
                time_last_s=(count-1)*dt, max_deshift_exponent=(shift*dt)*(count-1) if count>1 else 0.,
                damping_budget_nepers=DESHIFT_BUDGET, fft_period_s=n*dt)


def _nino_interpolation_size(policy, window):
    """Require a real bracket for the final NINO sample without extrapolation."""
    dt, shift = policy.sample_period_s, policy.laplace_shift_per_s
    last = math.ceil((NINO_SAMPLES-1)*(NINO_STEP_S/dt))
    count = window["sample_count"]
    if not (last < policy.fft_length and last <= count
            and last*dt <= window["stop_exclusive_s"] and (shift*dt)*last <= DESHIFT_BUDGET):
        raise ValueError("the Bromwich valid window cannot bracket the NINO aperture at 19.975 ns. "
                         "Reduce the positive Laplace shift or choose a compatible inverse time grid")
    return last+1


def _unshift(np, spectra, policy, window=None, nino_interpolation_size=None):
    n = policy.fft_length
    dt = policy.sample_period_s
    if window is None:
        window = _inverse_window(policy)
    prefix = window["sample_count"]
    if nino_interpolation_size is not None and nino_interpolation_size > prefix:
        # A coarse grid can need the sample at the closed endpoint to
        # interpolate the final, strictly inside NINO query. It is never
        # included in published waveforms or terminal statistics.
        if nino_interpolation_size != _nino_interpolation_size(policy, window):
            raise ValueError("invalid private NINO interpolation endpoint")
        prefix = nino_interpolation_size
    peak = max(float(np.max(np.abs(spectra))), np.finfo(float).tiny)
    discarded = float(np.max(np.abs(spectra[..., (0, -1)].imag))) / peak
    spectra[..., 0] = spectra[..., 0].real
    spectra[..., -1] = spectra[..., -1].real
    signal = np.fft.irfft(spectra, n=n, axis=-1)[..., :prefix].copy()
    if prefix > 1:
        signal *= np.exp(policy.laplace_shift_per_s * dt * np.arange(prefix))
    if not np.isfinite(signal).all():
        raise ValueError("non-finite detector time waveform within the valid window")
    return signal, discarded


def _detector_transfer(np, ctx, nodes, hit, current):
    """Use v3.3's complex128 batching and guarded propagation on actual crossing coordinates."""
    pos = ctx.model.probe_coordinate(hit["point_xz_m"])
    unique, where = np.unique(pos, return_inverse=True)
    where = where.reshape(pos.shape)
    event_count, gap_count = current.shape[1:]
    gap = np.arange(gap_count)
    counts = tuple(len(ctx.topology.endpoint(end).channel_ids) for end in ("minus", "plus"))
    if counts[0] != counts[1] or counts[0] < 1:
        raise ValueError("both propagated ends must expose matching nonempty channel counts")
    packed = np.empty((event_count, counts[0], 2, len(nodes)), dtype=np.complex128)
    nfar = 0
    modal_sign = np.asarray(ctx.model.geometry.drift_sign)
    if modal_sign.shape != (gap_count,) or not np.all(np.abs(modal_sign) == 1.):
        raise ValueError("unresolved detector gap current directions")
    min_sweep = math.inf
    max_sweep = 0.
    clock = hit["tof_s"]
    length = ctx.line.length_m
    z = hit["z_m"][..., None]
    max_metal_residual = 0.
    for j, (node, field) in enumerate(zip(nodes, ctx.model.sweep(nodes, x_m=unique, interpolate=False))):
        residual = float(field.stats["metal_constraint_max_abs"])
        if not math.isfinite(residual) or residual >= ctx.config.simulation.numerical.metal_residual_rtol:
            raise ValueError("metal Galerkin constraint failed at frequency index " + str(j))
        max_metal_residual = max(max_metal_residual, residual)
        weights = field.weights[where, gap]
        mode = ctx.mode(node, field)
        gamma_l = length*mode.gamma_per_m
        if not np.isfinite(gamma_l).all():
            raise ValueError("non-finite finite-line propagation constant")
        min_sweep = min(min_sweep, float(gamma_l.real.min()))
        max_sweep = max(max_sweep, float(np.max(np.abs(gamma_l))))
        far_at_length = None
        if np.max(np.abs(gamma_l.real)) <= 64. and np.max(np.abs(gamma_l.imag)) <= 4096.:
            far_at_length = np.exp(-gamma_l)
            nfar += 1
        near, far = _propagate(np, z, length, mode.gamma_per_m, far_at_length)
        modal = (weights.reshape(-1, ctx.line.port_count) @ mode.to_modes.T).reshape(weights.shape)
        incoming = current[j]*modal_sign*hit["active"]*np.exp(-node*clock)
        left, right = _factor_arrivals(np, modal, near, far, incoming[..., None])[:, :, :, 0].transpose(1, 0, 2)
        term = ctx.terminal(mode)
        if hasattr(term, "observe"):
            a, b = term.observe(left, right)
        else:
            direct = term.to_diff_V.T
            cross = (term.to_diff_V @ term.return_path).T
            a, b = left @ direct + right @ cross, right @ direct + left @ cross
        packed[:, :, 0, j] = a
        packed[:, :, 1, j] = b

    if j + 1 != len(nodes) or not np.isfinite(packed).all():
        raise ValueError("incomplete or non-finite EM/MTL contour")
    return packed, dict(
        exact_transverse_probe_count=len(unique), propagation_ratio_bins=nfar,
        propagation_direct_bins=len(nodes)-nfar,
        min_modal_real_times_length=min_sweep, max_modal_abs_times_length=max_sweep,
        aperture_interpolation=False, max_metal_constraint_abs=max_metal_residual)


def _subsample(np, wave, dt):
    ratio = np.arange(NINO_SAMPLES) * (NINO_STEP_S / dt)
    left = np.floor(ratio).astype(np.intp)
    frac = ratio - left
    if math.ceil(ratio[-1]) >= wave.shape[-1]:
        raise ValueError("NINO LP2 time queries exceed the valid inverse interpolation grid")
    right = np.minimum(left+1, wave.shape[-1]-1)
    return (wave[..., left]*(1.-frac)+wave[..., right]*frac)*1000.


def _frontend(np, config, wave, policy):
    spec = config.experiment.frontend
    count, channels, ends, _ = wave.shape
    sampled = _subsample(np, wave, policy.sample_period_s)
    if ends != 2 or channels > 9:
        raise ValueError("LP2/NINO supports 1 to 9 corresponding end channels")
    if spec.model!="lu_nino":
        from electronics_u18 import frontend as unity
        return unity(np,sampled,spec,config.experiment.network.frontend_input_impedance_ohm)
    if channels < 9:
        sampled = np.pad(sampled, ((0, 0), (0, 9-channels), (0, 0), (0, 0)))
    nominal_match = config.experiment.network.r_match_ohm
    match = math.inf if nominal_match is None else nominal_match
    inputs = dict(rext_ohm=spec.rext_ohm, amp_scale=spec.amp_scale,
                  threshold_uA=spec.threshold_uA, noise_uA=spec.noise_uA, tau_ns=spec.tau_ns,
                  jitter_ps=spec.jitter_ps, gm_exponent=spec.gm_exponent,
                  noise_gm_exponent=spec.noise_gm_exponent, tot_mode=spec.tot_mode,
                  allow_analog_right_touch=spec.allow_analog_right_touch)
    result = frontend(np, sampled, match, np.arange(count, dtype=np.int64), **inputs)
    return {key: result[key][:, :channels] for key in
            ("leading_ns", "tot_ns", "threshold_hit", "tot_valid", "Q_first_fC", "I_pk_uA")}, result["metadata"]


def _prompt_cfd(np, wave, hit, policy, length):
    """A separate 50% terminal-voltage clock after the causal flight bound."""
    dt = policy.sample_period_s
    bins = np.arange(wave.shape[-1])
    result = []
    for i, raw in enumerate(wave):
        z = hit["z_m"][i]
        clock = hit["tof_s"][i]
        bound = np.min(clock[:, None] + np.column_stack((z,length-z))/299792458.,axis=0)
        after = dt*bins >= np.max(bound)
        prompt = after & (dt*bins < np.max(bound)+5.e-9)
        peaks = np.max(raw[..., prompt], axis=-1)
        channel = int(np.argmax(np.min(peaks,axis=1)))
        local_peak = peaks[channel]
        cutoff = .5*local_peak
        leading, early_relative = [], []
        for end in range(2):
            w = raw[channel,end]
            early = w[dt*bins < bound[end]]
            pretrigger = float(np.max(np.abs(early))) if len(early) else 0.
            divided = pretrigger/local_peak[end] if local_peak[end] > 0. else math.inf
            early_relative.append(float(divided) if math.isfinite(divided) else None)
            crosses = np.flatnonzero(prompt[1:] & (w[1:] >= cutoff[end]) &
                                      (w[:-1] < cutoff[end]))+1
            if local_peak[end] <= 0. or divided >= .5 or not len(crosses):
                leading.append(None)
                continue
            k = int(crosses[0])
            t = dt*(k-1+(cutoff[end]-w[k-1])/(w[k]-w[k-1]))
            leading.append(t*1.e9 if t >= bound[end] else None)
        result.append(dict(channel_index=channel,fraction=.5,terminal_peak_V=local_peak.tolist(),
                           causal_flight_lower_bound_ns=(bound*1.e9).tolist(),
                           abs_pretrigger_to_prompt_peak=early_relative,
                           leading_ns=leading,
                           dual_mean_time_ns=(float(np.mean(leading)) if all(t is not None for t in leading)
                                               else None)))
    return result


def _results(np, wave, front, donors, spec):
    table = []
    for i, donor in enumerate(donors):
        leading = front["leading_ns"][i]
        tot = front["tot_ns"][i]
        hit = front["threshold_hit"][i]
        valid = front["tot_valid"][i] & np.isfinite(leading)
        same = (valid[:, 0] & valid[:, 1])
        candidates = np.flatnonzero(same)
        pair = np.mean(leading[candidates], axis=1)
        scores = pair if spec.strip_select == "earliest" else -np.sum(tot[candidates], axis=1)
        found = None
        if len(scores):
            j = int(candidates[np.argmin(scores)])
            found = dict(channel_index=j, leading_ns=[float(x) for x in leading[j]],
                         tot_ns=[float(x) for x in tot[j]], dual_mean_time_ns=float(np.mean(leading[j])))
        table.append(dict(
            source=donor, terminal_abs_peak_V=float(np.max(np.abs(wave[i]))),
            terminal_peak_V=float(wave[i].max()), terminal_min_V=float(wave[i].min()),
            threshold_channels=int(hit.sum()),
            dual_hit_channels=int(np.count_nonzero(hit[:, 0] & hit[:, 1])),
            dual_valid_channels=int(same.sum()), chosen=found))
    return table


def synthesize(np, config, library, plans, x_m, z_m, phi_deg):
    """One bounded block, using the same contour for every admitted donor."""
    from source_contract import require_operation

    tick = time.monotonic()
    if not 1 <= len(plans) <= 12:
        raise ValueError("one paired readout must use 1 to 12 exact source records")
    policy = config.simulation.numerical
    dt, n, shift = policy.sample_period_s, policy.fft_length, policy.laplace_shift_per_s
    if n > 131072 or n*dt < 20.05e-9:
        raise ValueError("require a bounded FFT and at least 20.05 ns of periodic support")
    window = _inverse_window(policy)
    nino_size = _nino_interpolation_size(policy, window)
    count = window["sample_count"]
    guard_time = (nino_size-1)*dt if nino_size > count else None
    ctx = ConfiguredSynthesis(config, OPERATION, portable_library=library)
    nodes = shift + 2j*np.pi*np.fft.rfftfreq(n, dt)
    hits, donors, contour_columns = [], [], []
    for cell, event_id in plans:
        contract = library.contract(cell)
        local = config.with_updates(simulation=config.simulation.with_updates(source_contract=contract))
        require_operation(local, OPERATION, ctx.geometry, portable_library=library)
        # A legacy iTOF basis uses its exact frozen E_ref expression; the
        # generic microscopic header can round the equivalent denominator
        # differently. Convert the reference current dimensionally using both
        # recorded fields instead of assuming that the values are bit-equal.
        incoming_reference_scale = (ctx.model.reference_weighting_field_per_m
                                    / contract.reference_weighting_field_per_m)
        one = _era(np, ctx, math.radians(contract.angle_deg), math.radians(phi_deg), x_m, z_m)
        if (not one["active"].all() or np.min(one["tof_s"]) <= 0.
                or np.min(one["z_m"]) < 0. or np.max(one["z_m"]) > ctx.line.length_m):
            raise ValueError("proof requires the specified inclined ray to cross every gas gap on the finite strips")
        max_source_time = n*dt - float(np.max(one["tof_s"])) - 5.e-9
        row, columns = library.waveform_spectrum(
            np, cell, event_id, nodes, max_support_s=max_source_time)
        hits.append(one)
        contour_columns.append(columns[:, 0]*(incoming_reference_scale/dt))
        donors.append(dict(cell_id=cell, event_id=event_id, angle_deg=contract.angle_deg,
                           discharge_status=row["status"], phase_scope=contract.phase_scope,
                           source_interval_end_s=row.get("uniform_end_s"),
                           normalized_to_field_per_m=contract.reference_weighting_field_per_m,
                           source_to_em_reference_current_scale=incoming_reference_scale))
    all_hits = {key: np.concatenate([h[key] for h in hits], axis=0) for key in
                ("active", "z_m", "tof_s", "point_xz_m")}
    source = np.broadcast_to(np.stack(contour_columns, axis=1)[..., None],
                             (len(nodes), len(plans), len(ctx.geometry.gaps)))
    packed, transfer = _detector_transfer(np, ctx, nodes, all_hits, source)
    interpolating_wave, discarded = _unshift(np, packed, policy, window, nino_size)
    front, electronics = _frontend(np, config, interpolating_wave, policy)
    wave = interpolating_wave[..., :count]
    rows = _results(np, wave, front, donors, config.experiment.frontend)
    if config.preset_id == "demo_fast_grid":
        for readout, cfd in zip(rows, _prompt_cfd(np,wave,all_hits,policy,ctx.line.length_m)):
            readout["terminal_cfd"] = cfd
            chosen = readout["chosen"]
            readout["nino_selected_is_after_causal_flight_bound"] = (
                None if chosen is None else bool(all(t >= b for t,b in zip(
                    chosen["leading_ns"],cfd["causal_flight_lower_bound_ns"]))))
    return wave, dict(
        wall_s=time.monotonic()-tick, frequency_points=len(nodes), fft_length=n,
        sample_period_s=dt, em_nodes=policy.em_nodes, transverse_box_m=policy.transverse_box_m,
        reference_field_per_m=ctx.model.reference_weighting_field_per_m,
        discarded_endpoint_imaginary_relative=discarded, transfer=transfer,
        valid_window_s=window["stop_exclusive_s"],
        valid_samples=count, valid_window=window,
        nino_interpolation_stop_sample_s=guard_time,
        source_representation="signed total interval-average A, exact Laplace integral/dt; gap midpoint and ray flight",
        donor_policy="same admitted single-gap donor repeated across the gaps of each explicit engineering trace",
        channel_order=[list(ctx.topology.endpoint(end).channel_ids) for end in ("minus", "plus")],
        topology_basis_signature=ctx.topology.basis_signature,
        n_conductors=len(ctx.geometry.conductors), n_gaps=len(ctx.geometry.gaps),
        electronics=electronics, events=rows)
