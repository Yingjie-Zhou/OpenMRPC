"""Build a bounded v2 frequency bank from the frozen 4-stack EM geometry."""

import copy
from pathlib import Path
import time

import stage2_synthesis as frozen
from cosmic_gen import MATCHES, N_FFT, DT, DT_CACHE_PS
from copper import CopperLine4


def require_memory():
    size = frozen.peak_rss_B()
    if size > frozen.RSS_LIMIT_B:
        raise MemoryError("worker reached the decimal 16 GB RSS limit")
    return size


class CopperBank:
    """Share transverse Ramo weights between smooth and rough copper lines."""

    @classmethod
    def prepare(cls, shift, scratch=None, rough=False):
        if scratch is not None and (Path(scratch).is_symlink() or not Path(scratch).is_dir()):
            raise ValueError("invalid private scratch directory")
        start = time.monotonic()
        bank = cls()
        (np, pins, provider, bank.model, ref, _, bank.contour,
         bank.donor_phase) = frozen._prepare_base(None)
        bank.np = np
        bank.ref = ref
        bank.shift = float(shift)
        if bank.shift != 540000000.:
            raise ValueError("unqualified v2 Laplace contour")
        bank.contour = bank.shift + 2j*np.pi*np.fft.rfftfreq(N_FFT, d=DT)
        bank.donor_phase = ref["drift_sign"][None,:]*np.exp(-bank.contour[:,None]*ref["tof_s"][None,:])
        bank.nominal_velocity_m_s = float(np.median(ref["velocities_m_s"]))
        bank.coarse_knots = frozen._uniform_knots(np, .20, True)
        bank.fine = {}
        bank.exact_bins = set()
        full_board_probes = frozen.sample_points(np)[::4]
        probes = full_board_probes
        if len(probes) != 38:
            raise RuntimeError("changed preflight spatial probe roster")
        x_map, mirror = frozen._x_map(np, bank.coarse_knots, probes, True)
        positions = np.r_[bank.coarse_knots, probes]
        nk = len(bank.coarse_knots)
        n, g, p = frozen.FREQUENCIES, frozen.GAPS, frozen.PORTS
        outputs = len(MATCHES) * frozen.STRIPS
        bank.field = np.empty((n, nk, g, p), dtype=np.complex64)
        bank.proof = dict(n_synthesis_events=0, n_synthesis_slabs=0,
                          total_synthesis_wall_s=0., peak_synthesis_rss_B=0)
        bank.rough = copy.copy(bank) if rough else None
        if bank.rough is not None:
            bank.rough.rough = None
            bank.rough.proof = dict(bank.proof)
        banks = [(bank, "smooth")]
        if bank.rough is not None:
            banks.append((bank.rough, "causal_ed"))
        lines = []
        for variant, roughness in banks:
            line = CopperLine4(ref["C0"], ref["C_inf"], length_m=frozen.Z_MAX, roughness=roughness)
            variant.gamma = np.empty((n, p), dtype=np.complex128)
            variant.to_modes = np.empty((n, p, p), dtype=np.complex128)
            variant.to_direct = np.empty((n, p, outputs), dtype=np.complex128)
            variant.to_cross = np.empty_like(variant.to_direct)
            lines.append((variant, line))
        peak_relative = peak_l2 = peak_metal = peak_reciprocity = 0.
        comparisons = 0
        for i, field in enumerate(bank.model.sweep(bank.contour, x_m=positions, interpolate=False)):
            table = field.weights[:nk].astype(np.complex64)
            actual = frozen._weight_projection(np, table, x_map, mirror)
            exact=field.weights[nk:nk+len(probes)]
            diagnostics = frozen._compare(np, exact, actual)
            relative = diagnostics["max_relative_with_floor"]
            metal = field.stats["metal_constraint_max_abs"]
            reciprocity = field.stats["reciprocity_rel"]
            if relative > 1.e-3 or metal > 6.e-12 or reciprocity > 1.e-12:
                raise ValueError("frozen EM projection gate failed at bin %d: %s" % (i, diagnostics))
            peak_relative = max(peak_relative, relative)
            peak_l2 = max(peak_l2, diagnostics["l2_relative"])
            peak_metal = max(peak_metal, metal)
            peak_reciprocity = max(peak_reciprocity, reciprocity)
            comparisons += actual.size
            bank.field[i] = table
            for variant, line in lines:
                mode = line.frequency(bank.contour[i], shunt_per_m=field.shunt)
                variant.gamma[i] = mode.gamma_per_m
                variant.to_modes[i] = mode.to_modes.T
                for j, match in enumerate(MATCHES):
                    terminal = mode.terminate(match, tau_pin_ps=24., z_pin_ohm=50.)
                    block = slice(j*frozen.STRIPS, (j+1)*frozen.STRIPS)
                    variant.to_direct[i, :, block] = terminal.to_diff_V.T
                    variant.to_cross[i, :, block] = (terminal.to_diff_V @ terminal.return_path).T
            if (i+1)%256 == 0 or i+1 == n:
                print("copper bank frequency", i+1, "/", n, "RSS B", require_memory(), flush=True)
        if comparisons != n*len(probes)*g*p:
            raise ValueError("incomplete exact spatial projection gate")
        for variant, roughness in banks:
            variant.proof.update(
                interpolation_passed=True, fft_frequency_points=n, exact_probes_per_bin=len(probes),
                production_full_table=True,
                denominator_board_probe_count=len(full_board_probes),
                checked_complex_entries=comparisons, max_relative_with_floor=peak_relative,
                max_relative_l2=peak_l2, relative_limit=1.e-3, coarse_step_mm=.20,
                coarse_knots=nk, weak_relative_floor=frozen.WEAK_RELATIVE_FLOOR,
                metal_constraint_max_abs=peak_metal, capacitance_reciprocity_relative=peak_reciprocity,
                roughness=roughness, fp64_complex_terminal=True, resident_field_B=bank.field.nbytes,
                prepare_peak_rss_B=require_memory(), prepare_wall_s=time.monotonic()-start,
                source_pins=pins, scipy_provider=provider, dt_s=DT, dt_cache_ps=DT_CACHE_PS,
                n_fft=N_FFT, laplace_shift_per_s=bank.shift,
                nominal_velocity_m_s=bank.nominal_velocity_m_s)
        return bank
