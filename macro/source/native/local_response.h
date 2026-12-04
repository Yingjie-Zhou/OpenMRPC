#ifndef P2C_LOCAL_RESPONSE_H
#define P2C_LOCAL_RESPONSE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* The near complement omits cosine orders 0..4 in each axis after accounting
 * for the actual interpolated panel moments. Its two-pole radial dipole model
 * is distinct from the mixed-contact layered solver (which owns low modes).
 * Lengths are m, times s, pulse charges C and observations V. Board dimensions
 * must contain an integer number of owned 31.25 um cells. */
void *p2c_local_create(double lx, double lz, double rho, double merge_s,
                       double transition_start_m_inv, double transition_end_m_inv);
/* Select the epoch-batched stamp path and bind its panel workers explicitly.
 * Apply to a freshly created owner, before depositing or restoring a state. */
int p2c_local_set_threads(void *, unsigned threads);
void p2c_local_destroy(void *);
const char *p2c_local_error(void);
double p2c_local_low_weight(double kappa, double start, double end);
int p2c_local_deposit(void *, double t, double x, double z, unsigned gap,
                      uint64_t source_id, double sigma_eff, double signed_dipole_C);
int p2c_local_query(void *, double t, double x, double z, double out[6]);
/* Materialize the current high-rho journal through t explicitly. */
int p2c_local_finish(void *, double t);

/* Counts: deposits, direct terms evaluated, window merges, merged pulses,
 * pulse-to-panel visits, resident panels, pending pulses. Optional seconds:
 * merge planning, stamp, projector. The fused region's wall is split by
 * per-panel stamp and projector time, with the final serial fold counted
 * under projector. Timing is excluded from the deterministic wire. */
int p2c_local_counts(const void *, uint64_t values[7], double seconds[3]);

/* Diagnostic low modes removed from the observed near layer, in real cosine
 * coefficient convention [5*x+z][6]. Query evaluation subtracts these terms
 * instead of adding another copy to the already-solved low layer. */
int p2c_local_removed(const void *, double out[150]);

/* Little-endian versioned scalar records. Panel samples use binary32.
 * Charges, clocks, coordinates and low moments use binary64. Each callback
 * returns zero on success. Restore requires a fresh handle and identical
 * dimensions, rho and window. */
typedef int (*p2c_local_io)(void *, void *, size_t);
int p2c_local_write(const void *, p2c_local_io, void *context);
int p2c_local_read(void *, p2c_local_io, void *context);

#ifdef __cplusplus
}
#endif
#endif
