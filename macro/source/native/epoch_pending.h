#ifndef P2C_EPOCH_PENDING_H
#define P2C_EPOCH_PENDING_H

#ifdef __cplusplus
extern "C" {
#endif

/* Reflected free-sheet Green function: a compact radial part (at most 4 mm)
 * and a board-wide DC subtraction. Mixed-contact effects are separate. */
void *p2c_epoch_pending_create(double lx, double lz, double rho, double radius,
                               unsigned threads);
void p2c_epoch_pending_destroy(void *kernel);
const char *p2c_epoch_pending_error(void);

/* Add the compact response at (x,z) to a two-face impulse at (sx,sz). The signed
 * charges are in C and sigma_eff is the source/probe Gaussian width in m.
 * Age is in [0,1 ms] and sigma_eff in [40,320] um. For a distributed-in-time
 * source the caller must choose the impulse decomposition. At age=0 this
 * is the capacitance response. Read-only once constructed. */
int p2c_epoch_pending_add(const void *kernel, double sx, double sz,
    double x, double z, unsigned gap, double sigma_eff, double age_s,
    double q_lo, double q_hi, double *six);

/* Subtract the exact rectangle mean of all compact contributions. The
 * 14 mean-mode forcing integrals are physical charges in C, ordered by face. */
int p2c_epoch_pending_remove_dc(const void *kernel, const double *face_charge, double *six);

#ifdef __cplusplus
}
#endif
#endif
