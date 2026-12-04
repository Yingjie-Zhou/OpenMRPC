#ifndef P2C_LAYERED_SOLVER_H
#define P2C_LAYERED_SOLVER_H

#ifdef __cplusplus
extern "C" {
#endif

/* Face order bottom to top. Modal states use [ix*nz+iz][14], with
 * psi_0=1 and psi_n=sqrt(2)*cos(n*pi*x/L) in the mean-area inner product.
 * Status is zero on success; the caller can read p2c_error() on failure. */
int p2c_layers(double kappa, double rho, double *cd, double *co,
               double *gd, double *go);

/* Contact kinds:
 * 0 no contact; 1 both outer faces at x=0, exact whole-edge traces;
 * 2 both outer faces at x=0 and x=Lx, exact whole-edge traces;
 * 3 CONFIG17 diagonal corners, exact finite subrectangle average moments.
 * Strip rows are ordered by iz, then x edge, then bottom/top face.
 * Patch rows are ordered by bottom/top face, then ix/iz clipped subcell. */
void *p2c_create(int nx, int nz, double lx, double lz, double rho, int contact);
void p2c_destroy(void *handle);
const char *p2c_error(void);
int p2c_constraint_count(const void *handle);
int p2c_contact_row(const void *handle, int row, double *out);

/* y=(cs*C+gs*G)x. x and y may alias. */
int p2c_apply(const void *handle, double cs, double gs, const double *x, double *y);
/* KKT solve (cs*C+gs*G)u+B^T lambda=rhs, Bu=contact. Null contact is zero;
 * null lambda omits the contact reaction output. cs must be positive. */
int p2c_solve(const void *handle, double cs, double gs, const double *rhs,
              const double *contact, double *u, double *lambda);

/* Two TR-BDF2 stages share an identical A and Schur factor. The prescribed
 * volume-charge projection b uses C du + G u dt + B^T lambda dt = f dt - db.
 * Null b/f/v pointers are zero. vg and v1 are the boundary values at each
 * stage. contact_charge is a*Lambda_gamma + Lambda_1 in C / board area. */
int p2c_step(const void *handle, double dt, const double *u0,
             const double *b0, const double *bg, const double *b1,
             const double *f0, const double *fg, const double *f1,
             const double *vg, const double *v1, double *u1,
             double *contact_charge);

/* Physical floating charges, ordered bottom-to-top, in C. */
int p2c_charges(const void *handle, const double *u, const double *b,
                double *q);

#ifdef __cplusplus
}
#endif
#endif
