#ifndef P2C_PREPARED_LAYERED_H
#define P2C_PREPARED_LAYERED_H
#ifdef __cplusplus
extern "C" {
#endif

/* Optional native fixed-step worker. Build prepared_layered.cpp in place of
 * layered_solver.cpp to share its exact ABI. The original handle must outlive
 * the prepared one. One caller, after worker fork. Changing dt requires a new
 * factor. State/potential/charge arguments otherwise match p2c_step. */
void* p2c_prepare(const void *layered,double dt);
void* p2c_prepare_threads(const void *layered,double dt,unsigned threads);
void p2c_prepared_destroy(void *prepared);
int p2c_prepared_step(void *prepared,const double *u0,
                      const double *b0,const double *bg,const double *b1,
                      const double *f0,const double *fg,const double *f1,
                      const double *vg,const double *v1,double *u1,double *contact_charge);
#ifdef __cplusplus
}
#endif
#endif
