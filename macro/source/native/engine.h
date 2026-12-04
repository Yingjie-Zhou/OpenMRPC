#ifndef P2C_ENGINE_H
#define P2C_ENGINE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double lx, lz, rho, base_gap, max_step_s;
    double near_merge_s, low_start_k, low_end_k, guard_s;
    uint64_t selection_seed, reservoir_seed, reservoir_capacity;
    uint32_t nx, nz, contact, arm, threads, local_enabled;
} p2c_engine_config;

typedef struct {
    uint32_t member_id, allow_bounded_open_tail;
    uint64_t lineage;
    double voltage;
} p2c_palette_row;

typedef struct {
    uint32_t left, right;
    double left_weight, right_weight;
} p2c_engine_pair;

typedef struct {
    uint64_t id;
    double time_s, x_m, z_m;
    double voltage[6];
    p2c_engine_pair donors[6];
} p2c_engine_record;

typedef struct {
    uint64_t events, source_knots, global_steps, impulses, local_inputs;
    double time_s, coordinator_wall_s, global_wall_s, local_wall_s, query_wall_s;
    double retired_open_signed_gas_C;
    uint64_t retired_open_sources;
    uint32_t beam_off;
} p2c_engine_stats;

typedef int (*p2c_engine_write)(void* context,const void* data,size_t bytes);
typedef int (*p2c_engine_read)(void* context,void* data,size_t bytes);

/* Uses the verified per-rho source directory; palette nodes come from frozen
 * TRAIN facts. Call only in a post-fork worker. */
void* p2c_engine_create(const p2c_engine_config*,const char* rho_dir,
                        const p2c_palette_row*,size_t palette_size);
/* Epoch mode is present in the P2C_EPOCH_BATCHED build only. */
void* p2c_engine_create_epoch(const p2c_engine_config*,const char*,const p2c_palette_row*,size_t,double epoch_s);
void* p2c_engine_create_epoch_step3(const p2c_engine_config*,const char*,const p2c_palette_row*,size_t,
                                    double epoch_s,uint32_t width_channels);
/* Perturbation potential on both outer sheets, x=0..L on nine nodes at
 * z=Lz/2; samples the committed spectrum without probe blurring. */
int p2c_engine_strip_profile(void*,double out[18]);
int p2c_engine_near_metrics(void*,double times[3],uint64_t counts[7]);
int p2c_engine_epoch_metrics(void*,double times[4],uint64_t counts[4]);
int p2c_engine_face_charges(void*,double charges[14]);
int p2c_engine_reservoir_info(void*,uint64_t counts[3]);
void p2c_engine_destroy(void*);
const char* p2c_engine_error(void);

/* Strict stable key order (FP64 absolute SI seconds, then increasing MIP ID).
 * All six voltages are evaluated before any of this target's births.
 * Non-null fixed points to six source pairs in physical gap order. */
int p2c_engine_event(void*,uint64_t id,double time,double x,double z,
                     const p2c_engine_pair* fixed,p2c_engine_record*);
int p2c_engine_advance(void*,double time);
/* Drain still active donors, then continue quiet recovery for the duration.
 * Returning to beam-on after recovery is currently refused. */
int p2c_engine_recover(void*,double duration,uint32_t quiet_steps);
/* Advance in BeamOff mode to an exact increasing absolute SI time. Query the
 * observation there with the normal field/charge API before the next call.
 * quiet_steps also caps quiet integration at interval/quiet_steps.
 * BeamOn input is refused after the first call. */
int p2c_engine_recover_to(void*,double absolute_time,uint32_t quiet_steps);
/* Same clocks and inputs, with a halved transient step controller, for
 * direct convergence comparisons from the same native checkpoint. */
int p2c_engine_recover_refined_to(void*,double absolute_time,uint32_t quiet_steps);
int p2c_engine_measure(void*,p2c_engine_stats*);
int p2c_engine_query(void*,double x,double z,double voltage[6]);
int p2c_engine_charges(void*,double q[5],double* contact,size_t contact_count);
int p2c_engine_contact_count(void*);

/* Identical physics inputs are required for fresh-engine restore.
 * Caller owns physical chunking, integrity and durable publication. */
int p2c_engine_save(void*,p2c_engine_write,void*);
int p2c_engine_restore(void*,p2c_engine_read,void*);
#ifdef __cplusplus
}
#endif
#endif

