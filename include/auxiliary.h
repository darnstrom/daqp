#ifndef DAQP_AUX_H
# define DAQP_AUX_H

# ifdef __cplusplus
extern "C" {
# endif // ifdef __cplusplus

#include "types.h"
#include "constants.h"
#include <math.h>

/* Shared slacks (see auxiliary.c). Side k = 2*g+lower of group g has the slack
 * coordinate t_k; the ids m+k (beyond the constraints) are the rows t_k >= omega_k
 * that make its linear weight exact. */

// Side of the shared slack that relaxes constraint id (-1 if its slack is its own)
static inline int daqp_slack_key(const DAQPWorkspace *work, const int id){
    if(work->slack_group == NULL) return -1;
    if(id >= work->m) return id - work->m; // The row t_k >= omega_k
    if(!(work->sense[id] & DAQP_SOFT) || work->slack_group[id] < 0) return -1;
    return 2*work->slack_group[id] + (DAQP_IS_LOWER(id) ? 1 : 0);
}

// Group of the shared slack of constraint id (-1 if its slack is its own)
static inline int daqp_slack_group(const DAQPWorkspace *work, const int id){
    const int k = daqp_slack_key(work,id);
    return k < 0 ? -1 : k/2;
}

// Reciprocal quadratic weight of the given side of constraint id (zero selects
// settings->rho_soft, which is given in the normalized formulation, except for
// a shared slack, which relaxes all of its constraints by the same amount in
// their original units)
static inline c_float daqp_soft_rho_side(DAQPWorkspace *work, const int id,
        const int lower){
    c_float rho = 0;
    if(id >= work->m) return 1; // The row t_k >= omega_k (its entry for t_k is -1)
#ifdef DAQP_SOFT_WEIGHTS
    if(work->rho_ls != NULL) rho = lower ? work->rho_ls[id] : work->rho_us[id];
#else
    (void)lower;
#endif
    if(rho == 0){
        if(daqp_slack_group(work,id) < 0) return work->settings->rho_soft;
        rho = work->settings->rho_soft;
    }
    return work->scaling ? rho*work->scaling[id]*work->scaling[id] : rho;
}

// Reciprocal quadratic weight of the active side of constraint id
static inline c_float daqp_soft_rho(DAQPWorkspace *work, const int id){
    return daqp_soft_rho_side(work,id,DAQP_IS_LOWER(id) ? 1 : 0);
}

// Entry of the row of (active) constraint id for its shared slack t_k
static inline c_float daqp_slack_coef(DAQPWorkspace *work, const int id){
    if(id >= work->m) return -1;
    const c_float c = sqrt(daqp_soft_rho(work,id));
    return DAQP_IS_LOWER(id) ? c : -c;
}

// Linear weight of the active side of constraint id, i.e. what the multiplier
// has to exceed for the slack to become nonzero (zero selects settings->w_soft).
// That of a shared slack is handled by its row t_k >= omega_k instead.
static inline c_float daqp_soft_w(DAQPWorkspace *work, const int id){
    if(daqp_slack_key(work,id) >= 0) return 0;
#ifdef DAQP_SOFT_WEIGHTS
    if(work->w_ls != NULL){
        const c_float w = DAQP_IS_LOWER(id) ? work->w_ls[id] : work->w_us[id];
        if(w != 0)
            return work->scaling ? w/work->scaling[id] : w;
    }
#endif
    return work->settings->w_soft;
}

// Shared slacks (see auxiliary.c)
void daqp_slack_group_sums(DAQPWorkspace *work, const c_float *lam);
int daqp_n_soft_columns(DAQPWorkspace *work, const int n_ws, const int extra);


void daqp_remove_constraint(DAQPWorkspace* work, const int rm_ind);
void daqp_add_constraint(DAQPWorkspace *work, const int add_ind, c_float lam);
void daqp_compute_primal_and_fval(DAQPWorkspace *work);
// Slack of the soft constraint active at working set index i, and the largest
// slack among them (in the units of the original problem)
c_float daqp_soft_slack(DAQPWorkspace *work, const int i);
c_float daqp_max_soft_slack(DAQPWorkspace *work);
int daqp_set_noise_floor(DAQPWorkspace *work);
c_float daqp_noise_floor(DAQPWorkspace *work);
void daqp_compute_Mu(DAQPWorkspace *work);
int daqp_add_infeasible(DAQPWorkspace *work);
int daqp_remove_blocking(DAQPWorkspace *work);
int daqp_implied_last(DAQPWorkspace *work);
int daqp_box_farkas(DAQPWorkspace *work, const c_float *u, const c_float *lam, const int equality);
int daqp_certified_dependency(DAQPWorkspace *work);
void daqp_compute_CSP(DAQPWorkspace *work);
void daqp_refine_active(DAQPWorkspace *work);
void daqp_refine_primal(DAQPWorkspace *work);
// One refinement step from residuals r[id] = A_id x - b_id of the active rows (soft slacks excluded), computed
// by the caller, unless the complementarity max|lam_i*r_i| of the active inequalities is <= tol (returns 0).
// Updates lam_star (scaled) and u; then x += Rinv*du. DAQP_EXIT_UNSUPPORTED: nothing done
int daqp_refine_step(DAQPWorkspace *work, const c_float *r, c_float *du, const c_float tol);
void daqp_solve_working_set(DAQPWorkspace *work);
void daqp_sub_working_set_rows(DAQPWorkspace *work, const c_float* dlam, c_float* y);
// Row id of M (a simple bound: of Rinv) times v
c_float daqp_row_dot(DAQPWorkspace *work, const int id, const c_float* v);
void daqp_refine_pivot(DAQPWorkspace *work, const int add_ind, const int L_start);
void daqp_apply_Rinv(DAQPWorkspace *work, c_float* y);
void daqp_compute_singular_direction(DAQPWorkspace *work);
int daqp_inconsistent_dual(DAQPWorkspace *work);

void daqp_pivot_last(DAQPWorkspace *work);

int daqp_drop_singular_last(DAQPWorkspace *work);
int daqp_activate_constraints(DAQPWorkspace *work);
int daqp_reactivate_constraints(DAQPWorkspace *work);
void daqp_deactivate_constraints(DAQPWorkspace *work);

# ifdef __cplusplus
}
# endif // ifdef __cplusplus

#endif //ifndef DAQP_AUX_H
