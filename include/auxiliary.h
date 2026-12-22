#ifndef DAQP_AUX_H
# define DAQP_AUX_H

# ifdef __cplusplus
extern "C" {
# endif // ifdef __cplusplus

#include "types.h"
#include "constants.h"
#include <math.h>

// Reciprocal quadratic weight of the given side of constraint id (zero
// selects settings->rho_soft, which is given in the normalized formulation)
static inline c_float daqp_soft_rho_side(DAQPWorkspace *work, const int id, const int lower){
#ifdef DAQP_SOFT_WEIGHTS
    if(work->rho_ls != NULL){
        const c_float rho = lower ? work->rho_ls[id] : work->rho_us[id];
        if(rho >= DAQP_INF) return DAQP_INF; // (might be infinite)
        if(rho != 0)
            return work->scaling ? rho*work->scaling[id]*work->scaling[id] : rho;
    }
#else
    (void)id; (void)lower;
#endif
    return work->settings->rho_soft < DAQP_INF ? work->settings->rho_soft : DAQP_INF;
}
// ... and of its active side
static inline c_float daqp_soft_rho(DAQPWorkspace *work, const int id){
    return daqp_soft_rho_side(work,id,DAQP_IS_LOWER(id) != 0);
}

// Shared slacks (see auxiliary.c): the side 2*g+lower of a slack group that the active side of constraint id is in
// (-1: a slack of its own), and the coefficient of the normalized slack t in the row of the constraint
static inline int daqp_slack_side(const DAQPWorkspace *work, const int id){
    if(work->slack_group == NULL || !DAQP_IS_SOFT(id) || work->slack_group[id] < 0) return -1;
    return 2*work->slack_group[id] + (DAQP_IS_LOWER(id) != 0);
}
static inline c_float daqp_slack_coef(DAQPWorkspace *work, const int id){
    const c_float e = sqrt(daqp_soft_rho(work,id));
    return DAQP_IS_LOWER(id) ? e : -e;
}

// Linear weight of the active side of constraint id (zero selects settings->w_soft)
static inline c_float daqp_linear_weight(DAQPWorkspace *work, const int id){
#ifdef DAQP_SOFT_WEIGHTS
    if(work->w_ls != NULL){
        const c_float w = DAQP_IS_LOWER(id) ? work->w_ls[id] : work->w_us[id];
        if(w != 0)
            return work->scaling ? w/work->scaling[id] : w;
    }
#else
    (void)id;
#endif
    return work->settings->w_soft;
}
// ... as what the multiplier has to exceed for the slack to become nonzero (not for a shared slack)
static inline c_float daqp_soft_w(DAQPWorkspace *work, const int id){
    return daqp_slack_side(work,id) >= 0 ? 0 : daqp_linear_weight(work,id);
}

// Purely linear penalty (rho >= DAQP_INF): a free slack fixes |lam| at w, and is given by u instead of lam
#define DAQP_IS_LINEAR(id) (DAQP_IS_SOFT(id) && daqp_soft_rho(work,id) >= DAQP_INF)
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
