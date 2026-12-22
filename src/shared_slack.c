/* Shared slacks (daqp_set_slack_groups). The constraints of a side of a group share a slack with the cost w*t + t^2/2,
 * which is a variable t+omega (omega = w) with the cost (t+omega)^2/2 in the LDP, and has the coefficient e_i
 * (daqp_slack_coef) in their rows. It adds the rank-one block e*e' to M*M', and is t+omega = -e'lam. The diagonal of
 * e*e' is as for an ordinary soft constraint, so the solver only calls the functions here for what differs from such
 * constraints. All calls are behind DAQP_HAS_GROUPS, which is constant (0) without DAQP_SHARED_SLACK. */
#include "api.h"
#include "auxiliary.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

// sqrt(rho_i) of a side of constraint i, in the scaling of the LDP
static c_float shared_scale(const DAQPWorkspace *work, const int i, const int lower){
    return sqrt(lower ? work->rho_ls[i] : work->rho_us[i])*(work->scaling != NULL ? work->scaling[i] : 1);
}
c_float daqp_slack_coef(const DAQPWorkspace *work, const int id){
    return DAQP_IS_LOWER(id) ? shared_scale(work,id,1) : -shared_scale(work,id,0);
}

/*
 * The soft constraints with the same group id g >= 0 share one slack t_u for their upper sides and one, t_l, for their
 * lower sides,
 *     l_i - sqrt(rho_l,i) t_l <= a_i'x <= u_i + sqrt(rho_u,i) t_u,
 * instead of having a slack each (id -1). A slack has the cost w*t + t^2/2, with w = weights[2*g] for t_u and
 * weights[2*g+1] for t_l (NULL: zero). For the penalty c*s + s^2/(2 rho) on s = sqrt(rho) t: w = c*sqrt(rho).
 * The rho_i > 0 are given by daqp_set_soft_weights, with zero linear weights for the constraints in groups.
 * With w > 0, the group has to contain t >= 0, which is the constraint 0'x <= 0 + t_u: an additional soft constraint
 * with a zero row (for t_l: 0'x >= 0 - t_l; not both in one row). A bound -c gives t_u >= c/sqrt(rho_i), for c >= 0.
 * Solves return DAQP_EXIT_UNSUPPORTED for other weights, without that row, and for AVIs and hierarchical problems.
 * Equalities are not eliminated (if they were at the setup, the next solve redoes it, from the same DAQPProblem).
 * groups = NULL removes all groups.
 * Multistage problems: called after the setup. The groups can span stages, but not include bounds on a fixed x_0
 * (DAQP_EXIT_UNSUPPORTED; as general constraints they can), and there are no sensitivities.
 * Returns 1 if successful, 0 for an id below -1 or a negative weight, if out of memory, or if the build has no support
 * for shared slacks (DAQP_SHARED_SLACK).
 */
int daqp_set_slack_groups(DAQPWorkspace *work, const int *groups, const c_float *weights){
    int i, ng = 0;
    const size_t m = work->m;
#ifndef DAQP_SHARED_SLACK
    if(groups != NULL) return 0;
#endif
    for(i = 0; groups != NULL && i < work->m; i++){
        if(groups[i] < -1) return 0;
        if(groups[i] >= ng) ng = groups[i]+1;
    }
    const size_t nk = 2*(size_t)ng;
    for(i = 0; weights != NULL && i < 2*ng; i++) if(!(weights[i] >= 0)) return 0;
    free(work->shared);
    work->shared = NULL;
    if(ng > 0){
        DAQPSharedSlacks *s = calloc(1, sizeof(DAQPSharedSlacks) + (3*nk+2*m)*sizeof(c_float) + (nk+m)*sizeof(int));
        if(s == NULL) return 0;
        s->n = 2*ng;
        s->w = (c_float*)(s+1);
        s->t = s->w+nk;
        s->omega = s->t+nk;
        s->dupper = s->omega+nk;
        s->dlower = s->dupper+m;
        s->floor = (int*)(s->dlower+m);
        s->group = s->floor+nk;
        memcpy(s->group, groups, m*sizeof(int));
        if(weights != NULL) memcpy(s->w, weights, nk*sizeof(c_float));
        work->shared = s;
    }
    daqp_refresh_soft_weights(work); // The factorization of active soft constraints changes
    return 1;
}

// Before a solve: whether the shared slacks are supported. Finds the row t >= 0 of each side, which a linear weight
// requires (zrow: whether each row of M is zero, NULL: from M)
int daqp_check_slack_groups(DAQPWorkspace *work, const char *zrow){
    int i, j, k, lower;
    DAQPSharedSlacks *s = work->shared;
    if(work->avi != NULL || DAQP_IS_HIERARCHICAL(work) || work->rho_ls == NULL || work->settings->w_soft != 0) return 0;
    for(k = 0; k < s->n; k++){ s->floor[k] = -1; s->t[k] = s->omega[k] = 0; }
    for(i = 0; i < work->m; i++){
        if(!DAQP_IS_SOFT(i) || s->group[i] < 0) continue;
        if(work->w_ls[i] != 0 || work->w_us[i] != 0) return 0;
        const int finite[2] = {work->dupper[i] < 1e-6*DAQP_INF, work->dlower[i] > -1e-6*DAQP_INF}; // (scaled)
        int zero = zrow != NULL ? zrow[i] : i >= work->ms;
        for(j = 0; zrow == NULL && zero && j < work->n; j++) zero = work->M[(size_t)(i-work->ms)*work->n+j] == 0;
        for(lower = 0; lower < 2; lower++){
            const c_float rho = lower ? work->rho_ls[i] : work->rho_us[i], b = lower ? work->dlower[i] : -work->dupper[i];
            k = 2*s->group[i]+lower;
            if(!(rho > 0 && rho < DAQP_INF)) return 0;
            if(!finite[lower]) continue;
            if(zero && !finite[!lower] && b >= -work->settings->primal_tol) s->floor[k] = i;
            s->t[k] = 1; // (the side is used)
        }
    }
    for(k = 0; k < s->n; k++){
        if(s->w[k] > 0 && s->t[k] != 0 && s->floor[k] < 0) return 0;
        s->t[k] = 0;
    }
    return 1;
}

// The coupling e*e' of constraint id to the working set, added to its new row l of M*M'
void daqp_shared_coupling(const DAQPWorkspace *work, const int id, c_float *l){
    int i;
    const int side = daqp_slack_side(work,id);
    if(side < 0) return;
    const c_float e = daqp_slack_coef(work,id);
    for(i = 0; i < work->n_active; i++)
        if(daqp_slack_side(work,work->WS[i]) == side) l[i] += e*daqp_slack_coef(work,work->WS[i]);
}

// The linear weights in the right-hand side xldl of the working set (from reuse_ind)
void daqp_shared_rhs(DAQPWorkspace *work){
    int i, k;
    for(i = work->reuse_ind; i < work->n_active; i++)
        if((k = daqp_slack_side(work,work->WS[i])) >= 0)
            work->xldl[i] -= daqp_slack_coef(work,work->WS[i])*work->shared->w[k];
}

// Forms t from lam_star, and omega = w (both zero for a side that is not in the working set). Returns what to add to
// fval, in which the constraints have been counted as with a slack each
c_float daqp_shared_fval(DAQPWorkspace *work){
    int i, k;
    DAQPSharedSlacks *s = work->shared;
    c_float fval = 0;
    for(k = 0; k < s->n; k++) s->t[k] = s->omega[k] = 0;
    for(i = 0; i < work->n_active; i++){
        if((k = daqp_slack_side(work,work->WS[i])) < 0) continue;
        const c_float ti = -daqp_slack_coef(work,work->WS[i])*work->lam_star[i];
        s->t[k] += ti;
        s->omega[k] = s->w[k];
        fval -= ti*ti;
    }
    for(k = 0; k < s->n; k++) fval += s->t[k]*s->t[k] - s->omega[k]*s->omega[k];
    return fval;
}

// Slack of constraint id, with the sign as in daqp_soft_slack
c_float daqp_shared_slack(const DAQPWorkspace *work, const int id){
    const int k = daqp_slack_side(work,id);
    return -daqp_slack_coef(work,id)*(work->shared->t[k] - work->shared->omega[k]);
}

// Relaxes the bounds of the constraints by the current slacks, or restores them: they are then scanned as any others
void daqp_shared_bounds(DAQPWorkspace *work, const int relax){
    int i;
    DAQPSharedSlacks *s = work->shared;
    for(i = 0; i < work->m; i++){
        if(!DAQP_IS_SOFT(i) || s->group[i] < 0) continue;
        if(!relax){ work->dupper[i] = s->dupper[i]; work->dlower[i] = s->dlower[i]; continue; }
        const int k = 2*s->group[i];
        s->dupper[i] = work->dupper[i]; s->dlower[i] = work->dlower[i];
        if(s->t[k] != s->omega[k]) work->dupper[i] += shared_scale(work,i,0)*(s->t[k]-s->omega[k]);
        if(s->t[k+1] != s->omega[k+1]) work->dlower[i] -= shared_scale(work,i,1)*(s->t[k+1]-s->omega[k+1]);
    }
}

// Before constraint id is added: if it is the first one of a side with a linear weight, t >= 0 is added first, with the
// multiplier w. The side is then at its optimum t = 0 as before (else t < 0: the dual objective decreases, and u
// overshoots). Returns the multiplier (magnitude) that id gets instead of lam
c_float daqp_shared_first(DAQPWorkspace *work, const int id, const c_float lam){
    const int side = daqp_slack_side(work,id), z = side < 0 ? -1 : work->shared->floor[side];
    if(z < 0 || work->shared->omega[side] != 0) return lam;
    if(side%2) DAQP_SET_LOWER(z);
    else DAQP_SET_UPPER(z);
    const c_float w = work->shared->w[side]/fabs(daqp_slack_coef(work,z));
    if(z == id) return w > lam ? w : lam;
    if(w > 0 && !DAQP_IS_ACTIVE(z)) daqp_add_constraint(work,z,side%2 ? -w : w);
    return lam;
}

// As daqp_soft_curvature, with (e'p)^2 for a shared slack. -1 if the slacks cancel (then they are not rounding)
c_float daqp_shared_curvature(DAQPWorkspace *work){
    int i, k;
    DAQPSharedSlacks *s = work->shared;
    c_float c = 0, r = 0; // (t: scratch, formed again with fval)
    for(k = 0; k < s->n; k++) s->t[k] = 0;
    for(i = 0; i <= work->sing_ind; i++){
        const int id = work->WS[i];
        if(!DAQP_IS_SOFT(id) || !DAQP_IS_SLACK_FREE(id)) continue;
        const c_float rp2 = daqp_soft_rho(work,id)*work->lam_star[i]*work->lam_star[i];
        if((k = daqp_slack_side(work,id)) < 0) c += rp2;
        else{ r += rp2; s->t[k] += daqp_slack_coef(work,id)*work->lam_star[i]; }
    }
    for(k = 0; k < s->n; k++) c += s->t[k]*s->t[k];
    return c <= DAQP_SOFT_CURV_TOL*r ? -1 : c;
}
