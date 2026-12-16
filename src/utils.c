#include "daqp.h"
#include "utils.h"
#include "presolve.h"
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef DAQP_AVI_PIVOT_TRIGGER
#define DAQP_AVI_PIVOT_TRIGGER ((c_float)0.05)
#endif
#ifndef DAQP_AVI_RHO_SCALE
#define DAQP_AVI_RHO_SCALE ((c_float)0.3)
#endif
#ifndef DAQP_AVI_KKT_EPS // H + DAQP_AVI_KKT_EPS*||H||_F*I is factored for a singular H
#define DAQP_AVI_KKT_EPS ((c_float)1e-5)
#endif
#ifndef DAQP_AVI_RETRY_RHO_REDUCTION
#define DAQP_AVI_RETRY_RHO_REDUCTION ((c_float)16.0)
#endif

// Form packed R from H, retaining reciprocal diagonals as used throughout DAQP.
// Return zero when an unfactored Hessian needs regularization.
static int daqp_form_R(DAQPWorkspace *work, const c_float *H, int is_factored,
        int regularize_all, c_float eps, c_float *min_pivot, c_float *max_pivot){
    int i, j, k, disp, disp2;
    const int n = work->n;
    const c_float zero_tol = work->settings->zero_tol;
    c_float *R = work->Rinv;
    *min_pivot = DAQP_INF;
    *max_pivot = 0;
    if(is_factored){
        for(i = 0, disp = 0; i < n; i++){
            if(H[disp] <= zero_tol) return DAQP_EXIT_NONCONVEX;
            R[disp] = 1/H[disp];
            for(j = 1, disp++; j < n-i; j++, disp++) R[disp] = H[disp];
        }
        return 1;
    }
    for(i = 0, disp = 0; i < n; i++){
        R[disp++] = H[i*n+i] + ((regularize_all ||
                    (work->n_prox > 0 && work->prox_mask[i])) ? eps : 0);
        for(j = i+1; j < n; j++) R[disp++] = (c_float)0.5*(H[i*n+j] + H[j*n+i]);
    }
    for(i = 0, disp = 0; i < n; disp += n-i, i++){
        c_float pivot = R[disp];
        for(k = 0, disp2 = i; k < i; k++, disp2 += n-k) pivot -= R[disp2]*R[disp2];
        if(pivot <= zero_tol) return 0;
        if(pivot < *min_pivot && (regularize_all || work->n_prox == 0 || !work->prox_mask[i]))
            *min_pivot = pivot;
        if(pivot > *max_pivot) *max_pivot = pivot;
        c_float inv_diag = 1/sqrt(pivot);
        // Four entries of row i per sweep over k, since R[k,j:j+4] are contiguous
        // (same order of summation; the sweep is too short to pay off for i < 2)
        for(j = 1; i >= 2 && j+4 <= n-i; j += 4){
            c_float s0 = R[disp+j], s1 = R[disp+j+1], s2 = R[disp+j+2], s3 = R[disp+j+3];
            for(k = 0, disp2 = i; k < i; k++, disp2 += n-k){
                const c_float c = R[disp2];
                s0 -= c*R[disp2+j]; s1 -= c*R[disp2+j+1];
                s2 -= c*R[disp2+j+2]; s3 -= c*R[disp2+j+3];
            }
            R[disp+j] = s0*inv_diag; R[disp+j+1] = s1*inv_diag;
            R[disp+j+2] = s2*inv_diag; R[disp+j+3] = s3*inv_diag;
        }
        for(; j < n-i; j++){
            for(k = 0, disp2 = i; k < i; k++, disp2 += n-k) R[disp+j] -= R[disp2]*R[disp2+j];
            R[disp+j] *= inv_diag;
        }
        R[disp] = inv_diag;
    }
    return 1;
}

static void daqp_invert_R(DAQPWorkspace *work){
    int k, i, j, disp, disp2;
    const int n = work->n;
    c_float *R = work->Rinv;
    for(k = 0, disp = 0; k < n; k++){
        disp2 = disp;
        R[disp] = R[disp2++];
        for(j = k+1; j < n; j++) R[disp2++] *= -R[disp];
        for(i = k+1, disp++; i < n; i++, disp++){
            R[disp] *= R[disp2++];
            for(j = 1; j < n-i; j++) R[disp+j] -= R[disp2++]*R[disp];
        }
    }
}

// Largest magnitude of the diagonal of the n x n matrix H
static c_float daqp_max_abs_diag(const c_float *H, const int n){
    int i;
    c_float scale = 0.0;
    for(i = 0; i < n; i++){
        c_float abs_diag = H[i*n+i];
        if(abs_diag < 0.0) abs_diag = -abs_diag;
        if(abs_diag > scale) scale = abs_diag;
    }
    return scale;
}

static int daqp_update_R(DAQPWorkspace *work, const c_float *H,
        int is_factored, int defer_inverse);
static int daqp_finish_Rinv(DAQPWorkspace *work, const c_float *H, int is_factored);

static c_float proximal_regularization_scaled(
        const DAQPWorkspace *work, c_float hessian_scale){
    c_float eps = work->settings->eps_prox;
    if(eps < 0.0) eps = -eps; // Negative eps_prox selects automatic mode.
    c_float floor = sqrt(work->settings->zero_tol)*hessian_scale;
    if(eps > 0.0 && eps < floor) eps = floor;
    return eps;
}

static void daqp_install_avi_rho(
        DAQPAVI* avi, const DAQPProblem* p, c_float rho){
    int i,j,disp;
    const int n = p->n;
    avi->rho = rho;
    for(i = 0, disp = 0; i < n; i++){
        for(j = 0; j < n; j++, disp++){
            avi->Hs_rho[disp] = avi->Hsym[disp];
            avi->H_rho[disp] = p->H[disp];
        }
        avi->Hs_rho[i*n+i] += rho;
        avi->H_rho[i*n+i] += rho;
    }
    avi->H_rho_factored = 0;
}

int daqp_retry_avi_with_reduced_rho(DAQPWorkspace* work){
    DAQPAVI* avi = work->avi;
    c_float retry_rho;
    int error_flag;

    if(avi == NULL || !avi->retry_rho_needed) return 0;
    avi->retry_rho_needed = 0; // At most one retry per setup
    retry_rho = avi->rho/DAQP_AVI_RETRY_RHO_REDUCTION;
    daqp_install_avi_rho(avi,work->qp,retry_rho);
    error_flag = daqp_update_Rinv(work,avi->Hs_rho,0);
    if(error_flag < 0) return error_flag;
    daqp_update_v(work->qp->f,work);
    error_flag = daqp_update_M(work,work->qp->A);
    if(error_flag < 0) return error_flag;
    daqp_normalize_Rinv(work);
    daqp_update_d(work,work->qp->bupper,work->qp->blower);
    return 1;
}

// A zero row is infeasible if its bounds cross (unless it is immutable, as in
// daqp_check_bounds), or if 0 is outside its bounds (unless it is soft or ignored)
static int daqp_zero_row_infeasible(DAQPWorkspace* work, int i, const c_float* bupper, const c_float* blower){
    const int s = DAQP_ZERO_ROW_SENSE(work->sense[i]);
    if(bupper[i]-blower[i] < -work->settings->primal_tol && !(s & DAQP_IMMUTABLE)) return 1;
    return (bupper[i] < -work->settings->primal_tol || blower[i] > work->settings->primal_tol) &&
        (s & (DAQP_IMMUTABLE | DAQP_ACTIVE)) != DAQP_IMMUTABLE && !(s & DAQP_SOFT);
}

/*
 * Form the LDP of qp, which is the problem that the solvers see (the reduced
 * problem of an equality elimination is passed here as it is).
 */
static int daqp_update_ldp_core(int mask, DAQPWorkspace *work, DAQPProblem* qp){
    int error_flag, i;
    int do_activate = 0;
    int unconstrained_flag = 0;

    // Also form what an earlier update left pending. Everything stays pending
    // until this update completes, so an update that fails is redone.
    mask |= work->state & DAQP_STATE_PENDING;
    work->state = (work->state & (DAQP_STATE_RINV_NORMALIZED|DAQP_STATE_ILL_CONDITIONED|
                DAQP_STATE_CHOLESKY_PENDING)) | (mask & DAQP_STATE_PENDING);

    // Add qp to workspace
    work->qp = qp;

    // Update dimensions of problem
    work->n = qp->n;
    work->m = qp->m;
    work->ms = qp->ms;

    // Update constraint sense
    if(mask&DAQP_UPDATE_sense){
        if(work->qp->sense == NULL) // Assume all constraints are "normal" inequality constraints
            for(i=0;i<work->m;i++) work->sense[i] = 0;
        else{
            for(i=0;i<work->m;i++) work->sense[i] = qp->sense[i];
            do_activate = 1;
        }
    }

    // A new A might make zero rows nonzero => restore their sense
    if(mask&DAQP_UPDATE_M)
        for(i=work->ms;i<work->m;i++) work->sense[i] = DAQP_ZERO_ROW_SENSE(work->sense[i]);

    // Check bounds early
    if(mask&DAQP_UPDATE_M||mask&DAQP_UPDATE_v||mask&DAQP_UPDATE_d||mask&DAQP_UPDATE_sense){
        error_flag = daqp_check_bounds(work,qp->bupper,qp->blower);
        if(error_flag<0){ // The sense might have changed => form the working set again
            reset_daqp_workspace(work);
            return error_flag;
        }
        if(error_flag==1) do_activate = 1;
    }

    // Asymmetric AVI: the DR iterations form v and d themselves => skip them
    // unless H or A change (or equality constraints, whose activation reads d, exist)
    const int is_asym_avi = work->avi != NULL && !work->avi->is_symmetric;
    int skip_vd = is_asym_avi && !(mask&(DAQP_UPDATE_Rinv|DAQP_UPDATE_M))
        && !DAQP_IS_HIERARCHICAL(work) && !DAQP_IS_REDUCED(work);
    for(i = 0; skip_vd && i < work->m; i++)
        if(DAQP_IS_IMMUTABLE(i)) skip_vd = 0;

    // Form R first; dense QPs defer inversion until after the candidate check.
    if(mask&DAQP_UPDATE_Rinv){
        if(work->avi == NULL)
            error_flag = daqp_update_R(work, qp->H, qp->problem_type==2 ? 1 : 0, 1);
        else{
            daqp_update_avi(work->avi,qp,work->settings->zero_tol);
            if(work->avi->is_symmetric){
                error_flag = daqp_update_Rinv(work,qp->H,0);
            }
            else{
                // Early unconstrained check for AVI: skip Cholesky if x=-H^{-1}f is feasible
                unconstrained_flag = daqp_check_unconstrained(work,mask);
                if(unconstrained_flag == DAQP_UNCONSTRAINED_OPTIMAL) return 0;
                error_flag = daqp_update_Rinv(work, work->avi->Hs_rho,0);
            }
        }
        if(error_flag<0) return error_flag;
    }

    // Update v (moved before M to enable early-exit check below). If Rinv
    // still holds R, the unconstrained check forms v itself.
    if(!skip_vd && !(work->state & DAQP_STATE_CHOLESKY_PENDING) &&
            (mask&DAQP_UPDATE_Rinv || mask&DAQP_UPDATE_v))
        daqp_update_v(qp->f,work);

    if(work->avi == NULL || work->avi->is_symmetric)
        unconstrained_flag = daqp_check_unconstrained(work,mask);
    if(unconstrained_flag == DAQP_UNCONSTRAINED_OPTIMAL){
        // Rinv (or R), v, and sense are formed, but not M and d, which depend on them
        work->state &= ~(DAQP_UPDATE_Rinv+DAQP_UPDATE_v+DAQP_UPDATE_sense);
        work->state |= DAQP_UPDATE_d;
        if(mask&DAQP_UPDATE_Rinv) work->state |= DAQP_UPDATE_M;
        return 0;
    }

    // A constrained solve needs Rinv (and M formed from it)
    if(work->state & DAQP_STATE_CHOLESKY_PENDING){
        work->state |= DAQP_UPDATE_M;
        mask |= DAQP_UPDATE_M;
        if(!daqp_finish_Rinv(work,qp->H,qp->problem_type==2)){
            // Refactor with regularization => v and d from the check are stale
            work->state |= DAQP_UPDATE_Rinv;
            mask |= DAQP_UPDATE_Rinv;
            error_flag = daqp_update_Rinv(work,qp->H,qp->problem_type==2);
            if(error_flag<0) return error_flag;
            unconstrained_flag = 0;
            daqp_update_v(qp->f,work);
        }
        else if(unconstrained_flag == 0 && (mask&DAQP_UPDATE_Rinv || mask&DAQP_UPDATE_v))
            daqp_update_v(qp->f,work); // Not formed by the check
    }

    // Update M
    if(mask&DAQP_UPDATE_Rinv||mask&DAQP_UPDATE_M){
        if(is_asym_avi && !(mask&DAQP_UPDATE_Rinv)) // A changed (H: in daqp_update_avi)
            daqp_avi_reset_kkt_cache(work->avi, work->n, work->m);
        error_flag = daqp_update_M(work,qp->A);
        if(error_flag<0) return error_flag;
        do_activate = 1; // daqp_update_M cleared the working set
    }

    daqp_normalize_Rinv(work);

    // Update d
    if(mask&DAQP_UPDATE_Rinv||mask&DAQP_UPDATE_M
            ||mask&DAQP_UPDATE_v||mask&DAQP_UPDATE_d){
        if(skip_vd){
            work->reuse_ind = 0; // (the only other effect of daqp_update_d)
        }
        else if(unconstrained_flag == 1){ // Already computed d, just need to normalize
            if(work->scaling != NULL){
                for(i = 0; i < work->m; i++){
                    work->dupper[i]*=work->scaling[i];
                    work->dlower[i]*=work->scaling[i];
                }
            }
            work->reuse_ind = 0; // d changed => cannot reuse intermediate results
        }
        else{// Normal update of d
            error_flag = daqp_update_d(work,qp->bupper,qp->blower);
        }
    }

    // Update hierarchy
    if(mask&DAQP_UPDATE_hierarchy)
        if(daqp_set_hierarchy(work,qp->break_points,qp->nh) < 0) return DAQP_EXIT_UNSUPPORTED;

    // Hierarchies not allowed for prox + avi
    if(DAQP_IS_HIERARCHICAL(work) &&
            (work->n_prox > 0 ||
             (work->avi != NULL && !work->avi->is_symmetric)))
        return DAQP_EXIT_UNSUPPORTED;

    error_flag = 0;
    // An empty working set can be one that a reset left out
    if(do_activate || work->n_active == 0)
        error_flag = daqp_reactivate_constraints(work);
    if(error_flag < 0) return error_flag;
    work->state &= ~DAQP_STATE_PENDING; // Everything has been formed
    if(skip_vd) work->state |= DAQP_UPDATE_v|DAQP_UPDATE_d; // ...except v and d

    return 0;
}

/*
 * Update the workspace with (changes in) qp, as marked by mask. If the equality
 * constraints are to be eliminated (see eq_elim.h), the LDP is formed for the
 * reduced problem, and the workspace keeps describing qp otherwise.
 */
// Mark if the LDP is formed from the presolved copy (after it is formed, which resets the state)
#define DAQP_SET_PRESOLVED(work,on) ((work)->state = (on) ? (work)->state | DAQP_STATE_PRESOLVED :\
        (work)->state & ~DAQP_STATE_PRESOLVED)
// Inconsistent equalities of a presolved problem (which include the binaries that the presolve
// fixed) mean that the mixed-integer problem is infeasible
#define DAQP_PRESOLVED_FLAG(flag,presolved) (((presolved) && (flag) == DAQP_EXIT_OVERDETERMINED_INITIAL) ?\
        DAQP_EXIT_INFEASIBLE : (flag))
static int update_ldp_qp(int mask, DAQPWorkspace *work, DAQPProblem* qp){
    int i, flag;
    DAQPProblem* pq;
    const int was_reduced = DAQP_IS_REDUCED(work);
    daqp_eq_restore(work);
    work->qp = qp;
    // The constraint states are indexed by qp, also while its equality
    // constraints are eliminated
    if(mask&DAQP_UPDATE_sense && qp->sense != work->sense){
        if(qp->sense == NULL) for(i = 0; i < qp->m; i++) work->sense[i] = 0;
        else for(i = 0; i < qp->m; i++) work->sense[i] = qp->sense[i];
    }
    // A mixed-integer problem is presolved into a copy that the LDP (and the elimination
    // of its equalities) is formed from (all of it, since the tightenings depend on all
    // of the data). The equality constraints are the same in the copy
    pq = (work->bnb != NULL && work->settings->presolve) ? daqp_presolve(work,qp) : qp;
    if(pq != qp || (work->state & DAQP_STATE_PRESOLVED)) mask |= DAQP_UPDATE_M+DAQP_UPDATE_d;
    if(daqp_eq_wanted(work,pq,mask)){
        flag = daqp_eq_update(work,pq,mask,daqp_update_ldp_core);
        if(flag != DAQP_EQ_NOT_REDUCED){
            work->n = qp->n;
            work->m = qp->m;
            work->ms = qp->ms;
            work->qp = qp; // As below (the equality constraints are the same in pq)
            DAQP_SET_PRESOLVED(work,pq != qp);
            return DAQP_PRESOLVED_FLAG(flag,pq != qp);
        }
    }
    else daqp_eq_deactivate(work);
    // The LDP of qp was not formed while its equalities were eliminated
    if(was_reduced){
        mask |= DAQP_UPDATE_M+DAQP_UPDATE_d;
        if(qp->H != NULL) mask |= DAQP_UPDATE_Rinv;
        if(qp->f != NULL) mask |= DAQP_UPDATE_v;
    }
    flag = daqp_update_ldp_core(mask,work,pq);
    work->qp = qp; // The solution is checked against qp
    DAQP_SET_PRESOLVED(work,pq != qp);
    return DAQP_PRESOLVED_FLAG(flag,pq != qp);
}

// A failed update leaves the workspace describing the previous problem, so it is
// marked for daqp_solve to redo it before solving (what failed is still pending,
// see daqp_update_ldp_core), which reports its exit flag if it fails again
int daqp_update_ldp(int mask, DAQPWorkspace *work, DAQPProblem* qp){
    const int flag = update_ldp_qp(mask,work,qp);
    if(flag < 0) work->state |= DAQP_STATE_UPDATE_FAILED;
    else work->state &= ~DAQP_STATE_UPDATE_FAILED;
    return flag;
}

int daqp_update_Rinv(DAQPWorkspace *work, const c_float* H, int is_factored){
    return daqp_update_R(work,H,is_factored,0);
}

static int daqp_update_R(DAQPWorkspace *work, const c_float* H, int is_factored, int defer_inverse){
    int i, j, k, disp;
    const int n = work->n;
    c_float eps = work->settings->eps_prox;
    c_float zero_tol = work->settings->zero_tol;
    c_float factor_tol = zero_tol;
    c_float hessian_scale = 0.0;
    int regularize_all = 0;
    int regularization_tries = 0;

    const int force_prox = work->settings->eps_prox > 0.0 && !is_factored
        && (work->avi == NULL || work->avi->is_symmetric);

    if(force_prox) regularize_all = 1;


    // Reset the semi-proximal mask for this factorization
    if(work->prox_mask != NULL){
        for(i = 0; i < n; i++) work->prox_mask[i] = 0;
    }
    work->n_prox = 0;
    work->state &= ~(DAQP_STATE_RINV_NORMALIZED|DAQP_STATE_ILL_CONDITIONED|DAQP_STATE_CHOLESKY_PENDING);

    if(H == NULL){ // LP: all directions need proximal regularization
        if(work->qp != NULL && work->qp->f != NULL) work->n_prox = n;
        if(work->scaling != NULL)
            for(i = 0; i < work->ms; i++) work->scaling[i] = 1.0;
        return 1;
    }

    // Check if Diagonal (from the upper triangle, which is packed if H is factored)
    int is_diagonal = 1;
    for(i = 0, disp = 0; i < n && is_diagonal; disp += n-i, i++){
        const c_float *Hi = is_factored ? H+disp : H+i*n+i; // H[i,i:n]
        for(j = 1; j < n-i; j++){
            if(Hi[j] > zero_tol || Hi[j] < -zero_tol){ is_diagonal = 0; break; }
        }
    }
    if(!is_factored && (is_diagonal || force_prox))
        hessian_scale = daqp_max_abs_diag(H,n);

    if(force_prox){
        eps = proximal_regularization_scaled(work, hessian_scale);
        if(eps <= 0.0) return DAQP_EXIT_NONCONVEX;
        work->n_prox = n;
        if(work->prox_mask != NULL)
            for(i = 0; i < n; i++) work->prox_mask[i] = 1;
    }

    // Diagonal Case — for unfactored H read diagonals directly (no packing needed).
    if(is_diagonal){
        if(!is_factored){
            if(hessian_scale > 0)
                factor_tol = zero_tol * hessian_scale;
            eps = proximal_regularization_scaled(work, hessian_scale);
        }
        // Allow small-scale Hessians without tightening the legacy absolute
        // acceptance threshold for large-scale Hessians.
        const c_float acceptance_tol = factor_tol < zero_tol ? factor_tol : zero_tol;
        if(work->Rinv != NULL){ work->RinvD = work->Rinv; work->Rinv = NULL; }
        c_float dmin = DAQP_INF, dmax = 0;
        for(i = 0, disp = 0; i < n; i++){
            c_float Hi;
            if(is_factored){ Hi = H[disp]; disp += n-i; }
            else            { Hi = H[i*n+i]; }
            if(!is_factored){
                if(force_prox || Hi <= factor_tol){
                    if(!force_prox){
                        if(work->prox_mask != NULL) work->prox_mask[i] = 1;
                        work->n_prox++;
                    }
                    Hi += eps;
                }
                if(Hi <= acceptance_tol) return DAQP_EXIT_NONCONVEX;
                Hi = sqrt(Hi);
            } else {
                if(Hi <= zero_tol) return DAQP_EXIT_NONCONVEX;
            }
            work->RinvD[i] = 1/Hi;
            if(work->scaling != NULL && i < work->ms) work->scaling[i] = Hi;
            if(Hi < dmin) dmin = Hi;
            if(Hi > dmax) dmax = Hi;
        }
        if(dmax*dmax > DAQP_REFINE_COND*dmin*dmin) work->state |= DAQP_STATE_ILL_CONDITIONED;
        return 1;
    }

    // Not diagonal: ensure Rinv points to allocated data, then pack
    // (symmetrize) H into Rinv before Cholesky.
    if(work->RinvD != NULL){ work->Rinv = work->RinvD; work->RinvD = NULL; }
    if(!is_factored && !regularize_all && work->prox_mask != NULL && work->avi == NULL){
        // Zero rows of H are decoupled => regularize only them (semi-proximal)
        hessian_scale = daqp_max_abs_diag(H,n);
        for(i = 0; i < n; i++){
            if(H[i*n+i] != 0) continue;
            for(j = 0; j < n && H[i*n+j] == 0 && H[j*n+i] == 0; j++);
            if(j < n) continue;
            work->prox_mask[i] = 1;
            work->n_prox++;
        }
        if(work->n_prox > 0){
            eps = proximal_regularization_scaled(work, hessian_scale);
            if(eps <= 0.0) return DAQP_EXIT_NONCONVEX;
        }
    }
    c_float min_pivot, max_pivot;
form_R:
    i = daqp_form_R(work,H,is_factored,regularize_all,eps,&min_pivot,&max_pivot);
    if(i < 0) return i;
    if(i == 0 || (!is_factored && min_pivot <=
                ((regularize_all || work->n_prox > 0) && !force_prox ?
                 sqrt(zero_tol) : zero_tol)*max_pivot)) goto regularize_hessian;

    // Defer the inverse unless cond(H) might be close to the limits for which
    // daqp_finish_Rinv regularizes H: cond(H) >= (max R_ii/min R_ii)^2 (each
    // pivot is between the extreme eigenvalues), with a margin for the bound
    if(defer_inverse){
        c_float dmin = DAQP_INF, dmax = 0;
        const c_float eps_mach = sizeof(c_float) == sizeof(float) ? FLT_EPSILON : DBL_EPSILON;
        for(i = 0, disp = 0; i < n; disp += n-i, i++){
            c_float d = work->Rinv[disp];
            if(d < dmin) dmin = d;
            if(d > dmax) dmax = d;
        }
        const c_float cond = DAQP_COND_DEFER_MARGIN*(dmax*dmax)/(dmin*dmin);
        if(isfinite(dmin) && isfinite(dmax) && dmin > 0 && isfinite(cond) &&
                n*eps_mach*cond <= DAQP_HESSIAN_COND_EPS &&
                !(work->eq != NULL && work->eq->installed && cond > DAQP_HESSIAN_COND_MAX)){
            work->state |= DAQP_STATE_CHOLESKY_PENDING;
            return 1;
        }
    }
    if(!daqp_finish_Rinv(work,H,is_factored)) goto regularize_hessian;
    return 1;

regularize_hessian:
    if(regularize_all){
        if(eps <= 0 || regularization_tries++ >= 16) return DAQP_EXIT_NONCONVEX;
        eps *= 2;
    }
    else{
        eps = proximal_regularization_scaled(work,daqp_max_abs_diag(H,n));
        if(eps <= 0) return DAQP_EXIT_NONCONVEX;
        regularize_all = 1;
        work->n_prox = n;
        if(work->prox_mask != NULL)
            for(k = 0; k < n; k++) work->prox_mask[k] = 1;
    }
    goto form_R;
}

// Complete the factor and retain the existing inverse-based condition checks.
// Return zero when the Hessian needs to be refactored with regularization.
static int daqp_finish_Rinv(DAQPWorkspace *work, const c_float *H, int is_factored){
    work->state &= ~DAQP_STATE_CHOLESKY_PENDING;
    daqp_invert_R(work);
    // cond(H) >= max (H^-1)_ii * max H_ii (H_ii >= R_ii^2 if H is factored)
    const int n = work->n;
    int i, j, disp;
    c_float hinv_max = 0, hmax = 0;
    for(i = 0, disp = 0; i < n; i++){
        const c_float hii = is_factored ? 1/(work->Rinv[disp]*work->Rinv[disp]) : H[i*n+i];
        c_float s2 = 0;
        for(j = i; j < n; j++, disp++) s2 += work->Rinv[disp]*work->Rinv[disp];
        if(s2 > hinv_max) hinv_max = s2;
        if(hii > hmax) hmax = hii;
    }
    // Regularize an ill-conditioned Hessian, or mark it for refinement
    const c_float eps_mach = sizeof(c_float) == sizeof(float) ? FLT_EPSILON : DBL_EPSILON;
    if(!is_factored && work->n_prox == 0 && work->avi == NULL &&
            ((work->eq != NULL && work->eq->installed && hinv_max*hmax > DAQP_HESSIAN_COND_MAX) ||
             n*eps_mach*hinv_max*hmax > DAQP_HESSIAN_COND_EPS))
        return 0;
    if(hinv_max*hmax > DAQP_REFINE_COND) work->state |= DAQP_STATE_ILL_CONDITIONED;
    return 1;
}

c_float daqp_get_proximal_regularization(const DAQPWorkspace *work){
    int i;
    c_float eps, recovered, rinv;

    if(work->n_prox > 0 && work->Mop != NULL && work->Mop->prox_center != NULL)
        return work->Mop->prox_eps;
    if(work->n_prox == 0 || work->qp == NULL || work->qp->H == NULL)
        return 0.0;

    eps = work->settings->eps_prox;
    if(eps < 0.0) eps = -eps;
    if(work->RinvD != NULL && work->prox_mask != NULL && work->n_prox < work->n){
        for(i = 0; i < work->n && !work->prox_mask[i]; i++);
        return 1/(work->RinvD[i]*work->RinvD[i]) - work->qp->H[i*work->n+i];
    }
    if(work->RinvD != NULL){
        // Diagonal regularization has no retry loop, so reproduce its
        // scale-based floor directly. Avoid subtracting nearly equal large
        // diagonals from the factor, which would lose a small eps.
        if(work->qp->problem_type != 2){
            eps = proximal_regularization_scaled(work,
                    daqp_max_abs_diag(work->qp->H,work->n));
        }
        return eps;
    }

    // Semi-proximal: recover eps from a regularized row of Rinv (e_i/sqrt(eps))
    if(work->n_prox < work->n && work->prox_mask != NULL){
        for(i = 0; i < work->n && !work->prox_mask[i]; i++);
        rinv = (i < work->ms && (work->state & DAQP_STATE_RINV_NORMALIZED)) ?
            1/work->scaling[i] : work->Rinv[DAQP_R_OFFSET(i,work->n)+i];
        return 1/(rinv*rinv);
    }

    // Handle eps-shift correctly for simple bounds
    rinv = work->Rinv[0];
    if(work->ms > 0)
        rinv /= work->scaling[0];
    recovered = 1.0/(rinv*rinv) - work->qp->H[0];

    eps = proximal_regularization_scaled(work,daqp_max_abs_diag(work->qp->H,work->n));
    if(eps <= 0.0) return 0.0;
    while(1.5*eps < recovered) eps *= 2.0;
    return eps;
}

// A blocked implementation of M <-- A*Rinv
static void daqp_rinv_product_block(const c_float* Rinv, const c_float** a,
        c_float** m, const int n){
    int i0, j;
    const c_float *a0 = a[0], *a1 = a[1], *a2 = a[2], *a3 = a[3];
    const c_float* r;
    for(i0 = n-2; i0 >= 0; i0 -= 2){
        // Row i0+1 of Rinv only reaches the second column of the tile
        r = Rinv+DAQP_R_OFFSET((i0+1),n)+i0;
        c_float s01 = a0[i0+1]*r[1], s11 = a1[i0+1]*r[1];
        c_float s21 = a2[i0+1]*r[1], s31 = a3[i0+1]*r[1];
        c_float s00 = 0, s10 = 0, s20 = 0, s30 = 0;
        for(j = i0; j >= 0; j--){
            r = Rinv+DAQP_R_OFFSET(j,n)+i0;
            const c_float r0 = r[0], r1 = r[1];
            const c_float x0 = a0[j], x1 = a1[j], x2 = a2[j], x3 = a3[j];
            s00 += x0*r0; s01 += x0*r1;
            s10 += x1*r0; s11 += x1*r1;
            s20 += x2*r0; s21 += x2*r1;
            s30 += x3*r0; s31 += x3*r1;
        }
        m[0][i0] = s00; m[0][i0+1] = s01;
        m[1][i0] = s10; m[1][i0+1] = s11;
        m[2][i0] = s20; m[2][i0+1] = s21;
        m[3][i0] = s30; m[3][i0+1] = s31;
    }
    if(n%2){ // The first column is left over, and only has a single term
        const c_float s0 = a0[0]*Rinv[0], s1 = a1[0]*Rinv[0];
        const c_float s2 = a2[0]*Rinv[0], s3 = a3[0]*Rinv[0];
        m[0][0] = s0; m[1][0] = s1; m[2][0] = s2; m[3][0] = s3;
    }
}

int daqp_update_M(DAQPWorkspace *work, const c_float *A){
    int i,j,k,disp;
    const int n = work->n;
    const int mA = work->m-work->ms;
    // The rows of Rinv of the simple bounds are scaled if Rinv is normalized
    const int ns = (work->state & DAQP_STATE_RINV_NORMALIZED) ? work->ms : 0;
    if(work->Rinv != NULL){
        for(k = 0; k < mA; k += 4){
            const c_float* a[4];
            c_float* m[4];
            for(i = 0; i < 4; i++){ // The last row fills an incomplete block
                const int row = (k+i < mA) ? k+i : mA-1;
                a[i] = A+(size_t)row*n;
                m[i] = work->M+(size_t)row*n;
            }
            if(ns > 0){ // Undo the scaling in Rinv, in place in M
                for(i = 0; i < 4 && k+i < mA; i++){
                    for(j = 0; j < ns; j++) m[i][j] = a[i][j]/work->scaling[j];
                    for(; j < n; j++) m[i][j] = a[i][j];
                    a[i] = m[i];
                }
                for(; i < 4; i++) a[i] = a[i-1];
            }
            daqp_rinv_product_block(work->Rinv,a,m,n);
        }
    }
    else{
        if(work->RinvD == NULL){ // Copy A to M
            for(k = 0,disp=0;k<mA;k++){
                for(i=0;i<n;i++,disp++)
                    work->M[disp] = A[disp];
            }
        }
        else{
            for(k = 0,disp=0;k<mA;k++){
                for(i=0;i<n;i++,disp++)
                    work->M[disp] = A[disp]*work->RinvD[i];
            }
        }
    }

    reset_daqp_workspace(work); // Internal factorizations need to be redone!
    return daqp_normalize_M(work);
}

void daqp_update_v(const c_float *f, DAQPWorkspace *work){
    if(work->v == NULL || f == NULL) return;
    daqp_form_v(work,f,work->v);
}

// v <-- R'\f (Rinv inverted)
void daqp_form_v(DAQPWorkspace *work, const c_float *f, c_float *v){
    int i,j,disp;
    const int n = work->n;
    if(work->Rinv == NULL){// Rinv = I => v = R'\v = f
        if(work->RinvD != NULL)
            for(i=0;i<n;++i) v[i] = f[i]*work->RinvD[i];
        else
            for(i=0;i<n;++i) v[i] = f[i];
        return;
    }
    int stop_id = (work->state & DAQP_STATE_RINV_NORMALIZED) ? work->ms : 0;
    for(j=n-1,disp=DAQP_ARSUM(n);j>=stop_id;j--){
        for(i=n-1;i>j;i--)
            v[i] +=work->Rinv[--disp]*f[j];
        v[j]=work->Rinv[--disp]*f[j];
    }
    for(;j>=0;j--){// Take into accoutn scaling in Rinv
        c_float col_scaling = f[j]/work->scaling[j];
        for(i=n-1;i>j;i--)
            v[i] +=work->Rinv[--disp]*col_scaling;
        v[j]=work->Rinv[--disp]*col_scaling;
    }
}

// x <-- -H\f and v <-- R'\f with the Cholesky factor R in Rinv (DAQP_STATE_CHOLESKY_PENDING; f NULL: zero)
void daqp_cholesky_solve(DAQPWorkspace *work, const c_float *f, c_float *v, c_float *x){
    int i, j, disp, offset;
    const int n = work->n;
    c_float sum;
    for(i = 0; i < n; i++) v[i] = f != NULL ? f[i] : 0;
    for(i = 0, disp = 0; i < n; i++){ // (row-wise to traverse R contiguously)
        const c_float vi = (v[i] *= work->Rinv[disp++]);
        for(j = i+1; j < n; j++) v[j] -= work->Rinv[disp++]*vi;
    }
    for(i = n-1, offset = n*(n+1)/2; i >= 0; i--){
        sum = -v[i];
        offset -= n-i;
        for(j = i+1; j < n; j++) sum -= work->Rinv[offset+j-i]*x[j];
        x[i] = sum*work->Rinv[offset];
    }
}

int daqp_update_d(DAQPWorkspace *work, const c_float *bupper, const c_float *blower){
    /* Compute d  = b+M*v */
    int i,j,disp;
    int do_activate = 0;
    c_float sum;

    const int n = work->n;
    work->reuse_ind = 0; // RHS of KKT system changed => cannot reuse intermediate results
    // Take into scaling of constraints
    if(work->scaling != NULL){
        for(i = 0;i<work->m;i++){
            work->dupper[i] = bupper[i]*work->scaling[i];
            work->dlower[i] = blower[i]*work->scaling[i];
        }
    }
    else{
        for(i = 0;i<work->m;i++){
            work->dupper[i] = bupper[i];
            work->dlower[i] = blower[i];
        }
    }

    if(work->v == NULL) return do_activate;
    // Simple bounds
    if(work->Rinv !=NULL){
        for(i = 0,disp=0;i<work->ms;i++){
            for(j=i, sum=0;j<n;j++)
                sum+=work->Rinv[disp++]*work->v[j];
            work->dupper[i]+=sum;
            work->dlower[i]+=sum;
        }
    }else{
        for(i = 0,disp=0;i<work->ms;i++){
            work->dupper[i]+=work->v[i];
            work->dlower[i]+=work->v[i];
        }
    }
    //General bounds
    daqp_M_times(work->M,work->v,work->m-work->ms,n,
            work->dupper+work->ms,work->dlower+work->ms);
    return do_activate;
}

int daqp_check_bounds(DAQPWorkspace* work, const c_float* bupper, const c_float* blower){
    int do_activate = 0;
#ifndef DAQP_ASSUME_VALID
    int i;
    c_float diff;
    for(i =0;i<work->m;i++){
        if(work->sense[i] & DAQP_ZERO_ROW){ // Only the new bounds need to be checked
            if(daqp_zero_row_infeasible(work,i,bupper,blower)) return DAQP_EXIT_INFEASIBLE;
            continue;
        }
        if(DAQP_IS_IMMUTABLE(i) && !(work->sense[i] & DAQP_AUTO_EQUALITY)) continue;
        diff = bupper[i] - blower[i];
        // Check for trivial infeasibility
        if ( diff < -work->settings->primal_tol ){
            return DAQP_EXIT_INFEASIBLE;
        }
        // Check for unmarked equality constraint (blower == bupper)
        // (not binaries, e.g., fixed by the presolve, which BnB handles as binaries)
        else if (diff < work->settings->zero_tol && !DAQP_IS_SOFT(i) && !DAQP_IS_BINARY(i)){
            if(!(work->sense[i] & DAQP_AUTO_EQUALITY) || !DAQP_IS_ACTIVE(i))
                do_activate = 1;
            work->sense[i] |= DAQP_ACTIVE | DAQP_IMMUTABLE | DAQP_AUTO_EQUALITY;
        }
        else if(work->sense[i] & DAQP_AUTO_EQUALITY){
            work->sense[i] &= ~(DAQP_ACTIVE | DAQP_IMMUTABLE | DAQP_AUTO_EQUALITY);
            do_activate = 1;
        }
    }
#endif
    return do_activate;
}

void daqp_normalize_Rinv(DAQPWorkspace* work){
    int i,j,disp;
    c_float scaling_i;
    if(work->state & DAQP_STATE_RINV_NORMALIZED) return;
    work->state |= DAQP_STATE_RINV_NORMALIZED;
    // Normalize simple constraints
    if(work->Rinv !=NULL){
        for(i=0, disp=0; i < work->ms;i++){
            scaling_i = 0;
            for(j=i; j < work->n; j++,disp++){
                scaling_i+=work->Rinv[disp]*work->Rinv[disp];
            }
            scaling_i = 1/sqrt(scaling_i);
            work->scaling[i] = scaling_i; // Need to save to correctly retrieve solution
            for(j=i,disp-=(work->n-i); j < work->n; j++,disp++)
                work->Rinv[disp]*= scaling_i;
        }
    }
}
int daqp_normalize_M(DAQPWorkspace* work){
    int i,j,disp,sense_i;
    c_float scaling_i;
    c_float zero_tol = work->settings->zero_tol;
    // Normalize general constraints
    for(i=work->ms, disp=0;i<work->m;i++){
        scaling_i = 0;
        for(j=0;j<work->n;disp++,j++)
            scaling_i+=work->M[disp]*work->M[disp];
        if(scaling_i < zero_tol && (DAQP_ZERO_ROW_SENSE(work->sense[i]) & DAQP_SOFT)){
            work->scaling[i] = 1.0; // Kept in the LDP, where its free slack adds rho to the pivot
            continue;
        }
        if(scaling_i < zero_tol){
            // Keep downstream transformations well-defined for constraints
            // that are deliberately omitted from the normalized LDP.
            work->scaling[i] = 1.0;
#ifndef DAQP_ASSUME_VALID
            if(daqp_zero_row_infeasible(work,i,work->qp->bupper,work->qp->blower))
                return DAQP_EXIT_INFEASIBLE;
#endif
            // Ignore zero-row constraint (and keep its sense). An equality that
            // was detected from the bounds is detected again (daqp_check_bounds)
            sense_i = DAQP_ZERO_ROW_SENSE(work->sense[i]);
            if(sense_i & DAQP_AUTO_EQUALITY) sense_i &= ~(DAQP_ACTIVE | DAQP_IMMUTABLE);
            work->sense[i] = DAQP_ZERO_ROW_MARK(sense_i);
            continue;
        }
        scaling_i = 1/sqrt(scaling_i);
        work->scaling[i]=scaling_i;
        for(j=0, disp-=work->n;j<work->n;j++,disp++)
            work->M[disp]*=scaling_i;
    }
    return 0;
}

// Returns 0 if it did not even compute the unconstrained solution
// Returns 1 if it computed the unconstrained solution, but it was not optimal
// Returns DAQP_UNCONSTRAINED_OPTIMAL if the unconstrained solution is optimal
int daqp_check_unconstrained(DAQPWorkspace* work, const int mask){
    int i;
    if ((mask&DAQP_UPDATE_unconstrained)==0) return 0;
    if ((mask&(DAQP_UPDATE_Rinv+DAQP_UPDATE_M+DAQP_UPDATE_v+DAQP_UPDATE_d)) == 0) return 0; // Nothing to update
    if (work->bnb != NULL || DAQP_IS_HIERARCHICAL(work) || work->n_prox >0) return 0; // Not a standard QP/AVI
    for(i = 0; i < work->m; i++) if(work->sense[i]&(DAQP_ACTIVE + DAQP_IMMUTABLE)) return 0; // No equalities

    const int cholesky = (work->state & DAQP_STATE_CHOLESKY_PENDING) != 0;
    // Check if unconstrained optimum is primal feasible.
    int j, disp;
    c_float sum;
    c_float* swp_ptr;
    int feasible = 1;
    const int n = work->n;
    const c_float primal_tol = work->settings->primal_tol;

    // Compute x_unc stored temporarily in work->x.
    swp_ptr = work->x; work->u = work->xold; work->x = work->xold; work->xold = swp_ptr;

    if(cholesky){
        // Form v only when checking the candidate: R' v = f, then R x = -v.
        // R is packed upper triangular with reciprocal diagonal entries.
        daqp_cholesky_solve(work, work->qp->f, work->v != NULL ? work->v : work->xldl, work->x);
        for(i = 0; i < n; i++) if(!isfinite(work->x[i])) feasible = 0;
    }
    else if(work->avi != NULL && !work->avi->is_symmetric){
        if(!daqp_avi_unconstrained(work, work->x)) feasible = 0;
    }
    else if(work->v != NULL){ // x = -Rinv*v
        for(i = 0; i < n; i++) work->x[i] = -work->v[i];
        daqp_apply_Rinv(work,work->x);
    } else {
        // No linear term: unconstrained optimum is x = 0
        for(i = 0; i < n; i++) work->x[i] = 0.0;
    }
    //
    // Check simple bounds: blower[i] <= x_unc[i] <= bupper[i]
    for(i = 0; i < work->ms; i++){
        work->dupper[i] = work->qp->bupper[i] - work->x[i];
        work->dlower[i] = work->qp->blower[i] - work->x[i];
        if(work->dupper[i] < -primal_tol || work->dlower[i] > primal_tol)
            feasible = 0;
    }

    // Check general constraints: blower[i] <= A[i,:]*x_unc <= bupper[i]
    for(i = work->ms, disp = 0; i < work->m; i++){
        for(j = 0, sum = 0.0; j < n; j++)
            sum += work->qp->A[disp++] * work->x[j];
        work->dupper[i] = work->qp->bupper[i] - sum;
        work->dlower[i] = work->qp->blower[i] - sum;
        if(work->dupper[i] < -primal_tol || work->dlower[i] > primal_tol)
            feasible = 0;
    }
    if(feasible){
        reset_daqp_workspace(work);
        work->state |= DAQP_STATE_UNCONSTRAINED;
        return DAQP_UNCONSTRAINED_OPTIMAL;
    }
    // Switch back such that any warm starts a preserved
    swp_ptr = work->x; work->u = work->xold; work->x = work->xold; work->xold = swp_ptr;
    return 1;
}

// Set the hierarchy (see DAQPHierarchy), and allocate its buffers (for the
// workspace) the first time. Returns -1 if they cannot be allocated
int daqp_set_hierarchy(DAQPWorkspace *work, const int* break_points, const int nh){
    if(work->hierarchy == NULL){
        if(nh <= 1) return 0;
        const int n = work->n, m = work->m;
        DAQPHierarchy *h = work->hierarchy = calloc(1,sizeof(DAQPHierarchy));
        if(h == NULL) return -1;
        h->M = malloc((size_t)m*n*sizeof(c_float));
        h->Mu = malloc(m*sizeof(c_float));
        h->V = malloc(((size_t)n*(n+1)/2)*sizeof(c_float));
        h->tau = malloc(n*sizeof(c_float));
        if(h->M == NULL || h->Mu == NULL || h->V == NULL || h->tau == NULL){
            free_daqp_hierarchy(work);
            return -1;
        }
    }
    work->hierarchy->nh = nh;
    work->hierarchy->break_points = break_points;
    return 0;
}

void free_daqp_hierarchy(DAQPWorkspace *work){
    DAQPHierarchy *h = work->hierarchy;
    if(h == NULL) return;
    free(h->M); free(h->Mu); free(h->V); free(h->tau); free(h);
    work->hierarchy = NULL;
}

// Invalidate the AVI KKT caches (H^{-1}A', factors of S); (re)allocate if grown
void daqp_avi_reset_kkt_cache(DAQPAVI* avi, const int n, const int m){
    int i;
    if(m > avi->HinvAT_m || n > avi->HinvAT_n){
        free(avi->HinvAT);
        free(avi->HinvAT_valid);
        avi->HinvAT = malloc((size_t)m*n*sizeof(c_float));
        avi->HinvAT_valid = malloc(m*sizeof(int));
        avi->HinvAT_m = m;
        avi->HinvAT_n = n;
    }
    for(i = 0; i < m; i++) avi->HinvAT_valid[i] = 0;
    avi->kkt_nAS = -1;
}

// x = -H^{-1}f. For a singular H, by the proximal refinement x <-- -(H+eps*I)^{-1}(f-eps*x)
// from x = 0, which converges if Hx = -f has a solution (returns 0 otherwise)
int daqp_avi_unconstrained(DAQPWorkspace* work, c_float* x){
    DAQPAVI* avi = work->avi;
    const int n = work->n;
    int i, it;
    for(i = 0; i < n; i++) x[i] = 0;
    if(work->qp->f == NULL) return 1;
    for(it = 0; it < (avi->eps_kkt > 0 ? DAQP_AVI_KKT_REFINE : 1); it++){
        c_float diff = 0, nx = 0;
        for(i = 0; i < n; i++) avi->xtemp[i] = avi->eps_kkt*x[i] - work->qp->f[i];
        daqp_lu_solve(avi->LU_H, avi->P_H, avi->xtemp, avi->Hx, n);
        for(i = 0; i < n; i++){
            if(fabs(avi->Hx[i]-x[i]) > diff) diff = fabs(avi->Hx[i]-x[i]);
            if(fabs(avi->Hx[i]) > nx) nx = fabs(avi->Hx[i]);
            x[i] = avi->Hx[i];
        }
        if(avi->eps_kkt == 0 || diff <= DAQP_AVI_KKT_REFINE_TOL*(1+nx)) return 1;
    }
    return 0;
}

// Estimate of ||(H-H')/2||_2 by power iterations
static c_float daqp_avi_skew_norm(DAQPAVI* avi, const c_float* H, const int n){
    int i, j, it;
    c_float *v = avi->Hx, *w = avi->xtemp, nrm = 0;
    for(i = 0; i < n; i++) v[i] = 1.0 + (c_float)(i%7)/7.0;
    for(it = 0; it < 10; it++){
        for(i = 0; i < n; i++)
            for(j = 0, w[i] = 0; j < n; j++) w[i] += (H[i*n+j]-avi->Hsym[i*n+j])*v[j];
        for(i = 0, nrm = 0; i < n; i++) nrm += w[i]*w[i];
        if((nrm = sqrt(nrm)) == 0) return 0;
        for(i = 0; i < n; i++) v[i] = w[i]/nrm;
    }
    return nrm;
}

int daqp_update_avi(DAQPAVI* avi, DAQPProblem* p, c_float zero_tol){
    const int n = p->n;
    // Setup matrices Hsym, Hs_rho, and H_rho, LU_H
    int i,j,disp;
    c_float val;
    c_float min_diag = DAQP_INF;
    c_float max_row_sum = 0.0;
    c_float fro_norm_sq = 0.0;
    c_float max_asymmetry = 0.0;
    avi->rho = 0.0;
    avi->retry_rho_needed = 0;
    for (i = 0, disp=0; i < n; i++) {
        c_float row_sum = 0.0;
        for (j = 0; j < n; j++, disp++) {
            if(j > i){
                c_float asymmetry = fabs(p->H[disp] - p->H[j * n + i]);
                if(asymmetry > max_asymmetry) max_asymmetry = asymmetry;
            }
            val = (p->H[disp] + p->H[j * n + i]) * 0.5;
            avi->Hsym[disp] = val;
            avi->Hs_rho[disp] = val;
            avi->H_rho[disp] = p->H[disp];
            avi->LU_H[disp] = p->H[disp];
            row_sum += (val < 0.0) ? -val : val;
            fro_norm_sq += p->H[disp] * p->H[disp];
            if(i == j && val < min_diag) min_diag = val;
        }
        if(row_sum > max_row_sum) max_row_sum = row_sum;
    }
    c_float hessian_scale = sqrt(fro_norm_sq);
    if(hessian_scale < 1.0) hessian_scale = 1.0;
    avi->is_symmetric = max_asymmetry <= zero_tol * hessian_scale;
    if(avi->is_symmetric) return 1;

    // Detect possible problematic rho from LU pivots
    int lu_status = daqp_lu(avi->LU_H, avi->P_H, n);
    daqp_avi_reset_kkt_cache(avi, n, p->m); // LU_H changed
    for(i = 0; lu_status == 0 && i < n; i++)
        if(fabs(avi->LU_H[i*n+i]) < 1e-10*sqrt(fro_norm_sq)) lu_status = -1;
    avi->eps_kkt = 0;
    if(lu_status != 0){ // Singular H (eps grows until H + eps*I is nonsingular)
        avi->eps_kkt = DAQP_AVI_KKT_EPS*(fro_norm_sq > 0 ? sqrt(fro_norm_sq) : 1);
        do{
            for(i = 0, disp = 0; i < n; i++)
                for(j = 0; j < n; j++, disp++) avi->LU_H[disp] = p->H[disp] + (i == j ? avi->eps_kkt : 0);
        } while(daqp_lu(avi->LU_H, avi->P_H, n) != 0 && (avi->eps_kkt *= 10) < DAQP_INF);
    }
    else if(min_diag > 0.0){
        c_float min_lu_pivot = DAQP_INF;
        for(i = 0; i < n; i++){
            c_float pivot = fabs(avi->LU_H[i*n+i]);
            if(pivot < min_lu_pivot) min_lu_pivot = pivot;
        }
        if(min_lu_pivot < DAQP_AVI_PIVOT_TRIGGER * min_diag)
            avi->retry_rho_needed = 1;
    }

    // Start with default step length heuristic
    if(min_diag > 0.0 && max_row_sum > 0.0)
        avi->rho = sqrt(min_diag * max_row_sum);
    else
        avi->rho = sqrt(fro_norm_sq)/2;
    avi->rho *= DAQP_AVI_RHO_SCALE;
    val = 1.2*daqp_avi_skew_norm(avi,p->H,n); // (DR is slow for rho < ||(H-H')/2||)
    if(val > avi->rho) avi->rho = val;
    for(i = 0, disp = 0; i < n; i++, disp += n+1){
        avi->Hs_rho[disp] += avi->rho;
        avi->H_rho[disp] += avi->rho;
    }
    avi->H_rho_factored = 0; // (factored in daqp_solve_avi when first needed)
    return 1;
}

int daqp_lu(c_float* A, int* P, int n) {
    c_float max_val,pA;
    for (int i = 0; i < n; i++) P[i] = i; // Initialize permutation vector
    for (int i = 0; i < n; i++) {
        // Pivot
        max_val = 0.0;
        int pivot = i;
        for (int j = i; j < n; j++) {
            pA = A[j*n+i];
            pA = (pA < 0) ? -pA : pA; // |pA|
                if (pA > max_val) {
                max_val = pA;
                pivot = j;
            }
        }

        // Check for singularity
        if (max_val < 1e-12) return -1;

        // Swap rows in A
        for (int k = 0; k < n; k++) {
            c_float temp = A[i * n + k];
            A[i * n + k] = A[pivot * n + k];
            A[pivot * n + k] = temp;
        }
        // Swap elements in permutation vector
        int tempP = P[i];
        P[i] = P[pivot];
        P[pivot] = tempP;

        // Elimination
        const c_float* Ai = A + i*n;
        for (int j = i + 1; j < n; j++) {
            c_float* Aj = A + j*n;
            const c_float l = Aj[i] /= Ai[i]; // Store multiplier in L part
            for (int k = i + 1; k < n; k++) Aj[k] -= l*Ai[k];
        }
    }
    return 0;
}

void daqp_lu_solve(c_float* LU, int* P, const c_float* b, c_float* x, int n) {
    // Solve Ly = Pb
    for (int i = 0; i < n; i++) {
        const c_float* LU_i = LU + i*n;
        c_float sum = b[P[i]]; // Apply permutation to b
        for (int j = 0; j < i; j++) sum -= LU_i[j] * x[j];
        x[i] = sum;
    }
    // Solve Ux = y
    for (int i = n - 1; i >= 0; i--) {
        const c_float* LU_i = LU + i*n;
        c_float sum = x[i];
        for (int j = i + 1; j < n; j++) sum -= LU_i[j] * x[j];
        x[i] = sum / LU_i[i];
    }
}

/* Remove Minrep */
void daqp_minrep_work(int* is_redundant, DAQPWorkspace* work){
    int i,j,exitflag;

    for(i=0; i < work->m; i++)
        is_redundant[i] = -1;

    for(i=0; i < work->m; i++){
        if(is_redundant[i] != -1 || DAQP_IS_IMMUTABLE(i)) continue;
        reset_daqp_workspace(work);
        work->sense[i] = 5;
        daqp_add_constraint(work,i,1.0);
        exitflag = daqp_ldp(work);
        if(exitflag== DAQP_EXIT_INFEASIBLE){
            is_redundant[i] = 1;
            work->sense[i] &=~DAQP_ACTIVE; // deactive (remains immutable -> ignored)
        }
        else{
            is_redundant[i] = 0;
            work->sense[i] &=~DAQP_IMMUTABLE;
            if(exitflag==DAQP_EXIT_OPTIMAL)
                for(j=0; j < work->n_active; j++) // all active constraint must also be nonredundant
                    is_redundant[work->WS[j]] = 0;
        }
        daqp_deactivate_constraints(work);
    }
}

// Whether the QP solution in work->x violates a hard constraint of work->qp by
// more than primal_tol (constraints that the LDP ignores are skipped)
int daqp_violates_hard(DAQPWorkspace *work){
    int i, j;
    const DAQPProblem* qp = work->qp;
    const c_float tol = work->settings->primal_tol;
    for(i = 0; i < work->m; i++){
        if(DAQP_IS_SOFT(i) || (DAQP_IS_IMMUTABLE(i) && !DAQP_IS_ACTIVE(i))) continue;
        c_float val = 0;
        if(i < work->ms) val = work->x[i];
        else{
            const c_float* a = qp->A+(size_t)(i-work->ms)*work->n;
            for(j = 0; j < work->n; j++) val += a[j]*work->x[j];
        }
        if(val > qp->bupper[i]+tol || val < qp->blower[i]-tol) return 1;
    }
    return 0;
}

/* Profiling */
#ifdef PROFILING
#ifdef _WIN32
void tic(DAQPtimer *timer){
    QueryPerformanceCounter(&(timer->start));
}
void toc(DAQPtimer *timer){
    QueryPerformanceCounter(&(timer->stop));
}
double get_time(DAQPtimer *timer){
    LARGE_INTEGER f;
    QueryPerformanceFrequency(&f);
    return (double)(timer->stop.QuadPart - timer->start.QuadPart)/f.QuadPart;
}
#else // not _WIN32 (assume that time.h works)

void tic(DAQPtimer *timer){
    clock_gettime(CLOCK_MONOTONIC, &(timer->start));
}
void toc(DAQPtimer *timer){
    clock_gettime(CLOCK_MONOTONIC, &(timer->stop));
}

double get_time(DAQPtimer *timer){
    struct timespec diff;
    if ((timer->stop.tv_nsec - timer->start.tv_nsec) < 0) {
        diff.tv_sec  = timer->stop.tv_sec - timer->start.tv_sec - 1;
        diff.tv_nsec = 1000000000L + timer->stop.tv_nsec - timer->start.tv_nsec;
    } else {
        diff.tv_sec  = timer->stop.tv_sec - timer->start.tv_sec;
        diff.tv_nsec = timer->stop.tv_nsec - timer->start.tv_nsec;
    }
    return (double)diff.tv_sec + (double )diff.tv_nsec / 1e9;
}
#endif // _WIN32
#endif // PROFILING

/* Tracing */
#ifdef DAQP_TRACE
#include <stdarg.h>
// Print an event within an iteration
void daqp_trace(const char *format, ...){
    va_list args;
    fprintf(stderr, "         ");
    va_start(args, format);
    vfprintf(stderr, format, args);
    va_end(args);
    fputc('\n', stderr);
}

void daqp_trace_begin(const DAQPWorkspace *work){
    const DAQPSettings *s = work->settings;
    fprintf(stderr, "[daqp %p] begin n=%d m=%d outer=%d primal_tol=%.1e dual_tol=%.1e progress_tol=%.1e cycle_tol=%d\n",
            (const void*)work, work->n, work->m, work->outer_iter,
            (double)s->primal_tol, (double)s->dual_tol, (double)s->progress_tol, s->cycle_tol);
}

// E: held as an equality. A binary fixed by B&B keeps its side, which gives its value
static char daqp_trace_side(const DAQPWorkspace *work, int id){
    if(DAQP_IS_IMMUTABLE(id) && !DAQP_IS_BINARY(id)) return 'E';
    return DAQP_IS_LOWER(id) ? 'L' : 'U';
}

// Print the working set at the start of an iteration, as index:side(multiplier)
void daqp_trace_iter(const DAQPWorkspace *work, int iter){
    int i;
    c_float min_D = DAQP_INF;
    for(i = 0; i < work->n_active; i++)
        if(work->D[i] < min_D) min_D = work->D[i];
    fprintf(stderr, "%6d   active=%d", iter, work->n_active);
    if(work->n_active > 0) fprintf(stderr, " min_D=%.1e%s", (double)min_D,
            work->sing_ind != DAQP_EMPTY_IND ? " (singular)" : "");
    fprintf(stderr, " ws={");
    for(i = 0; i < work->n_active; i++)
        fprintf(stderr, "%s%d:%c(%.2e)", i > 0 ? ", " : "", work->WS[i],
                daqp_trace_side(work, work->WS[i]), (double)work->lam[i]);
    fprintf(stderr, "}\n");
}

void daqp_trace_end(const DAQPWorkspace *work, int iter, int exitflag){
    fprintf(stderr, "[daqp %p] end iter=%d exitflag=%d active=%d\n",
            (const void*)work, iter, exitflag, work->n_active);
}
#endif // DAQP_TRACE
