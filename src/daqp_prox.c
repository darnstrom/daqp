#include "daqp_prox.h"
#include "bnb.h"
#include "auxiliary.h"
#include "utils.h"
#include <math.h>

// Delay the extra projection work until ordinary proximal steps are slow.
#define DAQP_PROX_FACE_START 16
#define DAQP_PROX_FACE_STEPS 3
// Lower eps (by 10, down to DAQP_PROX_EPS_MIN*max H_ii) if the proximal step has not
// halved during the last DAQP_PROX_STALL_ITERS outer iterations on an unchanged working set
#define DAQP_PROX_STALL_ITERS 20
#define DAQP_PROX_EPS_MIN 1e-9
// An LP is solved again with this primal_tol if its solution is violated by more than 10 times this (see daqp_prox)
#define DAQP_PROX_RETRY_TOL(tol) (10*(tol) > 1e-8 ? 10*(tol) : 1e-8)

static int prox_project_step(DAQPWorkspace* work, c_float eps);
static int prox_step(DAQPWorkspace* work, c_float* s_prev, c_float eps, int projected);
static void prox_rescale(DAQPWorkspace* work, c_float eps, c_float eps_new, int weigh);
static int prox_is_infeasible(const DAQPWorkspace* work);
static int prox_solve(DAQPWorkspace* work);
static int prox_is_violated(const DAQPWorkspace* work, c_float tol);

// Solve with the proximal-point method. The working set of an LP can become (almost) dependent when
// primal_tol is close to the rounding errors. The solution can then violate the constraints, although
// the solver reports that it is optimal (or cycles). Such LPs are solved again from scratch,
// with a larger primal_tol, and a solution that is still violated is not reported as optimal
int daqp_prox(DAQPWorkspace *work){
    const int check = work->Mop == NULL && work->Rinv == NULL && work->RinvD == NULL &&
        work->bnb == NULL && work->avi == NULL && !DAQP_IS_HIERARCHICAL(work);
    const c_float primal_tol = work->settings->primal_tol, retry_tol = DAQP_PROX_RETRY_TOL(primal_tol);
    int exitflag = prox_solve(work);
    if(check && (exitflag == DAQP_EXIT_CYCLE || (exitflag > 0 && prox_is_violated(work,10*retry_tol)))){
        int i;
        const int iterations = work->iterations, outer_iter = work->outer_iter;
        for(i = 0; i < work->n; i++) work->x[i] = 0;
        daqp_deactivate_constraints(work);
        daqp_reactivate_constraints(work);
        work->settings->primal_tol = retry_tol;
        exitflag = prox_solve(work);
        work->settings->primal_tol = primal_tol;
        work->iterations += iterations;
        work->outer_iter += outer_iter;
        if(exitflag > 0 && prox_is_violated(work,10*retry_tol)) exitflag = DAQP_EXIT_CYCLE;
    }
    return exitflag;
}

/* --------------------------------------------------------------------------
 * prox_solve  --  outer proximal-point / semi-proximal loop
 *
 * QP problems (Rinv or RinvD is set):
 *   Diagonal Hessians use a semi-proximal method, perturbing only singular
 *   coordinate directions. Dense Hessians use a full proximal shift when
 *   Cholesky detects numerical singularity; selectively shifting failed
 *   pivots is not a reliable nullspace regularization. If H is already
 *   positive definite (n_prox == 0), the inner QP equals the original and
 *   we exit after one solve.
 *
 * LP problems (Rinv == NULL && RinvD == NULL):
 *   Classical regularisation-based smoothing with adaptive eps.
 * --------------------------------------------------------------------------*/
static int prox_solve(DAQPWorkspace *work){
    int i, total_iter = 0;
    c_float s_prev = -1; // Exact step length of the latest prox_step (-1: none)
    int center_relaxed = 0;
    int nx, is_lp;
    const c_float relaxation = 1.5;
    int exitflag = DAQP_EXIT_ITERLIMIT; // If no iteration can be taken
    c_float *swp_ptr;
    c_float max_diff, tol_stat;
    c_float eta = work->settings->eta_prox;
    c_float eps;
    // Implicit M with its own proximal terms (see DAQPMOperator)
    const DAQPMOperator *op = (work->Mop != NULL && work->Mop->prox_center != NULL) ?
        work->Mop : NULL;

    work->outer_iter = 0;

    nx = work->n;
    is_lp = op == NULL && (work->Rinv == NULL && work->RinvD == NULL);
    eps = is_lp ? 1.0 : daqp_get_proximal_regularization(work);

    // For a QP whose Hessian is already positive definite (n_prox == 0),
    // no direction needs a proximal shift.  The inner QP equals the
    // original problem, so one solve gives the exact solution.
    const int all_pd = (!is_lp) && (work->n_prox == 0);

    // eps of semi-proximal directions can be changed cheaply (prox_rescale).
    // A failed inner problem (often due to a small eps) is resolved with eps_max
    const int adaptive = !is_lp && !all_pd && work->avi == NULL &&
        work->prox_mask != NULL && work->n_prox < nx;
    c_float eps_max = eps, eps_min = eps, dx_stall = -1; // eps_min = eps: not lowered
    int rescaled = 0;
    if(adaptive){
        c_float hmax = 0;
        for(i = 0; i < nx; i++){
            c_float hii = work->qp->H[(size_t)i*nx+i];
            if(hii < 0) hii = -hii;
            if(hii > hmax) hmax = hii;
        }
        // Reset an eps that an earlier solve has changed (as in daqp_update_Rinv)
        c_float eps0 = work->settings->eps_prox < 0 ? -work->settings->eps_prox : work->settings->eps_prox;
        if(eps0 < sqrt(work->settings->zero_tol)*hmax) eps0 = sqrt(work->settings->zero_tol)*hmax;
        if(eps > 1.01*eps0 || (work->settings->eps_prox < 0 && eps < 0.99*eps0)){
            prox_rescale(work,eps,eps0,0);
            eps = eps0;
            rescaled = 1;
        }
        eps_max = DAQP_PROX_EPS_MAX*hmax > eps ? DAQP_PROX_EPS_MAX*hmax : eps;
        if(work->settings->eps_prox < 0) eps_min = DAQP_PROX_EPS_MIN*hmax; // Automatic eps
    }

    // A negative eta selects an automatic tolerance. Preserve the established
    // default, but tighten it when the user requests a non-default dual
    // tolerance. Skip this entirely for positive-definite QPs, where no
    // proximal convergence test is needed.
    if(!all_pd && eta < 0.0){
        eta = DAQP_AUTO_ETA_CAP;
        if(work->settings->dual_tol != DAQP_DEFAULT_DUAL_TOL &&
           0.1 * work->settings->dual_tol < eta)
            eta = 0.1 * work->settings->dual_tol;
        // eta bounds the stationarity residual, so make it relative to a
        // large linear cost (which is at most twice the scale of the KKT terms)
        if(op == NULL && work->qp->f != NULL){
            c_float fmax = DAQP_AUTO_ETA_FSCALE;
            for(i = 0; i < nx; i++)
                if(fabs(work->qp->f[i]) > fmax) fmax = fabs(work->qp->f[i]);
            eta *= fmax/DAQP_AUTO_ETA_FSCALE;
        }
    }

    while(total_iter < work->settings->iter_limit){
#ifdef PROFILING
        if(work->timer != NULL){
            toc((DAQPtimer*)work->timer);
            if(get_time((DAQPtimer*)work->timer) > work->settings->time_limit){
                exitflag = DAQP_EXIT_TIMELIMIT;
                break;
            }
        }
#endif
        /* ----------------------------------------------------------------
         * Perturb the problem: form v = R'\(f - eps_mask * x_old)
         * ----------------------------------------------------------------*/
        if(op != NULL)
            op->prox_center(op->data);
        else if(is_lp){
            // No Hessian factor.  Adapt eps heuristically: grow when the
            // inner LP stalls (iterations==1), shrink otherwise to improve
            // accuracy. Keep the deterministic initial value for the first
            // solve; work->iterations has no current-loop value yet.
            if(total_iter > 0)
                eps *= (work->iterations == 1) ? 10.0 : 0.9;
            if(eps > 1e3) eps = 1e3;
            for(i = 0; i < nx; i++)
                work->v[i] = work->qp->f[i]*eps - work->x[i];
        }
        else{
            if(work->prox_mask == NULL || work->n_prox == nx){
                // Dense singular Hessians use a full shift. Avoid a mask
                // load and branch for every component on every outer step.
                if(work->qp->f != NULL)
                    for(i = 0; i < nx; i++)
                        work->v[i] = work->qp->f[i] - eps * work->x[i];
                else
                    for(i = 0; i < nx; i++)
                        work->v[i] = -eps * work->x[i];
            }
            else{
                // Diagonal Hessians can regularize only singular directions.
                if(work->qp->f != NULL)
                    for(i = 0; i < nx; i++)
                        work->v[i] = work->qp->f[i]
                                     - (work->prox_mask[i] ? eps : 0.0) * work->x[i];
                else
                    for(i = 0; i < nx; i++)
                        work->v[i] = -(work->prox_mask[i] ? eps : 0.0)
                                     * work->x[i];
            }
            daqp_update_v(work->v, work);
        }

        if(op == NULL) daqp_update_d(work, work->qp->bupper, work->qp->blower);
        if(rescaled){ // The working set is factored anew after a rescaling
            reset_daqp_workspace(work);
            daqp_activate_constraints(work);
            rescaled = 0;
        }

        // xold <-- x  (pointer swap avoids copying)
        if(op == NULL){
            swp_ptr = work->xold; work->xold = work->x; work->x = swp_ptr;
            work->u = work->x;
        }

        /* ----------------------------------------------------------------
         * Solve the (regularised) least-distance problem
         * ----------------------------------------------------------------*/
        work->outer_iter++;
        exitflag = daqp_ldp(work);

        total_iter += work->iterations;
        if(adaptive && eps < eps_max && total_iter < work->settings->iter_limit &&
                (exitflag == DAQP_EXIT_CYCLE ||
                 (exitflag == DAQP_EXIT_INFEASIBLE && !prox_is_infeasible(work)))){
            prox_rescale(work,eps,eps_max,0);
            eps = eps_max;
            rescaled = 1;
            eps_min = eps_max; // Not lowered again
            s_prev = -1;
            for(i = 0; i < nx; i++) work->x[i] = work->xold[i]; // The center
            continue;
        }
        if(exitflag < 0)
            break;              // Inner solver failed -- propagate error
        if(op != NULL) max_diff = op->prox_primal(op->data);
        else ldp2qp_solution(work); // Recover QP primal from LDP dual

        if(eps == 0) break;     // No regularisation -> single outer step

        /* ----------------------------------------------------------------
         * If H is fully positive definite, the inner QP is the original
         * problem.  The first solve gives the exact solution.
         * ----------------------------------------------------------------*/
        if(all_pd){
            exitflag = DAQP_EXIT_OPTIMAL;
            break;
        }

        /* ----------------------------------------------------------------
         * Convergence check: fixed point  ||x - x_old||_inf < tol_stat.
         *
         * A fixed point is a valid stationarity certificate regardless of
         * how many active-set changes the inner solve needed.  Checking it
         * after every successful solve avoids extra outer iterations and,
         * unlike objective stagnation, cannot label a non-stationary point
         * as optimal.
         * ----------------------------------------------------------------*/
        tol_stat = is_lp ? eta*eps : eta/eps;
        if(op != NULL){ // (no acceleration: it needs H and A)
            if(max_diff <= tol_stat){
                exitflag = DAQP_EXIT_OPTIMAL;
                break;
            }
            continue;
        }
        for(i = 0; i < nx; i++){
            max_diff = work->x[i] - work->xold[i];
            if(max_diff > tol_stat || max_diff < -tol_stat) break;
        }
        if(i == nx){
            if(center_relaxed &&
                    total_iter < work->settings->iter_limit){
                center_relaxed = 0;
                continue; // Confirm convergence from the feasible iterate.
            }
            exitflag = DAQP_EXIT_OPTIMAL;
            break;
        }

        // Slow progress: lower eps after this iteration (see DAQP_PROX_STALL_ITERS)
        int stalled = 0;
        if(eps > eps_min && work->outer_iter % DAQP_PROX_STALL_ITERS == 0){
            c_float dx = 0;
            for(i = 0; i < nx; i++){
                max_diff = fabs(work->x[i] - work->xold[i]);
                if(max_diff > dx) dx = max_diff;
            }
            stalled = work->iterations == 1 && dx_stall >= 0 && dx > 0.5*dx_stall;
            dx_stall = dx;
        }

        // Unchanged working set => accelerate by moving the center along the
        // step (relax the step for an AVI). Convergence is confirmed afterwards.
        // After many outer steps, also accelerate small working-set changes,
        // projecting the step onto the new face first.
        center_relaxed = 0;
        int projected = 0;
        if(work->iterations != 1){ // The working set has changed
            s_prev = -1;
            projected = !is_lp && work->avi == NULL && work->settings->eps_prox < 0 &&
                work->outer_iter >= DAQP_PROX_FACE_START && work->iterations <= 3 &&
                prox_project_step(work,eps);
        }
        if((work->iterations == 1 || projected) && work->n_active < nx &&
                total_iter < work->settings->iter_limit){
            if(work->avi != NULL){
                for(i = 0; i < nx; i++)
                    work->x[i] = work->xold[i]
                        + relaxation*(work->x[i] - work->xold[i]);
                center_relaxed = 1;
            }
            else{
                const int step_flag = prox_step(work,&s_prev,eps,projected);
                if(step_flag == DAQP_EXIT_UNBOUNDED){
                    exitflag = DAQP_EXIT_UNBOUNDED;
                    break;
                }
                center_relaxed = step_flag;
            }
        }
        if(stalled){
            const c_float eps_new = eps/10 > eps_min ? eps/10 : eps_min;
            prox_rescale(work,eps,eps_new,0);
            eps = eps_new;
            rescaled = 1;
            s_prev = -1;
            dx_stall = -1;
        }
    }

    // Finalize
    if(total_iter >= work->settings->iter_limit) exitflag = DAQP_EXIT_ITERLIMIT;
    work->iterations = total_iter;
    if(op != NULL) return exitflag; // (the operator forms the solution)
    // Refine x (skipped for short solves)
    if(exitflag > 0 && total_iter > DAQP_REFINE_MIN_ITER) daqp_refine_primal(work);
    if(is_lp){
        for(i = 0; i < work->n_active; i++)
            work->lam_star[i] /= eps; // Rescale dual variables
    }
    else{
        /*
         * daqp_extract_result forms 0.5*(fval - ||v||^2). Correct the
         * regularized objective here while the reconstructed eps is local,
         * avoiding a second reconstruction during result extraction.
         */
        c_float prox_norm = 0.0;
        for(i = 0; i < nx; i++){
            if(work->prox_mask == NULL || work->prox_mask[i])
                prox_norm += work->x[i]*work->x[i];
        }
        work->fval += eps*prox_norm;
    }
    return exitflag;
}

/* At the inner optimum, -g = E*(x-xold) + A_W'*lambda (E the proximal shift).
 * The steepest descent direction on the active face, in the metric of H+E, is
 * therefore Rinv*(I-M_W'*(M_W*M_W')^{-1}*M_W)*Rinv'*E*(x-xold). It is stored
 * as x-xold for prox_step (xold is not needed as a center again).
 */
static int prox_project_step(DAQPWorkspace* work, c_float eps){
    int i, j, id;
    const int n = work->n, na = work->n_active;
    c_float *r = work->xold, *saved_v = work->v, sum;
    // Near a vertex, the inner solver resolves the remaining face cheaper
    if(na >= 9*n/10 || work->sing_ind != DAQP_EMPTY_IND || work->qp->H == NULL) return 0;
    for(i = 0; i < na; i++) if(DAQP_IS_SOFT(work->WS[i])) return 0;
    // r = Rinv'*E*(x-xold) (daqp_update_v transforms in place into v)
    for(i = 0; i < n; i++)
        r[i] = (work->prox_mask == NULL || work->prox_mask[i]) ? eps*(work->x[i]-r[i]) : 0;
    work->v = r;
    daqp_update_v(r,work);
    work->v = saved_v;
    // r <-- r - M_W'*(M_W*M_W')^{-1}*M_W*r
    for(i = 0; i < na; i++){
        id = work->WS[i];
        if(id >= work->ms)
            for(j = 0, sum = 0; j < n; j++) sum += work->M[(size_t)(id-work->ms)*n+j]*r[j];
        else if(work->Rinv != NULL)
            for(j = id, sum = 0; j < n; j++) sum += work->Rinv[DAQP_R_OFFSET(id,n)+j]*r[j];
        else sum = r[id];
        work->xldl[i] = sum;
    }
    daqp_solve_working_set(work);
    daqp_sub_working_set_rows(work,work->xldl,r);
    daqp_apply_Rinv(work,r);
    for(i = 0; i < n; i++) work->xold[i] = work->x[i]-r[i];
    work->reuse_ind = 0;
    return 1;
}

// Step length -g'd/d'Hd that minimizes the objective along d = x-x_old (d in
// xldl). Returns DAQP_INF if d has no curvature, -1 if d is not a descent direction
static c_float prox_curvature_step(DAQPWorkspace* work){
    int i, j;
    const int n = work->n;
    const DAQPProblem* qp = work->qp;
    // Scratch (reuse_ind is reset by the next daqp_update_d)
    c_float *d = work->xldl, *hd = work->zldl;
    c_float gd = 0, dhd = 0, dd = 0, hmax = 0;

    for(i = 0; i < n; i++) d[i] = work->x[i] - work->xold[i];
    if(qp->f != NULL) for(i = 0; i < n; i++) gd += qp->f[i]*d[i];
    if(qp->H != NULL){
        for(i = 0; i < n; i++){
            const c_float* Hi = qp->H+(size_t)i*n;
            const c_float hii = Hi[i] < 0 ? -Hi[i] : Hi[i];
            c_float sum = 0;
            for(j = 0; j < n; j++) sum += Hi[j]*d[j];
            hd[i] = sum;
            if(hii > hmax) hmax = hii;
        }
        for(i = 0; i < n; i++){
            gd += work->x[i]*hd[i];
            dhd += d[i]*hd[i];
            dd += d[i]*d[i];
        }
    }
    if(gd >= 0) return -1;
    return (dhd > work->settings->zero_tol*hmax*dd) ? -gd/dhd : DAQP_INF;
}

// First inactive constraint that blocks x + s*(x-x_old) for s < *s (*s is
// shortened to the blocking step, *lower marks a lower bound)
static int prox_blocking_constraint(DAQPWorkspace* work, c_float* s, int* lower){
    int i, j, ind = DAQP_EMPTY_IND;
    const int n = work->n, m = work->m, ms = work->ms;
    const DAQPProblem* qp = work->qp;
    c_float ad, ax, sb;
    for(i = 0; i < m; i++){
        if(work->sense[i] & (DAQP_ACTIVE + DAQP_IMMUTABLE + DAQP_SET_ASIDE)) continue;
        if(i < ms){ ax = work->x[i]; ad = ax - work->xold[i]; }
        else{
            const c_float* a = qp->A+(size_t)(i-ms)*n;
            for(j = 0, ad = 0, ax = 0; j < n; j++){
                ax += a[j]*work->x[j];
                ad += a[j]*(work->x[j] - work->xold[j]);
            }
        }
        if(ad > 0 && qp->bupper[i] < DAQP_INF) sb = (qp->bupper[i]-ax)/ad;
        else if(ad < 0 && qp->blower[i] > -DAQP_INF) sb = (qp->blower[i]-ax)/ad;
        else continue;
        if(sb < *s){
            *s = sb;
            *lower = ad < 0;
            ind = i;
        }
    }
    return ind;
}

/* --------------------------------------------------------------------------
 * prox_step  --  step along the latest proximal step d = x - x_old
 *
 * With an unchanged working set, the proximal iterates converge slowly along
 * d. x is therefore moved to the minimizer along d, or to the first blocking
 * constraint, which is added to the working set (dependent ones are set aside).
 *
 * Returns 1 if x was moved, 0 otherwise, and DAQP_EXIT_UNBOUNDED for an
 * unblocked descent direction without curvature.
 * --------------------------------------------------------------------------*/
static int prox_step(DAQPWorkspace* work, c_float* s_prev, c_float eps, int projected){
    int i, k, ind, lower = 0, moved = 0, blocked = 0, skipped = 0, first = 1, n_projections = 0;
    c_float s;
    while((s = prox_curvature_step(work)) >= 0){
        const int null_direction = s >= DAQP_INF;
        const c_float* d = work->xldl;
        if(first){ // Lagged (Barzilai-Borwein) step length
            const c_float s_exact = s;
            if(s_exact < DAQP_INF && *s_prev >= 0)
                s = (*s_prev < 2*s_exact) ? *s_prev : 2*s_exact;
            *s_prev = (s_exact < DAQP_INF) ? s_exact : -1;
            first = 0;
        }
        ind = prox_blocking_constraint(work,&s,&lower);
        // Roundoff in a projected direction is amplified by a long step.
        // Keep the inner iterate if the step would leave the active face.
        if(projected && s > 0 && s < DAQP_INF){
            for(i = 0; i < work->n_active; i++){
                const int id = work->WS[i];
                c_float ad = 0;
                if(id < work->ms) ad = d[id];
                else for(k = 0; k < work->n; k++)
                    ad += work->qp->A[(size_t)(id-work->ms)*work->n+k]*d[k];
                if(fabs(s*ad) > work->settings->primal_tol) break;
            }
            if(i < work->n_active) break;
        }
        if(ind == DAQP_EMPTY_IND){
            if(s < DAQP_INF){ // The minimizer along d
                for(k = 0; k < work->n; k++) work->x[k] += s*d[k];
                moved = 1;
            }
            // Dependent blocking constraints only block d through roundoff
            else if(!blocked)
                return DAQP_EXIT_UNBOUNDED;
            break;
        }
        *s_prev = -1; // Blocked: the working set changes
        // Advance to the blocking constraint and activate it (no step back if
        // it is already violated)
        if(s >= 0) for(k = 0; k < work->n; k++) work->x[k] += s*d[k];
        moved = 1;
        if(lower) DAQP_SET_LOWER(ind);
        else DAQP_SET_UPPER(ind);
        daqp_add_constraint(work, ind, lower ? -1.0 : 1.0);
        if(work->sing_ind == DAQP_EMPTY_IND){
            blocked = 1;
            // Along a null direction of H, continue on the new face
            if(null_direction && work->settings->eps_prox < 0 &&
                    work->outer_iter >= DAQP_PROX_FACE_START &&
                    n_projections++ < DAQP_PROX_FACE_STEPS &&
                    prox_project_step(work,eps)){
                projected = 1;
                continue;
            }
            break;
        }
        // Linearly dependent on the active constraints: set it aside
        work->sense[daqp_drop_singular_last(work)] |= DAQP_SET_ASIDE;
        skipped = 1;
    }
    if(skipped)
        for(i = 0; i < work->m; i++) work->sense[i] &= ~DAQP_SET_ASIDE;
    return moved;
}

// 1/w^2, with w the width of the bounds of x_j (1 if x_j is not bounded)
static c_float prox_weight(const DAQPWorkspace* work, const int j){
    const c_float w = j < work->ms ? work->qp->bupper[j]-work->qp->blower[j] : 0;
    return (w > 0 && w < DAQP_INF) ? 1/(w*w) : 1;
}

// Change eps of the semi-proximal directions to eps_new. The directions are
// decoupled, so only their columns of Rinv and M are scaled (the working set
// has to be refactored afterwards). weigh > 0 (< 0) weights eps_new (eps)
static void prox_rescale(DAQPWorkspace* work, c_float eps, c_float eps_new, int weigh){
    int i, j, disp;
    const int n = work->n, ms = work->ms;
    const int* mask = work->prox_mask;
    const c_float* H = work->qp->H;
    // The scaling of column j of Rinv
#define DAQP_PROX_RATIO(j) sqrt(((H != NULL ? H[(size_t)(j)*n+(j)] : 0)+eps*(weigh < 0 ? prox_weight(work,j) : 1))/\
        ((H != NULL ? H[(size_t)(j)*n+(j)] : 0)+eps_new*(weigh > 0 ? prox_weight(work,j) : 1)))
    for(i = 0; i < n; i++){
        if(!mask[i]) continue;
        const c_float r = DAQP_PROX_RATIO(i);
        if(work->Rinv == NULL){
            work->RinvD[i] *= r;
            if(i < ms) work->scaling[i] /= r;
        }
        else if(i < ms && (work->state & DAQP_STATE_RINV_NORMALIZED))
            work->scaling[i] /= r;
        else
            work->Rinv[DAQP_R_OFFSET(i,n)+i] *= r;
    }
    for(i = ms, disp = 0; i < work->m; i++, disp += n){
        c_float* mi = work->M+disp;
        c_float norm2 = 1, sc;
        for(j = 0; j < n; j++){
            if(!mask[j] || mi[j] == 0) continue;
            const c_float r = DAQP_PROX_RATIO(j);
            norm2 += (r*r-1)*mi[j]*mi[j];
            mi[j] *= r;
        }
        if(norm2 == 1) continue;
        sc = 1/sqrt(norm2);
        for(j = 0; j < n; j++) mi[j] *= sc;
        work->scaling[i] *= sc;
    }
#undef DAQP_PROX_RATIO
}

// Whether the certificate of infeasibility from daqp_ldp (the dependency lam_star
// of a singular working set) is valid and implies a violation above primal_tol.
// In the constraints of the QP, q = S*lam_star gives sum q_i a_i = 0, and hence
// max violation >= (-sum q_i b_i - sum_wrong |q_i| (bu_i-bl_i))/sum |q_i|, where the
// sign of q_i is wrong for a violated b_i (only acceptable for two-sided constraints)
static int prox_is_infeasible(const DAQPWorkspace* work){
    int i, id, lower;
    c_float q, gap = 0, norm = 0, wrong = 0;
    if(work->sing_ind == DAQP_EMPTY_IND) return 0;
    for(i = 0; i < work->n_active; i++){
        id = work->WS[i];
        lower = DAQP_IS_LOWER(id);
        q = work->scaling != NULL ? work->lam_star[i]*work->scaling[id] : work->lam_star[i];
        gap -= q*(lower ? work->qp->blower[id] : work->qp->bupper[id]);
        if(!DAQP_IS_IMMUTABLE(id) && (lower ? q > 0 : q < 0)){
            if(work->qp->bupper[id] < DAQP_INF && work->qp->blower[id] > -DAQP_INF)
                gap -= (q < 0 ? -q : q)*(work->qp->bupper[id]-work->qp->blower[id]);
            else wrong += q < 0 ? -q : q;
        }
        norm += q < 0 ? -q : q;
    }
    return wrong <= 1e-8*norm && gap > work->settings->primal_tol*norm;
}

// Whether x violates a (hard) constraint by more than tol
// (relative to the norm of its row and to its bound)
static int prox_is_violated(const DAQPWorkspace* work, c_float tol){
    int i, j;
    const DAQPProblem* qp = work->qp;
    for(i = 0; i < work->m; i++){
        c_float ax = 0, viol, bound, scale;
        if((work->sense[i] & DAQP_SOFT) || (work->sense[i] & (DAQP_ACTIVE+DAQP_IMMUTABLE)) == DAQP_IMMUTABLE) continue; // (ignored)
        if(i < work->ms) ax = work->x[i];
        else for(j = 0; j < work->n; j++) ax += qp->A[(size_t)(i-work->ms)*work->n+j]*work->x[j];
        bound = ax > qp->bupper[i] ? qp->bupper[i] : qp->blower[i];
        viol = ax > qp->bupper[i] ? ax-bound : bound-ax;
        scale = work->scaling != NULL ? work->scaling[i] : 1;
        if(viol*scale > tol*(1+fabs(bound)*scale)) return 1;
    }
    return 0;
}

// The objective of the solution, as in daqp_extract_result (for a QP, it includes the
// penalties of soft constraints, which an LP does not)
static c_float bnb_prox_objective(const DAQPWorkspace* work, const int is_lp){
    int i;
    c_float J = is_lp ? 0 : work->fval;
    for(i = 0; i < work->n; i++)
        J += is_lp ? work->qp->f[i]*work->x[i] : -work->v[i]*work->v[i];
    return is_lp ? J : 0.5*J;
}

// The objective of the relaxation without the regularization (a lower bound on the objective
// of the problem), or -DAQP_INF if it is not found. The workspace is left as for daqp_bnb_prox
static c_float bnb_prox_relaxation(DAQPWorkspace* work, const int is_lp){
    int i, exitflag;
    DAQPBnB* bnb = work->bnb;
    DAQPProblem* qp = work->qp;
    c_float J = -DAQP_INF, *x = work->x, *xold = work->xold, *u = work->u;
    for(i = 0; is_lp && i < work->m; i++) if(work->sense[i] & DAQP_SOFT) return J; // (see above)
    for(i = 0; i < work->n; i++) bnb->xtmp[i] = x[i]; // An incumbent (see daqp_set_primal_start)
    // A presolved LDP is formed from the presolved copy (see daqp_presolve), whose relaxation
    // is tighter but has the same integer-feasible points (so J is still a lower bound)
    if(work->state & DAQP_STATE_PRESOLVED) work->qp = bnb->ps_qp;
    work->bnb = NULL; // The binaries are relaxed
    exitflag = daqp_prox(work);
    if(exitflag == DAQP_EXIT_OPTIMAL || exitflag == DAQP_EXIT_SOFT_OPTIMAL)
        J = bnb_prox_objective(work,is_lp);
    work->bnb = bnb;
    work->qp = qp;
    work->x = x; work->xold = xold; work->u = u; // (swapped and aliased by daqp_prox)
    for(i = 0; i < work->n; i++) x[i] = bnb->xtmp[i];
    return J;
}

/* BnB for a singular Hessian, regularized by eps_j/2*x_j^2. For decoupled
 * directions, eps_j = eps/w_j^2 (w_j the width of the bounds of x_j), which
 * bounds the suboptimality by n*eps/2 if each box contains 0. An LP is
 * treated as H = 0 (R = I with eps0 = 1) through a temporary diagonal R.
 * The result is reported as inexact if the regularization of the binaries can
 * change which binary values are optimal by more than abs/rel_subopt allows, unless
 * the relaxation (without the regularization) shows that it is optimal. */
int daqp_bnb_prox(DAQPWorkspace* work){
    int i, exitflag;
    const int n = work->n, is_lp = work->Rinv == NULL && work->RinvD == NULL;
    const int weigh = work->Rinv == NULL || work->n_prox < n; // Decoupled
    c_float eps = 0, eps0 = 1;
    const DAQPProblem* pq;
    c_float lb = bnb_prox_relaxation(work,is_lp);

    if(is_lp){
        work->RinvD = work->bnb->RinvD;
        for(i = 0; i < n; i++) work->RinvD[i] = work->prox_mask[i] = 1;
    }
    else eps0 = daqp_get_proximal_regularization(work);
    if(weigh){ // eps relative to the scale of f (LP) or H for x_j/w_j
        for(i = 0; i < n; i++)
            eps = fmax(eps, is_lp ? fabs(work->qp->f[i])/sqrt(prox_weight(work,i)) :
                    fabs(work->qp->H[(size_t)i*n+i])/prox_weight(work,i));
        eps *= sqrt(work->settings->zero_tol);
        if(!(eps > 0) || (!is_lp && eps < eps0)) eps = eps0;
        prox_rescale(work,eps0,eps,1);
        daqp_reactivate_constraints(work);
    }
    else eps = eps0;
    daqp_update_v(work->qp->f,work);
    pq = (work->state & DAQP_STATE_PRESOLVED) ? work->bnb->ps_qp : work->qp; // See daqp_presolve
    daqp_update_d(work,pq->bupper,pq->blower);

    // The regularization is removed from the objective J of rel_subopt (see daqp_bnb)
    for(i = 0; work->bnb->reg != NULL && i < n; i++)
        work->bnb->reg[i] = work->prox_mask[i] ? eps*(weigh ? prox_weight(work,i) : 1) : 0;
    // The search stops when an incumbent is within the allowed suboptimality of lb
    exitflag = daqp_bnb_lb(work,lb);
    if(exitflag > 0){
        work->x = work->u; // u points to the best leaf (x might alias xold)
        ldp2qp_solution(work);
    }
    if(weigh){ // Restore the regularization
        prox_rescale(work,eps,eps0,-1);
        if(is_lp) for(i = 0, work->RinvD = NULL; i < n; i++) work->prox_mask[i] = 0;
        daqp_reactivate_constraints(work);
    }
    for(i = 0; exitflag > 0 && i < n; i++) // Remove the regularization from fval
        if(work->prox_mask[i]) work->fval -= eps*(weigh ? prox_weight(work,i) : 1)*work->x[i]*work->x[i];
    if(exitflag == DAQP_EXIT_OPTIMAL){ // Inexact if the regularization of the binaries can
        c_float B = 0, J, tol;         // bias the choice between them by more than allowed,
        for(i = 0; i < work->bnb->nb; i++){
            const int id = work->bnb->bin_ids[i];
            if(id < work->ms && (is_lp || work->prox_mask[id]))
                B += 0.5*eps*(weigh ? prox_weight(work,id) : 1)*fabs(work->qp->bupper[id]*work->qp->bupper[id]
                        - work->qp->blower[id]*work->qp->blower[id]);
        }
        J = bnb_prox_objective(work,is_lp);   // unless x is within it of the lower bound
        tol = work->settings->abs_subopt + work->settings->rel_subopt*fabs(J);
        // J is only as accurate as the solution (feasible within primal_tol), so it can
        // exceed a tight lb (e.g., after presolve) by more than rounding when tol is 0
        if(B > tol && J-lb > tol + work->settings->primal_tol*(1+fabs(J)))
            exitflag = DAQP_EXIT_OPTIMAL_INEXACT;
    }
    return exitflag;
}
