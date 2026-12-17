#include "api.h"
#include "auxiliary.h"
#include "utils.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>

// Solve problem from a given workspace and measure setup and solve time
void daqp_solve(DAQPResult *res, DAQPWorkspace *work){
    int reduced;
    work->outer_iter = 1;
    work->state &= ~DAQP_STATE_SOLVED;
    // A failed update is redone, and a policy that no longer eliminates takes
    // effect, before the solve
    if(((work->state & DAQP_STATE_UPDATE_FAILED) ||
                (DAQP_IS_REDUCED(work) && work->settings->eq_reduction == DAQP_EQ_REDUCTION_OFF)) &&
            (res->exitflag = daqp_update_ldp(0,work,work->qp)) < 0)
        return;
    // Solve the reduced problem if the equalities are eliminated (unless the
    // latest update found its right-hand side to be infeasible)
    if(DAQP_IS_REDUCED(work) && work->eq->error < 0){
        res->exitflag = work->eq->error;
        return;
    }
    reduced = daqp_eq_install(work);
    if(!daqp_check_slack_groups(work)){
        res->exitflag = DAQP_EXIT_UNSUPPORTED;
        if(reduced) daqp_eq_restore(work);
        return;
    }
#ifdef PROFILING
    DAQPtimer timer;
    tic(&timer);
    if(work->settings->time_limit > 0)  work->timer = &timer;
#endif
    if(!(work->state & DAQP_STATE_UNCONSTRAINED)){
        // Select algorithm
        if(work->n_prox==0){
            if(work->avi == NULL || work->avi->is_symmetric){
                if(work->bnb != NULL)
                    res->exitflag = daqp_bnb(work);
                else if(DAQP_IS_HIERARCHICAL(work))
                    res->exitflag = daqp_hiqp(work,res->lam);
                else
                    res->exitflag = daqp_ldp(work);
                if(res->exitflag > 0){
                    ldp2qp_solution(work); // Retrieve qp solution
                    // Refine x (if it might be inaccurate)
                    if(work->bnb == NULL && !DAQP_IS_HIERARCHICAL(work)){
                        daqp_refine_primal(work);
                        // Constraints were only added above the rounding level
                        if((work->state & DAQP_STATE_NOISE_FLOOR) && daqp_violates_hard(work))
                            res->exitflag = DAQP_EXIT_OPTIMAL_INEXACT;
                    }
                }
            }
            else{ //AVI
                res->exitflag = daqp_solve_avi(work);
            }
        }
        else{//Prox
            if(work->bnb != NULL)
                res->exitflag = work->avi == NULL ? daqp_bnb_prox(work) : DAQP_EXIT_NONCONVEX;
            else
                res->exitflag = daqp_prox(work);
        }
    }
    else{// Unconstrained optimum
        work->iterations = 1;
        work->fval = 0;
        work->soft_slack = 0;
        res->exitflag = DAQP_EXIT_OPTIMAL;
    }
#ifdef PROFILING
    work->timer = NULL;
    toc(&timer);
#endif

    // Package result
    daqp_extract_result(res,work);
    if(reduced){
        daqp_eq_expand(res,work);
        daqp_eq_restore(work);
    }
    else if(res->exitflag > 0) work->state |= DAQP_STATE_SOLVED;
    // Add time to result
#ifdef PROFILING
    res->solve_time = get_time(&timer);
#else
    res->solve_time = 0;
#endif
}

// Derivative of the working set's KKT system with the Hessian of the LDP (H, or H + E after proximal-point iterations)
static void daqp_sensitivity_ws(DAQPWorkspace *work, const c_float *df, const c_float *dbu, const c_float *dbl,
        c_float *dx, c_float *dlam){
    int i, j;
    const int n = work->n;
    if(dlam != NULL) for(i = 0; i < work->m; i++) dlam[i] = 0;
    if(work->state & DAQP_STATE_CHOLESKY_PENDING){ // (unconstrained, Rinv not formed) dx = -H\df
        daqp_cholesky_solve(work,df,work->zldl,dx);
        return;
    }
    // v = R'\df (in dx) and the right-hand side -d_W, d = S*db + M*v
    if(df != NULL) daqp_form_v(work,df,dx);
    else for(j = 0; j < n; j++) dx[j] = 0;
    for(i = 0; i < work->n_active; i++){
        const int id = work->WS[i];
        const c_float *db = DAQP_IS_LOWER(id) ? dbl : dbu;
        c_float d = db != NULL ? db[id] : 0;
        if(work->scaling != NULL) d *= work->scaling[id];
        work->xldl[i] = -(d + daqp_row_dot(work,id,dx));
    }
    // lam_W = (L D L')\(-d_W) (in xldl), u = -M_W'*lam_W (in zldl), dx = Rinv*(u-v)
    daqp_solve_working_set(work);
    for(j = 0; j < n; j++) work->zldl[j] = 0;
    daqp_sub_working_set_rows(work,work->xldl,work->zldl);
    work->reuse_ind = 0; // (xldl and zldl used as scratch)
    for(j = 0; j < n; j++) dx[j] = work->zldl[j]-dx[j];
    daqp_apply_Rinv(work,dx);
    for(i = 0; dlam != NULL && i < work->n_active; i++){
        const int id = work->WS[i];
        dlam[id] = work->xldl[i]*(work->scaling != NULL ? work->scaling[id] : 1);
    }
}

// Refinement after proximal-point iterations: iteration limit and relative tolerance
#define DAQP_SENS_PROX_ITER 100
#define DAQP_SENS_PROX_TOL 1e-10

// Derivative (dx, dlam) of the latest solution for the perturbation (df, dbu, dbl) of (f, bupper, blower) (NULL: zero)
int daqp_sensitivity(DAQPWorkspace *work, const c_float *df, const c_float *dbu, const c_float *dbl,
        c_float *dx, c_float *dlam){
    int i, k;
    const int n = work->n;
    c_float eps, *dfk = work->xold, diff, nrm;
    if(!(work->state & DAQP_STATE_SOLVED) || work->sing_ind != DAQP_EMPTY_IND) return 0;
    if(work->bnb != NULL || work->avi != NULL || DAQP_IS_HIERARCHICAL(work)) return 0;
    if((work->state & DAQP_STATE_RINV_NORMALIZED) && work->scaling == NULL) return 0; // (generated workspace)
    for(i = 0; i < work->n_active; i++) if(work->WS[i] >= work->m) return 0; // (shared slacks, w > 0)
    if(work->n_prox == 0){
        daqp_sensitivity_ws(work,df,dbu,dbl,dx,dlam);
        return 1;
    }
    // Solved with H + E (proximal-point iterations): the derivative for H is the fixed point of dx <-- sens(df - E dx)
    if(dfk == NULL) return 0;
    const int is_lp = work->Rinv == NULL && work->RinvD == NULL;
    const int *mask = is_lp ? NULL : work->prox_mask;
    // (an LP scales the weights of soft constraints by eps)
    for(i = 0; is_lp && i < work->n_active; i++)
        if(DAQP_IS_SOFT(work->WS[i]) && DAQP_IS_SLACK_FREE(work->WS[i])) return 0;
    eps = is_lp ? 1 : daqp_get_proximal_regularization(work);
    for(i = 0; i < n; i++) dfk[i] = df != NULL ? df[i] : 0;
    for(k = 0; k < DAQP_SENS_PROX_ITER; k++){
        daqp_sensitivity_ws(work,dfk,dbu,dbl,dx,dlam);
        for(i = 0, diff = 0, nrm = 1; i < n; i++){
            if(mask != NULL && !mask[i]) continue;
            const c_float dxold = ((df != NULL ? df[i] : 0) - dfk[i])/eps;
            if(fabs(dx[i]-dxold) > diff) diff = fabs(dx[i]-dxold);
            if(fabs(dx[i]) > nrm) nrm = fabs(dx[i]);
            dfk[i] = (df != NULL ? df[i] : 0) - eps*dx[i];
        }
        if(k > 0 && diff <= DAQP_SENS_PROX_TOL*nrm) return 1;
    }
    return 0;
}

// Setup and solve problem
void daqp_quadprog(DAQPResult *res, DAQPProblem* qp, DAQPSettings *settings){
    int setup_flag;

    DAQPWorkspace work;
    work.settings = settings;
    // The problem is solved once, so automatic equality reduction applies
    setup_flag = setup_daqp_main(qp,&work,&(res->setup_time),
            DAQP_UPDATE_unconstrained | DAQP_UPDATE_eliminate);
    res->exitflag = setup_flag;

    if(setup_flag >= 0){
        daqp_solve(res,&work);
        // Free memory
        if(settings != NULL) work.settings = NULL;
        free_daqp_workspace(&work);
        free_daqp_ldp(&work);
    }
}

void daqp_avi(DAQPResult *res, DAQPProblem* problem, DAQPSettings *settings){
    // Set the flag correctly
    problem->problem_type = 1;
    daqp_quadprog(res,problem,settings);
}

// Setup workspace and transform QP to LDP
int setup_daqp(DAQPProblem* qp, DAQPWorkspace *work, c_float* setup_time){
    return setup_daqp_main(qp,work,setup_time,0);
}

// Internal function for setting workspace and transform QP to LDP
int setup_daqp_main(DAQPProblem* qp, DAQPWorkspace *work, c_float* setup_time, int init_mask){
    int errorflag;
    int own_settings=1;
    (void)setup_time; // avoids warning when compiling without profiling
#ifdef PROFILING
    DAQPtimer timer;
    if(setup_time != NULL){
        *setup_time = 0; // in case setup fails
        tic(&timer);
    }
#endif
    // Check if QP is well-posed
    //validate_QP(qp);

    // Count number of soft/binary constraints
    // (to account for it in allocation)
    int ns = 0, nb = 0;
    int i;
    if(qp->sense != NULL){
        for(i = 0; i < qp->m ; i++){
            if(qp->sense[i] & DAQP_SOFT) ns++;
            if(qp->sense[i] & DAQP_BINARY) nb++;
        }
    }
    // Correct number of soft constraints if several hierarchies
    if(qp->nh > 1){
        ns = 0; // Reset
        int start = 0;
        for(i = 0; i < qp->nh; i++){
            ns = (ns  > qp->break_points[i]-start) ? ns : qp->break_points[i]-start;
            start = qp->break_points[i];
        }
     }

    // Setup workspace
    if(work->settings == NULL)
        allocate_daqp_settings(work);
    else
        own_settings = 0;
    allocate_daqp_workspace(work,qp->n,ns);

    if(qp->problem_type == 1){ // Problem type 1 == AVI
        work->avi= malloc(sizeof(DAQPAVI));
        allocate_daqp_avi(work->avi,qp->n);
    }

    errorflag = setup_daqp_bnb(work, qp->sense, nb, ns, qp->m);
    if(errorflag >= 0) errorflag = setup_daqp_ldp(work,qp,init_mask);
    if(errorflag < 0){
        if(own_settings==0) work->settings = NULL;
        free_daqp_workspace(work);
        return errorflag;
    }

#ifdef PROFILING
    if(setup_time != NULL){
        toc(&timer);
        *setup_time = get_time(&timer);
    }
#endif
    return 1;
}

//  Setup LDP from QP
int setup_daqp_ldp(DAQPWorkspace *work, DAQPProblem *qp, const int init_mask){
    // Always update M, d and sense
    int update_mask =
        init_mask | DAQP_UPDATE_M | DAQP_UPDATE_d | DAQP_UPDATE_sense;
    int error_flag;
    int alloc_R=0, alloc_v=0;


    // Only allocate Rinv if H is not NULL
    if(qp->H!=NULL){
        alloc_R = 1;
        update_mask |= DAQP_UPDATE_Rinv;
    }
    // Only allocate v if f is not NULL (QP linear term or LP objective).
    if(qp->f!=NULL){
        alloc_v = 1;
        update_mask |= DAQP_UPDATE_v;
    }

    // For LPs (no Hessian), mark all directions as needing proximal regularisation.
    // This lets daqp_solve dispatch to daqp_prox based on n_prox rather than eps_prox.
    if(qp->H == NULL && qp->f!=NULL)
        work->n_prox = work->n;

    // Allocate memory for LDP
    allocate_daqp_ldp(work, qp->n, qp->m, qp->ms, alloc_R, alloc_v);

    // Update hierarchy if hqp
    if(qp->nh > 1) update_mask |= DAQP_UPDATE_hierarchy;

    // Form LDP
    error_flag = daqp_update_ldp(update_mask, work, qp);
    if(error_flag<0){
        free_daqp_ldp(work);
        return error_flag;
    }

    /*
     * A singular quadratic needs v for the proximal linear term even when
     * the original problem has no f. Allocate it only after factorization
     * has identified that need, keeping the positive-definite path unchanged.
     */
    if(work->n_prox > 0 && work->v == NULL && qp->H != NULL)
        work->v = calloc(work->n, sizeof(c_float));

    return 1;
}


void setup_daqp_hiqp(DAQPWorkspace* work, const int* break_points, int nh){
    if(nh > 1) daqp_set_hierarchy(work,break_points,nh);
}

// Memory for branch and bound: from the given block, or allocated if there is none
static void* bnb_take(char** mem, const size_t bytes){
    void* p = *mem;
    if(p == NULL) return malloc(bytes);
    *mem += bytes;
    return p;
}
size_t daqp_bnb_memsize(int n, int nb, int ns, int m){
    if(nb == 0) return 0;
    return sizeof(DAQPBnB) + (nb+1)*sizeof(DAQPNode) + (3*(size_t)n+m)*sizeof(c_float)
        + ((size_t)(n+ns+1)*(nb+2) + 2*nb+1 + m)*sizeof(int);
}
int setup_daqp_bnb_mem(DAQPWorkspace* work, const int* sense, int nb, int ns, int m, void* mem){
    char* p = mem;
    int i, nadded;
    if(nb > work->n) return DAQP_EXIT_OVERDETERMINED_INITIAL;
    if((work->bnb == NULL) && (nb >0)){
        // (the integers last, which keeps all arrays in a given block aligned)
        work->bnb= bnb_take(&p, sizeof(DAQPBnB));
        work->bnb->tree= bnb_take(&p, (nb+1)*sizeof(DAQPNode));
        work->bnb->RinvD= bnb_take(&p, work->n*sizeof(c_float));
        work->bnb->reg= bnb_take(&p, work->n*sizeof(c_float));
        work->bnb->xtmp= bnb_take(&p, work->n*sizeof(c_float));
        work->bnb->lam= bnb_take(&p, m*sizeof(c_float));
        work->bnb->tree_WS= bnb_take(&p, (work->n+ns+1)*(nb+1)*sizeof(int));
        work->bnb->root_WS= bnb_take(&p, (work->n+ns+1)*sizeof(int));
        work->bnb->bin_ids = bnb_take(&p, nb*sizeof(int));
        work->bnb->fixed_ids= bnb_take(&p, (nb+1)*sizeof(int));
        work->bnb->mark = bnb_take(&p, m*sizeof(int));
        memset(work->bnb->mark, 0, m*sizeof(int));
        work->bnb->ps_qp = NULL; // Allocated by the first presolve

        work->bnb->nb = nb;
        work->bnb->n_nodes = 0;
        work->bnb->nWS= 0;
        work->bnb->n_root_WS= 0;
        // Detect which constraints are binary
        for(i = 0, nadded = 0; nadded < nb; i++){
            if(sense[i] & DAQP_BINARY)
                work->bnb->bin_ids[nadded++] = i;
        }
    }
    return 1;
}
int setup_daqp_bnb(DAQPWorkspace* work, const int* sense, int nb, int ns, int m){
    return setup_daqp_bnb_mem(work, sense, nb, ns, m, NULL);
}

// Free data for LDP
void free_daqp_ldp(DAQPWorkspace *work){
    if(work->sense==NULL) return; // Already freed
    free_daqp_eq(work); // Restores the full LDP before it is freed
    free(work->sense);
    free(work->Rinv);
    free(work->RinvD);
    free(work->v);
    if(work->scaling != NULL){
        free(work->scaling);
        free(work->M);
        free(work->Mu);
        free(work->dupper);
        free(work->dlower);
    }

#ifdef DAQP_SOFT_WEIGHTS
    free(work->rho_ls); // Single block for all the weights
#endif
    work->rho_ls = NULL;
    work->rho_us = NULL;
    work->w_ls = NULL;
    work->w_us = NULL;
    free(work->slack_group); // Single block for the groups and their scratch
    work->slack_group = NULL;
    work->slack_z = NULL;
    work->slack_w = NULL;
    work->slack_mark = NULL;
    work->slack_cnt = NULL;
    work->n_slack_groups = 0;
    work->slack_rows = 0;

    work->sense = NULL;
}

void allocate_daqp_settings(DAQPWorkspace *work){
    if(work->settings == NULL){
        work->settings = malloc(sizeof(DAQPSettings));
        daqp_default_settings(work->settings);
    }
}

void free_daqp_bnb(DAQPWorkspace* work){
    if(work->bnb != NULL){
        free(work->bnb->bin_ids);
        free(work->bnb->tree);
        free(work->bnb->tree_WS);
        free(work->bnb->fixed_ids);
        free(work->bnb->root_WS);
        free(work->bnb->RinvD);
        free(work->bnb->reg);
        free(work->bnb->xtmp);
        free(work->bnb->ps_qp);
        free(work->bnb->mark);
        free(work->bnb->lam);
        free(work->bnb);
        work->bnb = NULL;
    }
}

// Allocate memory for iterates
void allocate_daqp_workspace(DAQPWorkspace *work, int n, int ns){
    const int nt = n + ns; //To account for soft_constraints
    work->lam = malloc((nt+1)*sizeof(c_float));
    work->lam_star = malloc((nt+1)*sizeof(c_float));

    work->WS= malloc((nt+1)*sizeof(int));

    work->D= malloc((nt+1)*sizeof(c_float));
    work->xldl= malloc((nt+1)*sizeof(c_float));
    work->zldl= malloc((nt+1)*sizeof(c_float));
    work->L= malloc(((nt+1)*(nt+2)/2)*sizeof(c_float));

    work->u= calloc(n,sizeof(c_float)); // calloc -> uninitialized itearte is 0
    work->xold= malloc(n*sizeof(c_float));
    work->prox_mask = calloc(n, sizeof(int)); // all zeros initially

    work->rho_ls= NULL;
    work->rho_us= NULL;
    work->w_ls= NULL;
    work->w_us= NULL;

    init_daqp_workspace(work, n);
    work->ws_max = nt+1;
}

// Initialize a workspace whose arrays are already set (the iterate x is u)
void init_daqp_workspace(DAQPWorkspace *work, int n){
    work->n = n;
    work->Rinv = NULL;
    work->RinvD = NULL;
    work->v = NULL;
    work->scaling = NULL;
    work->Mu = NULL;
    work->x = work->u;
    work->n_prox = 0;
    work->state = 0;
    work->soft_slack = 0;
    work->fval_offset = 0;
    work->bnb = NULL;
    work->outer_iter = 1;
    work->hierarchy = NULL;
    work->avi = NULL;
    work->eq = NULL;
    work->timer = NULL;
    work->Mop = NULL;
    work->slack_group = NULL;
    work->slack_z = NULL;
    work->slack_w = NULL;
    work->slack_mark = NULL;
    work->slack_cnt = NULL;
    work->n_slack_groups = 0;
    work->slack_rows = 0;
    work->ws_max = 0;

    reset_daqp_workspace(work);
}

void allocate_daqp_ldp(DAQPWorkspace *work, int n, int m, int ms, int alloc_R, int alloc_v){
    int i;
    // Always allocate scaling, M ,dupper, dlower,sense
    work->scaling= malloc(m*sizeof(c_float));
    for(i =0; i < ms; i++) work->scaling[i] =1;
    work->M = malloc(n*(m-ms)*sizeof(c_float));
    work->Mu = m > ms ? malloc((m-ms)*sizeof(c_float)) : NULL;
    work->dupper = malloc(m*sizeof(c_float));
    work->dlower = malloc(m*sizeof(c_float));
    work->sense = malloc(m*sizeof(int));

    // Allocate memory for Rinv
    work->Rinv = (alloc_R == 1) ? malloc(((n+1)*n/2)*sizeof(c_float)) : NULL;
    // Allocate memory for v
    work->v = (alloc_v == 1) ? malloc(n*sizeof(c_float)) :  NULL;

}

// Weights of the soft constraints, in one block (zero selects the default).
// They are only allocated on request, so that a solve that uses the uniform
// weights in settings neither spends the memory nor reads the arrays.
int daqp_allocate_soft_weights(DAQPWorkspace *work){
#ifdef DAQP_SOFT_WEIGHTS
    if(work->rho_ls != NULL) return 1; // Already allocated
    // The weights are indexed by the original problem (also if its equality
    // constraints are eliminated). An interface may set work->m to allocate
    // for a later, larger problem.
    const int m = work->m;
    if(m == 0) return 0;
    work->rho_ls = calloc(4*m,sizeof(c_float));
    if(work->rho_ls == NULL) return 0;
    work->rho_us = work->rho_ls + m;
    work->w_ls = work->rho_ls + 2*m;
    work->w_us = work->rho_ls + 3*m;
    return 1;
#else
    (void)work; return 0; // Built without support for individual weights
#endif
}

// Refresh the cached active set after uniform or individual soft weights change.
void daqp_refresh_soft_weights(DAQPWorkspace *work){
    int i, rebuild = 0;
    // The working set is that of the reduced problem if equalities are eliminated
    const int reduced = daqp_eq_install(work);
    // Only an active soft constraint makes the factorization stale.
    for(i = 0; i < work->n_active; i++)
        if(DAQP_IS_SOFT(work->WS[i])){
            rebuild = 1;
            break;
        }
    // Reset the factorization
    if(rebuild) daqp_reactivate_constraints(work);
    if(reduced) daqp_eq_restore(work);
}

// Set the weights of the soft constraints, one entry per constraint of the
// original problem (NULL leaves that weight untouched). Returns 0 if the
// weights are unavailable, i.e. if the build has no support for them.
int daqp_set_soft_weights(DAQPWorkspace *work, const c_float *rho_l, const c_float *rho_u,
        const c_float *w_l, const c_float *w_u){
    int i;
    if(!daqp_allocate_soft_weights(work)) return 0;
    const int m = work->m;
    for(i = 0; i < m; i++){
        if(rho_l != NULL) work->rho_ls[i] = rho_l[i];
        if(rho_u != NULL) work->rho_us[i] = rho_u[i];
        if(w_l != NULL) work->w_ls[i] = w_l[i];
        if(w_u != NULL) work->w_us[i] = w_u[i];
    }
    daqp_refresh_soft_weights(work);
    return 1;
}

// Room for the rows t_k >= omega_k after the m constraints (in the LDP that is
// installed: rows counts the sides that already have one)
static int daqp_slack_reserve_rows(DAQPWorkspace *work, int *rows){
    int k;
    const int m = work->m, nr = 2*work->n_slack_groups;
    if(*rows >= nr) return 1;
    if(work->scaling == NULL) return 0; // (the arrays are not owned)
    int *sense = realloc(work->sense, (m+nr)*sizeof(int));
    if(sense == NULL) return 0;
    work->sense = sense;
    c_float *du = realloc(work->dupper, (m+nr)*sizeof(c_float));
    if(du == NULL) return 0;
    work->dupper = du;
    c_float *dl = realloc(work->dlower, (m+nr)*sizeof(c_float));
    if(dl == NULL) return 0;
    work->dlower = dl;
    c_float *sc = realloc(work->scaling, (m+nr)*sizeof(c_float));
    if(sc == NULL) return 0;
    work->scaling = sc;
    for(k = *rows; k < nr; k++){ // -t_k <= -omega_k (the shift is applied as for the members)
        work->sense[m+k] = DAQP_SOFT;
        work->dupper[m+k] = 0;
        work->dlower[m+k] = -DAQP_INF;
        work->scaling[m+k] = 1;
    }
    *rows = nr;
    return 1;
}

// Room in the working set for the rows t_k >= omega_k
static int daqp_slack_reserve_ws(DAQPWorkspace *work){
    int i, ns = 0;
    for(i = 0; i < work->m; i++) if(work->sense[i] & DAQP_SOFT) ns++;
    const int need = work->n + ns + 2*work->n_slack_groups + 1;
    if(need <= work->ws_max) return 1;
    if(work->ws_max == 0) return 0; // (not owned)
    c_float **f[] = {&work->lam, &work->lam_star, &work->D, &work->xldl, &work->zldl};
    for(i = 0; i < 5; i++){
        c_float *p = realloc(*f[i], need*sizeof(c_float));
        if(p == NULL) return 0;
        *f[i] = p;
    }
    int *ws = realloc(work->WS, need*sizeof(int));
    if(ws == NULL) return 0;
    work->WS = ws;
    c_float *L = realloc(work->L, ((size_t)need*(need+1)/2)*sizeof(c_float));
    if(L == NULL) return 0;
    work->L = L;
    work->ws_max = need;
    return 1;
}

// Whether the shared slacks are supported for the problem in the workspace,
// and the linear weights omega_k of the group sides (equal for all members of
// a side). Not for AVIs, hierarchical or multistage problems, and with linear
// weights not for branch and bound or proximal-point iterations.
int daqp_check_slack_groups(DAQPWorkspace *work){
    int i, side, has_w = 0;
    if(work->slack_group == NULL) return 1;
    if(work->avi != NULL || DAQP_IS_HIERARCHICAL(work) || work->Mop != NULL) return 0;
    for(i = 0; i < 2*work->n_slack_groups; i++) work->slack_w[i] = -1;
    for(i = 0; i < work->m; i++){
        const int g = (work->sense[i] & DAQP_SOFT) ? work->slack_group[i] : -1;
        if(g < 0) continue;
        for(side = 0; side < 2; side++){
            c_float w = 0, rho = 0, omega;
#ifdef DAQP_SOFT_WEIGHTS
            if(work->w_ls != NULL){
                w = side ? work->w_ls[i] : work->w_us[i];
                rho = side ? work->rho_ls[i] : work->rho_us[i];
            }
#endif
            if(w == 0) w = work->settings->w_soft;
            if(rho == 0) rho = work->settings->rho_soft;
            omega = w*sqrt(rho); // (in the normalized formulation too)
            c_float *wk = work->slack_w + 2*g + side;
            if(*wk < 0) *wk = omega;
            else if(fabs(*wk-omega) > 1e-12*(*wk+omega)) return 0; // Unequal linear weights
            if(omega > 0) has_w = 1;
        }
    }
    for(i = 0; i < 2*work->n_slack_groups; i++) if(work->slack_w[i] < 0) work->slack_w[i] = 0;
    if(!has_w) return 1;
    if(work->bnb != NULL || work->n_prox > 0) return 0;
    int *rows = (work->eq != NULL && work->eq->installed) ? &work->eq->rows_r : &work->slack_rows;
    return daqp_slack_reserve_rows(work,rows) && daqp_slack_reserve_ws(work);
}

/*
 * Shared slacks (one entry per constraint of the original problem): the soft
 * constraints with the same group id g >= 0 share their slacks, as in the
 * idxs_rev of acados/HPIPM. A single slack s_u relaxes the upper sides of all
 * of them and s_l the lower sides,
 *     l_i - s_l <= a_i'x <= u_i + s_u,
 * with the penalty w*s + s^2/(2 rho) for each (w, rho: the weights from
 * daqp_set_soft_weights; zero selects settings->w_soft and settings->rho_soft,
 * here in the original units). Members with different weights rho_i are
 * relaxed by sqrt(rho_i/rho)*s, and w*sqrt(rho) has to be equal for all
 * members of a side. Not supported for AVIs, hierarchical or multistage
 * problems, and with w > 0 not for branch and bound or problems that need
 * proximal-point iterations (the solve then returns DAQP_EXIT_UNSUPPORTED).
 * An id of -1 (or groups = NULL, which removes all groups) gives the
 * constraint a slack of its own.
 * Returns 1 if successful, 0 otherwise (a negative id below -1, or no memory).
 */
int daqp_set_slack_groups(DAQPWorkspace *work, const int *groups){
    int i, ng = 0;
    const int m = work->m;
    if(DAQP_IS_REDUCED(work) && work->eq->installed) return 0;
    if(groups != NULL)
        for(i = 0; i < m; i++){
            if(groups[i] < -1) return 0;
            if(groups[i] >= ng) ng = groups[i]+1;
        }
    free(work->slack_group);
    work->slack_group = NULL;
    work->n_slack_groups = 0;
    if(ng > 0){
        // One block: the groups, the marks and counts (2*ng each), then t and omega (2*ng each, aligned)
        const size_t ni = (size_t)m + 4*(size_t)ng;
        const size_t off = (ni*sizeof(int) + sizeof(c_float)-1)/sizeof(c_float);
        c_float *block = malloc((off + 4*(size_t)ng)*sizeof(c_float));
        if(block == NULL) return 0;
        work->slack_group = (int*)block;
        work->slack_mark = work->slack_group + m;
        work->slack_cnt = work->slack_mark + 2*ng;
        work->slack_z = block + off;
        work->slack_w = work->slack_z + 2*ng;
        for(i = 0; i < m; i++) work->slack_group[i] = groups[i];
        for(i = 0; i < 2*ng; i++){
            work->slack_mark[i] = 0; work->slack_cnt[i] = 0;
            work->slack_z[i] = 0; work->slack_w[i] = 0;
        }
        work->n_slack_groups = ng;
    }
    // (rows of a previous, larger number of groups are kept in the arrays)
    if(work->slack_rows > 2*ng) work->slack_rows = 2*ng;
    // The factorization of active soft constraints changes (and the rows
    // t_k >= omega_k leave the working set, see daqp_activate_constraints)
    daqp_refresh_soft_weights(work);
    return 1;
}

void allocate_daqp_avi(DAQPAVI* avi, const int n){
    avi->is_symmetric = 0;
    avi->retry_rho_needed = 0;
    avi->rho = 0.0;


    // Allocate matrices
    avi->Hsym = malloc(n*n*sizeof(c_float));
    avi->Hs_rho = malloc(n*n*sizeof(c_float));
    avi->H_rho = malloc(n*n*sizeof(c_float));
    avi->P_H2= malloc(n*sizeof(int));

    avi->LU_H = malloc(n*n*sizeof(c_float));
    avi->P_H = malloc(n*sizeof(int));

    avi->kkt_buffer = malloc((n*n+2*n)*sizeof(c_float));
    avi->P_S = malloc(n*sizeof(int));
    avi->kkt_WS = malloc(n*sizeof(int));
    avi->kkt_nAS = -1;
    avi->kkt_raw = malloc(n*n*sizeof(c_float));
    avi->kkt_raw_old = malloc(n*n*sizeof(c_float));
    avi->kkt_pos = malloc(n*sizeof(int));
    avi->Hinv_f = malloc(n*sizeof(c_float));
    avi->Hinv_f_valid = 0;

    // (H^{-1}A' is allocated in daqp_avi_reset_kkt_cache)
    avi->HinvAT = NULL;
    avi->HinvAT_valid = NULL;
    avi->HinvAT_m = avi->HinvAT_n = 0;
    avi->Sinv = malloc(n*n*sizeof(c_float));

    // Allocate iterate (maybe reuse from normal workspace...)
    avi->Hx = malloc(n*sizeof(c_float));
    avi->x = malloc(n*sizeof(c_float));
    avi->y = malloc(n*sizeof(c_float));
    avi->xtemp = malloc(n*sizeof(c_float));
    avi->unit = malloc(n*sizeof(c_float));
    avi->lam_buffer = malloc(n*sizeof(c_float));
}


// Free memory for iterates
void free_daqp_workspace(DAQPWorkspace *work){
    if(work->lam != NULL){
        free(work->lam);
        free(work->lam_star);

        free(work->WS);

        free(work->L);
        free(work->D);

        free(work->xldl);
        free(work->zldl);

        free(work->u);

        free(work->xold);

        free(work->prox_mask);

        work->lam = NULL;
    }

    if(work->settings != NULL){
        free(work->settings);
        work->settings = NULL;
    }

    free_daqp_bnb(work);
    free_daqp_avi(work);
    free_daqp_hierarchy(work);
}

void free_daqp_avi(DAQPWorkspace* work){
    if(work->avi != NULL){
        free(work->avi->Hsym);
        free(work->avi->Hs_rho);
        free(work->avi->H_rho);
        free(work->avi->P_H2);

        free(work->avi->LU_H);
        free(work->avi->P_H);

        free(work->avi->kkt_buffer);
        free(work->avi->P_S);
        free(work->avi->kkt_WS);
        free(work->avi->kkt_raw);
        free(work->avi->kkt_raw_old);
        free(work->avi->kkt_pos);
        free(work->avi->Hinv_f);

        free(work->avi->HinvAT);
        free(work->avi->HinvAT_valid);
        free(work->avi->Sinv);

        free(work->avi->Hx);
        free(work->avi->x);
        free(work->avi->y);
        free(work->avi->xtemp);
        free(work->avi->unit);
        free(work->avi->lam_buffer);
        free(work->avi);
        work->avi = NULL;
    }
}


// Extract solution information from workspace
void daqp_extract_result(DAQPResult* res, DAQPWorkspace* work){
    int i;
    // Extract primal solution
    for(i=0;i<work->n;i++) res->x[i] = work->x[i];

    // The dual solution and the objective are only well-defined when a
    // solution has been found (they are left untouched otherwise)
    if(res->exitflag > 0){
        // Extract dual solution for ordinary QPs. Hierarchical QPs populate the
        // output duals in daqp_hiqp(), where they represent the soft-level
        // penalties used by the public interfaces.
        if(res->lam != NULL && !DAQP_IS_HIERARCHICAL(work)){
            for(i=0;i<work->m;i++)
                res->lam[i] = 0;
            for(i=0;i<work->n_active;i++){
                const int id = work->WS[i];
                const c_float lam = work->lam_star[i];
                if(id >= work->m) continue; // A row t_k >= omega_k of a shared slack
                // Report a multiplier of the wrong sign (within dual_tol) as zero
                if(!DAQP_IS_IMMUTABLE(id) && !DAQP_IS_SOFT(id) &&
                        (DAQP_IS_LOWER(id) ? lam > 0 : lam < 0))
                    res->lam[id] = 0;
                else
                    res->lam[id] = lam;
            }
        }

        // Shift back function value
        if(work->v != NULL &&
                (work->avi == NULL || work->avi->is_symmetric) &&
                (work->Rinv != NULL || work->RinvD != NULL)){ // QP or symmetric AVI
            res->fval = work->fval;
            for(i=0;i<work->n;i++) res->fval-=work->v[i]*work->v[i];
            res->fval *=0.5;
        }
        else if(work->qp != NULL && work->qp->f != NULL ){ // LP
            res->fval = 0;
            for(i=0;i<work->n;i++) res->fval+=work->qp->f[i]*work->x[i];
        }
    }

    // info
    res->soft_slack = work->soft_slack;
    res->iter = work->iterations;
    if(work->bnb != NULL)
        res->nodes = work->bnb->nodecount;
    else if(DAQP_IS_HIERARCHICAL(work))
        res->nodes = 1;
    else
        res->nodes = work->outer_iter;
}

void daqp_default_settings(DAQPSettings* settings){
    settings->primal_tol = DAQP_DEFAULT_PRIM_TOL;
    settings->dual_tol = DAQP_DEFAULT_DUAL_TOL;
    settings->zero_tol = DAQP_DEFAULT_ZERO_TOL;
    settings->pivot_tol = DAQP_DEFAULT_PIVOT_TOL;
    settings->progress_tol= DAQP_DEFAULT_PROG_TOL;

    settings->cycle_tol = DAQP_DEFAULT_CYCLE_TOL;
    settings->iter_limit = DAQP_DEFAULT_ITER_LIMIT;
    settings->fval_bound = DAQP_INF;

    settings->eps_prox = DAQP_DEFAULT_EPS_PROX;
    settings->eta_prox = DAQP_DEFAULT_ETA;

    settings->rho_soft = DAQP_DEFAULT_RHO_SOFT;
    settings->w_soft = DAQP_DEFAULT_W_SOFT;

    settings->rel_subopt = DAQP_DEFAULT_REL_SUBOPT;
    settings->abs_subopt = DAQP_DEFAULT_ABS_SUBOPT;

    settings->sing_tol = DAQP_DEFAULT_SING_TOL;
    settings->refactor_tol = DAQP_DEFAULT_REFACTOR_TOL;
    settings->time_limit = 0;
    settings->eq_reduction = DAQP_EQ_REDUCTION_AUTO;
    settings->presolve = 1;
}

/* Remove redundant constraints*/
// Determine reundant constraint of the polyhedron A*x <= b
void daqp_minrep(int* is_redundant, c_float* A, c_float* b, int n, int m, int ms)
{
    int i;
    // Setup workspace
    DAQPWorkspace work;
    work.settings = NULL;
    allocate_daqp_workspace(&work,n,0);
    allocate_daqp_settings(&work);
    work.M = A;
    work.dupper = b;
    work.m = m;
    work.ms = ms;

    work.dlower = malloc(m*sizeof(c_float));
    work.sense = malloc(m*sizeof(int));
    for(i = 0; i<m; i++){
        work.dlower[i] = -DAQP_INF;
        work.sense[i] = 0;
    }


    // Solve minrep
    daqp_minrep_work(is_redundant, &work);
    // free
    free_daqp_workspace(&work);
    free(work.dlower);
    free(work.sense);
}


// Find which constraints the point x first violates
int daqp_first_violating(const c_float* x, const c_float* A, const c_float* bu, const c_float* bl, int n, int m, int ms, c_float tol){
    int i,j,disp;
    c_float Ax;
    for(i=0; i < ms; i++)
        if(x[i] > bu[i]+tol || x[i] < bl[i]-tol) return i;

    for(disp=0; i < m; i++){
        Ax = 0;
        for(j=0;j<n;j++) Ax += A[disp++]*x[j];
        if(Ax > bu[i]+tol || Ax < bl[i]-tol) return i;
    }
    return m; // No constraint is violating
}


// Sets the starting active-set (by modifying sense)
// based on a primal iterate
void daqp_primal_init_active(DAQPProblem* qp, c_float* x){
    int i;
    c_float val, slack; // val = (A*x)_i
    c_float tol= 1e-9;

    // For MIQPs, x is only used as an incumbent (see daqp_set_primal_start)
    for(i=0; i < qp->m; i++)
        if(qp->sense[i] & DAQP_BINARY) return;

    for(i=0; i < qp->m; i++){
        if(qp->sense[i] & DAQP_IMMUTABLE) continue;
        val = (i < qp->ms) ? x[i] : daqp_dot_inline(x,qp->A+(size_t)(i-qp->ms)*qp->n,qp->n);
        slack = val - qp->bupper[i];
        if (slack < tol && slack > -tol){
            qp->sense[i] |= DAQP_ACTIVE;
            qp->sense[i] &= ~DAQP_LOWER;
        }
        else{
            slack = val - qp->blower[i];
            if (slack < tol && slack > -tol){
                qp->sense[i] |= DAQP_ACTIVE+DAQP_LOWER;
            }
        }
    }
}

// Sets the starting active-set (by modifying sense)
// based on a dual iterate
void daqp_dual_init_active(DAQPProblem* qp, c_float* lam){
    int i;
    c_float tol = 1e-12;
    for(i=0; i < qp->m; i++){
        if(qp->sense[i] & DAQP_IMMUTABLE) continue;
        if(lam[i] > tol){
            qp->sense[i] |= DAQP_ACTIVE;
            qp->sense[i] &= ~DAQP_LOWER;
        }
        else if(lam[i] < -tol){
            qp->sense[i] |= DAQP_ACTIVE+DAQP_LOWER;
        }
    }
}

// Set the starting iterate
void daqp_set_primal_start(DAQPWorkspace* work, c_float* x){
    // x is given for the original problem, also if its equalities are eliminated
    const int reduced = daqp_eq_install(work);
    if(!(work->state & DAQP_STATE_UNCONSTRAINED)){
        int i;
        if(reduced) daqp_eq_set_primal_start(work,x);
        else for(i = 0; i < work->n; i++) work->x[i] = x[i];
        if(work->bnb != NULL) work->state |= DAQP_STATE_INCUMBENT;
    }
    if(reduced) daqp_eq_restore(work);
}
