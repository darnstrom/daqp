#include "avi.h"
#include "daqp.h"
#include "utils.h"
#include "auxiliary.h"
#include <math.h>

// Max pivots to repair a working set whose KKT point is not a solution
#ifndef DAQP_AVI_MAX_GROWTH
#define DAQP_AVI_MAX_GROWTH 1e3 // Form S from scratch rather than update Sinv with a pivot this much smaller
#endif
#ifndef DAQP_AVI_MAX_REPAIR
#define DAQP_AVI_MAX_REPAIR 64
#endif

// A cold start from -H^{-1}f is skipped if its constraint violation exceeds this
// times the largest distance from the origin to a constraint
#ifndef DAQP_AVI_COLD_FAR
#define DAQP_AVI_COLD_FAR ((c_float)1.0)
#endif

static const c_float* daqp_avi_hinv_row(DAQPWorkspace* work, const int row);
static c_float daqp_avi_arow_dot(const DAQPWorkspace* work, const int r, const c_float* y);

// The added constraint l is dependent on the working set: a_l = A_W'alpha. Replace it by the
// constraint in W whose multiplier first changes sign along lam_W - t*s_l*alpha (dual simplex
// ratio test). Returns 0 if no constraint in W blocks.
static int daqp_avi_exchange(DAQPWorkspace* work, const int l, const int l_upper){
    DAQPAVI* avi = work->avi;
    const int nAS = work->n_active, n = work->n;
    c_float *u = avi->xtemp, *alpha = avi->Hx, tmin = DAQP_INF;
    int i, j, rm = -1;
    if(avi->kkt_nAS != nAS) return 0;
    for(i = 0; i < nAS; i++) if(avi->kkt_WS[i] != work->WS[i]) return 0;
    const c_float* Yl = daqp_avi_hinv_row(work, l);
    for(i = 0; i < nAS; i++) u[i] = daqp_avi_arow_dot(work, work->WS[i], Yl);
    if(avi->Sinv_valid)
        for(i = 0; i < nAS; i++) for(j = 0, alpha[i] = 0; j < nAS; j++) alpha[i] += avi->Sinv[i*n+j]*u[j];
    else daqp_lu_solve(avi->kkt_buffer, avi->P_S, u, alpha, nAS);
    for(i = 0; i < nAS; i++){
        if(DAQP_IS_IMMUTABLE(work->WS[i])) continue;
        const c_float sgn = DAQP_IS_LOWER(work->WS[i]) ? -1 : 1;
        const c_float rate = (l_upper ? 1 : -1)*sgn*alpha[i]; // decrease of sgn*lam_i per unit t
        if(rate <= 1e-12) continue;
        const c_float t = sgn*work->lam_star[i]/rate;
        if(t < tmin){ tmin = t; rm = i; }
    }
    if(rm < 0) return 0;
    daqp_remove_constraint(work, rm);
    if(l_upper) DAQP_SET_UPPER(l); else DAQP_SET_LOWER(l);
    daqp_add_constraint(work, l, l_upper ? 1.0 : -1.0);
    return work->sing_ind == DAQP_EMPTY_IND;
}

// Pivot on violations of the KKT point from daqp_solve_avi_kkt until it is optimal
static int daqp_avi_repair(DAQPWorkspace* work, const int max_pivots, int* pivots){
    DAQPAVI* avi = work->avi;
    int optimal = daqp_check_optimal_avi(work);
    for(*pivots = 0; !optimal && *pivots < max_pivots && !avi->kkt_inexact;){
        (*pivots)++;
        if(avi->viol < 0) daqp_remove_constraint(work, -avi->viol-1);
        else{
            if(avi->viol & 1) DAQP_SET_UPPER(avi->viol >> 1); else DAQP_SET_LOWER(avi->viol >> 1);
            daqp_add_constraint(work, avi->viol >> 1, (avi->viol & 1) ? 1.0 : -1.0);
        }
        if(work->sing_ind != DAQP_EMPTY_IND){ // Dependent: exchange it with a constraint in W
            if(avi->viol < 0) break; // (daqp_ldp drops the dependent constraint)
            daqp_drop_singular_last(work);
            if(!daqp_avi_exchange(work, avi->viol >> 1, avi->viol & 1)) break;
        }
        daqp_solve_avi_kkt(work);
        optimal = daqp_check_optimal_avi(work);
    }
    return optimal;
}

// Cold start (only equality constraints active): avi->x = -H^{-1}f, subject to the equality
// constraints, unless it is far from the feasible set. Its projection includes the coupling
// (H-H')x/2, which is missing at x = 0 (where the projection can land on a wrong face)
static int daqp_avi_cold_start(DAQPWorkspace* work){
    DAQPAVI* avi = work->avi;
    const int n = work->n;
    int i, j, ok;
    c_float viol = 0, scale = 0;
    if(work->sing_ind != DAQP_EMPTY_IND || work->n_active > n) return 0;
    for(i = 0; i < work->n_active; i++) if(!DAQP_IS_IMMUTABLE(work->WS[i])) return 0;
    if(work->n_active == 0) ok = daqp_avi_unconstrained(work, avi->x);
    else{
        for(i = 0; i < n; i++) avi->x[i] = 0;
        daqp_solve_avi_kkt(work);
        ok = !avi->kkt_inexact;
    }
    for(i = 0; ok && i < n; i++) ok = isfinite(avi->x[i]);
    for(i = 0; ok && i < work->m; i++){
        c_float ax = i < work->ms ? avi->x[i] : 0, nrm = 1;
        const c_float bu = work->qp->bupper[i], bl = work->qp->blower[i];
        if(i >= work->ms){
            const c_float* a = work->qp->A+(size_t)(i-work->ms)*n;
            for(j = 0, ax = 0, nrm = 0; j < n; j++){ ax += a[j]*avi->x[j]; nrm += a[j]*a[j]; }
            if(nrm == 0) continue;
            nrm = sqrt(nrm);
        }
        if(bu < DAQP_INF){
            if(fabs(bu) > scale*nrm) scale = fabs(bu)/nrm;
            if(!DAQP_IS_IMMUTABLE(i) && ax-bu > viol*nrm) viol = (ax-bu)/nrm;
        }
        if(bl > -DAQP_INF){
            if(fabs(bl) > scale*nrm) scale = fabs(bl)/nrm;
            if(!DAQP_IS_IMMUTABLE(i) && bl-ax > viol*nrm) viol = (bl-ax)/nrm;
        }
    }
    return ok && viol <= DAQP_AVI_COLD_FAR*scale + work->settings->primal_tol;
}

// Solve AVI
int daqp_solve_avi(DAQPWorkspace *work) {
    DAQPAVI* avi = work->avi;
    int n = work->n;
    int i,j,k,disp;
    int exitflag = -10;
    c_float val,sum,sum2;
    int tot_iter = 0;
    int counter = 0;
    int terminate_limit = 1;
    int retry_requested = 0;
    c_float minimum_newton_residual = DAQP_INF;
    int keep_x = 0;

    work->outer_iter = 0;
    avi->Hinv_f_valid = 0;

    // Shortcut: return directly if the (warm-started) working set is optimal
    // (not if it has a dependent constraint, which daqp_ldp drops first)
    if(work->sing_ind == DAQP_EMPTY_IND && work->n_active <= n){
        for(i = 0; i < work->n_active; i++) avi->lam_buffer[i] = work->lam_star[i];
        for(i = 0; i < n; i++) avi->x[i] = work->x[i]; // (anchor for a singular H)
        // Otherwise, try to repair a warm-started working set by pivoting on violated constraints
        int pivots, warm = 0;
        for(i = 0; i < work->n_active; i++) warm |= !DAQP_IS_IMMUTABLE(work->WS[i]);
        daqp_solve_avi_kkt(work);
        int optimal = daqp_avi_repair(work, warm ? DAQP_AVI_MAX_REPAIR : 0, &pivots);
        if(optimal){
            for(i = 0; i < n; i++) work->x[i] = avi->x[i];
            work->iterations = 1 + pivots;
            return 1;
        }
        for(i = 0; i < work->n_active; i++) work->lam_star[i] = avi->lam_buffer[i];
        keep_x = warm; // Start DR from the KKT point of the repair (if finite)
        for(i = 0; keep_x && i < n; i++) keep_x = isfinite(avi->x[i]);
    }

    // Initial avi iterate (a cold start restarts at the projection of -H^{-1}f)
    int restart = daqp_avi_cold_start(work);
    if(!restart && !keep_x) for(i=0; i < work->n; i++) work->avi->x[i] = work->x[i];

    // Start the iterations
    // TODO iter_limit should be the for tot_iter...
    for (k = 0; k < work->settings->iter_limit; k++) {
        work->outer_iter++;
        // Compute xtemp = H*x + f - (Hsym + I)x
        for(i=0, disp=0; i < work->n; i++){
            sum = sum2 = 0.0;
            for(j=0; j < work->n; j++) {
                sum += work->qp->H[disp]*avi->x[j];
                sum2 += avi->Hs_rho[disp++]*avi->x[j];
            }
            avi->Hx[i] = sum;
            avi->xtemp[i] = sum + (work->qp->f != NULL ? work->qp->f[i] : 0) - sum2;
        }

        // Update linear term
        daqp_update_v(avi->xtemp,work);
        daqp_update_d(work, work->qp->bupper,work->qp->blower);

        exitflag = daqp_ldp(work);

        if (exitflag < 0) break;
        ldp2qp_solution(work);
        tot_iter += work->iterations;

        if (counter == terminate_limit){ // Check if Newton step made progress
            // Compute ||natural residual||^2
            sum = 0.0;
            for(i=0; i < n; i++){
                val = work->avi->x[i]-work->x[i];
                sum += val*val;
            }
            // If no decrease since last Newton iterate -> revert Newton step
            if(sum >= minimum_newton_residual){ // (>=: a repeated failed step would cycle)
                for(i = 0; i < n; i++) work->avi->x[i] = work->xold[i];
                if(terminate_limit == 30 && avi->retry_rho_needed){
                    retry_requested = 1;
                    break;
                }
                terminate_limit += 5; // Increase terminate limit to give DR more time to converge
                if(terminate_limit > 30) terminate_limit = 30;
                counter = 0;
                continue; // (Hx and y are from the rejected point: redo the step from xold)
            }
            else{
                minimum_newton_residual = sum;
                for(i=0; i < n; i++) avi->y[i]=work->x[i];
            }
            counter = 0;
        }
        else{ // Update y iterate
            for(i=0; i < n; i++) avi->y[i]=work->x[i];
        }

        // AS has not changed -> Check KKT conditions
        if (work->iterations == 1) {
            if (++counter == terminate_limit) {
                for(i=0; i < n; i++) work->xold[i] = work->avi->x[i]; // Store xold in case Newton step fails
                // Find KKT point
                daqp_solve_avi_kkt(work);
                int pivots, optimal = daqp_avi_repair(work, DAQP_AVI_MAX_REPAIR, &pivots);
                tot_iter += pivots;
                if (optimal) {
                    for(i=0; i < n; i++) work->x[i] = work->avi->x[i]; // TODO no need for local x in avi
                    exitflag = 1;
                    break;
                }
                continue;
            }
        }
        else {
            counter = 0;
        }

        if(restart && k == 0){
            for (i = 0; i < n; i++) avi->x[i] = avi->y[i];
            continue;
        }
        if(!avi->H_rho_factored){
            daqp_lu(avi->H_rho, avi->P_H2, n);
            avi->H_rho_factored = 1;
        }
        for (i = 0; i < work->n; i++){
            avi->xtemp[i] = avi->rho*avi->y[i]+avi->Hx[i];
            avi->y[i] -= avi->x[i];
        }
        for (i = 0; i < n; i++) {
            const c_float* Hsym_i = avi->Hsym + i*n;
            for (j = 0, sum = 0.0; j < n; j++) sum += Hsym_i[j]*avi->y[j];
            avi->xtemp[i] += 0.5*sum;
        }
        daqp_lu_solve(avi->H_rho, avi->P_H2, avi->xtemp, avi->x, n);
    }
    if(retry_requested){
        int original_limit = work->settings->iter_limit;
        int previous_outer_iterations = work->outer_iter;
        int retry_flag = daqp_retry_avi_with_reduced_rho(work);
        if(retry_flag < 0) return retry_flag;
        if(retry_flag > 0 && k+1 < original_limit){
            work->settings->iter_limit = original_limit-(k+1);
            retry_flag = daqp_solve_avi(work);
            work->settings->iter_limit = original_limit;
            work->iterations += tot_iter;
            work->outer_iter += previous_outer_iterations;
            return retry_flag;
        }
        work->iterations = tot_iter;
        return DAQP_EXIT_ITERLIMIT;
    }
    if(k==work->settings->iter_limit) exitflag = -4;
    work->iterations = tot_iter;
    return exitflag;
}

// H^{-1}a_i (a_i = e_i for simple bounds), computed when first needed
static const c_float* daqp_avi_hinv_row(DAQPWorkspace* work, const int row){
    DAQPAVI* avi = work->avi;
    const int n = work->n;
    c_float* Yi = avi->HinvAT + (size_t)row*n;
    if(!avi->HinvAT_valid[row]){
        if(row < work->ms){ // Simple bound
            int j;
            for(j = 0; j < n; j++) avi->unit[j] = 0;
            avi->unit[row] = 1.0;
            daqp_lu_solve(avi->LU_H, avi->P_H, avi->unit, Yi, n);
        }
        else
            daqp_lu_solve(avi->LU_H, avi->P_H, work->qp->A + (size_t)(row-work->ms)*n, Yi, n);
        avi->HinvAT_valid[row] = 1;
    }
    return Yi;
}

// a_r' y (a_r = e_r for a simple bound)
static c_float daqp_avi_arow_dot(const DAQPWorkspace* work, const int r, const c_float* y){
    if(r < work->ms) return y[r];
    const c_float* a = work->qp->A + (size_t)(r-work->ms)*work->n;
    c_float sum = 0;
    for(int k = 0; k < work->n; k++) sum += a[k]*y[k];
    return sum;
}

// Update Sinv (and kkt_raw_old) when WS is kkt_WS with one constraint appended or one removed
// (the orders DAQP uses on add/remove). Returns 0 if S must be formed from scratch.
static int daqp_avi_update_Sinv(DAQPWorkspace* work, const int* WS, const int nAS){
    DAQPAVI* avi = work->avi;
    const int n = work->n, old = avi->kkt_nAS;
    c_float *B = avi->Sinv, *R = avi->kkt_raw_old, *u = avi->xtemp, *v = avi->Hx, *p = avi->unit;
    int i, j, r;
    if(old < 0) return 0;
    if(!avi->Sinv_valid){ // Form Sinv from the LU factors of S
        for(j = 0; j < old; j++){
            for(i = 0; i < old; i++) p[i] = (i == j);
            daqp_lu_solve(avi->kkt_buffer, avi->P_S, p, u, old);
            for(i = 0; i < old; i++) B[i*n+j] = u[i];
        }
        avi->Sinv_valid = 1;
    }
    for(r = 0; r < nAS && r < old && WS[r] == avi->kkt_WS[r]; r++);
    if(nAS == old+1 && r == old){ // Append l: bordered inverse
        const int l = WS[old];
        const c_float* Yl = daqp_avi_hinv_row(work, l);
        const c_float sll = daqp_avi_arow_dot(work, l, Yl);
        c_float d = sll, dabs = fabs(sll);
        for(i = 0; i < old; i++){
            u[i] = daqp_avi_arow_dot(work, WS[i], Yl);                       // S[i][l]
            v[i] = daqp_avi_arow_dot(work, l, daqp_avi_hinv_row(work, WS[i])); // S[l][i]
        }
        for(i = 0; i < old; i++) // p = B*u, d = S[l][l] - v'*B*u
            for(j = 0, p[i] = 0; j < old; j++) p[i] += B[i*n+j]*u[j];
        for(i = 0; i < old; i++) d -= v[i]*p[i];
        if(!(fabs(d) > 1e-10*(dabs > 1 ? dabs : 1))) return 0;
        if(dabs > DAQP_AVI_MAX_GROWTH*fabs(d)) return 0; // (the update would amplify errors in Sinv)
        for(j = 0; j < old; j++){ // B[old][:] = -v'*B/d
            c_float q = 0;
            for(i = 0; i < old; i++) q += v[i]*B[i*n+j];
            B[old*n+j] = -q/d;
        }
        for(i = 0; i < old; i++){
            for(j = 0; j < old; j++) B[i*n+j] -= p[i]*B[old*n+j];
            B[i*n+old] = -p[i]/d;
            R[i*n+old] = u[i]; R[old*n+i] = v[i];
        }
        B[old*n+old] = 1/d;
        R[old*n+old] = sll;
        avi->kkt_WS[old] = l;
    }
    else if(nAS == old-1){ // Remove row/column r: Schur complement of the inverse
        for(i = r; i < nAS; i++) if(WS[i] != avi->kkt_WS[i+1]) return 0;
        const c_float brr = B[r*n+r];
        if(!(fabs(brr) > 1e-12)) return 0;
        for(j = 0; j < old; j++){ u[j] = B[r*n+j]; v[j] = B[j*n+r]/brr; }
        for(i = 0; i < old; i++){
            if(i == r) continue;
            for(j = 0; j < old; j++){
                if(j == r) continue;
                B[(i-(i>r))*n+j-(j>r)] = B[i*n+j] - v[i]*u[j];
                R[(i-(i>r))*n+j-(j>r)] = R[i*n+j];
            }
        }
        for(i = r; i < nAS; i++) avi->kkt_WS[i] = avi->kkt_WS[i+1];
    }
    else return 0;
    avi->kkt_nAS = nAS;
    return 1;
}

void daqp_solve_avi_kkt(DAQPWorkspace* work) {
    DAQPAVI* avi = work->avi;
    int i, j, k, disp,row_idx;
    c_float sum;
    int nAS = work->n_active;
    const int n = work->n;
    c_float* lambda = work->lam_star;
    c_float* x = avi->x;
    c_float* S = avi->kkt_buffer;
    c_float* rhs = avi->kkt_buffer+nAS*nAS;
    c_float* temp = avi->Hinv_f;
    int* WS = work->WS;

    // Form and factorize S = A_WS * H^-1 * A_WS^T (unless cached for this WS)
    int reuse = (avi->kkt_nAS == nAS);
    for (i = 0; reuse && i < nAS; i++) reuse = (avi->kkt_WS[i] == WS[i]);
    if(!reuse) reuse = daqp_avi_update_Sinv(work, WS, nAS);
    if(!reuse){
        int has_soft = 0;
        // Reuse entries of S for constraints that were in the previous working set
        int* pos = avi->kkt_pos;
        for (i = 0; i < nAS; i++)
            for (pos[i] = -1, j = 0; j < avi->kkt_nAS; j++)
                if(avi->kkt_WS[j] == WS[i]){ pos[i] = j; break; }
        for (i = 0; i < nAS; i++) {
            const c_float* Yi = NULL;
            for (j = 0; j < nAS; j++) {
                if(pos[i] >= 0 && pos[j] >= 0)
                    sum = avi->kkt_raw_old[pos[j]*n + pos[i]];
                else{
                    if(Yi == NULL) Yi = daqp_avi_hinv_row(work, WS[i]);
                    sum = daqp_avi_arow_dot(work, WS[j], Yi);
                }
                avi->kkt_raw[j*n + i] = sum;
                S[j * nAS + i] = sum;
            }
            // Soft constraints -> diagonal of S gets regularized
            if(DAQP_IS_SOFT(WS[i])){
                S[i*(nAS+1)] += work->settings->rho_soft/(work->scaling[WS[i]] * work->scaling[WS[i]]);
                has_soft = 1;
            }
        }
        c_float* swp = avi->kkt_raw; avi->kkt_raw = avi->kkt_raw_old; avi->kkt_raw_old = swp;
        daqp_lu(S, avi->P_S, nAS);
        avi->Sinv_valid = 0;
        for (i = 0; i < nAS; i++) avi->kkt_WS[i] = WS[i];
        avi->kkt_nAS = has_soft ? -1 : nAS; // (soft weights may change)
    }

    // Singular H (LU_H factors H + eps*I): proximal refinement x <-- KKT point with f - eps*x
    const c_float eps = avi->eps_kkt;
    int it;
    avi->kkt_inexact = 0;
    for(it = 0; it < (eps > 0 ? DAQP_AVI_KKT_REFINE : 1); it++){
    // Form rhs for Schur system: rhs = -A_WS * H^-1 * f - b_WS
    if(eps > 0){
        for (i = 0; i < n; i++){
            avi->Hx[i] = x[i];
            avi->xtemp[i] = (work->qp->f != NULL ? work->qp->f[i] : 0) - eps*x[i];
        }
        daqp_lu_solve(avi->LU_H, avi->P_H, avi->xtemp, temp, n);
    }
    else if(!avi->Hinv_f_valid){
        if(work->qp->f != NULL) daqp_lu_solve(avi->LU_H, avi->P_H, work->qp->f, temp, n);
        else for(i = 0; i < n; i++) temp[i] = 0;
        avi->Hinv_f_valid = 1;
    }

    for (i = 0; i < nAS; i++) {
        row_idx = WS[i];
        sum = DAQP_IS_LOWER(row_idx) ?
            work->qp->blower[row_idx] : work->qp->bupper[row_idx];
        if(row_idx < work->ms) // Simple bound
            sum += temp[row_idx];
        else{ // General constraint
            disp = (row_idx-work->ms)*n;
            for (k = 0; k < n; k++) {
                sum += work->qp->A[disp++] * temp[k];
            }
        }
        rhs[i] = -sum;
    }

    // Get lambda by solving S * lambda = rhs
    if(avi->Sinv_valid)
        for (i = 0; i < nAS; i++)
            for (j = 0, lambda[i] = 0; j < nAS; j++) lambda[i] += avi->Sinv[i*n+j]*rhs[j];
    else daqp_lu_solve(S, avi->P_S, rhs, lambda, nAS);

    // x = -H^-1 f - sum_j lambda_j H^-1 a_j
    for (i = 0; i < n; i++) x[i] = -temp[i];
    for (j = 0; j < nAS; j++) {
        const c_float* Yj = daqp_avi_hinv_row(work, WS[j]);
        const c_float lj = lambda[j];
        for (i = 0; i < n; i++) x[i] -= lj*Yj[i];
    }
    if(eps == 0) return;
    c_float diff = 0, nx = 0;
    for (i = 0; i < n; i++){
        if(fabs(x[i]-avi->Hx[i]) > diff) diff = fabs(x[i]-avi->Hx[i]);
        if(fabs(x[i]) > nx) nx = fabs(x[i]);
    }
    if(diff <= DAQP_AVI_KKT_REFINE_TOL*(1+nx)) return; // (stationarity residual eps*diff)
    }
    avi->kkt_inexact = 1;
}


// Check the KKT point; if it is not optimal, avi->viol is the most violated constraint (duals first)
int daqp_check_optimal_avi(DAQPWorkspace* work){
    int i, j;
    c_float v, worst = 0;
    if(work->avi->kkt_inexact) return 0;
    const c_float dual_tol = work->settings->dual_tol, primal_tol = work->settings->primal_tol;
    for(i = 0; i < work->n_active; i++){
        if(DAQP_IS_IMMUTABLE(work->WS[i])) continue;
        v = DAQP_IS_LOWER(work->WS[i]) ? work->lam_star[i] : -work->lam_star[i];
        if(v > dual_tol && v > worst){ worst = v; work->avi->viol = -1-i; }
    }
    if(worst > 0) return 0;
    for(i = 0; i < work->m; i++){
        if(DAQP_IS_ACTIVE(i)) continue;
        c_float ax = i < work->ms ? work->avi->x[i] : 0;
        if(i >= work->ms){
            const c_float* a = work->qp->A + (size_t)(i-work->ms)*work->n;
            for(j = 0; j < work->n; j++) ax += a[j]*work->avi->x[j];
        }
        v = ax - work->qp->bupper[i];
        if(v > primal_tol && v > worst){ worst = v; work->avi->viol = 2*i+1; }
        v = work->qp->blower[i] - ax;
        if(v > primal_tol && v > worst){ worst = v; work->avi->viol = 2*i; }
    }
    return worst == 0;
}
