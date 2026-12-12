// daqp_refine_step on SQP-like QPs: a small solution x* (the step), a large
// gradient f = -H x* - A_W' lam* and large multipliers. Recovering x as
// Rinv*(u-v) leaves active residuals of about eps*|v| (|v| ~ |f|), i.e. a
// complementarity error of about eps*|lam|*|f| that does not shrink with x*.
// One step, from residuals computed in the original coordinates, should bring
// the active residuals down to the rounding level of those coordinates.
// Hard rows, and soft rows with quadratic (w = 0) and L1 (free and fixed
// slack) penalties.
#include "api.h"
#include "auxiliary.h"
#include "constants.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#define NMAX 30
#define MMAX 60
static double randu(void){ return 2.0*rand()/RAND_MAX-1; }

// Largest active residual |A_i x - b_i - s_i| relative to its rounding level
static double rel_residual(int n, int m, const double *A, const double *b, const double *x,
        const double *lam, const double *rho, const double *w, int nsoft, int k){
    double worst = 0;
    for(int i = 0; i < k; i++){
        double v = -b[i], mag = fabs(b[i]);
        for(int j = 0; j < n; j++){ v += A[i*n+j]*x[j]; mag += fabs(A[i*n+j]*x[j]); }
        if(i < nsoft){
            const double s = lam[i] > w[i] ? rho[i]*(lam[i]-w[i]) : 0;
            v -= s; mag += rho[i]*fabs(lam[i]);
        }
        const double rel = fabs(v)/(DBL_EPSILON*(mag+DBL_MIN));
        if(rel > worst) worst = rel;
    }
    (void)m;
    return worst;
}

int main(int argc, char **argv){
    int ntests = argc > 1 ? atoi(argv[1]) : 200, fails = 0, used = 0;
    srand(argc > 2 ? atoi(argv[2]) : 1);
    static double H[NMAX*NMAX], f[NMAX], A[MMAX*NMAX], bu[MMAX], bl[MMAX], xs[NMAX], ls[MMAX];
    static double x[NMAX], du[NMAX], r[MMAX], lam[MMAX], rho[MMAX], w[MMAX];
    static int sense[MMAX];
    double worst_before = 0, worst_after = 0;
    for(int t = 0; t < ntests; t++){
        const int n = 5 + rand()%(NMAX-5), m = n + rand()%(MMAX-n), k = 1 + rand()%(n-1);
        const int nsoft = (t%4 == 0) ? 0 : rand()%(k+1);
        const double gamma = pow(10, 1+4*fabs(randu())), delta = pow(10, -2-6*fabs(randu()));
        const double wfrac = (t%4 == 1) ? 0 : (t%4 == 2 ? 0.5 : 2.0); // quadratic, L1 free, L1 fixed
        // H = I + sum of n random rank-one terms
        memset(H, 0, sizeof(H));
        for(int i = 0; i < n; i++) H[i*n+i] = 1;
        for(int l = 0; l < n; l++){ double v[NMAX]; for(int i = 0; i < n; i++) v[i] = randu();
            for(int i = 0; i < n; i++) for(int j = 0; j < n; j++) H[i*n+j] += v[i]*v[j]; }
        for(int j = 0; j < n; j++) xs[j] = delta*randu();
        for(int i = 0; i < m; i++){
            double ax = 0;
            for(int j = 0; j < n; j++){ A[i*n+j] = randu(); ax += A[i*n+j]*xs[j]; }
            sense[i] = i < nsoft ? DAQP_SOFT : 0; bl[i] = -DAQP_INF;
            ls[i] = i < k ? gamma*(0.1+0.9*fabs(randu())) : 0;
            rho[i] = 1e-2; w[i] = i < nsoft ? wfrac*ls[i] : 0;
            const double s = i < nsoft && ls[i] > w[i] ? rho[i]*(ls[i]-w[i]) : 0;
            bu[i] = i < k ? ax - s : ax + delta*(0.1+fabs(randu()));
        }
        for(int j = 0; j < n; j++){
            double g = 0; for(int l = 0; l < n; l++) g += H[j*n+l]*xs[l];
            for(int i = 0; i < k; i++) g += A[i*n+j]*ls[i];
            f[j] = -g;
        }
        DAQPProblem qp = {n, m, 0, H, f, A, bu, bl, sense, NULL, 0, 0};
        DAQPWorkspace work; memset(&work, 0, sizeof(work));
        double st;
        if(setup_daqp(&qp, &work, &st) < 0){ fails++; continue; }
        work.settings->w_soft = 0;
        if(nsoft > 0){ daqp_allocate_soft_weights(&work); daqp_set_soft_weights(&work, rho, rho, w, w); }
        // Solve the LDP and recover x as an interface does (without daqp_refine_primal)
        int ok = daqp_ldp(&work) > 0 && work.n_active == k;
        for(int i = 0; ok && i < work.n_active; i++) ok = work.WS[i] < k;
        if(!ok){ free_daqp_workspace(&work); free_daqp_ldp(&work); continue; } // (another active set)
        used++;
        for(int j = 0; j < n; j++) x[j] = work.u[j]-work.v[j];
        daqp_apply_Rinv(&work, x);
        memset(lam, 0, sizeof(lam));
        for(int i = 0; i < work.n_active; i++) lam[work.WS[i]] = work.lam_star[i]*work.scaling[work.WS[i]];
        const double before = rel_residual(n, m, A, bu, x, lam, rho, w, nsoft, k);

        // One refinement step, from the residual in the original coordinates
        for(int i = 0; i < m; i++){ double v = -bu[i]; for(int j = 0; j < n; j++) v += A[i*n+j]*x[j]; r[i] = v; }
        if(daqp_refine_step(&work, r, du) != DAQP_EXIT_OPTIMAL){ fails++; printf("test %d: step declined\n", t); }
        daqp_apply_Rinv(&work, du);
        for(int j = 0; j < n; j++) x[j] += du[j];
        for(int i = 0; i < work.n_active; i++) lam[work.WS[i]] = work.lam_star[i]*work.scaling[work.WS[i]];
        const double after = rel_residual(n, m, A, bu, x, lam, rho, w, nsoft, k);
        if(before > worst_before) worst_before = before;
        if(after > worst_after) worst_after = after;
        if(after > 100){
            fails++;
            if(fails <= 5) printf("test %d (n=%d, k=%d, nsoft=%d, gamma %.1e, delta %.1e): residual %.1e -> %.1e eps-units\n",
                    t, n, k, nsoft, gamma, delta, before, after);
        }
        free_daqp_workspace(&work); free_daqp_ldp(&work);
    }
    printf("%d QPs: largest active residual %.1e -> %.1e (units of eps*rounding level), %d failures\n",
            used, worst_before, worst_after, fails);
    return fails > 0 || used < ntests/4;
}
