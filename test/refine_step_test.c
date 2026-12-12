// daqp_refine_step on SQP-like QPs (small x, large gradient and multipliers), where x = Rinv*(u-v)
// leaves active residuals of about eps*|v|. Hard, quadratic soft and L1 soft rows.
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

int main(int argc, char **argv){
    int ntests = argc > 1 ? atoi(argv[1]) : 200, fails = 0, used = 0;
    srand(argc > 2 ? atoi(argv[2]) : 1);
    static double H[NMAX*NMAX], f[NMAX], A[MMAX*NMAX], bu[MMAX], bl[MMAX], xs[NMAX], ls[MMAX];
    static double x[NMAX], du[NMAX], r[MMAX], rho[MMAX], w[MMAX];
    static int sense[MMAX];
    for(int t = 0; t < ntests; t++){
        // Solution xs (size delta) with the first k rows active, multipliers ls (size gamma)
        const int n = 5 + rand()%(NMAX-5), m = n + rand()%(MMAX-n), k = 1 + rand()%(n-1);
        const int nsoft = t%4 ? rand()%(k+1) : 0;
        const double gamma = pow(10, 1+4*fabs(randu())), delta = pow(10, -2-6*fabs(randu()));
        const double wfrac = t%4 == 1 ? 0 : t%4 == 2 ? 0.5 : 2.0; // quadratic, L1 free, L1 fixed slack
        memset(H, 0, sizeof(H));
        for(int i = 0; i < n; i++) H[i*n+i] = 1;
        for(int l = 0; l < n; l++){ double v[NMAX]; for(int i = 0; i < n; i++) v[i] = randu();
            for(int i = 0; i < n; i++) for(int j = 0; j < n; j++) H[i*n+j] += v[i]*v[j]; }
        for(int j = 0; j < n; j++) xs[j] = delta*randu();
        for(int i = 0; i < m; i++){
            double ax = 0;
            for(int j = 0; j < n; j++){ A[i*n+j] = randu(); ax += A[i*n+j]*xs[j]; }
            ls[i] = i < k ? gamma*(0.1+0.9*fabs(randu())) : 0;
            sense[i] = i < nsoft ? DAQP_SOFT : 0; bl[i] = -DAQP_INF; rho[i] = 1e-2; w[i] = i < nsoft ? wfrac*ls[i] : 0;
            bu[i] = i < k ? ax - (ls[i] > w[i] && i < nsoft ? rho[i]*(ls[i]-w[i]) : 0) : ax + delta*(0.1+fabs(randu()));
        }
        for(int j = 0; j < n; j++){
            f[j] = 0;
            for(int l = 0; l < n; l++) f[j] -= H[j*n+l]*xs[l];
            for(int i = 0; i < k; i++) f[j] -= A[i*n+j]*ls[i];
        }
        DAQPProblem qp = {n, m, 0, H, f, A, bu, bl, sense, NULL, 0, 0};
        DAQPWorkspace work; memset(&work, 0, sizeof(work));
        double st, err[2] = {0, 0};
        if(setup_daqp(&qp, &work, &st) < 0){ fails++; continue; }
        work.settings->w_soft = 0;
        if(nsoft > 0){ daqp_allocate_soft_weights(&work); daqp_set_soft_weights(&work, rho, rho, w, w); }
        // Solve the LDP and recover x as acados does (only the generated active set is compared)
        int ok = daqp_ldp(&work) > 0 && work.n_active == k;
        for(int i = 0; ok && i < k; i++) ok = work.WS[i] < k;
        if(!ok){ free_daqp_workspace(&work); free_daqp_ldp(&work); continue; }
        used++;
        for(int j = 0; j < n; j++) x[j] = work.u[j]-work.v[j];
        daqp_apply_Rinv(&work, x);
        for(int pass = 0; pass < 2; pass++){
            // Active residuals (minus the soft slacks), and their largest size in units of rounding
            for(int a = 0; a < k; a++){
                const int i = work.WS[a];
                const double lam = work.lam_star[a]*work.scaling[i], s = lam > w[i] && i < nsoft ? rho[i]*(lam-w[i]) : 0;
                double mag = fabs(bu[i]) + rho[i]*fabs(lam);
                r[i] = -bu[i];
                for(int j = 0; j < n; j++){ r[i] += A[i*n+j]*x[j]; mag += fabs(A[i*n+j]*x[j]); }
                if(fabs(r[i]-s) > err[pass]*DBL_EPSILON*mag) err[pass] = fabs(r[i]-s)/(DBL_EPSILON*mag);
            }
            if(pass) break;
            // (skipped, without changes, when complementarity already meets tol)
            if(daqp_refine_step(&work, r, du, INFINITY) != 0 ||
               daqp_refine_step(&work, r, du, -1) != DAQP_EXIT_OPTIMAL){ err[1] = INFINITY; break; }
            daqp_apply_Rinv(&work, du);
            for(int j = 0; j < n; j++) x[j] += du[j];
        }
        if(err[1] > 100 && ++fails <= 5)
            printf("test %d (n=%d, k=%d, nsoft=%d): active residuals %.1e -> %.1e (units of rounding)\n", t, n, k, nsoft, err[0], err[1]);
        free_daqp_workspace(&work); free_daqp_ldp(&work);
    }
    printf("%d QPs refined, %d failures\n", used, fails);
    return fails > 0 || used < ntests/4;
}
