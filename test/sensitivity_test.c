// daqp_sensitivity on random dense QPs vs central differences and the adjoint (every 3rd: singular H, every 7th: LP)
#include "api.h"
#include "constants.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NMAX 20
#define MMAX 50

static double randu(void){ return 2.0*rand()/RAND_MAX-1; }

// The constraints with a nonzero multiplier (sign pattern)
static int same_active(const double *l1, const double *l2, const int m){
    for(int i = 0; i < m; i++)
        if((l1[i] > 1e-9) != (l2[i] > 1e-9) || (l1[i] < -1e-9) != (l2[i] < -1e-9)) return 0;
    return 1;
}

// (setup_daqp: daqp_quadprog may eliminate equalities, which changes the scaling of rho_soft)
static int solve(DAQPProblem *qp, double *x, double *lam){
    DAQPResult res; res.x = x; res.lam = lam;
    DAQPWorkspace work; memset(&work, 0, sizeof(work));
    if(setup_daqp(qp, &work, NULL) < 0) return -1;
    daqp_solve(&res, &work);
    free_daqp_workspace(&work); free_daqp_ldp(&work);
    return res.exitflag;
}

int main(int argc, char **argv){
    int ntests = argc > 1 ? atoi(argv[1]) : 1000, fails = 0, skipped = 0, unavailable = 0, unconstrained = 0;
    int nprox = 0, prox_unavailable = 0;
    srand(argc > 2 ? atoi(argv[2]) : 1);
    for(int k = 0; k < ntests; k++){
        const int islp = k%7 == 6, singular = !islp && k%3 == 2, prox = islp || singular;
        const int n = 1 + rand()%NMAX, ms = prox ? n : rand()%(n+1), m = ms + rand()%(MMAX-n+1);
        static double H[NMAX*NMAX], f[NMAX], A[MMAX*NMAX], bu[MMAX], bl[MMAX], x[NMAX], lam[MMAX];
        static double df[NMAX], db[MMAX], dx[NMAX], dlam[MMAX], xbar[NMAX], dxa[NMAX], dlama[MMAX];
        static double fp[NMAX], bup[MMAX], blp[MMAX], xp[NMAX], xm[NMAX], lp[MMAX], lmn[MMAX];
        static int sense[MMAX], sense0[MMAX];
        memset(H, 0, sizeof(H));
        for(int i = 0; i < n; i++) H[i*n+i] = singular ? 0 : 0.1;
        for(int l = 0; l < (singular ? n/2 : n); l++){ double w[NMAX]; for(int i = 0; i < n; i++) w[i] = randu();
            for(int i = 0; i < n; i++) for(int j = 0; j < n; j++) H[i*n+j] += w[i]*w[j]; }
        for(int i = 0; i < n; i++) f[i] = 5*randu();
        for(int i = 0; i < m-ms; i++) for(int j = 0; j < n; j++) A[i*n+j] = randu();
        for(int i = 0; i < m; i++){
            const double r = fabs(randu()) + (k%5 == 0 ? 100 : 0); // (k%5 == 0: often unconstrained)
            bu[i] = 0.2+r; bl[i] = rand()%4 || (prox && i < ms) ? -bu[i]-fabs(randu()) : -DAQP_INF;
            sense0[i] = 0;
            if(i >= ms && k%5 != 0 && rand()%10 == 0) bl[i] = bu[i] = randu()*0.2; // Equality
            else if(i >= ms && rand()%10 == 0) sense0[i] = DAQP_SOFT;
        }
        DAQPProblem qp = {n, m, ms, islp ? NULL : H, f, A, bu, bl, sense, NULL, 0, 0};
        memcpy(sense, sense0, sizeof(sense));
        DAQPWorkspace work; memset(&work, 0, sizeof(work));
        // (odd k: the unconstrained optimum is checked at setup, with the inverse of the Cholesky factor deferred)
        if(setup_daqp_main(&qp, &work, NULL, k%2 ? DAQP_UPDATE_unconstrained : 0) < 0){ k--; continue; }
        DAQPResult res; res.x = x; res.lam = lam;
        daqp_solve(&res, &work);
        if(res.exitflag <= 0){ free_daqp_workspace(&work); free_daqp_ldp(&work); k--; continue; }
        unconstrained += (work.state & DAQP_STATE_UNCONSTRAINED) != 0;
        nprox += prox;

        for(int i = 0; i < n; i++){ df[i] = randu(); xbar[i] = randu(); }
        for(int i = 0; i < m; i++) db[i] = randu();
        if(daqp_sensitivity(&work, df, db, db, dx, dlam) != 1 ||
                daqp_sensitivity(&work, xbar, NULL, NULL, dxa, dlama) != 1){
            unavailable++;
            prox_unavailable += prox;
            free_daqp_workspace(&work); free_daqp_ldp(&work);
            continue;
        }
        free_daqp_workspace(&work); free_daqp_ldp(&work);

        // Adjoint identity
        double lhs = 0, rhs = 0, sc = 0;
        for(int i = 0; i < n; i++){ lhs += xbar[i]*dx[i]; rhs += dxa[i]*df[i]; sc += fabs(xbar[i]*dx[i]) + fabs(dxa[i]*df[i]); }
        for(int i = 0; i < m; i++){ rhs -= dlama[i]*db[i]; sc += fabs(dlama[i]*db[i]); }
        if(fabs(lhs-rhs) > 1e-8*(1+sc)){
            printf("test %d: adjoint mismatch %g vs %g\n", k, lhs, rhs);
            fails++;
            continue;
        }

        // Central differences (skipped if the active set changes)
        const double h = prox ? 1e-2 : 1e-4; // (proximal-point solutions: accurate to about eta_prox)
        int ok = 1;
        for(int s = 0; s < 2; s++){
            const double hs = s == 0 ? h : -h;
            for(int i = 0; i < n; i++) fp[i] = f[i] + hs*df[i];
            for(int i = 0; i < m; i++){
                bup[i] = bu[i] + hs*db[i];
                blp[i] = bl[i] > -DAQP_INF ? bl[i] + hs*db[i] : bl[i];
            }
            memcpy(sense, sense0, sizeof(sense));
            DAQPProblem qpp = {n, m, ms, islp ? NULL : H, fp, A, bup, blp, sense, NULL, 0, 0};
            if(solve(&qpp, s == 0 ? xp : xm, s == 0 ? lp : lmn) <= 0) ok = 0;
        }
        if(!ok || !same_active(lam, lp, m) || !same_active(lam, lmn, m)){ skipped++; continue; }
        double err = 0, nrm = 0;
        for(int i = 0; i < n; i++){
            const double fd = (xp[i]-xm[i])/(2*h);
            if(fabs(fd-dx[i]) > err) err = fabs(fd-dx[i]);
            if(fabs(dx[i]) > nrm) nrm = fabs(dx[i]);
        }
        for(int i = 0; i < m; i++){
            const double fd = (lp[i]-lmn[i])/(2*h);
            if(fabs(fd-dlam[i]) > err) err = fabs(fd-dlam[i]);
            if(fabs(dlam[i]) > nrm) nrm = fabs(dlam[i]);
        }
        if(err > (prox ? 1e-3 : 1e-5)*(1+nrm)){
            printf("test %d (n %d, m %d, ms %d): finite-difference error %g (norm %g)\n", k, n, m, ms, err, nrm);
            fails++;
        }
    }
    printf("sensitivity_test: %d tests (%d unconstrained, %d proximal-point), %d failed, %d skipped (active set changed), "
            "%d unavailable (%d proximal-point)\n", ntests, unconstrained, nprox, fails, skipped, unavailable, prox_unavailable);
    return fails > 0 || unavailable > ntests/10;
}
