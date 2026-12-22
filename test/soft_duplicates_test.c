// Duplicate soft constraints (two identical rows a'x <= 0, each with the
// linear weight w and reciprocal quadratic weight rho) in random dense QPs,
// with many other active constraints and data scaled up to 1e5. The
// multipliers of the duplicates sum to lam in (w, 2w) at the optimum, so one
// of them is at the threshold w with a zero slack, where rounding made DAQP
// switch its slack back and forth until the iteration limit (fixed by
// DAQP_SLACK_SWITCHED in daqp_remove_blocking). Since 2w > lam, the duplicates
// are an exact penalty, and the solution is that of the QP with a'x <= 0 hard.
// With a third argument 1, the duplicates share their slack instead
// (daqp_set_slack_groups), which is zero iff lam_1+lam_2 <= w: w just above lam
// (relatively by 1e-10 to 1e-1) puts the sum at the threshold.
//
// Build: gcc -O2 -Iinclude -Ibuild/include test/soft_duplicates_test.c build/libdaqpstat.a -lm
#include "api.h"
#include "constants.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static double randu(void){ return 2.0*rand()/RAND_MAX-1; }

int main(int argc, char **argv){
    int ntests = argc > 1 ? atoi(argv[1]) : 1000, fails = 0, iterlim = 0;
    srand(argc > 2 ? atoi(argv[2]) : 1);
    const int grouped = argc > 3 && atoi(argv[3]) == 1;
    static int group[200];
    for(int k = 0; k < ntests; k++){
        const int n = 2 + rand()%39, nd = 2, mo = n/2 + rand()%(n+1), m = nd + mo;
        static double H[40*40], f[40], A[200*40], bu[200], bl[200], x[40], xr[40], lam[200];
        static double rl[200], ru[200], wl[200], wu[200];
        double scale = pow(10, 5*fabs(randu()));
        static int sense[200];
        memset(H, 0, sizeof(H));
        // H = I + sum of n random rank-one terms
        for(int i = 0; i < n; i++) H[i*n+i] = 1;
        for(int l = 0; l < n; l++){ double wv[40]; for(int i = 0; i < n; i++) wv[i] = randu();
            for(int i = 0; i < n; i++) for(int j = 0; j < n; j++) H[i*n+j] += wv[i]*wv[j]; }
        for(int i = 0; i < n; i++) f[i] = scale*randu();
        // the duplicates (rows 0 and 1), and other inactive-ish soft/hard constraints
        double a[40]; for(int j = 0; j < n; j++) a[j] = randu();
        for(int i = 0; i < m; i++){
            for(int j = 0; j < n; j++) A[i*n+j] = i < nd ? a[j] : randu();
            bu[i] = i < nd ? 0 : scale*0.3*randu(); bl[i] = -DAQP_INF;
            sense[i] = i < nd ? DAQP_SOFT : 0;
            rl[i] = ru[i] = 1 + fabs(randu());
            wl[i] = wu[i] = 0;
        }
        // the multiplier of the hard version a'x <= 0, to put w in (lam/2, lam)
        DAQPProblem qr = {n, m-nd+1, 0, H, f, A+(nd-1)*n, bu+nd-1, bl+nd-1, NULL, NULL, 0, 0};
        static int sr[200]; memset(sr, 0, sizeof(sr)); qr.sense = sr;
        DAQPResult rr; rr.x = xr; rr.lam = lam;
        daqp_quadprog(&rr, &qr, NULL);
        if(rr.exitflag <= 0 || lam[0] < 1e-6){ k--; continue; } // (want an active a'x <= 0)
        const double lam_hard = lam[0], w = grouped ? lam_hard*(1 + pow(10, -10 + 9*fabs(randu())))
            : lam_hard*(0.55 + 0.4*fabs(randu()));
        for(int i = 0; i < m; i++){
            group[i] = grouped && i < nd ? 0 : -1;
            if(grouped && i < nd) rl[i] = ru[i] = rl[0]; // (equal weights in the group)
        }
        for(int i = 0; i < nd; i++) wl[i] = wu[i] = grouped ? 0 : w; // (else the weight of the shared slack)
        if(grouped){ // the lower bound on the shared slack: a zero row in the group, last
            for(int j = 0; j < n; j++) A[m*n+j] = 0;
            bu[m] = 0; bl[m] = -DAQP_INF; group[m] = 0;
            rl[m] = ru[m] = rl[0]; wl[m] = wu[m] = 0;
        }
        // the soft version (cold, and warm from both duplicates active with fixed slacks)
        for(int warm = 0; warm < 2; warm++){
            for(int i = 0; i < m; i++) sense[i] = (i < nd ? DAQP_SOFT : 0) | (warm && i < nd ? DAQP_ACTIVE | DAQP_SLACK_FIXED : 0);
            sense[m] = DAQP_SOFT;
            DAQPProblem qp = {n, m+grouped, 0, H, f, A, bu, bl, sense, NULL, 0, 0};
            DAQPWorkspace work; memset(&work, 0, sizeof(work));
            double st;
            if(setup_daqp(&qp, &work, &st) < 0){ fails++; continue; }
            work.settings->iter_limit = 2000;
            daqp_set_soft_weights(&work, rl, ru, wl, wu);
            if(grouped){
                const double omega[2] = {w*sqrt(rl[0]), w*sqrt(rl[0])};
                daqp_set_slack_groups(&work, group, omega);
                work.settings->primal_tol = 1e-9; // (the slack is within primal_tol of its bound)
            }
            DAQPResult res; res.x = x; res.lam = lam;
            daqp_solve(&res, &work);
            double dx = 0;
            for(int i = 0; i < n; i++) if(fabs(x[i]-xr[i]) > dx) dx = fabs(x[i]-xr[i]);
            int ok = res.exitflag > 0 && dx < 1e-6*(1+scale);
            if(!ok){
                fails++; iterlim += res.exitflag == DAQP_EXIT_ITERLIMIT;
                if(fails <= 5) printf("test %d (%s, n=%d, scale %.1e, w/lam %.2f): exitflag %d, %d iterations, |dx| %.2e\n",
                        k, warm ? "warm" : "cold", n, scale, w/lam_hard, res.exitflag, res.iter, dx);
            }
            free_daqp_workspace(&work); free_daqp_ldp(&work);
        }
    }
    printf("%d of %d solves wrong (%d at the iteration limit)\n", fails, 2*ntests, iterlim);
    return fails > 0;
}
