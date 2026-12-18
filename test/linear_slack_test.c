// Soft constraints with purely linear penalties (infinite rho), some with zero
// weight, in random dense QPs. The solution is checked against the KKT
// conditions, and fval and soft_slack against x, after a warm start.
//
// Build: gcc -O2 -Iinclude -Ibuild/include test/linear_slack_test.c build/libdaqpstat.a -lm
#include "api.h"
#include "constants.h"
#include "utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define N 20
#define M 60

static double randu(void){ return 2.0*rand()/RAND_MAX-1; }

int main(int argc, char **argv){
    const int ntests = argc > 1 ? atoi(argv[1]) : 500;
    int fails = 0;
    srand(argc > 2 ? atoi(argv[2]) : 1);
    for(int k = 0; k < ntests; k++){
        double H[N*N] = {0}, f[N], A[M*N], bu[M], bl[M], rho[M], w[M], x[N], lam[M], st;
        int sense[M];
        const double scale = pow(10, 4*fabs(randu())), reg = k%2 ? 1e-4 : 1;
        for(int l = 0; l < N/2; l++){
            double v[N];
            for(int i = 0; i < N; i++) v[i] = randu();
            for(int i = 0; i < N; i++) for(int j = 0; j < N; j++) H[i*N+j] += v[i]*v[j];
        }
        for(int i = 0; i < N; i++){ H[i*N+i] += reg; f[i] = 3*scale*randu(); }
        for(int i = 0; i < M; i++){ // (x = 0 satisfies the hard constraints)
            for(int j = 0; j < N; j++) A[i*N+j] = randu();
            bu[i] = fabs(randu()); bl[i] = -fabs(randu());
            sense[i] = i%10 == 9 || (k%4 == 0 && i != 1) ? 0 : DAQP_SOFT; // (sometimes a single soft one)
            rho[i] = INFINITY; w[i] = i%5 ? scale : 0;
        }
        // A hard copy of a soft constraint, which is first inactive
        for(int j = 0; j < N; j++) A[(M-1)*N+j] = A[N+j];
        bu[M-1] = DAQP_INF;
        DAQPProblem qp = {N, M, 0, H, f, A, bu, bl, sense, NULL, 0, 0};
        DAQPWorkspace work = {0};
        DAQPResult res = {0};
        res.x = x; res.lam = lam;
        if(setup_daqp(&qp, &work, &st) < 0){ fails++; continue; }
        if(!daqp_set_soft_weights(&work, rho, rho, w, w)) return 0; // (DAQP_NO_SOFT_WEIGHTS)
        daqp_solve(&res, &work);
        bu[M-1] = bu[1]-2e-6; // (slightly tighter than the soft constraint)
        daqp_update_ldp(DAQP_UPDATE_d, &work, &qp);
        daqp_solve(&res, &work);

        double stat = 0, comp = 0, slack = 0, J = 0, tol = 1e-6;
        for(int j = 0; j < N; j++){
            double Hx = 0, g = f[j];
            for(int i = 0; i < N; i++) Hx += H[j*N+i]*x[i];
            for(int i = 0; i < M; i++) g += A[i*N+j]*lam[i];
            stat = fmax(stat, fabs(Hx+g)/scale);
            J += (0.5*Hx+f[j])*x[j];
        }
        for(int i = 0; i < M; i++){
            const double a = fabs(lam[i]);
            double v = 0;
            for(int j = 0; j < N; j++) v += A[i*N+j]*x[j];
            const double up = v-bu[i], lo = bl[i]-v, viol = fmax(0, fmax(up,lo));
            if(sense[i] & DAQP_SOFT){
                stat = fmax(stat, (a-w[i])/scale); // |lam| <= w
                slack = fmax(slack, viol);
                J += w[i]*viol;
            }
            if(!(sense[i] & DAQP_SOFT) || a < w[i]*(1-1e-9)) comp = fmax(comp, viol);
            if(a > 1e-9*scale) comp = fmax(comp, lam[i] > 0 ? -up : -lo);
            tol += 2e-6*a; // (active constraints hold within primal_tol)
        }
        if(!(res.exitflag > 0 && stat < 1e-9 && comp < 1e-5 && fabs(slack-res.soft_slack) < 1e-5 && fabs(J-res.fval) < tol)){
            fails++;
            printf("test %d: exitflag %d, stationarity %.1e, complementarity %.1e, slack %.3e (%.3e), fval %.8e (%.8e)\n",
                    k, res.exitflag, stat, comp, res.soft_slack, slack, res.fval, J);
        }
        free_daqp_workspace(&work); free_daqp_ldp(&work);
    }
    printf("%d of %d solves wrong\n", fails, ntests);
    return fails > 0;
}
