// Warm starts with linear penalties on soft constraints, in random dense QPs.
// The working set of the solution is activated, which places the multipliers of
// all violated constraints at their weights, and the solution should be the same.
//
// Build: gcc -O2 -Iinclude -Ibuild/include test/soft_warm_start_test.c build/libdaqpstat.a -lm
#include "api.h"
#include "constants.h"
#include "utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define N 14
#define M 40

static double randu(void){ return 2.0*rand()/RAND_MAX-1; }

int main(int argc, char **argv){
    const int ntests = argc > 1 ? atoi(argv[1]) : 10000;
    int fails = 0;
    srand(argc > 2 ? atoi(argv[2]) : 1);
    for(int k = 0; k < ntests; k++){
        const int n = 2+rand()%(N-1), m = n+5+rand()%(M-N-4);
        double H[N*N] = {0}, f[N], A[M*N], bu[M], bl[M], rho[M] = {0}, w[M] = {0};
        double x[N], lam[M], xw[N], lamw[M], diff = 0, size = 1;
        int sense[M] = {0}, warm[M];
        const double scale = k%2 ? pow(10, 4*fabs(randu())) : 1;
        for(int l = 0; l < n; l++){
            double v[N];
            for(int i = 0; i < n; i++) v[i] = randu();
            for(int i = 0; i < n; i++) for(int j = 0; j < n; j++) H[i*n+j] += v[i]*v[j];
        }
        for(int i = 0; i < n; i++){ H[i*n+i] += 0.2; f[i] = 5*scale*randu(); }
        for(int i = 0; i < m*n; i++) A[i] = randu();
        for(int i = 0; i < m; i++){ // (x = 0 satisfies all constraints)
            bu[i] = 0.05+0.3*fabs(randu()); bl[i] = -0.05-0.3*fabs(randu());
            if(rand()%3 == 0) continue;
            sense[i] = DAQP_SOFT;
            rho[i] = pow(10, -6*fabs(randu())); w[i] = scale*pow(10, -3*fabs(randu()));
        }
        DAQPProblem qp = {n, m, 0, H, f, A, bu, bl, sense, NULL, 0, 0};
        DAQPWorkspace work = {0};
        DAQPResult cold = {0}, res = {0};
        cold.x = x; cold.lam = lam; res.x = xw; res.lam = lamw;
        if(setup_daqp(&qp, &work, NULL) < 0){ fails++; continue; }
        if(!daqp_set_soft_weights(&work, rho, rho, w, w)) return 0; // (DAQP_NO_SOFT_WEIGHTS)
        daqp_solve(&cold, &work);

        for(int i = 0; i < m; i++)
            warm[i] = sense[i] | (lam[i] != 0 ? DAQP_ACTIVE : 0) | (lam[i] < 0 ? DAQP_LOWER : 0);
        qp.sense = warm;
        daqp_update_ldp(DAQP_UPDATE_sense, &work, &qp);
        daqp_solve(&res, &work);

        for(int i = 0; i < n; i++){
            diff = fmax(diff, fabs(x[i]-xw[i]));
            size = fmax(size, fabs(x[i]));
        }
        if(!(cold.exitflag > 0 && res.exitflag == cold.exitflag && diff < 1e-6*size)){
            fails++;
            printf("test %d: exitflag %d (cold %d), %d iterations (cold %d), difference in x %.1e\n",
                    k, res.exitflag, cold.exitflag, res.iter, cold.iter, diff);
        }
        free_daqp_workspace(&work); free_daqp_ldp(&work);
    }
    printf("%d of %d warm starts wrong\n", fails, ntests);
    return fails > 0;
}
