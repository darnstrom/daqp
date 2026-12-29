// LPs with small costs: the solution is independent of the scale of f, and the multipliers are proportional to it.
// Random LPs with a known nondegenerate vertex, solved cold and then warm started with another cost.
#include "api.h"
#include "constants.h"
#include "utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NMAX 15
#define MMAX 60
static double randu(void){ return 2.0*rand()/RAND_MAX-1; }

int main(int argc, char **argv){
    const int ntests = argc > 1 ? atoi(argv[1]) : 200;
    const double scales[] = {1e2, 1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-12};
    int fails = 0;
    static double A[MMAX*NMAX], bu[MMAX], bl[MMAX], xs[NMAX], f[NMAX], x[NMAX], lam[MMAX], ls[MMAX];
    static int sense[MMAX];
    srand(argc > 2 ? atoi(argv[2]) : 1);
    for(int t = 0; t < ntests; t++){
        const int n = 2+rand()%(NMAX-1), m = 2*n+rand()%(MMAX-2*n+1);
        const double s = scales[t%7];
        DAQPWorkspace work;
        DAQPResult res;
        DAQPProblem qp = {n, m, 0, NULL, f, A, bu, bl, sense, NULL, 0, 0};
        memset(&work, 0, sizeof(work));
        memset(&res, 0, sizeof(res));
        res.x = x; res.lam = lam;
        for(int j = 0; j < n; j++) xs[j] = randu();
        for(int i = 0; i < m; i++){ // The first n rows are active at xs
            sense[i] = 0; bl[i] = -DAQP_INF; bu[i] = i < n ? 0 : 0.1+fabs(randu());
            for(int j = 0; j < n; j++){ A[i*n+j] = randu(); bu[i] += A[i*n+j]*xs[j]; }
        }
        for(int k = 0; k < 2; k++){
            for(int j = 0; j < n; j++) f[j] = 0;
            for(int i = 0; i < m; i++){
                ls[i] = i < n ? s*(0.1+fabs(randu())) : 0;
                for(int j = 0; j < n; j++) f[j] -= ls[i]*A[i*n+j];
            }
            const int flag = k == 0 ? setup_daqp(&qp, &work, NULL) : daqp_update_ldp(DAQP_UPDATE_v, &work, &qp);
            double ex = 0, el = 0;
            if(flag >= 0) daqp_solve(&res, &work);
            for(int j = 0; j < n; j++) ex = fmax(ex, fabs(x[j]-xs[j]));
            for(int i = 0; i < m; i++) el = fmax(el, fabs(lam[i]-ls[i])/s);
            if(flag < 0 || res.exitflag != DAQP_EXIT_OPTIMAL || !(ex < 1e-5) || !(el < 1e-3)){
                fails++;
                printf("test %d (%s, scale %g): flag %d, exitflag %d, error x %g, lam %g\n",
                        t, k ? "warm" : "cold", s, flag, res.exitflag, ex, el);
            }
        }
        free_daqp_workspace(&work);
        free_daqp_ldp(&work);
    }
    printf("LP scaling: %d tests, %d failures\n", ntests, fails);
    return fails != 0;
}
