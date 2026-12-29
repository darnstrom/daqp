// LPs with small costs: the solution does not depend on the scale of f, and the multipliers are proportional to it.
// Every other LP has equality constraints. For half of these, the cost is constant on the equalities (so that it is
// only rounding errors once they are eliminated, and any feasible point is optimal).
#include "api.h"
#include <math.h>
#include <stdio.h>

#define N 16
#define M 24
static unsigned int state = 1; // (the same problems on all platforms)
static double randu(void){ state = 1103515245u*state+12345u; return 2.0*((state >> 8) & 0xFFFFFF)/0xFFFFFF-1; }

int main(void){
    const double scales[] = {1e2, 1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-12};
    static c_float A[M*N], bu[M], bl[M], x[N], lam[M];
    int fails = 0;
    for(int t = 0; t < 1400; t++){
        // The first N rows are active at xs, and the first neq of them are equalities
        const int neq = t%2 ? N/2 : 0, constant = t%4 == 3;
        const double s = scales[t%7];
        double xs[N], ls[M], err = 0;
        c_float f[N] = {0};
        int sense[M] = {0};
        DAQPResult res = {0};
        DAQPProblem qp = {N, M, 0, NULL, f, A, bu, bl, sense, NULL, 0, 0};
        res.x = x; res.lam = lam;
        for(int j = 0; j < N; j++) xs[j] = randu();
        for(int i = 0; i < M; i++){
            bu[i] = i < N ? 0 : 0.1+fabs(randu());
            ls[i] = i < (constant ? neq : N) ? s*(0.1+fabs(randu())) : 0;
            for(int j = 0; j < N; j++){
                A[i*N+j] = randu();
                bu[i] += A[i*N+j]*xs[j];
                f[j] -= ls[i]*A[i*N+j];
            }
            bl[i] = i < neq ? bu[i] : -DAQP_INF;
            if(i < neq) sense[i] = DAQP_ACTIVE+DAQP_IMMUTABLE;
        }
        daqp_quadprog(&res, &qp, NULL);
        for(int j = 0; j < N && !constant; j++) err = fmax(err, fabs(x[j]-xs[j]));
        for(int i = 0; i < M; i++) err = fmax(err, (fabs(lam[i]-ls[i])-1e-13)/s); // (1e-13: rounding errors)
        if(res.exitflag != DAQP_EXIT_OPTIMAL || !(err < 1e-4)){
            printf("FAIL %d: scale %g, exitflag %d, error %g\n", t, s, res.exitflag, err);
            fails++;
        }
    }
    printf("LP scaling: %d failures\n", fails);
    return fails != 0;
}
