// LPs with small costs: the solution does not depend on the scale of f, and the multipliers are proportional to it.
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
        const int neq = t%2 ? N/2 : 0;
        const int constant = t%4 == 3; // f is constant over the (ill-conditioned) equalities: any feasible point is optimal
        const double s = scales[t%7];
        const int large = t%4 == 1 && s >= 1; // The cost is dominated by a part that is constant over the equalities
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
            if(large && i == 0) ls[i] *= 1e12;
            for(int j = 0; j < N; j++){
                A[i*N+j] = randu();
                f[j] -= ls[i]*A[i*N+j];
                if(constant && i < neq && i%2) A[i*N+j] += 1e5*A[(i-1)*N+j];
                bu[i] += A[i*N+j]*xs[j];
            }
            bl[i] = i < neq ? bu[i] : -DAQP_INF;
            if(i < neq) sense[i] = DAQP_ACTIVE+DAQP_IMMUTABLE;
        }
        daqp_quadprog(&res, &qp, NULL);
        for(int j = 0; j < N && !constant; j++) err = fmax(err, fabs(x[j]-xs[j]));
        for(int i = 0; i < M && !constant && !large; i++) err = fmax(err, fabs(lam[i]-ls[i])/s);
        if(res.exitflag != DAQP_EXIT_OPTIMAL || !(err < 1e-4)){
            printf("FAIL %d: scale %g, exitflag %d, error %g\n", t, s, res.exitflag, err);
            fails++;
        }
    }
    { // min -1e-6*x with x <= 1 (soft) and x <= 10
        c_float f[1] = {-1e-6}, As[2] = {1, 1}, u[2] = {1, 10}, l[2] = {-DAQP_INF, -DAQP_INF};
        int sense[2] = {DAQP_SOFT, 0};
        DAQPResult res = {0};
        DAQPProblem qp = {1, 2, 0, NULL, f, As, u, l, sense, NULL, 0, 0};
        res.x = x; res.lam = lam;
        daqp_quadprog(&res, &qp, NULL);
        if(res.exitflag < 0 || !(fabs(x[0]-1) < 1e-6)){ printf("FAIL soft: exitflag %d, x %g\n", res.exitflag, x[0]); fails++; }
    }
    printf("LP scaling: %d failures\n", fails);
    return fails != 0;
}
