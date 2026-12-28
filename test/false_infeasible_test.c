// Feasible QPs with a singular Hessian and nearly dependent constraints of different scales, for which
// rounding errors in singular directions used to give a false certificate of infeasibility (#306)
#include "api.h"
#include "constants.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NMAX 30
#define MMAX (5*NMAX)
static double randu(void){ return 2.0*rand()/RAND_MAX-1; }
static double randn(void){ double s = 0; for(int i = 0; i < 12; i++) s += 0.5*randu(); return s; }

int main(int argc, char **argv){
    const int ntests = argc > 1 ? atoi(argv[1]) : 1000;
    int infeasible = 0, solved = 0;
    static c_float H[NMAX*NMAX], f[NMAX], A[MMAX*NMAX], bu[MMAX], bl[MMAX], x0[NMAX], x[NMAX], lam[MMAX];
    static int sense[MMAX];
    srand(argc > 2 ? atoi(argv[2]) : 1);
    for(int t = 0; t < ntests; t++){
        const int n = 8 + rand()%(NMAX-7), k = n/2, m = 4*k+n;
        const double near = 1e-3, xscale = 3;
        memset(H, 0, sizeof(H));
        memset(A, 0, sizeof(A));
        for(int j = 0; j < n; j++){
            H[j*n+j] = rand()%5 == 0 ? 1+24.5*(1+randu()) : 0;
            f[j] = 0;
            x0[j] = randn()*pow(10, xscale*fabs(randu()));
        }
        // Rows: B, B+near*N, combinations of them, and combinations of N (dependent with large coefficients)
        for(int i = 0; i < k; i++) for(int j = 0; j < n; j++){
            A[i*n+j] = rand()%2 ? randn() : 0;
            A[(k+i)*n+j] = A[i*n+j] + near*randn();
        }
        for(int i = 2*k; i < m; i++) for(int l = 0; l < (i < 2*k+n ? 2*k : k); l++){
            const double c = randn();
            if(rand()%10 >= 3) continue;
            for(int j = 0; j < n; j++)
                A[i*n+j] += i < 2*k+n ? c*A[l*n+j] : c/near*(A[(k+l)*n+j]-A[l*n+j]);
        }
        // x0 is optimal, with most of the constraints active
        for(int i = 0; i < m; i++){
            const double scale = pow(10, 2*randu()), l = 0.5*(1+randu())*pow(10, 3*fabs(randu()));
            const int active = rand()%10 < 7;
            double ax = 0, amax = 0;
            for(int j = 0; j < n; j++){
                A[i*n+j] *= scale;
                ax += A[i*n+j]*x0[j];
                amax = fmax(amax, fabs(A[i*n+j]));
            }
            bu[i] = active ? ax : ax+100*amax*fabs(randu());
            bl[i] = rand()%10 < 3 ? ax-100*amax*fabs(randu()) : -DAQP_INF;
            sense[i] = 0;
            for(int j = 0; active && j < n; j++) f[j] -= A[i*n+j]*l;
        }
        for(int j = 0; j < n; j++) f[j] -= H[j*n+j]*x0[j];

        DAQPProblem qp = {n, m, 0, H, f, A, bu, bl, sense, NULL, 0, 0};
        DAQPResult res;
        memset(&res, 0, sizeof(res));
        res.x = x; res.lam = lam;
        daqp_quadprog(&res, &qp, NULL);
        infeasible += res.exitflag == DAQP_EXIT_INFEASIBLE;
        solved += res.exitflag > 0;
    }
    printf("tests %d, solved %d, infeasible %d\n", ntests, solved, infeasible);
    // (some of the problems are too ill-conditioned to be solved, or to tell that they are feasible)
    return !(infeasible <= 0.01*ntests && solved >= 0.95*ntests);
}
