// Soft constraints with linear penalties in single precision, where rounding matters more.
// The library is compiled for single precision with this test (see CMakeLists.txt).
//
//  - Random QPs, from a cold and a warm start: slack switches should not repeat until the iteration limit.
//  - QPs with small integer data, and hence many dependent constraints: the working set should fit in its memory.
#include "api.h"
#include "constants.h"
#include "utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define N 14
#define M 40
#define UNUSED -7

// (Own generator, for the same problems on all platforms)
static unsigned int state;
static int randi(int n){ state = state*1664525u+1013904223u; return (int)((state >> 16)%(unsigned int)n); }
static double randu(void){ return randi(32768)/16383.5-1; }

// Returns 1 if the iteration limit is reached, and 2 if the working set becomes too large
static int test(const int ties){
    const int n = 2+randi(ties ? 3 : N-1), m = n+5+randi(M-4-(ties ? 4 : N));
    c_float H[N*N] = {0}, f[N], A[M*N], bu[M], bl[M], rho[M] = {0}, w[M] = {0}, x[N], lam[M];
    int sense[M] = {0}, all_soft[M], i, j, l, ns = 0, fail = 0;
    const double scale = !ties && randi(2) ? pow(10, 4*fabs(randu())) : 1;
    for(l = 0; l < n; l++){
        double v[N];
        for(i = 0; i < n; i++) v[i] = randu();
        for(i = 0; i < n; i++) for(j = 0; j < n; j++) H[i*n+j] += (c_float)(v[i]*v[j]);
    }
    for(i = 0; i < n; i++){
        H[i*n+i] += (c_float)0.2;
        f[i] = (c_float)(5*(ties ? 5*(randi(5)-2) : scale*randu()));
    }
    for(i = 0; i < m*n; i++) A[i] = (c_float)(ties ? randi(3)-1 : randu());
    for(i = 0; i < m; i++){ // (x = 0 satisfies all constraints)
        bu[i] = (c_float)(ties ? 1 : 0.05+0.3*fabs(randu()));
        bl[i] = (c_float)(ties ? -1 : -0.05-0.3*fabs(randu()));
        all_soft[i] = DAQP_SOFT;
        if(randi(ties ? 2 : 3) == 0) continue;
        sense[i] = DAQP_SOFT;
        ns++;
        rho[i] = (c_float)pow(10, -6*fabs(randu()));
        w[i] = (c_float)(ties ? 1 : scale*pow(10, -3*fabs(randu())));
    }
    // Set up with memory for m soft constraints, to detect if more than the memory for ns is used
    DAQPProblem qp = {n, m, 0, H, f, A, bu, bl, all_soft, NULL, 0, 0};
    DAQPWorkspace work = {0};
    DAQPResult res = {0};
    res.x = x; res.lam = lam;
    if(setup_daqp(&qp, &work, NULL) < 0) return 0;
    daqp_set_soft_weights(&work, rho, rho, w, w);
    for(i = n+ns+1; i < n+m+1; i++) work.WS[i] = UNUSED;
    for(l = 0; l < 2; l++){ // Cold start, and warm start in the solution
        qp.sense = sense;
        daqp_update_ldp(DAQP_UPDATE_sense, &work, &qp);
        daqp_solve(&res, &work);
        if(!ties && res.exitflag == DAQP_EXIT_ITERLIMIT) fail = 1;
        for(i = 0; i < m; i++)
            if(lam[i] != 0) sense[i] |= DAQP_ACTIVE | (lam[i] < 0 ? DAQP_LOWER : 0);
    }
    if(ns < m && work.WS[n+ns+1] != UNUSED) fail = 2;
    free_daqp_workspace(&work); free_daqp_ldp(&work);
    return fail;
}

int main(int argc, char **argv){
    const int ntests = argc > 1 ? atoi(argv[1]) : 10000;
    int fails[3] = {0}, k;
    state = argc > 2 ? (unsigned int)atoi(argv[2]) : 1;
    for(k = 0; k < ntests; k++) fails[test(0)]++;
    for(k = 0; k < ntests; k++) fails[test(1)]++;
    printf("%d solves of %d QPs at the iteration limit, %d working sets too large\n", fails[1], ntests, fails[2]);
    return fails[1] > ntests/2000 || fails[2] > 0; // (some rare cycles through several slacks remain)
}
