// Steps along directions without curvature in QPs with a singular Hessian (#295)
#include "api.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

#define INF DAQP_INF

// Returns 1 if the exit flag is not the expected one, or if x is not xopt (if given)
static int check(const char* name, DAQPProblem qp, const int expected, const c_float* xopt){
    c_float x[4] = {0}, lam[5] = {0};
    int i, sense[5] = {0}, fail;
    DAQPResult res;
    DAQPSettings settings;
    memset(&res,0,sizeof(res));
    res.x = x; res.lam = lam;
    qp.sense = sense;
    daqp_default_settings(&settings);
    settings.eps_prox = 1e-6;
    daqp_quadprog(&res,&qp,&settings);
    fail = res.exitflag != expected;
    for(i = 0; xopt != NULL && i < qp.n; i++) fail |= !(fabs(x[i]-xopt[i]) <= 1e-6);
    printf("%s: flag %d (expected %d), %d iterations%s\n",name,res.exitflag,expected,res.iter,fail ? " FAILED" : "");
    return fail;
}

int main(void){
    int fails = 0;
    // min v0 + v1 + 5e7*(d0^2 + d1^2) with bounds on v0, v1 and d0. Long steps along v0 and v1
    // leave rounding errors in the center, so the last step points out of the bound on v1.
    {
        c_float H[] = {0,0,0,0, 0,0,0,0, 0,0,1e8,0, 0,0,0,1e8}, f[] = {1,1,0,0}, A[] = {0,0,-0.9,0};
        c_float bu[] = {INF,INF,INF,INF,INF}, bl[] = {-1760.8,-448.2,-INF,-INF,10.01};
        const c_float xopt[] = {-1760.8,-448.2,-10.01/0.9,0};
        DAQPProblem qp = {4,5,4,H,f,A,bu,bl,NULL,NULL,0,0};
        fails += check("Bounded",qp,DAQP_EXIT_OPTIMAL,xopt);
        bl[0] = -INF;
        fails += check("Unbounded without a bound on v0",qp,DAQP_EXIT_UNBOUNDED,NULL);
    }
    // Unbounded problems where the direction without curvature follows a relaxed step
    {
        c_float H[] = {100,0,0, 0,1e5,0, 0,0,0}, f[] = {3,-2,4}, A[] = {-4,2,0}, bu[] = {2}, bl[] = {-INF};
        DAQPProblem qp = {3,1,0,H,f,A,bu,bl,NULL,NULL,0,0};
        fails += check("Unbounded, one constraint",qp,DAQP_EXIT_UNBOUNDED,NULL);
    }
    {
        c_float H[] = {1e6,0,0, 0,1e5,0, 0,0,0}, f[] = {4,-2,3}, A[] = {-4,1,1, -4,-3,0, -2,4,4};
        c_float bu[] = {19,10,2}, bl[] = {-INF,-INF,-INF};
        DAQPProblem qp = {3,3,0,H,f,A,bu,bl,NULL,NULL,0,0};
        fails += check("Unbounded, three constraints",qp,DAQP_EXIT_UNBOUNDED,NULL);
    }
    return fails != 0;
}
