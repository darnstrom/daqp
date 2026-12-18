#include "api.h"
#include <math.h>
#include <stdio.h>

int main(void){
    // Minimize v0 + v1 + 5e7*(d0^2 + d1^2) with bounds on v0, v1 and d0.
    // The proximal step can move much farther in the zero-curvature v directions.
    c_float H[] = {0,0,0,0, 0,0,0,0, 0,0,1e8,0, 0,0,0,1e8};
    c_float f[] = {1,1,0,0}, A[] = {0,0,-0.9,0};
    c_float bl[] = {-1760.8,-448.2,-DAQP_INF,-DAQP_INF,10.01};
    c_float bu[] = {DAQP_INF,DAQP_INF,DAQP_INF,DAQP_INF,DAQP_INF};
    int sense[] = {0,0,0,0,0};
    DAQPProblem qp = {4,5,4,H,f,A,bu,bl,sense,NULL,0,0};
    c_float x[4], lam[5];
    DAQPResult res = {0};
    res.x = x; res.lam = lam;
    DAQPSettings settings;
    daqp_default_settings(&settings);
    settings.eps_prox = 1e-6;
    int fails = 0;

    daqp_quadprog(&res,&qp,&settings);
    printf("Bounded: flag %d, x = [%g, %g, %g, %g]\n",res.exitflag,x[0],x[1],x[2],x[3]);
    if(res.exitflag != DAQP_EXIT_OPTIMAL ||
            !(fabs(x[0]+1760.8) <= 1e-6 && fabs(x[1]+448.2) <= 1e-6 &&
                fabs(x[2]+10.01/0.9) <= 1e-6 && fabs(x[3]) <= 1e-6))
        fails++;

    // Without the lower bound on v0, there is an unblocked null direction.
    bl[0] = -DAQP_INF;
    daqp_quadprog(&res,&qp,&settings);
    printf("Unbounded: flag %d\n",res.exitflag);
    if(res.exitflag != DAQP_EXIT_UNBOUNDED) fails++;

    return fails != 0;
}
