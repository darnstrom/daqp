#include "api.h"
#include "utils.h"
#include <math.h>
#include <stdio.h>

static int check_bound_update(c_float h11){
    // min 0.5*x0^2 + 0.5*h11*x1^2 - 3*x0 - 3*x1, with bounds on x0 + x1
    c_float H[] = {1, 0, 0, h11};
    c_float f[] = {-3, -3};
    c_float A[] = {1, 1};
    c_float bu[] = {2};
    c_float bl[] = {-DAQP_INF};
    int sense[] = {0};
    DAQPProblem qp = {2, 1, 0, H, f, A, bu, bl, sense, NULL, 0, 0};
    DAQPWorkspace work = {0};
    c_float x[2], lam[1];
    DAQPResult res = {0};
    res.x = x;
    res.lam = lam;
    int failed = 0;

    int flag = setup_daqp(&qp, &work, NULL);
    if(flag < 0){
        printf("Initial setup failed with exit flag %d\n", flag);
        return 1;
    }
    daqp_solve(&res, &work);
    if(res.exitflag != DAQP_EXIT_OPTIMAL || fabs(x[0] + x[1] - 2) > 1e-5){
        printf("Initial solve failed with exit flag %d\n", res.exitflag);
        failed = 1;
    }

    bl[0] = 3;
    flag = daqp_update_ldp(DAQP_UPDATE_d, &work, &qp);
    if(flag != DAQP_EXIT_INFEASIBLE){
        printf("Expected infeasible bound update, got exit flag %d\n", flag);
        failed = 1;
    }
    for(int attempt = 0; attempt < 2; attempt++){
        daqp_solve(&res, &work);
        if(res.exitflag != DAQP_EXIT_INFEASIBLE){
            printf("Expected infeasible solve after rejected update, got exit flag %d\n", res.exitflag);
            failed = 1;
        }
    }

    bl[0] = 1;
    flag = daqp_update_ldp(DAQP_UPDATE_d, &work, &qp);
    daqp_solve(&res, &work);
    if(flag < 0 || res.exitflag != DAQP_EXIT_OPTIMAL || fabs(x[0] + x[1] - 2) > 1e-5){
        printf("Expected an optimal solve after correcting bounds, got update %d and solve %d\n",
                flag, res.exitflag);
        failed = 1;
    }

    // Corrected in place (without an update): the solve redoes the failed update
    bl[0] = 3;
    daqp_update_ldp(DAQP_UPDATE_d, &work, &qp);
    bl[0] = 1;
    daqp_solve(&res, &work);
    if(res.exitflag != DAQP_EXIT_OPTIMAL || fabs(x[0] + x[1] - 2) > 1e-5){
        printf("Expected an optimal solve after correcting bounds in place, got %d\n", res.exitflag);
        failed = 1;
    }

    // Other failed updates are reported with their own exit flag
    H[3] = -1;
    flag = daqp_update_ldp(DAQP_UPDATE_Rinv, &work, &qp);
    daqp_solve(&res, &work);
    if(flag != DAQP_EXIT_NONCONVEX || res.exitflag != DAQP_EXIT_NONCONVEX){
        printf("Expected a nonconvex update and solve, got update %d and solve %d\n", flag, res.exitflag);
        failed = 1;
    }
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
    return failed;
}

int main(void){
    int failed = check_bound_update(1);
    return check_bound_update(0) || failed;
}
