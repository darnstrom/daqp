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

// The type of problem (feasibility/LP/QP) cannot be changed by an update
static int check_null_update(int mask, c_float *H0, c_float *f0, c_float *H, c_float *f){
    c_float A[] = {1, 1};
    c_float bu[] = {1, 1, 1.5};
    c_float bl[] = {-1, -1, -1.5};
    int sense[] = {0, 0, 0};
    DAQPProblem qp = {2, 3, 2, H0, f0, A, bu, bl, sense, NULL, 0, 0};
    DAQPWorkspace work = {0};
    c_float x[2], lam[3];
    DAQPResult res = {0};
    res.x = x;
    res.lam = lam;
    int failed = 0;

    int flag = setup_daqp(&qp, &work, NULL);
    if(flag < 0){
        printf("Setup with NULL data failed with exit flag %d\n", flag);
        return 1;
    }
    daqp_solve(&res, &work);
    if(res.exitflag != DAQP_EXIT_OPTIMAL){
        printf("Solve with NULL data failed with exit flag %d\n", res.exitflag);
        failed = 1;
    }

    // The old problem should not be solved after the refused update
    qp.H = H;
    qp.f = f;
    flag = daqp_update_ldp(mask, &work, &qp);
    daqp_solve(&res, &work);
    if(flag != DAQP_EXIT_UNSUPPORTED || res.exitflag != DAQP_EXIT_UNSUPPORTED){
        printf("Expected an unsupported update and solve, got update %d and solve %d\n", flag, res.exitflag);
        failed = 1;
    }

    // The workspace is still usable for the problem it was set up for
    qp.H = H0;
    qp.f = f0;
    flag = daqp_update_ldp(mask, &work, &qp);
    daqp_solve(&res, &work);
    if(flag < 0 || res.exitflag != DAQP_EXIT_OPTIMAL){
        printf("Expected an optimal solve after restoring the data, got update %d and solve %d\n",
                flag, res.exitflag);
        failed = 1;
    }
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
    return failed;
}

// A linear term can be introduced in a problem with a Hessian
static int check_introduced_f(c_float *H, c_float *f, int type){
    c_float A[] = {1, 1};
    c_float bu[] = {1, 1, 1.5};
    c_float bl[] = {-1, -1, -1.5};
    int sense[] = {0, 0, 0};
    DAQPProblem qp = {2, 3, 2, H, NULL, A, bu, bl, sense, NULL, 0, type};
    DAQPWorkspace work = {0};
    c_float x[2], lam[3];
    DAQPResult res = {0};
    res.x = x;
    res.lam = lam;
    int failed = 0;

    int flag = setup_daqp(&qp, &work, NULL);
    if(flag < 0){
        printf("Setup with NULL data failed with exit flag %d\n", flag);
        return 1;
    }
    // Should give the same solution as a new setup
    c_float xref[2], lamref[3];
    DAQPWorkspace ref = {0};
    DAQPResult res_ref = {0};
    res_ref.x = xref;
    res_ref.lam = lamref;
    qp.f = f;
    flag = daqp_update_ldp(DAQP_UPDATE_v, &work, &qp);
    daqp_solve(&res, &work);
    if(setup_daqp(&qp, &ref, NULL) < 0) failed = 1;
    else{
        daqp_solve(&res_ref, &ref);
        if(flag < 0 || res.exitflag != DAQP_EXIT_OPTIMAL || res_ref.exitflag != DAQP_EXIT_OPTIMAL ||
                fabs(x[0]-xref[0]) > 1e-6 || fabs(x[1]-xref[1]) > 1e-6){
            printf("Introduced data: update %d, solve %d, x = (%g, %g), expected (%g, %g)\n",
                    flag, res.exitflag, x[0], x[1], xref[0], xref[1]);
            failed = 1;
        }
        free_daqp_workspace(&ref);
        free_daqp_ldp(&ref);
    }
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
    return failed;
}

// Solve the problem in work and compare with the expected solution
static int check_solution(DAQPWorkspace *work, int flag, c_float x0, c_float x1){
    c_float x[2], lam[4];
    DAQPResult res = {0};
    res.x = x;
    res.lam = lam;
    daqp_solve(&res, work);
    if(flag >= 0 && res.exitflag == DAQP_EXIT_OPTIMAL && fabs(x[0]-x0) < 1e-6 && fabs(x[1]-x1) < 1e-6)
        return 0;
    printf("Update %d, solve %d, x = (%g, %g), expected (%g, %g)\n", flag, res.exitflag, x[0], x[1], x0, x1);
    return 1;
}

// The previous linear term (or proximal term) should not remain when f is NULL
static int check_removed_f(int eq_reduction){
    c_float H[] = {1, 0, 0, 1}, Hsing[] = {1, 0, 0, 0}, f[] = {-1, 1}, A[] = {1, 1};
    c_float bu[] = {5, 5, 1}, bl[] = {-5, -5, 1};
    int sense[] = {0, 0, DAQP_ACTIVE+DAQP_IMMUTABLE};
    DAQPProblem qp = {2, 3, 2, H, f, A, bu, bl, sense, NULL, 0, 0};
    DAQPWorkspace work = {0};
    allocate_daqp_settings(&work);
    work.settings->eq_reduction = eq_reduction;
    int failed = check_solution(&work, setup_daqp(&qp, &work, NULL), 1.5, -0.5);
    qp.f = NULL;
    failed |= check_solution(&work, daqp_update_ldp(DAQP_UPDATE_v, &work, &qp), 0.5, 0.5);
    qp.H = Hsing;
    failed |= check_solution(&work, daqp_update_ldp(DAQP_UPDATE_Rinv, &work, &qp), 0, 1);
    qp.H = H;
    failed |= check_solution(&work, daqp_update_ldp(DAQP_UPDATE_Rinv, &work, &qp), 0.5, 0.5);
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
    return failed;
}

// A change of sense in a refused update should not be lost
static int check_refused_sense(int eq_reduction){
    c_float H[] = {1, 0, 0, 1}, f[] = {-1, 1}, A[] = {1, 1, 1, 0};
    c_float bu[] = {5, 5, 1, 0.75}, bl[] = {-5, -5, 1, -5};
    int sense[] = {0, 0, DAQP_ACTIVE+DAQP_IMMUTABLE, 0};
    DAQPProblem qp = {2, 4, 2, NULL, f, A, bu, bl, sense, NULL, 0, 0};
    DAQPWorkspace work = {0};
    allocate_daqp_settings(&work);
    work.settings->eq_reduction = eq_reduction;
    int failed = check_solution(&work, setup_daqp(&qp, &work, NULL), 0.75, 0.25);
    qp.H = H;
    sense[3] = DAQP_IMMUTABLE; // Disable the last constraint
    failed |= daqp_update_ldp(DAQP_UPDATE_Rinv+DAQP_UPDATE_sense, &work, &qp) != DAQP_EXIT_UNSUPPORTED;
    qp.H = NULL;
    failed |= check_solution(&work, daqp_update_ldp(DAQP_UPDATE_Rinv, &work, &qp), 5, -4);
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
    return failed;
}

int main(void){
    c_float Hns[] = {2, 1, -1, 2};
    c_float H[] = {2, 0.5, 0.5, 1};
    c_float f[] = {-1, 1};
    int failed = check_bound_update(1);
    failed |= check_bound_update(0);
    failed |= check_null_update(DAQP_UPDATE_Rinv, NULL, f, H, f); // LP -> QP (#307)
    failed |= check_introduced_f(H, f, 0); // (#308)
    failed |= check_introduced_f(Hns, f, 1); // Nonsymmetric AVI
    failed |= check_null_update(DAQP_UPDATE_v, NULL, NULL, NULL, f);
    for(int eq_reduction = -1; eq_reduction <= 1; eq_reduction += 2){
        failed |= check_removed_f(eq_reduction);
        failed |= check_refused_sense(eq_reduction);
    }
    return failed;
}
