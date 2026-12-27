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

static int check_solve(DAQPWorkspace *work, int flag, int exitflag, c_float x0, c_float x1){
    c_float x[2], lam[3];
    DAQPResult res = {0};
    res.x = x;
    res.lam = lam;
    daqp_solve(&res, work);
    if(res.exitflag == exitflag && (exitflag < 0 ? flag == exitflag :
                flag >= 0 && fabs(x[0]-x0) < 1e-6 && fabs(x[1]-x1) < 1e-6)) return 0;
    printf("Expected %d (%g, %g), got update %d and solve %d\n", exitflag, x0, x1, flag, res.exitflag);
    return 1;
}

// The type of problem (feasibility/LP/QP) cannot be changed by an update
static int check_type_change(int mask, c_float *H0, c_float *f0, c_float *H, c_float *f){
    c_float A[] = {1, 1}, bu[] = {1, 1, 1.5}, bl[] = {-1, -1, -1.5};
    DAQPProblem qp = {2, 3, 2, H0, f0, A, bu, bl, NULL, NULL, 0, 0};
    DAQPWorkspace work = {0};
    if(setup_daqp(&qp, &work, NULL) < 0) return 1;
    qp.H = H;
    qp.f = f;
    // The old problem should not be solved after the refused update
    int failed = check_solve(&work, daqp_update_ldp(mask, &work, &qp), DAQP_EXIT_UNSUPPORTED, 0, 0);
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
    return failed;
}

// Introduce and remove f, with x0 + x1 = 1
static int check_f_update(int eq_reduction, c_float eps_prox){
    c_float H[] = {1, 0, 0, 1}, Hsing[] = {1, 0, 0, 0}, f[] = {-1, 1}, A[] = {1, 1};
    c_float bu[] = {5, 5, 1}, bl[] = {-5, -5, 1};
    int sense[] = {0, 0, DAQP_ACTIVE+DAQP_IMMUTABLE};
    DAQPProblem qp = {2, 3, 2, H, NULL, A, bu, bl, sense, NULL, 0, 0};
    DAQPWorkspace work = {0};
    allocate_daqp_settings(&work);
    work.settings->eq_reduction = eq_reduction;
    work.settings->eps_prox = eps_prox;
    int failed = check_solve(&work, setup_daqp(&qp, &work, NULL), 1, 0.5, 0.5);
    qp.f = f;
    failed |= check_solve(&work, daqp_update_ldp(DAQP_UPDATE_v, &work, &qp), 1, 1.5, -0.5);
    qp.f = NULL;
    failed |= check_solve(&work, daqp_update_ldp(DAQP_UPDATE_v, &work, &qp), 1, 0.5, 0.5);
    // The linear term from the proximal iterations should not remain either
    qp.H = Hsing;
    failed |= check_solve(&work, daqp_update_ldp(DAQP_UPDATE_Rinv, &work, &qp), 1, 0, 1);
    qp.H = H;
    failed |= check_solve(&work, daqp_update_ldp(DAQP_UPDATE_Rinv, &work, &qp), 1, 0.5, 0.5);
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
    return failed;
}

// Removing f without DAQP_UPDATE_v keeps the old f, also when forming d (-1 <= x0 + x1 <= 1)
static int check_unmarked_f_removal(void){
    c_float H[] = {1, 0, 0, 1}, f[] = {-3, -3}, A[] = {1, 1};
    c_float bu[] = {5, 5, 1}, bl[] = {-5, -5, -1};
    DAQPProblem qp = {2, 3, 2, H, f, A, bu, bl, NULL, NULL, 0, 0};
    DAQPWorkspace work = {0};
    int failed = check_solve(&work, setup_daqp(&qp, &work, NULL), 1, 0.5, 0.5);
    qp.f = NULL;
    failed |= check_solve(&work, daqp_update_ldp(DAQP_UPDATE_d, &work, &qp), 1, 0.5, 0.5);
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
    return failed;
}

// An asymmetric AVI without f, from setup or after removing it, with x0 + x1 <= -1
static int check_avi_f_update(void){
    c_float H[] = {2, 1, -1, 2}, f[] = {-3, 1}, A[] = {1, 1};
    c_float bu[] = {5, 5, -1}, bl[] = {-5, -5, -DAQP_INF};
    DAQPProblem qp = {2, 3, 2, H, NULL, A, bu, bl, NULL, NULL, 0, 1};
    DAQPWorkspace work = {0};
    int failed = check_solve(&work, setup_daqp(&qp, &work, NULL), 1, -0.25, -0.75);
    qp.f = f;
    failed |= check_solve(&work, daqp_update_ldp(DAQP_UPDATE_v, &work, &qp), 1, 0.75, -1.75);
    qp.f = NULL;
    failed |= check_solve(&work, daqp_update_ldp(DAQP_UPDATE_v, &work, &qp), 1, -0.25, -0.75);
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
    return failed;
}

// Changes marked in a refused update should not be lost in the next update
static int check_refused_update(int eq_reduction){
    c_float H[] = {1, 0, 0, 1}, f0[] = {0, 0}, f[] = {-1, 1};
    c_float A0[] = {1, 1}, A[] = {1, 3};
    c_float bu[] = {5, 5, 0}, bl[] = {-5, -5, 0};
    int sense[] = {0, 0, DAQP_ACTIVE+DAQP_IMMUTABLE};
    DAQPProblem qp = {2, 3, 2, H, f0, A0, bu, bl, sense, NULL, 0, 0};
    DAQPWorkspace work = {0};
    allocate_daqp_settings(&work);
    work.settings->eq_reduction = eq_reduction;
    int failed = check_solve(&work, setup_daqp(&qp, &work, NULL), 1, 0, 0);
    // (the response to f is reused after this, since the right-hand side is zero)
    failed |= check_solve(&work, daqp_update_ldp(DAQP_UPDATE_d, &work, &qp), 1, 0, 0);
    qp.H = NULL;
    qp.f = f;
    failed |= check_solve(&work, daqp_update_ldp(DAQP_UPDATE_Rinv+DAQP_UPDATE_v, &work, &qp),
            DAQP_EXIT_UNSUPPORTED, 0, 0);
    qp.H = H;
    failed |= check_solve(&work, daqp_update_ldp(DAQP_UPDATE_d, &work, &qp), 1, 1, -1);
    qp.H = NULL;
    qp.A = A;
    failed |= check_solve(&work, daqp_update_ldp(DAQP_UPDATE_Rinv+DAQP_UPDATE_M, &work, &qp),
            DAQP_EXIT_UNSUPPORTED, 0, 0);
    qp.H = H;
    failed |= check_solve(&work, daqp_update_ldp(DAQP_UPDATE_d, &work, &qp), 1, 1.2, -0.4);
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
    return failed;
}

int main(void){
    c_float H[] = {1, 0, 0, 1}, f[] = {-1, 1};
    int failed = check_bound_update(1);
    failed |= check_bound_update(0);
    failed |= check_type_change(DAQP_UPDATE_Rinv, NULL, f, H, f);
    failed |= check_type_change(DAQP_UPDATE_Rinv, H, f, NULL, f);
    failed |= check_type_change(DAQP_UPDATE_v, NULL, NULL, NULL, f);
    failed |= check_type_change(DAQP_UPDATE_v, NULL, f, NULL, NULL);
    failed |= check_f_update(-1, DAQP_DEFAULT_EPS_PROX);
    failed |= check_f_update(1, DAQP_DEFAULT_EPS_PROX);
    failed |= check_unmarked_f_removal();
    failed |= check_avi_f_update();
    failed |= check_refused_update(-1);
    failed |= check_refused_update(1);
    // Proximal iterations also for a nonsingular Hessian
    failed |= check_f_update(-1, 1e-4);
    failed |= check_f_update(1, 1e-4);
    return failed;
}
