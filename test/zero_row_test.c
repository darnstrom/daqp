// Zero rows in A (0'x in [bl, bu]) are omitted from the LDP. Checks that
// a soft one still gets its multiplier, objective penalty and slack, that it
// survives updates of the sense alone, and that one-sided soft weights are respected
#include "api.h"
#include "utils.h"
#include <math.h>
#include <stdio.h>

static int fails = 0;

static void solve_and_check(DAQPWorkspace *work, const char *name, int flag,
        c_float lam1, c_float fval, c_float slack){
    c_float x[2], lam[2];
    DAQPResult res = {0};
    res.x = x; res.lam = lam;
    daqp_solve(&res, work);
    if(res.exitflag != flag || (flag > 0 && (fabs(x[0]-1) > 1e-10 || fabs(x[1]-1) > 1e-10 ||
                    fabs(lam[0]-2) > 1e-10 || fabs(lam[1]-lam1) > 1e-10 ||
                    fabs(res.fval-fval) > 1e-10 || fabs(res.soft_slack-slack) > 1e-10))){
        printf("FAIL %s: flag %d, x [%g %g], lam [%g %g], fval %g, slack %g\n", name,
                res.exitflag, x[0], x[1], lam[0], lam[1], res.fval, res.soft_slack);
        fails++;
    }
}

static void update_and_check(DAQPWorkspace *work, DAQPProblem *qp, int mask, const char *name,
        int flag, c_float lam1, c_float fval, c_float slack){
    if(daqp_update_ldp(mask, work, qp) < 0){
        if(flag != DAQP_EXIT_INFEASIBLE){ printf("FAIL %s: update failed\n", name); fails++; }
        return;
    }
    solve_and_check(work, name, flag, lam1, fval, slack);
}

int main(void){
    // min x0^2 + 2 x1^2 - 4 x0 - 4 x1 s.t. x0 <= 1 and the zero row 1. The
    // solution is x = [1, 1] (lam0 = 2, fval = -5), plus the penalty
    // w v + v^2/(2 rho) of the violation v of row 1 (lam1 = +-(w + v/rho))
    c_float H[] = {2, 0, 0, 4}, f[] = {-4, -4}, A[] = {0, 0};
    c_float bu[] = {1, -1}, bl[] = {-10, -DAQP_INF};
    int sense[] = {0, DAQP_SOFT};
    DAQPProblem qp = {2, 2, 1, H, f, A, bu, bl, sense, NULL, 0, 0};
    DAQPSettings settings;
    daqp_default_settings(&settings);
    settings.rho_soft = 0.25;
    settings.w_soft = 1.5;
    DAQPWorkspace work = {0};
    work.settings = &settings;
    if(setup_daqp(&qp, &work, NULL) < 0){ printf("FAIL setup\n"); return 1; }

    // 0'x <= -1 (v = 1)
    solve_and_check(&work, "upper", DAQP_EXIT_SOFT_OPTIMAL, 5.5, -1.5, 1);
    // 0'x >= 1.5 (v = 1.5)
    bu[1] = DAQP_INF; bl[1] = 1.5;
    update_and_check(&work, &qp, DAQP_UPDATE_d+DAQP_UPDATE_sense, "lower",
            DAQP_EXIT_SOFT_OPTIMAL, -7.5, 1.75, 1.5);
    // Updating the sense alone to hard keeps the row a zero row
    sense[1] = 0;
    update_and_check(&work, &qp, DAQP_UPDATE_sense, "hard", DAQP_EXIT_INFEASIBLE, 0, 0, 0);
    // A violation within primal_tol is accepted no matter how the problem is updated
    bl[1] = 1e-8;
    update_and_check(&work, &qp, DAQP_UPDATE_M+DAQP_UPDATE_d+DAQP_UPDATE_sense, "within tol (M)",
            DAQP_EXIT_OPTIMAL, 0, -5, 0);
    update_and_check(&work, &qp, DAQP_UPDATE_d+DAQP_UPDATE_sense, "within tol (sense)",
            DAQP_EXIT_OPTIMAL, 0, -5, 0);
    // A row that becomes a zero row: 0'x >= 3 (v = 3)
    sense[1] = DAQP_SOFT; A[1] = 1; bl[1] = 3;
    if(daqp_update_ldp(DAQP_UPDATE_M+DAQP_UPDATE_d+DAQP_UPDATE_sense, &work, &qp) < 0){
        printf("FAIL nonzero: update failed\n"); fails++;
    }
    A[1] = 0;
    update_and_check(&work, &qp, DAQP_UPDATE_M, "zeroed", DAQP_EXIT_SOFT_OPTIMAL, -13.5, 17.5, 3);

#ifdef DAQP_SOFT_WEIGHTS
    // Only the upper side of row 1 is soft (rho = 0.5)
    c_float rho_l[] = {0, 0}, rho_u[] = {0, 0.5};
    settings.rho_soft = 0;
    if(daqp_set_soft_weights(&work, rho_l, rho_u, NULL, NULL) == 0){
        printf("FAIL set_soft_weights\n"); fails++;
    }
    bu[1] = -1; bl[1] = -DAQP_INF; // v = 1
    update_and_check(&work, &qp, DAQP_UPDATE_d, "soft upper side",
            DAQP_EXIT_SOFT_OPTIMAL, 3.5, -2.5, 1);
    bu[1] = DAQP_INF; bl[1] = 1;
    update_and_check(&work, &qp, DAQP_UPDATE_d, "hard lower side", DAQP_EXIT_INFEASIBLE, 0, 0, 0);
#endif

    work.settings = NULL;
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
    if(fails == 0) printf("All zero-row tests passed.\n");
    return fails > 0;
}
