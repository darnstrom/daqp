// Zero constraint rows (A[i, :] = 0):
//   1. Bounds + sense updates (without DAQP_UPDATE_M) and unconstrained checks
//      on zero rows whose violation lies between zero_tol and primal_tol.
//   2. One-sided soft zero rows (rho_soft = 0, only one side has rho > 0) at
//      setup with pre-allocated soft weights and after bounds/sense updates.
//   3. Violated soft zero rows reporting DAQP_EXIT_SOFT_OPTIMAL, exact dual
//      multipliers, objective penalty, and soft_slack across initial solves,
//      DAQP_UPDATE_M transitions, and DAQP_UPDATE_d | DAQP_UPDATE_sense updates.
//
// Build: gcc -O2 -Iinclude test/zero_row_test.c build/libdaqpstat.a -lm
#include "api.h"
#include "constants.h"
#include "utils.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static int fails = 0;

static void check(int cond, const char *name, const char *detail){
    if(!cond){
        fails++;
        printf("FAIL [%s]: %s\n", name, detail);
    }
}

static int near(c_float a, c_float b, c_float tol){
    return fabs(a - b) <= tol;
}

// Helper: returns 1 if either daqp_update_ldp or a subsequent daqp_solve
// reports DAQP_EXIT_INFEASIBLE (keeps assertions independent of where an
// implementation detects zero-row infeasibility).
static int update_is_infeasible(int mask, DAQPWorkspace *work, DAQPProblem *qp){
    int flag = daqp_update_ldp(mask, work, qp);
    if(flag == DAQP_EXIT_INFEASIBLE) return 1;
    if(flag < 0) return 0;
    c_float x[4] = {0}, lam[4] = {0};
    DAQPResult res;
    memset(&res, 0, sizeof(res));
    res.x = x;
    res.lam = lam;
    daqp_solve(&res, work);
    return res.exitflag == DAQP_EXIT_INFEASIBLE;
}

// ---------------------------------------------------------------------------
// 1. Bounds + DAQP_UPDATE_sense on a zero row (0' x = 1e-8) and
//    daqp_check_unconstrained for violations in (zero_tol, primal_tol].
// ---------------------------------------------------------------------------
static void test_sense_update_zero_row_infeasible(void){
    c_float H[4] = {1.0, 0.0, 0.0, 1.0};
    c_float f[2] = {0.0, 0.0};
    c_float A[2] = {0.0, 0.0};
    c_float bu[1] = {1.0}, bl[1] = {-1.0};
    int sense[1] = {0};
    DAQPProblem qp = {2, 1, 0, H, f, A, bu, bl, sense, NULL, 0, 0};

    DAQPSettings settings;
    daqp_default_settings(&settings);

    DAQPWorkspace work;
    memset(&work, 0, sizeof(work));
    work.settings = &settings;
    check(setup_daqp(&qp, &work, NULL) > 0, "1a_setup", "initial feasible zero-row setup failed");

    c_float x[2] = {0}, lam[1] = {0};
    DAQPResult res;
    memset(&res, 0, sizeof(res));
    res.x = x;
    res.lam = lam;
    daqp_solve(&res, &work);
    check(res.exitflag == DAQP_EXIT_OPTIMAL, "1a_initial_solve", "expected OPTIMAL");

    // Update bounds to 0' x = 1e-8 (between zero_tol=1e-11 and primal_tol=1e-6)
    // together with DAQP_UPDATE_sense (no DAQP_UPDATE_M).
    bu[0] = 1e-8;
    bl[0] = 1e-8;
    sense[0] = 0;
    check(update_is_infeasible(DAQP_UPDATE_d | DAQP_UPDATE_sense, &work, &qp),
          "1a_eq_bounds_and_sense", "0' x = 1e-8 with DAQP_UPDATE_sense must be INFEASIBLE");

    // Same with explicit equality sense bits.
    sense[0] = DAQP_ACTIVE | DAQP_IMMUTABLE;
    check(update_is_infeasible(DAQP_UPDATE_d | DAQP_UPDATE_sense, &work, &qp),
          "1a_explicit_eq_sense", "explicit equality 0' x = 1e-8 must be INFEASIBLE");

    // Same with non-equality hard bounds 1e-8 <= 0' x <= 1 and sense == NULL.
    bu[0] = 1.0;
    bl[0] = 1e-8;
    qp.sense = NULL;
    check(update_is_infeasible(DAQP_UPDATE_d | DAQP_UPDATE_sense, &work, &qp),
          "1b_ineq_null_sense", "1e-8 <= 0' x <= 1 with sense=NULL must be INFEASIBLE");

    // Making the row ignored via DAQP_UPDATE_sense must restore feasibility.
    bu[0] = -1.0;
    bl[0] = -DAQP_INF;
    sense[0] = DAQP_IMMUTABLE;
    qp.sense = sense;
    check(daqp_update_ldp(DAQP_UPDATE_d | DAQP_UPDATE_sense, &work, &qp) >= 0,
          "1c_ignored_update", "ignored zero row update should succeed");
    daqp_solve(&res, &work);
    check(res.exitflag == DAQP_EXIT_OPTIMAL && near(lam[0], 0.0, 1e-12),
          "1c_ignored_solve", "ignored zero row must be OPTIMAL with lam=0");

    // Toggling from soft to hard via DAQP_UPDATE_sense alone must detect infeasibility.
    sense[0] = DAQP_SOFT;
    check(daqp_update_ldp(DAQP_UPDATE_sense, &work, &qp) >= 0,
          "1d_soft_update", "softening zero row should succeed");
    sense[0] = 0;
    check(update_is_infeasible(DAQP_UPDATE_sense, &work, &qp),
          "1d_hard_sense_only", "hardening violated zero row via DAQP_UPDATE_sense must be INFEASIBLE");

    work.settings = NULL;
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);

    // One-shot daqp_quadprog (uses DAQP_UPDATE_unconstrained) must not accept
    // a hard zero row whose violation lies in (zero_tol, primal_tol].
    bu[0] = 1.0;
    bl[0] = 1e-8;
    sense[0] = 0;
    qp.sense = sense;
    daqp_quadprog(&res, &qp, &settings);
    check(res.exitflag == DAQP_EXIT_INFEASIBLE,
          "1e_quadprog_unconstrained_ineq", "daqp_quadprog on 1e-8 <= 0' x <= 1 must be INFEASIBLE");

    bu[0] = 1e-8;
    bl[0] = 1e-8;
    daqp_quadprog(&res, &qp, &settings);
    check(res.exitflag == DAQP_EXIT_INFEASIBLE,
          "1e_quadprog_unconstrained_eq", "daqp_quadprog on 0' x = 1e-8 must be INFEASIBLE");
}

// ---------------------------------------------------------------------------
// 2. One-sided soft zero rows (rho_soft = 0, only one side has rho > 0).
// ---------------------------------------------------------------------------
static void test_one_sided_soft_zero_row(void){
    c_float H[4] = {1.0, 0.0, 0.0, 1.0};
    c_float f[2] = {0.0, 0.0};
    c_float A[2] = {0.0, 0.0};
    c_float bu[1] = {2.0}, bl[1] = {1.0};
    int sense[1] = {DAQP_SOFT};
    DAQPProblem qp = {2, 1, 0, H, f, A, bu, bl, sense, NULL, 0, 0};

    DAQPSettings settings;
    daqp_default_settings(&settings);
    settings.rho_soft = 0.0;

    // 2a: DAQP_SOFT with rho_soft = 0 and no per-side weights -> hard -> INFEASIBLE.
    {
        c_float x[2] = {0}, lam[1] = {0};
        DAQPResult res;
        memset(&res, 0, sizeof(res));
        res.x = x;
        res.lam = lam;
        daqp_quadprog(&res, &qp, &settings);
        check(res.exitflag == DAQP_EXIT_INFEASIBLE,
              "2a_zero_rho_soft_quadprog", "DAQP_SOFT with rho_soft=0 on 1 <= 0' x <= 2 must be INFEASIBLE");
    }

#ifdef DAQP_SOFT_WEIGHTS
    // 2b: Pre-allocated one-sided soft weights at setup:
    //     1 <= 0' x <= 2 with rho_soft = 0, rho_us = 0.5, rho_ls = 0 (lower is hard!).
    {
        DAQPWorkspace work;
        memset(&work, 0, sizeof(work));
        work.settings = &settings;
        allocate_daqp_workspace(&work, qp.n, 1);
        work.m = qp.m;
        check(daqp_allocate_soft_weights(&work) != 0,
              "2b_alloc_weights", "daqp_allocate_soft_weights failed");
        c_float rho_l[1] = {0.0}, rho_u[1] = {0.5};
        check(daqp_set_soft_weights(&work, rho_l, rho_u, NULL, NULL) != 0,
              "2b_set_weights", "daqp_set_soft_weights failed");
        int flag = setup_daqp_ldp(&work, &qp, 0);
        int infeasible = (flag == DAQP_EXIT_INFEASIBLE);
        if(flag >= 0){
            c_float x[2] = {0}, lam[1] = {0};
            DAQPResult res;
            memset(&res, 0, sizeof(res));
            res.x = x;
            res.lam = lam;
            daqp_solve(&res, &work);
            infeasible = (res.exitflag == DAQP_EXIT_INFEASIBLE);
            free_daqp_ldp(&work);
        }
        check(infeasible, "2b_setup_hard_lower_violated",
              "1 <= 0' x <= 2 with rho_soft=0, rho_u=0.5, rho_l=0 must be INFEASIBLE");
        work.settings = NULL;
        free_daqp_workspace(&work);
    }

    // 2c: Mirror at setup: -2 <= 0' x <= -1 with rho_soft = 0, rho_ls = 0.5, rho_us = 0.
    {
        bu[0] = -1.0;
        bl[0] = -2.0;
        DAQPWorkspace work;
        memset(&work, 0, sizeof(work));
        work.settings = &settings;
        allocate_daqp_workspace(&work, qp.n, 1);
        work.m = qp.m;
        check(daqp_allocate_soft_weights(&work) != 0,
              "2c_alloc_weights", "daqp_allocate_soft_weights failed");
        c_float rho_l[1] = {0.5}, rho_u[1] = {0.0};
        check(daqp_set_soft_weights(&work, rho_l, rho_u, NULL, NULL) != 0,
              "2c_set_weights", "daqp_set_soft_weights failed");
        int flag = setup_daqp_ldp(&work, &qp, 0);
        int infeasible = (flag == DAQP_EXIT_INFEASIBLE);
        if(flag >= 0){
            c_float x[2] = {0}, lam[1] = {0};
            DAQPResult res;
            memset(&res, 0, sizeof(res));
            res.x = x;
            res.lam = lam;
            daqp_solve(&res, &work);
            infeasible = (res.exitflag == DAQP_EXIT_INFEASIBLE);
            free_daqp_ldp(&work);
        }
        check(infeasible, "2c_setup_hard_upper_violated",
              "-2 <= 0' x <= -1 with rho_soft=0, rho_l=0.5, rho_u=0 must be INFEASIBLE");
        work.settings = NULL;
        free_daqp_workspace(&work);
    }

    // 2d: Feasible setup -> set one-sided weights -> bounds + sense update to violated hard side.
    {
        bu[0] = 2.0;
        bl[0] = -1.0;
        sense[0] = DAQP_SOFT;
        DAQPWorkspace work;
        memset(&work, 0, sizeof(work));
        work.settings = &settings;
        check(setup_daqp(&qp, &work, NULL) > 0, "2d_setup", "feasible setup failed");

        c_float rho_l[1] = {0.0}, rho_u[1] = {0.5};
        check(daqp_set_soft_weights(&work, rho_l, rho_u, NULL, NULL) != 0,
              "2d_set_weights", "daqp_set_soft_weights failed");

        // Violate hard lower side: 1 <= 0' x <= 2 -> INFEASIBLE (bounds-only and bounds+sense).
        bu[0] = 2.0;
        bl[0] = 1.0;
        check(update_is_infeasible(DAQP_UPDATE_d, &work, &qp),
              "2d_update_hard_lower_d", "1 <= 0' x <= 2 after d update must be INFEASIBLE");
        check(update_is_infeasible(DAQP_UPDATE_d | DAQP_UPDATE_sense, &work, &qp),
              "2d_update_hard_lower_sense", "1 <= 0' x <= 2 after d|sense update must be INFEASIBLE");

        // Violate soft upper side: -2 <= 0' x <= -1 -> SOFT_OPTIMAL with lam = 1 / 0.5 = 2.
        bu[0] = -1.0;
        bl[0] = -2.0;
        check(daqp_update_ldp(DAQP_UPDATE_d | DAQP_UPDATE_sense, &work, &qp) >= 0,
              "2d_update_soft_upper", "-2 <= 0' x <= -1 on soft upper side should be feasible");
        c_float x[2] = {0}, lam[1] = {0};
        DAQPResult res;
        memset(&res, 0, sizeof(res));
        res.x = x;
        res.lam = lam;
        daqp_solve(&res, &work);
        check(res.exitflag == DAQP_EXIT_SOFT_OPTIMAL &&
              near(lam[0], 2.0, 1e-10) &&
              near(res.fval, 1.0, 1e-10) &&
              near(res.soft_slack, 1.0, 1e-10),
              "2d_solve_soft_upper", "soft upper side must give SOFT_OPTIMAL, lam=2, fval=1, slack=1");

        work.settings = NULL;
        free_daqp_workspace(&work);
        free_daqp_ldp(&work);
    }
#endif
}

// ---------------------------------------------------------------------------
// 3. Violated soft zero rows: exact lam, fval, soft_slack, and exitflag across
//    initial solve, DAQP_UPDATE_M, and DAQP_UPDATE_d | DAQP_UPDATE_sense.
// ---------------------------------------------------------------------------
static void test_violated_soft_zero_row(void){
    // min 0.5*(2 x0^2 + 4 x1^2) - 4 x0 - 4 x1
    // s.t. -10 <= x0 <= 1   (active upper: x* = [1, 1], lam0 = 2, J_qp = -5)
    //      bl1 <= A1 x <= bu1  (row 1: zero row, soft)
    c_float H[4] = {2.0, 0.0, 0.0, 4.0};
    c_float f[2] = {-4.0, -4.0};
    c_float A[2] = {0.0, 0.0};
    c_float bu[2] = {1.0, -1.0};
    c_float bl[2] = {-10.0, -DAQP_INF};
    int sense[2] = {0, DAQP_SOFT};
    DAQPProblem qp = {2, 2, 1, H, f, A, bu, bl, sense, NULL, 0, 0};

    DAQPSettings settings;
    daqp_default_settings(&settings);
    settings.rho_soft = 0.25;
    settings.w_soft = 1.5;

    DAQPWorkspace work;
    memset(&work, 0, sizeof(work));
    work.settings = &settings;
    check(setup_daqp(&qp, &work, NULL) > 0, "3a_setup", "setup failed");

    c_float x[2] = {0}, lam[2] = {0};
    DAQPResult res;
    memset(&res, 0, sizeof(res));
    res.x = x;
    res.lam = lam;

    // 3a: Initial solve with violated upper soft zero row (0' x <= -1, v = 1):
    //     lam1 = +(w + v/rho) = +(1.5 + 4) = 5.5
    //     penalty = w*v + 0.5*v^2/rho = 1.5 + 2.0 = 3.5 -> fval = -5 + 3.5 = -1.5
    daqp_solve(&res, &work);
    check(res.exitflag == DAQP_EXIT_SOFT_OPTIMAL, "3a_exitflag", "expected SOFT_OPTIMAL");
    check(near(x[0], 1.0, 1e-10) && near(x[1], 1.0, 1e-10), "3a_x", "x should be [1, 1]");
    check(near(lam[0], 2.0, 1e-10) && near(lam[1], 5.5, 1e-10), "3a_lam", "lam should be [2, 5.5]");
    check(near(res.fval, -1.5, 1e-10), "3a_fval", "fval should be -1.5");
    check(near(res.soft_slack, 1.0, 1e-10), "3a_slack", "soft_slack should be 1.0");

    // 3b: Update to violated lower soft zero row (0' x >= 1.5, v = 1.5) via d | sense:
    //     lam1 = -(w + v/rho) = -(1.5 + 6) = -7.5
    //     penalty = 1.5*1.5 + 0.5*2.25/0.25 = 2.25 + 4.5 = 6.75 -> fval = -5 + 6.75 = 1.75
    bu[1] = DAQP_INF;
    bl[1] = 1.5;
    sense[1] = DAQP_SOFT;
    check(daqp_update_ldp(DAQP_UPDATE_d | DAQP_UPDATE_sense, &work, &qp) >= 0,
          "3b_update", "update to lower violated soft zero row failed");
    daqp_solve(&res, &work);
    check(res.exitflag == DAQP_EXIT_SOFT_OPTIMAL, "3b_exitflag", "expected SOFT_OPTIMAL");
    check(near(x[0], 1.0, 1e-10) && near(x[1], 1.0, 1e-10), "3b_x", "x should be [1, 1]");
    check(near(lam[0], 2.0, 1e-10) && near(lam[1], -7.5, 1e-10), "3b_lam", "lam should be [2, -7.5]");
    check(near(res.fval, 1.75, 1e-10), "3b_fval", "fval should be 1.75");
    check(near(res.soft_slack, 1.5, 1e-10), "3b_slack", "soft_slack should be 1.5");

    // 3c: Update to feasible zero-row bounds via d | sense -> OPTIMAL, lam1 = 0, slack = 0.
    bu[1] = 1.0;
    bl[1] = -1.0;
    check(daqp_update_ldp(DAQP_UPDATE_d | DAQP_UPDATE_sense, &work, &qp) >= 0,
          "3c_update", "update to feasible soft zero row failed");
    daqp_solve(&res, &work);
    check(res.exitflag == DAQP_EXIT_OPTIMAL, "3c_exitflag", "expected OPTIMAL");
    check(near(lam[0], 2.0, 1e-10) && near(lam[1], 0.0, 1e-10), "3c_lam", "lam should be [2, 0]");
    check(near(res.fval, -5.0, 1e-10), "3c_fval", "fval should be -5.0");
    check(near(res.soft_slack, 0.0, 1e-10), "3c_slack", "soft_slack should be 0.0");

    // 3d: Transition via DAQP_UPDATE_M: nonzero -> zero -> nonzero.
    // Nonzero row: x1 >= 3.0 (soft, w = 1.5, rho = 0.25):
    //   min 2 x1^2 - 4 x1 + 1.5 s + 2 s^2 s.t. x1 + s >= 3
    //   4 x1 - 4 = 1.5 + 4(3 - x1) => 8 x1 = 17.5 => x1 = 2.1875 (moved from 1.0)
    A[0] = 0.0; A[1] = 1.0;
    bu[1] = DAQP_INF;
    bl[1] = 3.0;
    check(daqp_update_ldp(DAQP_UPDATE_M | DAQP_UPDATE_d, &work, &qp) >= 0,
          "3d_nonzero_update", "update to nonzero soft row failed");
    daqp_solve(&res, &work);
    check(res.exitflag == DAQP_EXIT_SOFT_OPTIMAL && x[1] > 1.5,
          "3d_nonzero_solve", "nonzero soft row must actively pull x1 > 1.5");

    // Now zero out row 1 via DAQP_UPDATE_M (without DAQP_UPDATE_sense):
    // 0' x >= 3.0 => v = 3.0, lam1 = -(1.5 + 12) = -13.5,
    // penalty = 1.5*3 + 0.5*9/0.25 = 4.5 + 18 = 22.5 -> fval = -5 + 22.5 = 17.5
    A[0] = 0.0; A[1] = 0.0;
    check(daqp_update_ldp(DAQP_UPDATE_M, &work, &qp) >= 0,
          "3d_zero_update", "DAQP_UPDATE_M back to zero row failed");
    daqp_solve(&res, &work);
    check(res.exitflag == DAQP_EXIT_SOFT_OPTIMAL, "3d_zero_exitflag", "expected SOFT_OPTIMAL");
    check(near(x[0], 1.0, 1e-10) && near(x[1], 1.0, 1e-10), "3d_zero_x", "x should be [1, 1]");
    check(near(lam[0], 2.0, 1e-10) && near(lam[1], -13.5, 1e-10), "3d_zero_lam", "lam should be [2, -13.5]");
    check(near(res.fval, 17.5, 1e-10), "3d_zero_fval", "fval should be 17.5");
    check(near(res.soft_slack, 3.0, 1e-10), "3d_zero_slack", "soft_slack should be 3.0");

#ifdef DAQP_SOFT_WEIGHTS
    // 3e: Per-side soft weights (rho_soft = 0, w_soft = 0) on violated upper & lower zero rows.
    settings.rho_soft = 0.0;
    settings.w_soft = 0.0;
    c_float rho_l[2] = {0.0, 0.5}, rho_u[2] = {0.0, 0.2};
    c_float w_l[2] = {0.0, 1.0}, w_u[2] = {0.0, 0.5};
    check(daqp_set_soft_weights(&work, rho_l, rho_u, w_l, w_u) != 0,
          "3e_set_weights", "daqp_set_soft_weights failed");

    // Lower violated: 0' x >= 2.0 -> lam1 = -(1 + 2/0.5) = -5, pen = 2 + 4 = 6, fval = 1.
    bu[1] = 3.0;
    bl[1] = 2.0;
    check(daqp_update_ldp(DAQP_UPDATE_d | DAQP_UPDATE_sense, &work, &qp) >= 0,
          "3e_lower_update", "per-side lower update failed");
    daqp_solve(&res, &work);
    check(res.exitflag == DAQP_EXIT_SOFT_OPTIMAL &&
          near(lam[1], -5.0, 1e-10) &&
          near(res.fval, 1.0, 1e-10) &&
          near(res.soft_slack, 2.0, 1e-10),
          "3e_lower_solve", "per-side lower must give SOFT_OPTIMAL, lam=-5, fval=1, slack=2");

    // Upper violated: 0' x <= -1.0 -> lam1 = +(0.5 + 1/0.2) = 5.5, pen = 0.5 + 2.5 = 3, fval = -2.
    bu[1] = -1.0;
    bl[1] = -3.0;
    check(daqp_update_ldp(DAQP_UPDATE_d | DAQP_UPDATE_sense, &work, &qp) >= 0,
          "3e_upper_update", "per-side upper update failed");
    daqp_solve(&res, &work);
    check(res.exitflag == DAQP_EXIT_SOFT_OPTIMAL &&
          near(lam[1], 5.5, 1e-10) &&
          near(res.fval, -2.0, 1e-10) &&
          near(res.soft_slack, 1.0, 1e-10),
          "3e_upper_solve", "per-side upper must give SOFT_OPTIMAL, lam=5.5, fval=-2, slack=1");
#endif

    work.settings = NULL;
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);

    // 3f: One-shot daqp_quadprog (exercises unconstrained path) with violated soft zero row.
    {
        c_float H1[1] = {2.0}, f1[1] = {-2.0}, A1[1] = {0.0};
        c_float bu1[1] = {-1.0}, bl1[1] = {-DAQP_INF};
        int s1[1] = {DAQP_SOFT};
        DAQPProblem qp1 = {1, 1, 0, H1, f1, A1, bu1, bl1, s1, NULL, 0, 0};
        DAQPSettings set1;
        daqp_default_settings(&set1);
        set1.rho_soft = 0.5;
        set1.w_soft = 1.0;
        c_float x1[1] = {0}, lam1[1] = {0};
        DAQPResult res1;
        memset(&res1, 0, sizeof(res1));
        res1.x = x1;
        res1.lam = lam1;
        // x_unc = 1, J_unc = -1; zero-row penalty = 1*1 + 0.5*1/0.5 = 2 -> fval = 1, lam = 3
        daqp_quadprog(&res1, &qp1, &set1);
        check(res1.exitflag == DAQP_EXIT_SOFT_OPTIMAL &&
              near(x1[0], 1.0, 1e-10) &&
              near(lam1[0], 3.0, 1e-10) &&
              near(res1.fval, 1.0, 1e-10) &&
              near(res1.soft_slack, 1.0, 1e-10),
              "3f_quadprog_upper_soft", "daqp_quadprog upper soft zero row mismatch");

        // Same with f == NULL (pure quadratic): x* = 0, J_qp = 0, pen = 2 -> fval = 2
        qp1.f = NULL;
        daqp_quadprog(&res1, &qp1, &set1);
        check(res1.exitflag == DAQP_EXIT_SOFT_OPTIMAL &&
              near(x1[0], 0.0, 1e-10) &&
              near(lam1[0], 3.0, 1e-10) &&
              near(res1.fval, 2.0, 1e-10) &&
              near(res1.soft_slack, 1.0, 1e-10),
              "3f_quadprog_null_f", "daqp_quadprog with f=NULL soft zero row mismatch");
    }

    // 3g: Combined with another violated soft constraint: soft_slack must be max of both.
    {
        // min 0.5 x^2 - 10 x s.t. x <= 0 (soft, rho=0.5, w=0 -> x=10/3, slack=10/3)
        //                         0*x <= -v (soft, rho=0.5, w=0 -> slack=v)
        c_float H1[1] = {1.0}, f1[1] = {-10.0}, A1[1] = {0.0};
        c_float bu2[2] = {0.0, -5.0}, bl2[2] = {-DAQP_INF, -DAQP_INF};
        int s2[2] = {DAQP_SOFT, DAQP_SOFT};
        DAQPProblem qp2 = {1, 2, 1, H1, f1, A1, bu2, bl2, s2, NULL, 0, 0};
        DAQPSettings set2;
        daqp_default_settings(&set2);
        set2.rho_soft = 0.5;
        set2.w_soft = 0.0;
        DAQPWorkspace w2;
        memset(&w2, 0, sizeof(w2));
        w2.settings = &set2;
        check(setup_daqp(&qp2, &w2, NULL) > 0, "3g_setup", "setup failed");
        c_float x2[1] = {0}, lam2[2] = {0};
        DAQPResult res2;
        memset(&res2, 0, sizeof(res2));
        res2.x = x2;
        res2.lam = lam2;

        // Zero-row slack (5.0) > nonzero soft slack (10/3) -> soft_slack = 5.0.
        daqp_solve(&res2, &w2);
        const c_float j_base = 0.5*(10.0/3.0)*(10.0/3.0) - 10.0*(10.0/3.0) + (10.0/3.0)*(10.0/3.0);
        check(res2.exitflag == DAQP_EXIT_SOFT_OPTIMAL &&
              near(x2[0], 10.0/3.0, 1e-10) &&
              near(lam2[0], 20.0/3.0, 1e-10) &&
              near(lam2[1], 10.0, 1e-10) &&
              near(res2.fval, j_base + 25.0, 1e-10) &&
              near(res2.soft_slack, 5.0, 1e-10),
              "3g_zero_dominates_slack", "zero-row slack 5.0 must dominate 10/3");

        // Zero-row slack (1.0) < nonzero soft slack (10/3) -> soft_slack = 10/3.
        bu2[1] = -1.0;
        check(daqp_update_ldp(DAQP_UPDATE_d, &w2, &qp2) >= 0, "3g_update", "update failed");
        daqp_solve(&res2, &w2);
        check(res2.exitflag == DAQP_EXIT_SOFT_OPTIMAL &&
              near(lam2[1], 2.0, 1e-10) &&
              near(res2.fval, j_base + 1.0, 1e-10) &&
              near(res2.soft_slack, 10.0/3.0, 1e-10),
              "3g_nonzero_dominates_slack", "nonzero soft slack 10/3 must dominate 1.0");

        w2.settings = NULL;
        free_daqp_workspace(&w2);
        free_daqp_ldp(&w2);
    }
}

int main(void){
    test_sense_update_zero_row_infeasible();
    test_one_sided_soft_zero_row();
    test_violated_soft_zero_row();
    if(fails == 0)
        printf("All zero-row tests passed.\n");
    else
        printf("%d zero-row test(s) failed.\n", fails);
    return fails > 0;
}
