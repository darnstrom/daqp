// Unit and regression tests for daqp_dot_inline and daqp_M_times across
// scalar, unrolled, and SIMD paths (lengths 0..33+, edge shapes, assign and
// accumulate modes, and end-to-end dense QP KKT optimality).
#include "api.h"
#include "factorization.h"
#include "utils.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static uint64_t rng_state = 0x243f6a8885a308d3ULL;

static c_float rng_val(void) {
    rng_state = rng_state * 6364136223846793005ULL + 1442695040888963407ULL;
    int32_t s = (int32_t)(rng_state >> 32);
    return (c_float)((double)s * (1.0 / 2147483648.0));
}

static long double ref_dot_ld(const c_float *a, const c_float *b, int n) {
    long double s = 0.0L;
    for (int i = 0; i < n; i++) s += (long double)a[i] * (long double)b[i];
    return s;
}

static double dot_tol(int n) {
#ifdef DAQP_SINGLE_PRECISION
    return 1e-4 * (n > 0 ? (double)n : 1.0);
#else
    return 1e-12 * (n > 0 ? (double)n : 1.0);
#endif
}

static int test_dot_lengths(void) {
    const int max_n = 129;
    c_float v1[130], v2[130];
    rng_state = 0x243f6a8885a308d3ULL;
    for (int i = 0; i < max_n; i++) {
        v1[i] = rng_val();
        v2[i] = rng_val();
    }

    // All lengths 0..33 plus larger sizes around SIMD/unroll boundaries
    const int extra[] = {47, 48, 49, 63, 64, 65, 95, 96, 127, 128, 129};
    for (int n = 0; n <= 33; n++) {
        c_float got = daqp_dot_inline(v1, v2, n);
        long double ref = ref_dot_ld(v1, v2, n);
        double err = fabs((double)got - (double)ref);
        if (err > dot_tol(n)) {
            printf("FAIL daqp_dot_inline(n=%d): got=%.17g ref=%.17g err=%.3e\n",
                    n, (double)got, (double)ref, err);
            return 1;
        }
    }
    for (size_t k = 0; k < sizeof(extra) / sizeof(extra[0]); k++) {
        int n = extra[k];
        c_float got = daqp_dot_inline(v1, v2, n);
        long double ref = ref_dot_ld(v1, v2, n);
        double err = fabs((double)got - (double)ref);
        if (err > dot_tol(n)) {
            printf("FAIL daqp_dot_inline(n=%d): got=%.17g ref=%.17g err=%.3e\n",
                    n, (double)got, (double)ref, err);
            return 1;
        }
    }

    // Edge cases: zero vectors, alternating signs, negative values
    c_float zeros[33] = {0};
    if (daqp_dot_inline(v1, zeros, 33) != (c_float)0.0) {
        printf("FAIL daqp_dot_inline zero vector\n");
        return 1;
    }
    c_float alt1[33], alt2[33];
    for (int i = 0; i < 33; i++) {
        alt1[i] = (i & 1) ? (c_float)-2.0 : (c_float)2.0;
        alt2[i] = (c_float)0.5;
    }
    // 17 positive (+1) and 16 negative (-1) => exact sum +1.0
    if (fabs((double)daqp_dot_inline(alt1, alt2, 33) - 1.0) > dot_tol(33)) {
        printf("FAIL daqp_dot_inline alternating signs\n");
        return 1;
    }
    return 0;
}

static int test_M_times_matrix(void) {
    const int row_cases[] = {0, 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 33, 64};
    const int col_cases[] = {0, 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33, 64};
    const int max_r = 64, max_n = 64;
    c_float *M = (c_float *)malloc((size_t)max_r * max_n * sizeof(c_float));
    c_float *x = (c_float *)malloc((size_t)max_n * sizeof(c_float));
    c_float *y = (c_float *)malloc((size_t)(max_r + 1) * sizeof(c_float));
    c_float *y2 = (c_float *)malloc((size_t)(max_r + 1) * sizeof(c_float));
    if (!M || !x || !y || !y2) {
        free(M); free(x); free(y); free(y2);
        return 1;
    }

    rng_state = 0x13198a2e03707344ULL;
    for (int i = 0; i < max_r * max_n; i++) M[i] = rng_val();
    for (int i = 0; i < max_n; i++) x[i] = rng_val();

    int failed = 0;
    const c_float guard = (c_float)-12345.5;
    for (size_t ri = 0; ri < sizeof(row_cases) / sizeof(row_cases[0]) && !failed; ri++) {
        int rows = row_cases[ri];
        for (size_t ci = 0; ci < sizeof(col_cases) / sizeof(col_cases[0]) && !failed; ci++) {
            int n = col_cases[ci];
            double tol = dot_tol(n);

            // Assign mode: y2 == NULL
            for (int r = 0; r < rows; r++) y[r] = (c_float)777.0;
            y[rows] = guard;
            daqp_M_times(M, x, rows, n, y, NULL);
            if (y[rows] != guard) {
                printf("FAIL daqp_M_times assign guard overwritten (%dx%d)\n", rows, n);
                failed = 1;
                break;
            }
            for (int r = 0; r < rows; r++) {
                long double ref = ref_dot_ld(M + (size_t)r * n, x, n);
                if (fabs((double)y[r] - (double)ref) > tol) {
                    printf("FAIL daqp_M_times assign (%dx%d) row %d: got=%.17g ref=%.17g\n",
                            rows, n, r, (double)y[r], (double)ref);
                    failed = 1;
                    break;
                }
            }
            if (failed) break;

            // Accumulate mode: y2 != NULL
            for (int r = 0; r < rows; r++) {
                y[r] = (c_float)(0.25 * (r - 5));
                y2[r] = (c_float)(-0.5 * (r + 2));
            }
            y[rows] = guard;
            y2[rows] = guard;
            daqp_M_times(M, x, rows, n, y, y2);
            if (y[rows] != guard || y2[rows] != guard) {
                printf("FAIL daqp_M_times accum guard overwritten (%dx%d)\n", rows, n);
                failed = 1;
                break;
            }
            for (int r = 0; r < rows; r++) {
                long double ref = ref_dot_ld(M + (size_t)r * n, x, n);
                long double exp1 = (long double)(c_float)(0.25 * (r - 5)) + ref;
                long double exp2 = (long double)(c_float)(-0.5 * (r + 2)) + ref;
                if (fabs((double)y[r] - (double)exp1) > tol ||
                        fabs((double)y2[r] - (double)exp2) > tol) {
                    printf("FAIL daqp_M_times accum (%dx%d) row %d\n", rows, n, r);
                    failed = 1;
                    break;
                }
            }
        }
    }

    free(M); free(x); free(y); free(y2);
    return failed;
}

static int test_qp_solve_kkt(int n, int m_gen) {
    int ms = n;
    int m = ms + m_gen;
    c_float *H = (c_float *)calloc((size_t)n * n, sizeof(c_float));
    c_float *B = (c_float *)malloc((size_t)n * n * sizeof(c_float));
    c_float *f = (c_float *)malloc((size_t)n * sizeof(c_float));
    c_float *A = (c_float *)malloc((size_t)m_gen * n * sizeof(c_float));
    c_float *bu = (c_float *)malloc((size_t)m * sizeof(c_float));
    c_float *bl = (c_float *)malloc((size_t)m * sizeof(c_float));
    int *sense = (int *)calloc((size_t)m, sizeof(int));
    c_float *x = (c_float *)malloc((size_t)n * sizeof(c_float));
    c_float *lam = (c_float *)malloc((size_t)m * sizeof(c_float));
    if (!H || !B || !f || !A || !bu || !bl || !sense || !x || !lam) return 1;

    rng_state = 0xa4093822299f31d0ULL ^ (uint64_t)(n * 97 + m_gen);
    for (int i = 0; i < n * n; i++) B[i] = rng_val();
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double s = (i == j) ? 2.0 : 0.0;
            for (int k = 0; k < n; k++) s += (double)B[k * n + i] * (double)B[k * n + j] / n;
            H[i * n + j] = (c_float)s;
        }
        f[i] = (c_float)(2.0 * (double)rng_val());
        bl[i] = (c_float)-1.5;
        bu[i] = (c_float)1.5;
    }
    for (int i = 0; i < m_gen; i++) {
        for (int j = 0; j < n; j++) A[i * n + j] = rng_val();
        bl[ms + i] = (c_float)(-0.3 - 0.5 * fabs((double)rng_val()));
        bu[ms + i] = (c_float)(0.3 + 0.5 * fabs((double)rng_val()));
    }

    DAQPProblem qp = {n, m, ms, H, f, A, bu, bl, sense, NULL, 0, 0};
    DAQPWorkspace work = {0};
    DAQPResult res = {0};
    res.x = x;
    res.lam = lam;

    int failed = 0;
    if (setup_daqp(&qp, &work, NULL) < 0) {
        printf("FAIL setup_daqp(%d, %d)\n", n, m_gen);
        failed = 1;
    } else {
        daqp_solve(&res, &work);
        if (res.exitflag != DAQP_EXIT_OPTIMAL) {
            printf("FAIL daqp_solve(%d, %d): exitflag=%d\n", n, m_gen, res.exitflag);
            failed = 1;
        } else {
#ifdef DAQP_SINGLE_PRECISION
            const double kkt_tol = 1e-3;
#else
            const double kkt_tol = 1e-6;
#endif
            // Check primal feasibility and complementarity
            for (int i = 0; i < m; i++) {
                double ax = (i < ms) ? (double)x[i]
                    : (double)ref_dot_ld(A + (size_t)(i - ms) * n, x, n);
                if (ax < (double)bl[i] - kkt_tol || ax > (double)bu[i] + kkt_tol) {
                    printf("FAIL primal feasibility (%d,%d) row %d: ax=%g [%g,%g]\n",
                            n, m_gen, i, ax, (double)bl[i], (double)bu[i]);
                    failed = 1;
                    break;
                }
                if (lam[i] > kkt_tol && fabs(ax - (double)bu[i]) > kkt_tol) {
                    printf("FAIL upper complementarity (%d,%d) row %d\n", n, m_gen, i);
                    failed = 1;
                    break;
                }
                if (lam[i] < -kkt_tol && fabs(ax - (double)bl[i]) > kkt_tol) {
                    printf("FAIL lower complementarity (%d,%d) row %d\n", n, m_gen, i);
                    failed = 1;
                    break;
                }
            }
            // Check dual stationarity: H*x + f + A_full'*lam == 0
            for (int j = 0; j < n && !failed; j++) {
                double g = (double)f[j] + (double)lam[j];
                for (int k = 0; k < n; k++) g += (double)H[j * n + k] * (double)x[k];
                for (int i = 0; i < m_gen; i++) g += (double)A[i * n + j] * (double)lam[ms + i];
                if (fabs(g) > kkt_tol) {
                    printf("FAIL stationarity (%d,%d) var %d: g=%g\n", n, m_gen, j, g);
                    failed = 1;
                }
            }
        }
        free_daqp_workspace(&work);
        free_daqp_ldp(&work);
    }

    free(H); free(B); free(f); free(A); free(bu); free(bl); free(sense); free(x); free(lam);
    return failed;
}

int main(void) {
    int failed = 0;
    failed |= test_dot_lengths();
    failed |= test_M_times_matrix();
    failed |= test_qp_solve_kkt(4, 12);
    failed |= test_qp_solve_kkt(9, 25);
    failed |= test_qp_solve_kkt(17, 45);
    failed |= test_qp_solve_kkt(32, 96);
    if (!failed) printf("All factorization dot and M_times tests passed.\n");
    return failed;
}
