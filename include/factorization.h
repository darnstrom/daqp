#ifndef DAQP_FACTORIZATION_H
# define DAQP_FACTORIZATION_H

# ifdef __cplusplus
extern "C" {
# endif // ifdef __cplusplus

#include "types.h"
#include "constants.h"

#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 199901L && !defined(__cplusplus)
# define DAQP_RESTRICT restrict
#elif defined(__GNUC__) || defined(__clang__)
# define DAQP_RESTRICT __restrict__
#else
# define DAQP_RESTRICT
#endif

#if (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__)) && !defined(__AVX512F__)
# include <immintrin.h>
# if defined(__AVX2__) && defined(__FMA__)
#  define DAQP_STATIC_AVX2_FMA 1
# else
#  define DAQP_RUNTIME_AVX2_FMA 1
# endif
#endif

// Portable 4-way striped dot product (breaks scalar accumulation latency chain)
static inline c_float daqp_dot_scalar(const c_float *DAQP_RESTRICT v1,
        const c_float *DAQP_RESTRICT v2, const int n) {
    c_float s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    int i = 0;
    for (; i + 3 < n; i += 4) {
        s0 += v1[i + 0] * v2[i + 0];
        s1 += v1[i + 1] * v2[i + 1];
        s2 += v1[i + 2] * v2[i + 2];
        s3 += v1[i + 3] * v2[i + 3];
    }
    for (; i < n; i++) s0 += v1[i] * v2[i];
    return (s0 + s1) + (s2 + s3);
}

#if defined(DAQP_STATIC_AVX2_FMA) || defined(DAQP_RUNTIME_AVX2_FMA)

# ifdef DAQP_RUNTIME_AVX2_FMA
#  define DAQP_AVX2_FMA_ATTR __attribute__((target("avx2,fma")))
#  define DAQP_AVX2_FMA_INLINE __attribute__((target("avx2,fma"))) inline
static inline int daqp_cpu_has_avx2_fma(void) {
    static int supported = -1;
    int s = __atomic_load_n(&supported, __ATOMIC_RELAXED);
    if (s < 0) {
#  if defined(__GNUC__) && !defined(__clang__)
        __builtin_cpu_init();
#  endif
        s = (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) ? 1 : 0;
        __atomic_store_n(&supported, s, __ATOMIC_RELAXED);
    }
    return s;
}
# else
#  define DAQP_AVX2_FMA_ATTR inline
#  define DAQP_AVX2_FMA_INLINE inline
# endif

# ifdef DAQP_SINGLE_PRECISION

static DAQP_AVX2_FMA_INLINE c_float daqp_hsum256_ps(__m256 v) {
    __m128 hi = _mm256_extractf128_ps(v, 1);
    __m128 lo = _mm256_castps256_ps128(v);
    __m128 s = _mm_add_ps(lo, hi);
    __m128 shuf = _mm_movehdup_ps(s);
    s = _mm_add_ps(s, shuf);
    shuf = _mm_movehl_ps(shuf, s);
    return _mm_cvtss_f32(_mm_add_ss(s, shuf));
}

static DAQP_AVX2_FMA_ATTR c_float daqp_dot_avx2_fma(const c_float *DAQP_RESTRICT v1,
        const c_float *DAQP_RESTRICT v2, const int n) {
    __m256 a0 = _mm256_setzero_ps();
    __m256 a1 = _mm256_setzero_ps();
    int i = 0;
    for (; i + 15 < n; i += 16) {
        a0 = _mm256_fmadd_ps(_mm256_loadu_ps(v1 + i), _mm256_loadu_ps(v2 + i), a0);
        a1 = _mm256_fmadd_ps(_mm256_loadu_ps(v1 + i + 8), _mm256_loadu_ps(v2 + i + 8), a1);
    }
    for (; i + 7 < n; i += 8) {
        a0 = _mm256_fmadd_ps(_mm256_loadu_ps(v1 + i), _mm256_loadu_ps(v2 + i), a0);
    }
    c_float sum = daqp_hsum256_ps(_mm256_add_ps(a0, a1));
    for (; i < n; i++) sum += v1[i] * v2[i];
    return sum;
}

static DAQP_AVX2_FMA_ATTR void daqp_M_times_avx2_fma(const c_float *DAQP_RESTRICT M,
        const c_float *DAQP_RESTRICT x, const int rows, const int n,
        c_float *DAQP_RESTRICT y, c_float *DAQP_RESTRICT y2) {
    int row = 0;
    for (; row + 3 < rows; row += 4) {
        const c_float *m0 = M + (size_t)(row + 0) * n;
        const c_float *m1 = M + (size_t)(row + 1) * n;
        const c_float *m2 = M + (size_t)(row + 2) * n;
        const c_float *m3 = M + (size_t)(row + 3) * n;
        __m256 s0a = _mm256_setzero_ps(), s1a = _mm256_setzero_ps();
        __m256 s2a = _mm256_setzero_ps(), s3a = _mm256_setzero_ps();
        __m256 s0b = _mm256_setzero_ps(), s1b = _mm256_setzero_ps();
        __m256 s2b = _mm256_setzero_ps(), s3b = _mm256_setzero_ps();
        int k = 0;
        for (; k + 15 < n; k += 16) {
            __m256 x0 = _mm256_loadu_ps(x + k);
            __m256 x1 = _mm256_loadu_ps(x + k + 8);
            s0a = _mm256_fmadd_ps(_mm256_loadu_ps(m0 + k), x0, s0a);
            s1a = _mm256_fmadd_ps(_mm256_loadu_ps(m1 + k), x0, s1a);
            s2a = _mm256_fmadd_ps(_mm256_loadu_ps(m2 + k), x0, s2a);
            s3a = _mm256_fmadd_ps(_mm256_loadu_ps(m3 + k), x0, s3a);
            s0b = _mm256_fmadd_ps(_mm256_loadu_ps(m0 + k + 8), x1, s0b);
            s1b = _mm256_fmadd_ps(_mm256_loadu_ps(m1 + k + 8), x1, s1b);
            s2b = _mm256_fmadd_ps(_mm256_loadu_ps(m2 + k + 8), x1, s2b);
            s3b = _mm256_fmadd_ps(_mm256_loadu_ps(m3 + k + 8), x1, s3b);
        }
        for (; k + 7 < n; k += 8) {
            __m256 x0 = _mm256_loadu_ps(x + k);
            s0a = _mm256_fmadd_ps(_mm256_loadu_ps(m0 + k), x0, s0a);
            s1a = _mm256_fmadd_ps(_mm256_loadu_ps(m1 + k), x0, s1a);
            s2a = _mm256_fmadd_ps(_mm256_loadu_ps(m2 + k), x0, s2a);
            s3a = _mm256_fmadd_ps(_mm256_loadu_ps(m3 + k), x0, s3a);
        }
        c_float sum0 = daqp_hsum256_ps(_mm256_add_ps(s0a, s0b));
        c_float sum1 = daqp_hsum256_ps(_mm256_add_ps(s1a, s1b));
        c_float sum2 = daqp_hsum256_ps(_mm256_add_ps(s2a, s2b));
        c_float sum3 = daqp_hsum256_ps(_mm256_add_ps(s3a, s3b));
        for (; k < n; k++) {
            const c_float xk = x[k];
            sum0 += m0[k] * xk;
            sum1 += m1[k] * xk;
            sum2 += m2[k] * xk;
            sum3 += m3[k] * xk;
        }
        if (y2 == NULL) {
            y[row + 0] = sum0; y[row + 1] = sum1;
            y[row + 2] = sum2; y[row + 3] = sum3;
        } else {
            y[row + 0] += sum0; y[row + 1] += sum1;
            y[row + 2] += sum2; y[row + 3] += sum3;
            y2[row + 0] += sum0; y2[row + 1] += sum1;
            y2[row + 2] += sum2; y2[row + 3] += sum3;
        }
    }
    for (; row < rows; row++) {
        const c_float s = daqp_dot_avx2_fma(M + (size_t)row * n, x, n);
        if (y2 == NULL) y[row] = s;
        else { y[row] += s; y2[row] += s; }
    }
}

# else /* double precision */

static DAQP_AVX2_FMA_INLINE c_float daqp_hsum256_pd(__m256d v) {
    __m128d hi = _mm256_extractf128_pd(v, 1);
    __m128d lo = _mm256_castpd256_pd128(v);
    __m128d s = _mm_add_pd(lo, hi);
    __m128d shuf = _mm_unpackhi_pd(s, s);
    return _mm_cvtsd_f64(_mm_add_sd(s, shuf));
}

static DAQP_AVX2_FMA_ATTR c_float daqp_dot_avx2_fma(const c_float *DAQP_RESTRICT v1,
        const c_float *DAQP_RESTRICT v2, const int n) {
    __m256d a0 = _mm256_setzero_pd();
    __m256d a1 = _mm256_setzero_pd();
    int i = 0;
    for (; i + 7 < n; i += 8) {
        a0 = _mm256_fmadd_pd(_mm256_loadu_pd(v1 + i), _mm256_loadu_pd(v2 + i), a0);
        a1 = _mm256_fmadd_pd(_mm256_loadu_pd(v1 + i + 4), _mm256_loadu_pd(v2 + i + 4), a1);
    }
    for (; i + 3 < n; i += 4) {
        a0 = _mm256_fmadd_pd(_mm256_loadu_pd(v1 + i), _mm256_loadu_pd(v2 + i), a0);
    }
    c_float sum = daqp_hsum256_pd(_mm256_add_pd(a0, a1));
    for (; i < n; i++) sum += v1[i] * v2[i];
    return sum;
}

static DAQP_AVX2_FMA_ATTR void daqp_M_times_avx2_fma(const c_float *DAQP_RESTRICT M,
        const c_float *DAQP_RESTRICT x, const int rows, const int n,
        c_float *DAQP_RESTRICT y, c_float *DAQP_RESTRICT y2) {
    int row = 0;
    for (; row + 3 < rows; row += 4) {
        const c_float *m0 = M + (size_t)(row + 0) * n;
        const c_float *m1 = M + (size_t)(row + 1) * n;
        const c_float *m2 = M + (size_t)(row + 2) * n;
        const c_float *m3 = M + (size_t)(row + 3) * n;
        __m256d s0a = _mm256_setzero_pd(), s1a = _mm256_setzero_pd();
        __m256d s2a = _mm256_setzero_pd(), s3a = _mm256_setzero_pd();
        __m256d s0b = _mm256_setzero_pd(), s1b = _mm256_setzero_pd();
        __m256d s2b = _mm256_setzero_pd(), s3b = _mm256_setzero_pd();
        int k = 0;
        for (; k + 7 < n; k += 8) {
            __m256d x0 = _mm256_loadu_pd(x + k);
            __m256d x1 = _mm256_loadu_pd(x + k + 4);
            s0a = _mm256_fmadd_pd(_mm256_loadu_pd(m0 + k), x0, s0a);
            s1a = _mm256_fmadd_pd(_mm256_loadu_pd(m1 + k), x0, s1a);
            s2a = _mm256_fmadd_pd(_mm256_loadu_pd(m2 + k), x0, s2a);
            s3a = _mm256_fmadd_pd(_mm256_loadu_pd(m3 + k), x0, s3a);
            s0b = _mm256_fmadd_pd(_mm256_loadu_pd(m0 + k + 4), x1, s0b);
            s1b = _mm256_fmadd_pd(_mm256_loadu_pd(m1 + k + 4), x1, s1b);
            s2b = _mm256_fmadd_pd(_mm256_loadu_pd(m2 + k + 4), x1, s2b);
            s3b = _mm256_fmadd_pd(_mm256_loadu_pd(m3 + k + 4), x1, s3b);
        }
        for (; k + 3 < n; k += 4) {
            __m256d x0 = _mm256_loadu_pd(x + k);
            s0a = _mm256_fmadd_pd(_mm256_loadu_pd(m0 + k), x0, s0a);
            s1a = _mm256_fmadd_pd(_mm256_loadu_pd(m1 + k), x0, s1a);
            s2a = _mm256_fmadd_pd(_mm256_loadu_pd(m2 + k), x0, s2a);
            s3a = _mm256_fmadd_pd(_mm256_loadu_pd(m3 + k), x0, s3a);
        }
        c_float sum0 = daqp_hsum256_pd(_mm256_add_pd(s0a, s0b));
        c_float sum1 = daqp_hsum256_pd(_mm256_add_pd(s1a, s1b));
        c_float sum2 = daqp_hsum256_pd(_mm256_add_pd(s2a, s2b));
        c_float sum3 = daqp_hsum256_pd(_mm256_add_pd(s3a, s3b));
        for (; k < n; k++) {
            const c_float xk = x[k];
            sum0 += m0[k] * xk;
            sum1 += m1[k] * xk;
            sum2 += m2[k] * xk;
            sum3 += m3[k] * xk;
        }
        if (y2 == NULL) {
            y[row + 0] = sum0; y[row + 1] = sum1;
            y[row + 2] = sum2; y[row + 3] = sum3;
        } else {
            y[row + 0] += sum0; y[row + 1] += sum1;
            y[row + 2] += sum2; y[row + 3] += sum3;
            y2[row + 0] += sum0; y2[row + 1] += sum1;
            y2[row + 2] += sum2; y2[row + 3] += sum3;
        }
    }
    for (; row < rows; row++) {
        const c_float s = daqp_dot_avx2_fma(M + (size_t)row * n, x, n);
        if (y2 == NULL) y[row] = s;
        else { y[row] += s; y2[row] += s; }
    }
}

# endif /* DAQP_SINGLE_PRECISION */
# undef DAQP_AVX2_FMA_ATTR
# undef DAQP_AVX2_FMA_INLINE
#endif /* DAQP_STATIC_AVX2_FMA || DAQP_RUNTIME_AVX2_FMA */

static inline c_float daqp_dot_inline(const c_float* v1, const c_float* v2, const int n) {
#if defined(DAQP_STATIC_AVX2_FMA)
    return daqp_dot_avx2_fma(v1, v2, n);
#elif defined(DAQP_RUNTIME_AVX2_FMA)
# ifdef DAQP_SINGLE_PRECISION
    if (n >= 16 && daqp_cpu_has_avx2_fma()) return daqp_dot_avx2_fma(v1, v2, n);
# else
    if (n >= 8 && daqp_cpu_has_avx2_fma()) return daqp_dot_avx2_fma(v1, v2, n);
# endif
    return daqp_dot_scalar(v1, v2, n);
#else
    return daqp_dot_scalar(v1, v2, n);
#endif
}

// Row of M for general constraint id; only the first *len elements can be nonzero
static inline const c_float* daqp_M_row(DAQPWorkspace *work, const int id, int* len){
    if(work->Mop != NULL)
        return work->Mop->row(work->Mop->data, id-work->ms, len);
    *len = work->n;
    return work->M+(size_t)work->n*(id-work->ms);
}

// y <-- M*x for the row-major rows x n matrix M, or, if y2 is not NULL, both
// y and y2 are incremented by M*x. Four rows are accumulated together to
// reuse x and expose independent accumulation chains.
static inline void daqp_M_times(const c_float *M, const c_float *x, const int rows, const int n,
        c_float *y, c_float *y2){
#if defined(DAQP_STATIC_AVX2_FMA)
    daqp_M_times_avx2_fma(M, x, rows, n, y, y2);
    return;
#elif defined(DAQP_RUNTIME_AVX2_FMA)
# ifdef DAQP_SINGLE_PRECISION
    if (rows > 0 && n >= 8 && daqp_cpu_has_avx2_fma()) {
# else
    if (rows > 0 && n >= 4 && daqp_cpu_has_avx2_fma()) {
# endif
        daqp_M_times_avx2_fma(M, x, rows, n, y, y2);
        return;
    }
#endif
    const c_float *DAQP_RESTRICT xp = x;
    int row = 0;
    if (y2 == NULL) {
        c_float *DAQP_RESTRICT yp = y;
        for (; row + 3 < rows; row += 4) {
            const c_float *DAQP_RESTRICT m0 = M + (size_t)(row + 0) * n;
            const c_float *DAQP_RESTRICT m1 = M + (size_t)(row + 1) * n;
            const c_float *DAQP_RESTRICT m2 = M + (size_t)(row + 2) * n;
            const c_float *DAQP_RESTRICT m3 = M + (size_t)(row + 3) * n;
            c_float sum0 = 0, sum1 = 0, sum2 = 0, sum3 = 0;
            for (int k = 0; k < n; k++) {
                const c_float xk = xp[k];
                sum0 += m0[k] * xk;
                sum1 += m1[k] * xk;
                sum2 += m2[k] * xk;
                sum3 += m3[k] * xk;
            }
            yp[row + 0] = sum0; yp[row + 1] = sum1;
            yp[row + 2] = sum2; yp[row + 3] = sum3;
        }
        for (; row < rows; row++) {
            yp[row] = daqp_dot_scalar(M + (size_t)row * n, xp, n);
        }
    } else {
        c_float *DAQP_RESTRICT yp = y;
        c_float *DAQP_RESTRICT y2p = y2;
        for (; row + 3 < rows; row += 4) {
            const c_float *DAQP_RESTRICT m0 = M + (size_t)(row + 0) * n;
            const c_float *DAQP_RESTRICT m1 = M + (size_t)(row + 1) * n;
            const c_float *DAQP_RESTRICT m2 = M + (size_t)(row + 2) * n;
            const c_float *DAQP_RESTRICT m3 = M + (size_t)(row + 3) * n;
            c_float sum0 = 0, sum1 = 0, sum2 = 0, sum3 = 0;
            for (int k = 0; k < n; k++) {
                const c_float xk = xp[k];
                sum0 += m0[k] * xk;
                sum1 += m1[k] * xk;
                sum2 += m2[k] * xk;
                sum3 += m3[k] * xk;
            }
            yp[row + 0] += sum0; yp[row + 1] += sum1;
            yp[row + 2] += sum2; yp[row + 3] += sum3;
            y2p[row + 0] += sum0; y2p[row + 1] += sum1;
            y2p[row + 2] += sum2; y2p[row + 3] += sum3;
        }
        for (; row < rows; row++) {
            const c_float s = daqp_dot_scalar(M + (size_t)row * n, xp, n);
            yp[row] += s;
            y2p[row] += s;
        }
    }
}

#undef DAQP_RESTRICT
#undef DAQP_STATIC_AVX2_FMA
#undef DAQP_RUNTIME_AVX2_FMA

// x[start:n] <-- L\x for the unit lower triangular L (packed by rows; x[0:start] is already the solution)
void daqp_solve_L(const c_float *L, c_float *x, const int start, const int n);
// rho is the reciprocal quadratic weight for a free soft slack, zero otherwise
void daqp_update_LDL_add(DAQPWorkspace *work, const int add_ind, const c_float rho);
void daqp_update_LDL_remove(DAQPWorkspace *work, const int rm_ind);

# ifdef __cplusplus
}
# endif // ifdef __cplusplus

#endif //ifndef DAQP_FACTORIZATION_H
