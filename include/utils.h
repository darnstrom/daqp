#ifndef DAQP_UTILS_H
# define DAQP_UTILS_H

# ifdef __cplusplus
extern "C" {
# endif // ifdef __cplusplus

#include "daqp.h"
#include "eq_elim.h"
// Utils for transforming QP to LDP
int daqp_update_ldp(const int mask, DAQPWorkspace *work, DAQPProblem *qp);
int daqp_update_Rinv(DAQPWorkspace *work, const c_float *H, int is_factored);
c_float daqp_get_proximal_regularization(const DAQPWorkspace *work);
int daqp_update_M(DAQPWorkspace *work, const c_float *A);
void daqp_update_v(const c_float *f, DAQPWorkspace *work);
void daqp_form_v(DAQPWorkspace *work, const c_float *f, c_float *v);
void daqp_cholesky_solve(DAQPWorkspace *work, const c_float *f, c_float *v, c_float *x);
int daqp_update_d(DAQPWorkspace *work, const c_float *bupper, const c_float *blower);
int daqp_check_bounds(DAQPWorkspace* work, const c_float* bupper, const c_float* blower);
void daqp_normalize_Rinv(DAQPWorkspace *work);
int daqp_normalize_M(DAQPWorkspace *work);
int daqp_check_unconstrained(DAQPWorkspace* work, const int mask);

int daqp_set_hierarchy(DAQPWorkspace *work, const int* break_points, const int nh);
void free_daqp_hierarchy(DAQPWorkspace *work);
int daqp_update_avi(DAQPAVI *avi, DAQPProblem *problem, c_float zero_tol);
void daqp_avi_reset_kkt_cache(DAQPAVI* avi, const int n, const int m);
int daqp_retry_avi_with_reduced_rho(DAQPWorkspace *work);
int daqp_lu(c_float* A, int* P, int n);
void daqp_lu_solve(c_float* LU, int* P, const c_float* b, c_float* x, int n);
int daqp_avi_unconstrained(DAQPWorkspace* work, c_float* x);

// Proximal refinement of KKT solves with a singular H: max steps and tolerance (relative change of x)
#ifndef DAQP_AVI_KKT_REFINE
#define DAQP_AVI_KKT_REFINE 50
#endif
#ifndef DAQP_AVI_KKT_REFINE_TOL
#define DAQP_AVI_KKT_REFINE_TOL ((c_float)1e-8)
#endif


void daqp_minrep_work(int* is_redundant,DAQPWorkspace* work);

// Check of a solution found with the noise floor (see daqp_set_noise_floor)
int daqp_violates_hard(DAQPWorkspace *work);
// Utils for profiling
#ifdef PROFILING
#ifdef _WIN32
#include <windows.h>
typedef struct{
    LARGE_INTEGER start;
    LARGE_INTEGER stop;
}DAQPtimer;
#else // not _WIN32
#include <time.h>
typedef struct{
    struct timespec start;
    struct timespec stop;
}DAQPtimer;
#endif // _WIN32


void tic(DAQPtimer *timer);
void toc(DAQPtimer *timer);
double get_time(DAQPtimer *timer);
#endif // PROFILING

// Utils for tracing the active-set iterations (printed to stderr)
#ifdef DAQP_TRACE
void daqp_trace(const char *format, ...);
void daqp_trace_begin(const DAQPWorkspace *work);
void daqp_trace_iter(const DAQPWorkspace *work, int iter);
void daqp_trace_end(const DAQPWorkspace *work, int iter, int exitflag);
#else
#define daqp_trace(...) ((void)0)
#define daqp_trace_begin(work) ((void)0)
#define daqp_trace_iter(work,iter) ((void)0)
#define daqp_trace_end(work,iter,exitflag) ((void)0)
#endif // DAQP_TRACE

# ifdef __cplusplus
}
# endif // ifdef __cplusplus

#endif //ifndef DAQP_UTILS_H
