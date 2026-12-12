// daqp_multistage_refine on SQP-like OCP QPs: large linear costs (gamma) and
// small bounds (delta), so that the solution is at the bounds with multipliers
// of size gamma. The solution z_lqr + dz then has active residuals of about
// eps*gamma (complementarity eps*gamma^2), which two refinement steps bring
// down to the rounding level of x and the bounds. Hard and soft constraints,
// fixed and free x_0. Also checks that a warm-started solve after the
// refinement is unaffected.
#include "multistage.h"
#include "constants.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

static double randu(void){ return 2.0*rand()/RAND_MAX-1; }
#define NMAX 6
#define TMAX 21

int main(int argc, char **argv){
    int ntests = argc > 1 ? atoi(argv[1]) : 200, fails = 0;
    srand(argc > 2 ? atoi(argv[2]) : 1);
    double mx0 = 0, mx1 = 0; int cnt = 0, skipped = 0;
    for(int it = 0; it < ntests; it++){
        const double gamma = pow(10, 1+4*fabs(randu())), delta = pow(10, -2-6*fabs(randu()));
        const int soft = it%2, x0free = (it/2)%2;
        const int N = 5 + rand()%15, nx = 2 + rand()%(NMAX-1), nu = 1 + rand()%(NMAX-1), ng = 1 + rand()%2;
        static int nxv[TMAX], nuv[TMAX], nbv[TMAX], ngv[TMAX], idxb_d[TMAX][2*NMAX];
        static double A[TMAX][NMAX*NMAX], B[TMAX][NMAX*NMAX], Q[TMAX][NMAX*NMAX], R[TMAX][NMAX*NMAX];
        static double q[TMAX][NMAX], r[TMAX][NMAX], lb[TMAX][2*NMAX], ub[TMAX][2*NMAX];
        static double C[TMAX][2*NMAX*NMAX], D[TMAX][2*NMAX*NMAX], lg[TMAX][2], ug[TMAX][2];
        c_float *Ap[TMAX], *Bp[TMAX], *Qp[TMAX], *Rp[TMAX], *qp[TMAX], *rp[TMAX], *lbp[TMAX], *ubp[TMAX];
        c_float *Cp[TMAX], *Dp[TMAX], *lgp[TMAX], *ugp[TMAX];
        int *idxbp[TMAX];
        static int sense[TMAX*(2*NMAX+2)];
        static double x[TMAX*2*NMAX], lam[TMAX*(2*NMAX+2)], rho[TMAX*(2*NMAX+2)], wz[TMAX*(2*NMAX+2)];
        int m = 0;
        for(int t = 0; t <= N; t++){
            nxv[t] = nx; nuv[t] = t < N ? nu : 0;
            const int n = nxv[t] + nuv[t];
            for(int i = 0; i < nx*nx; i++) A[t][i] = (i%(nx+1) == 0 ? 1 : 0) + 0.3*randu();
            for(int i = 0; i < nx*nu; i++) B[t][i] = randu();
            memset(Q[t], 0, sizeof(Q[t])); memset(R[t], 0, sizeof(R[t]));
            for(int i = 0; i < nx; i++) Q[t][i*nx+i] = 1 + fabs(randu());
            for(int i = 0; i < nu; i++) R[t][i*nu+i] = 1 + fabs(randu());
            for(int i = 0; i < nx; i++) q[t][i] = gamma*randu();
            for(int i = 0; i < nu; i++) r[t][i] = gamma*randu();
            // bounds on all of [u; x] (x_0 fixed at stage 0 unless x0free), and ng general constraints
            nbv[t] = n;
            for(int i = 0; i < n; i++){
                idxb_d[t][i] = i;
                if(t == 0 && i >= nuv[0] && !x0free){ lb[t][i] = ub[t][i] = 0.5*delta*randu(); }
                else{ lb[t][i] = -delta*(0.5+fabs(randu())); ub[t][i] = delta*(0.5+fabs(randu())); }
            }
            ngv[t] = ng;
            for(int i = 0; i < ng*nx; i++) C[t][i] = randu();
            for(int i = 0; i < ng*nu; i++) D[t][i] = t < N ? randu() : 0;
            for(int i = 0; i < ng; i++){ lg[t][i] = -delta*(0.5+fabs(randu())); ug[t][i] = delta*(0.5+fabs(randu())); }
            Ap[t] = A[t]; Bp[t] = B[t]; Qp[t] = Q[t]; Rp[t] = R[t]; qp[t] = q[t]; rp[t] = r[t];
            lbp[t] = lb[t]; ubp[t] = ub[t]; Cp[t] = C[t]; Dp[t] = D[t]; lgp[t] = lg[t]; ugp[t] = ug[t]; idxbp[t] = idxb_d[t];
            for(int i = 0; i < n + ng; i++){
                // soft: the general constraints (quadratic penalty, rho 1e-2)
                sense[m] = soft && i >= n && !(t == 0 && !x0free) ? DAQP_SOFT : 0;
                rho[m] = 1e-2; wz[m] = 0; m++;
            }
        }
        DAQPMultistage o; memset(&o, 0, sizeof(o));
        o.N = N; o.nx = nxv; o.nu = nuv; o.nb = nbv; o.ng = ngv;
        o.A = Ap; o.B = Bp; o.Q = Qp; o.R = Rp; o.q = qp; o.r = rp;
        o.idxb = idxbp; o.lb = lbp; o.ub = ubp; o.C = Cp; o.D = Dp; o.lg = lgp; o.ug = ugp; o.sense = sense;
        if(daqp_multistage_pack(&o) < 0){ skipped++; continue; }
        DAQPWorkspace work; memset(&work, 0, sizeof(work));
        if(setup_daqp_multistage(&o, &work) < 0){ skipped++; daqp_multistage_pack_free(&o); continue; }
        if(soft){ daqp_allocate_soft_weights(&work); daqp_set_soft_weights(&work, rho, rho, wz, wz); }
        DAQPResult res; res.x = x; res.lam = lam;
        daqp_multistage_solve(&res, &work);
        if(res.exitflag <= 0){ skipped++; free_daqp_multistage(&work); daqp_multistage_pack_free(&o); continue; }
        double comp[2];
        static double x1[TMAX*2*NMAX];
        memcpy(x1, x, sizeof(x1));
        for(int pass = 0; pass < 2; pass++){
            if(pass == 1) for(int s = 0; s < 2; s++)
                if(daqp_multistage_refine(&work, x) != DAQP_EXIT_OPTIMAL){ printf("test %d: refinement declined\n", it); fails++; }
            daqp_multistage_duals(&work, lam, NULL);
            // comp: |lam_i| * |c_i(x) - bound - slack| over constraints with nonzero multiplier (long double)
            long double cmax = 0; int id = 0, off = 0;
            for(int t = 0; t <= N; t++){
                const int n = nxv[t] + nuv[t];
                const double *xt = x + off, *ut = x + off + nxv[t]; // [x_t; u_t]
                for(int i = 0; i < n + ng; i++, id++){
                    if(lam[id] == 0) continue;
                    long double v = 0;
                    if(i < n) v = i < nuv[t] ? ut[i] : xt[i-nuv[t]];
                    else{ const int k = i-n; for(int j = 0; j < nxv[t]; j++) v += (long double)C[t][k*nxv[t]+j]*xt[j];
                        for(int j = 0; j < nuv[t]; j++) v += (long double)D[t][k*nuv[t]+j]*ut[j]; }
                    const double bl = i < n ? lb[t][i] : lg[t][i-n], bu = i < n ? ub[t][i] : ug[t][i-n];
                    v -= lam[id] > 0 ? bu : bl;
                    long double mag = fabs(lam[id] > 0 ? bu : bl) + delta;
                    if(sense[id] & DAQP_SOFT){ v -= rho[id]*lam[id]; mag += fabs(rho[id]*lam[id]); }
                    if(fabsl(v)/(DBL_EPSILON*mag) > cmax) cmax = fabsl(v)/(DBL_EPSILON*mag); // (in units of rounding)
                }
                off += n;
            }
            comp[pass] = cmax;
        }
        cnt++;
        if(comp[0] > mx0) mx0 = comp[0];
        if(comp[1] > mx1) mx1 = comp[1];
        if(comp[1] > 1e3){ fails++; if(fails <= 5) printf("test %d (gamma %.0e, delta %.0e, soft %d, x0free %d): residual %.1e -> %.1e eps-units\n",
                it, gamma, delta, soft, x0free, comp[0], comp[1]); }
        // A warm-started solve of the same data after the refinement: the same (unrefined) solution
        if(daqp_multistage_update(&work, 0) < 0){ fails++; printf("test %d: update failed\n", it); }
        daqp_multistage_solve(&res, &work);
        double dx = 0;
        for(int i = 0; i < daqp_multistage_nz(&o); i++) if(fabs(x[i]-x1[i]) > dx) dx = fabs(x[i]-x1[i]);
        if(res.exitflag <= 0 || dx > 1e-9*delta + 1e-12){ fails++; printf("test %d: warm solve after refinement: exitflag %d, |dx| %.1e\n", it, res.exitflag, dx); }
        free_daqp_multistage(&work); daqp_multistage_pack_free(&o);
    }
    printf("%d QPs (%d skipped): largest active residual %.1e -> %.1e (units of eps*rounding level), %d failures\n",
            cnt, skipped, mx0, mx1, fails);
    return fails > 0 || cnt < ntests/2;
}
