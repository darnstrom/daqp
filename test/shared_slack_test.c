// Shared slacks (daqp_set_slack_groups) in random dense QPs, compared with the
// equivalent QP in which the shared slacks are explicit variables: group g has
// the variables z_u, z_l >= 0 (Hessian I), and its constraint i the rows
//     a_i'x - sqrt(rho_u,i) z_u <= u_i,    a_i'x + sqrt(rho_l,i) z_l >= l_i
// (so that s = sqrt(rho) z has the penalty w*s + s^2/(2 rho), with the linear
// cost w*sqrt(rho) for z). With groups, s >= 0 is
// a zero row per group side (see daqp_set_slack_groups). Soft constraints without a group (also with linear
// weights), simple bounds in groups, groups without linear weights, and
// unequal quadratic weights in a group are included, and the solves are cold,
// warm (after a change of f), and with hard equalities that are eliminated.
//
// Build: gcc -O2 -Iinclude test/shared_slack_test.c build/libdaqpstat.a -lm
#include "api.h"
#include "constants.h"
#include "utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NMAX 20
#define MMAX 60
#define GMAX 6
#define MG (MMAX+NMAX+2*GMAX)
#define NR (NMAX+2*GMAX)
#define MR (NMAX+2*MMAX+2*NMAX+2*GMAX)

static double randu(void){ return 2.0*rand()/RAND_MAX-1; }

// The reference problem with explicit slack variables
static int solve_reference(int n, int m, int ms, int ng, const double *H, const double *f,
        const double *A, const double *bu, const double *bl, const int *sense, const int *group,
        const double *rl, const double *ru, const double *wl, const double *wu, double *x, double *fval){
    static double Hr[NR*NR], Ar[MR*NR], bur[MR+NMAX], blr[MR+NMAX], rlr[MR+NMAX], rur[MR+NMAX], xr[NR], lam[MR+NMAX];
    static double wlr[MR+NMAX], wur[MR+NMAX];
    double omega[2*GMAX] = {0};
    static int sr[MR+NMAX];
    const int nr = n + 2*ng;
    int i, j, k = ms; // (rows of the reference; the simple bounds are kept first)
    memset(Hr, 0, sizeof(Hr));
    for(i = 0; i < n; i++) for(j = 0; j < n; j++) Hr[i*nr+j] = H[i*n+j];
    for(i = n; i < nr; i++) Hr[i*nr+i] = 1;
    for(i = 0; i < m; i++){
        const double *a = i < ms ? NULL : A+(i-ms)*n;
        const int g = (sense[i] & DAQP_SOFT) ? group[i] : -1;
        if(i < ms){ // Simple bound: relaxed by explicit rows if in a group
            bur[i] = g < 0 ? bu[i] : DAQP_INF; blr[i] = g < 0 ? bl[i] : -DAQP_INF;
            sr[i] = g < 0 ? sense[i] : 0; rlr[i] = rl[i]; rur[i] = ru[i]; wlr[i] = wl[i]; wur[i] = wu[i];
            if(g < 0) continue;
        }
        for(int side = 0; side < 2; side++){ // (0: upper, 1: lower)
            if(g < 0 && side == 1) break;
            if(g >= 0 && (side == 0 ? bu[i] >= DAQP_INF : bl[i] <= -DAQP_INF)) continue;
            double *row = Ar+(k-ms)*nr;
            for(j = 0; j < nr; j++) row[j] = 0;
            for(j = 0; j < n; j++) row[j] = a != NULL ? a[j] : (j == i);
            if(g < 0){ bur[k] = bu[i]; blr[k] = bl[i]; sr[k] = sense[i]; }
            else if(side == 0){ row[n+2*g] = -sqrt(ru[i]); bur[k] = bu[i]; blr[k] = -DAQP_INF; sr[k] = 0; }
            else{ row[n+2*g+1] = sqrt(rl[i]); bur[k] = DAQP_INF; blr[k] = bl[i]; sr[k] = 0; }
            rlr[k] = rl[i]; rur[k] = ru[i]; wlr[k] = wl[i]; wur[k] = wu[i];
            if(g >= 0) omega[2*g+side] = side == 0 ? wu[i]*sqrt(ru[i]) : wl[i]*sqrt(rl[i]);
            k++;
        }
    }
    for(int z = 0; z < 2*ng; z++){ // z >= 0
        double *row = Ar+(k-ms)*nr;
        for(j = 0; j < nr; j++) row[j] = (j == n+z);
        bur[k] = DAQP_INF; blr[k] = 0; sr[k] = 0; rlr[k] = rur[k] = wlr[k] = wur[k] = 0;
        k++;
    }
    double fr[NR];
    for(i = 0; i < nr; i++) fr[i] = i < n ? f[i] : omega[i-n];
    DAQPProblem qp = {nr, k, ms, Hr, fr, Ar, bur, blr, sr, NULL, 0, 0};
    DAQPWorkspace work; memset(&work, 0, sizeof(work));
    double st;
    if(setup_daqp(&qp, &work, &st) < 0) return -100;
    daqp_set_soft_weights(&work, rlr, rur, wlr, wur);
    DAQPResult res; res.x = xr; res.lam = lam;
    daqp_solve(&res, &work);
    for(i = 0; i < n; i++) x[i] = xr[i];
    *fval = res.fval;
    free_daqp_workspace(&work); free_daqp_ldp(&work);
    return res.exitflag;
}

int main(int argc, char **argv){
    int ntests = argc > 1 ? atoi(argv[1]) : 1000, fails = 0, solves = 0;
    srand(argc > 2 ? atoi(argv[2]) : 1);
    for(int k = 0; k < ntests; k++){
        const int n = 2 + rand()%(NMAX-1), ms = n, mg = 1 + rand()%(2*n), m = ms + mg;
        const int ng = 1 + rand()%GMAX, neq = (k%3 == 2) ? 1 + rand()%(n/2+1) : 0;
        const int equal_weights = k%2;
        static double H[NMAX*NMAX], f[NMAX], A[MMAX*NMAX], bu[MMAX+NMAX], bl[MMAX+NMAX];
        static double rl[MMAX+NMAX], ru[MMAX+NMAX], x[NMAX], xr[NMAX], lam[MG], x0[NMAX];
        static double wl[MMAX+NMAX], wu[MMAX+NMAX];
        static int sense[MMAX+NMAX], group[MMAX+NMAX];
        double grl[GMAX], gru[GMAX], gwl[GMAX], gwu[GMAX]; // (gw: w*sqrt(rho), equal in a group side)
        memset(H, 0, sizeof(H));
        for(int i = 0; i < n; i++) H[i*n+i] = 1e-2;
        for(int l = 0; l < n; l++){ double wv[NMAX]; for(int i = 0; i < n; i++) wv[i] = randu();
            for(int i = 0; i < n; i++) for(int j = 0; j < n; j++) H[i*n+j] += wv[i]*wv[j]/n; }
        for(int i = 0; i < n; i++){ f[i] = 10*randu(); x0[i] = randu(); }
        for(int g = 0; g < ng; g++){
            grl[g] = pow(10, 2*randu()); gru[g] = pow(10, 2*randu());
            // Linear weights (none in every fifth problem, and in a third of the sides)
            gwl[g] = (k%5 == 4 || rand()%3 == 0) ? 0 : pow(10, randu());
            gwu[g] = (k%5 == 4 || rand()%3 == 0) ? 0 : pow(10, randu());
            if(k%4 == 1){ gwl[g] *= 1000; gwu[g] *= 1000; } // (nearly exact penalties)
        }
        for(int i = 0; i < m; i++){
            const int soft = i < neq + ms ? (i < ms && rand()%3 == 0) : rand()%4 != 0;
            double ax = 0;
            if(i >= ms){
                double *a = A+(i-ms)*n;
                for(int j = 0; j < n; j++){ a[j] = randu(); ax += a[j]*x0[j]; }
            }
            else ax = x0[i];
            sense[i] = soft ? DAQP_SOFT : 0;
            group[i] = rand()%(ng+1) - 1; // (ignored for hard constraints)
            if(i >= ms && i < ms + neq){ bu[i] = bl[i] = ax; sense[i] = 0; } // Hard equality (detected from the bounds)
            else if(i < ms && !soft){ bu[i] = 5; bl[i] = -5; } // (x0 is feasible for the hard ones)
            else if(!soft){ bu[i] = ax + 0.5 + fabs(randu()); bl[i] = ax - 0.5 - fabs(randu()); }
            else{ // Conflicting soft constraints, some one-sided
                const double c = 2*randu(), w = 0.2*fabs(randu());
                bu[i] = rand()%4 == 0 ? DAQP_INF : c + w;
                bl[i] = rand()%4 == 0 ? -DAQP_INF : c - w;
            }
            const int g = group[i];
            if(soft && g >= 0 && equal_weights){ rl[i] = grl[g]; ru[i] = gru[g]; }
            else{ rl[i] = pow(10, 2*randu()); ru[i] = pow(10, 2*randu()); }
            // Duplicates (scaled) of a soft row in the same group, which make the working set
            // singular if both are active, unlike with individual slacks
            if(i > ms + neq && (sense[i-1] & DAQP_SOFT) && rand()%4 == 0){
                const double sc = 0.5 + fabs(randu());
                for(int j = 0; j < n; j++) A[(i-ms)*n+j] = sc*A[(i-1-ms)*n+j];
                bu[i] = bu[i-1] < DAQP_INF ? sc*bu[i-1] : DAQP_INF;
                bl[i] = bl[i-1] > -DAQP_INF ? sc*bl[i-1] : -DAQP_INF;
                sense[i] = DAQP_SOFT; group[i] = group[i-1];
                rl[i] = rl[i-1]*sc*sc; ru[i] = ru[i-1]*sc*sc; // (the same relaxation in the original units)
            }
            if((sense[i] & DAQP_SOFT) && group[i] >= 0){
                wl[i] = gwl[group[i]]/sqrt(rl[i]); wu[i] = gwu[group[i]]/sqrt(ru[i]);
            }
            else{ wl[i] = rand()%2 ? 0 : pow(10, randu()); wu[i] = rand()%2 ? 0 : pow(10, randu()); }
        }
        // Shared slacks, cold and warm after a change of f. The zero rows 0'x <= s_u and 0'x >= -s_l of each group
        static int sw[MG], gr[MG];
        static double As[MG*NMAX], bus[MG], bls[MG], rls[MG], rus[MG], wls[MG], wus[MG];
        const int mt = m + 2*ng;
        double gw[2*GMAX]; // (the linear weights of the slacks)
        for(int g = 0; g < ng; g++){ gw[2*g] = gwu[g]; gw[2*g+1] = gwl[g]; }
        memset(As, 0, sizeof(As));
        memcpy(As, A, sizeof(double)*mg*n);
        for(int i = 0; i < mt; i++){
            const int g = (i-m)/2, lower = (i-m)%2, zero = i >= m;
            sw[i] = zero ? DAQP_SOFT : sense[i];
            gr[i] = zero ? g : group[i];
            bus[i] = zero ? (lower ? DAQP_INF : 0) : bu[i];
            bls[i] = zero ? (lower ? 0 : -DAQP_INF) : bl[i];
            rls[i] = zero ? 1 : rl[i]; rus[i] = zero ? 1 : ru[i];
            wls[i] = gr[i] >= 0 && (sw[i] & DAQP_SOFT) ? 0 : wl[i]; wus[i] = gr[i] >= 0 && (sw[i] & DAQP_SOFT) ? 0 : wu[i];
        }
        DAQPProblem qp = {n, mt, ms, H, f, As, bus, bls, sw, NULL, 0, 0};
        DAQPWorkspace work; memset(&work, 0, sizeof(work));
        work.settings = malloc(sizeof(DAQPSettings));
        daqp_default_settings(work.settings);
        if(neq > 0) work.settings->eq_reduction = DAQP_EQ_REDUCTION_ON;
        double st;
        if(setup_daqp(&qp, &work, &st) < 0){ printf("test %d: setup failed\n", k); fails++; continue; }
        daqp_set_soft_weights(&work, rls, rus, wls, wus);
        if(!daqp_set_slack_groups(&work, gr, gw)){ printf("test %d: groups rejected\n", k); fails++; continue; }
        for(int warm = 0; warm < 2; warm++){
            if(warm){
                for(int i = 0; i < n; i++) f[i] += 5*randu();
                daqp_update_ldp(DAQP_UPDATE_v, &work, &qp);
            }
            double fr = 0;
            const int ef_ref = solve_reference(n, m, ms, ng, H, f, A, bu, bl, sense, group, rl, ru, wl, wu, xr, &fr);
            DAQPResult res; res.x = x; res.lam = lam;
            daqp_solve(&res, &work);
            solves++;
            double dx = 0, nx = 1;
            for(int i = 0; i < n; i++){
                if(fabs(x[i]-xr[i]) > dx) dx = fabs(x[i]-xr[i]);
                if(fabs(xr[i]) > nx) nx = fabs(xr[i]);
            }
            const double df = fabs(res.fval-fr)/(1+fabs(fr));
            const int ok = res.exitflag > 0 && ef_ref > 0 && dx < 1e-6*nx && df < 1e-6;
            if(!ok){
                fails++;
                if(fails <= 10) printf("test %d (%s, n=%d, m=%d, ng=%d, neq=%d): exitflag %d (ref %d), |dx| %.2e, dfval %.2e\n",
                        k, warm ? "warm" : "cold", n, m, ng, neq, res.exitflag, ef_ref, dx, df);
            }
        }
        free_daqp_workspace(&work); free_daqp_ldp(&work);
    }
    printf("%d of %d solves wrong\n", fails, solves);
    return fails > 0;
}
