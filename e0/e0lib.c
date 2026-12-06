/* E0 helper library: batched plug-in surrogate advance (the userChemStep C core, model or ensemble file),
 * finite-difference Jacobian of that one-step map in Y at fixed (h, p), and the ARC22 one-step map by CVODES
 * (BDF, dense, rtol/atol as scripts/34) with forward sensitivities to the initial state.
 * Build: see build.sh. Read-only use of the COVLOOP model files. */
#include "chemmanifold_core.h"
#include "chemmanifold_ensemble.h"
#include "arc_gri30_nox22.h"
#include <cvodes/cvodes.h>
#include <nvector/nvector_serial.h>
#include <sunmatrix/sunmatrix_dense.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <fenv.h>

#define NS 22

void arc_rhs(double p, const double *y, double *dydt);

typedef struct { int ens; cm_model *m; cm_ensemble *e; cm_options o; } e0_sur;

void *e0_sur_load(const char *path, double T_freeze, int max_substeps)
{
    char err[512];
    e0_sur *s = calloc(1, sizeof *s);
    cm_default_options(&s->o);
    s->o.T_freeze = T_freeze;
    s->o.max_substeps = max_substeps;
    s->o.ood_action = 0;
    s->o.check_ood = 0;
    if (cme_is_ensemble_file(path)) {
        s->ens = 1;
        s->e = cme_load(path, err, sizeof err);
        if (!s->e) { fprintf(stderr, "e0: %s\n", err); free(s); return NULL; }
        s->m = cme_member(s->e, 0);
    } else {
        s->m = cm_load(path, err, sizeof err);
        if (!s->m) { fprintf(stderr, "e0: %s\n", err); free(s); return NULL; }
    }
    return s;
}

int e0_sur_n_members(void *h) { e0_sur *s = h; return s->ens ? cme_n_members(s->e) : 1; }
double e0_sur_dt_max(void *h) { e0_sur *s = h; return cm_dt_max(s->m); }
double e0_sur_dt_min(void *h) { e0_sur *s = h; return cm_dt_min(s->m); }

static int adv1(e0_sur *s, double *Y, double T, double P, double dt, double *Tout, int *nsub)
{
    cm_info info;
    int rc;
    if (s->ens) rc = cme_advance(s->e, &s->o, Y, T, P, dt, &info, NULL);
    else rc = cm_advance(s->m, &s->o, Y, T, P, dt, &info);
    *Tout = info.T_out;
    if (nsub) *nsub = info.n_sub;
    return rc;
}

/* n cells: Y (n x 22) advanced into Yo; To, rc, nsub per cell */
void e0_sur_advance(void *h, int n, const double *T, const double *P, const double *dt, const double *Y,
                    double *Yo, double *To, int *rc, int *nsub)
{
    e0_sur *s = h;
    for (int i = 0; i < n; i++) {
        memcpy(Yo + (size_t)i * NS, Y + (size_t)i * NS, NS * sizeof(double));
        rc[i] = adv1(s, Yo + (size_t)i * NS, T[i], P[i], dt[i], To + i, nsub + i);
    }
}

double e0_sur_enthalpy(void *h, const double *Y, double T) { e0_sur *s = h; return cm_enthalpy(s->m, Y, T); }
double e0_sur_temperature(void *h, const double *Y, double hh, double T0) { e0_sur *s = h; return cm_temperature(s->m, Y, hh, T0); }

/* Jacobian dY'/dY (22 x 22, row-major, J[i*22+j] = dY'_i/dY_j) at fixed (h, p, dt) by central differences;
 * step d_j = max(rel*Y_j, dabs); forward difference where Y_j < d_j. Returns 0, or -1 if any advance failed. */
int e0_sur_jac(void *h, double T, double P, double dt, const double *Y, double rel, double dabs, double *J)
{
    e0_sur *s = h;
    double h0 = cm_enthalpy(s->m, Y, T), Yp[NS], Ym[NS], Tp, Tm, To;
    double Yb[NS];
    memcpy(Yb, Y, sizeof Yb);
    if (adv1(s, Yb, T, P, dt, &To, NULL) != 0) return -1;
    for (int j = 0; j < NS; j++) {
        double d = fmax(rel * Y[j], dabs);
        int central = Y[j] >= d;
        memcpy(Yp, Y, sizeof Yp);
        Yp[j] += d;
        Tp = cm_temperature(s->m, Yp, h0, T);
        if (adv1(s, Yp, Tp, P, dt, &To, NULL) != 0) return -1;
        if (central) {
            memcpy(Ym, Y, sizeof Ym);
            Ym[j] -= d;
            Tm = cm_temperature(s->m, Ym, h0, T);
            if (adv1(s, Ym, Tm, P, dt, &To, NULL) != 0) return -1;
            for (int i = 0; i < NS; i++) J[i * NS + j] = (Yp[i] - Ym[i]) / (2 * d);
        } else {
            for (int i = 0; i < NS; i++) J[i * NS + j] = (Yp[i] - Yb[i]) / d;
        }
    }
    return 0;
}

/* ------------------------------------------------------------------ ARC22 by CVODES */

typedef struct { double p; } udata;

static int rhs(sunrealtype t, N_Vector y, N_Vector yd, void *ud)
{
    (void)t;
    double *yy = N_VGetArrayPointer(y);
    if (!(yy[NS] > 150.0 && yy[NS] < 5000.0) || !isfinite(yy[NS])) return 1;   /* recoverable */
    arc_rhs(((udata *)ud)->p, yy, N_VGetArrayPointer(yd));
    for (int k = 0; k <= NS; k++) if (!isfinite(N_VGetArrayPointer(yd)[k])) return 1;
    return 0;
}

static SUNContext ctx = NULL;
static double J[(NS + 1) * (NS + 1)], ylast[NS + 1];   /* fsens cache, reset per integration */
static int have = 0;

/* sensitivity RHS: ySdot_i = J(y) yS_i with J by one-sided differences of arc_rhs (23 rhs calls per call) */
static int fsens(int Ns, sunrealtype t, N_Vector y, N_Vector yd, N_Vector *yS, N_Vector *ySd, void *ud,
                 N_Vector tmp1, N_Vector tmp2)
{
    (void)t; (void)tmp1; (void)tmp2;
    const int N = NS + 1;
    double yy[NS + 1], f1[NS + 1];
    const double *y0 = N_VGetArrayPointer(y), *f0 = N_VGetArrayPointer(yd);
    double p = ((udata *)ud)->p;
    /* the corrector calls this repeatedly at the same converged y: reuse J there (exact, same y) */
    if (!(have && memcmp(ylast, y0, sizeof ylast) == 0)) for (int j = 0; j < N; j++) {
        memcpy(yy, y0, sizeof yy);
        double d = (j == NS) ? 1e-6 * fabs(y0[j]) : fmax(1e-7 * fabs(y0[j]), 1e-13);
        yy[j] += d;
        arc_rhs(p, yy, f1);
        for (int i = 0; i < N; i++) J[i * N + j] = (f1[i] - f0[i]) / d;
        if (j == N - 1) { memcpy(ylast, y0, sizeof ylast); have = 1; }
    }
    for (int s = 0; s < Ns; s++) {
        const double *v = N_VGetArrayPointer(yS[s]);
        double *o = N_VGetArrayPointer(ySd[s]);
        for (int i = 0; i < N; i++) {
            double a = 0.0;
            for (int j = 0; j < N; j++) a += J[i * N + j] * v[j];
            o[i] = a;
        }
    }
    return 0;
}

/* y (23: Y22, T) advanced over dt at pressure p. sens != 0: S (23 x 23 row-major, S[i*23+j] = dy_i(dt)/dy_j(0)).
 * Returns 0 on success, < 0 on CVODES failure, 1 on floating point exception. */
int e0_arc_step(double p, double dt, const double *y0, double *y1, double rtol, double atol, int sens, double *S)
{
    const int N = NS + 1;
    int ret = 0, flag;
    if (!ctx) SUNContext_Create(SUN_COMM_NULL, &ctx);
    have = 0;
    udata ud = { p };
    N_Vector y = N_VNew_Serial(N, ctx);
    memcpy(N_VGetArrayPointer(y), y0, N * sizeof(double));
    void *cv = CVodeCreate(CV_BDF, ctx);
    SUNMatrix A = SUNDenseMatrix(N, N, ctx);
    SUNLinearSolver LS = SUNLinSol_Dense(y, A, ctx);
    N_Vector *yS = NULL;
    feclearexcept(FE_ALL_EXCEPT);
    CVodeInit(cv, rhs, 0.0, y);
    N_Vector av = N_VNew_Serial(N, ctx);
    for (int k = 0; k < N; k++) N_VGetArrayPointer(av)[k] = (k == NS) ? 1e-6 : atol;
    CVodeSVtolerances(cv, rtol, av);
    CVodeSetUserData(cv, &ud);
    CVodeSetLinearSolver(cv, LS, A);
    CVodeSetMaxNumSteps(cv, 200000);
    CVodeSetStopTime(cv, dt);
    if (sens) {
        yS = N_VCloneVectorArray(N, y);
        for (int j = 0; j < N; j++) {
            N_VConst(0.0, yS[j]);
            N_VGetArrayPointer(yS[j])[j] = 1.0;
        }
        CVodeSensInit(cv, N, CV_STAGGERED, fsens, yS);
        {
            double sat[NS + 1];
            for (int k = 0; k < N; k++) sat[k] = (k == NS) ? 1e-4 : 1e-10;
            CVodeSensSStolerances(cv, 1e-6, sat);
        }
        CVodeSetSensErrCon(cv, SUNFALSE);
    }
    sunrealtype t = 0.0;
    flag = CVode(cv, dt, y, &t, CV_NORMAL);
    if (flag < 0) ret = flag;
    else {
        memcpy(y1, N_VGetArrayPointer(y), N * sizeof(double));
        if (sens) {
            CVodeGetSens(cv, &t, yS);
            for (int j = 0; j < N; j++) {
                double *c = N_VGetArrayPointer(yS[j]);
                for (int i = 0; i < N; i++) S[i * N + j] = c[i];
            }
        }
    }
    if (ret == 0 && fetestexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW)) {
        for (int k = 0; k < N; k++) if (!isfinite(y1[k])) { ret = 1; break; }
    }
    if (yS) N_VDestroyVectorArray(yS, N);
    N_VDestroy(av);
    N_VDestroy(y);
    SUNLinSolFree(LS);
    SUNMatDestroy(A);
    CVodeFree(&cv);
    return ret;
}

/* species enthalpy [J/kg] and cp [J/kg/K] of the ARC species at T */
void e0_arc_h_cp(double T, double *h, double *cp)
{
    for (int k = 0; k < NS; k++) {
        double hk, cpk, W = arc_species_W(k);
        arc_species_h_cp(k, T, &hk, &cpk);
        h[k] = hk / W;
        cp[k] = cpk / W;
    }
}

/* E1: projection mode of the surrogate (CM_PROJ_ABUNDANCE 0 default, CM_PROJ_UNIFORM 1, CM_PROJ_CLIP 2).
 * Needs the core with cm_set_projection (libe0_v3.so). */
void e0_sur_set_projection(void *h, int mode)
{
    e0_sur *s = h;
    if (s->ens) cme_set_projection(s->e, mode);
    else cm_set_projection(s->m, mode);
}
