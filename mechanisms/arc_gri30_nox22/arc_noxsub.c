/* ANNBENCH S7a: NOx sub-model ("noxsub") applied after a surrogate step (LOG "ANNBENCH S7", cd96b3d).
 *
 * After the network step (T0, Y0) -> (T1, Y1) over dt, only K = {NO, NO2, N2O, HCN, N2} is re-integrated with the
 * ARC22 kernel (arc_rhs: arc_wdot incl. QSS species, density from the ideal gas at p, Tm and the mixture). The other
 * 17 species are frozen at Ym = (Y0 + Y1)/2 and T at Tm = (T0 + T1)/2. The N species start from Y0[K]. Backward
 * Euler, simplified Newton (5x5 forward-difference Jacobian at the start of each substep, at most NS_NEWTON
 * iterations), n equal substeps, n = clamp(ceil(dt |dY_NO/dt(start)| / (0.1 max(Y_NO0, 1e-6))), 1, 50).
 * Y1[K] is replaced by the result (negative values set to 0), then arc_project onto the element totals of Y0, then
 * negative values set to 0. T is left to the caller (enthalpy of Y0/T0).
 * Species order = ARC22 ODE order (arc_species_name 0..21). Twin: chemmanifold/noxsub.py.
 */
#include <math.h>
#include <string.h>
#include "arc_gri30_nox22.h"
#include "arc_noxsub.h"

#define NS_NK 5
#define NS_NODE 22
#define NS_REL 0.1
#define NS_NOFLOOR 1e-6
#define NS_NMAX 50
#define NS_NEWTON 8
#define NS_FDREL 1e-7
#define NS_FDABS 1e-14
#define NS_TOLREL 1e-10
#define NS_TOLABS 1e-20

static const char *ns_names[NS_NK] = {"NO", "NO2", "N2O", "HCN", "N2"};

int arc_noxsub_index(int *K)
{
    int i, k;
    for (i = 0; i < NS_NK; i++) {
        K[i] = -1;
        for (k = 0; k < NS_NODE; k++)
            if (strcmp(arc_species_name(k), ns_names[i]) == 0) K[i] = k;
        if (K[i] < 0) return -1;
    }
    return 0;
}

/* f = dY_K/dt at the frozen state y (23 entries: Y then T), with Y_K = z */
static void ns_f(double p, double *y, const int *K, const double *z, double *f)
{
    double d[NS_NODE + 1];
    int i;
    for (i = 0; i < NS_NK; i++) y[K[i]] = z[i];
    arc_rhs(p, y, d);
    for (i = 0; i < NS_NK; i++) f[i] = d[K[i]];
}

/* Gaussian elimination with partial pivoting, n = NS_NK (same order of operations as the Python twin) */
static int ns_solve(double M[NS_NK][NS_NK], double *b)
{
    int i, j, k, piv;
    double t, f;
    for (k = 0; k < NS_NK; k++) {
        piv = k;
        for (i = k + 1; i < NS_NK; i++) if (fabs(M[i][k]) > fabs(M[piv][k])) piv = i;
        if (!(fabs(M[piv][k]) > 0.0)) return -1;
        if (piv != k) {
            for (j = 0; j < NS_NK; j++) { t = M[k][j]; M[k][j] = M[piv][j]; M[piv][j] = t; }
            t = b[k]; b[k] = b[piv]; b[piv] = t;
        }
        for (i = k + 1; i < NS_NK; i++) {
            f = M[i][k] / M[k][k];
            for (j = k; j < NS_NK; j++) M[i][j] -= f * M[k][j];
            b[i] -= f * b[k];
        }
    }
    for (i = NS_NK - 1; i >= 0; i--) {
        t = b[i];
        for (j = i + 1; j < NS_NK; j++) t -= M[i][j] * b[j];
        b[i] = t / M[i][i];
    }
    return 0;
}

int arc_noxsub(double p, double dt, const double *Y0, double T0, double *Y1, double T1, int *n_sub)
{
    int K[NS_NK], i, j, s, it, n, rc = 0;
    double y[NS_NODE + 1], z[NS_NK], zo[NS_NK], zp[NS_NK], f0[NS_NK], fp[NS_NK], g[NS_NK];
    double J[NS_NK][NS_NK], M[NS_NK][NS_NK], el0[4], h, dz, ok;
    if (n_sub) *n_sub = 0;
    if (!(dt > 0.0)) return 0;
    if (arc_noxsub_index(K) != 0) return -1;
    for (i = 0; i < NS_NODE; i++) y[i] = 0.5 * (Y0[i] + Y1[i]);
    y[NS_NODE] = 0.5 * (T0 + T1);
    for (i = 0; i < NS_NK; i++) z[i] = Y0[K[i]];
    ns_f(p, y, K, z, f0);
    {
        double r = dt * fabs(f0[0]) / (NS_REL * (z[0] > NS_NOFLOOR ? z[0] : NS_NOFLOOR));
        n = (int)ceil(r);
        if (!(n >= 1)) n = 1;            /* also NaN */
        if (n > NS_NMAX) n = NS_NMAX;
    }
    h = dt / n;
    for (s = 0; s < n; s++) {
        if (s > 0) ns_f(p, y, K, z, f0);
        for (j = 0; j < NS_NK; j++) {   /* forward-difference Jacobian at the substep start */
            double d = NS_FDREL * fabs(z[j]) + NS_FDABS;
            for (i = 0; i < NS_NK; i++) zp[i] = z[i];
            zp[j] += d;
            ns_f(p, y, K, zp, fp);
            for (i = 0; i < NS_NK; i++) J[i][j] = (fp[i] - f0[i]) / d;
        }
        for (i = 0; i < NS_NK; i++) zo[i] = z[i];
        for (i = 0; i < NS_NK; i++) z[i] = zo[i] + h * f0[i];        /* explicit predictor */
        for (it = 0; it < NS_NEWTON; it++) {
            ns_f(p, y, K, z, fp);
            for (i = 0; i < NS_NK; i++) {
                g[i] = -(z[i] - zo[i] - h * fp[i]);
                for (j = 0; j < NS_NK; j++) M[i][j] = (i == j ? 1.0 : 0.0) - h * J[i][j];
            }
            if (ns_solve(M, g) != 0) { rc = 1; break; }
            ok = 1.0;
            for (i = 0; i < NS_NK; i++) {
                z[i] += g[i];
                dz = fabs(g[i]);
                if (!(dz <= NS_TOLREL * fabs(z[i]) + NS_TOLABS)) ok = 0.0;
            }
            if (ok > 0.0) break;
        }
        if (it == NS_NEWTON) rc = 1;      /* not converged: keep the last iterate */
        for (i = 0; i < NS_NK; i++) if (!(z[i] > 0.0)) z[i] = 0.0;
    }
    arc_elements(Y0, el0);
    for (i = 0; i < NS_NK; i++) Y1[K[i]] = z[i];
    arc_project(Y1, el0);
    for (i = 0; i < NS_NODE; i++) if (!(Y1[i] > 0.0)) Y1[i] = 0.0;
    if (n_sub) *n_sub = n;
    return rc;
}
