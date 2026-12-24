/* ANNBENCH S7a NOx sub-model after a surrogate step; see arc_noxsub.c. */
#ifndef ARC_NOXSUB_H
#define ARC_NOXSUB_H
#ifdef __cplusplus
extern "C" {
#endif
/* indices of NO, NO2, N2O, HCN, N2 in the ARC22 ODE order; 0 or -1 */
int arc_noxsub_index(int *K);
/* Y1 (22 ARC ODE species, in/out): network end state; returns 0 ok, 1 Newton not converged in a substep (last
   iterate kept), -1 species missing. n_sub (may be NULL): substeps used. */
int arc_noxsub(double p, double dt, const double *Y0, double T0, double *Y1, double T1, int *n_sub);
#ifdef __cplusplus
}
#endif
#endif
