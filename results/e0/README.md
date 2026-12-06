# E0: retrospective analysis of the COVLOOP models

Plan: "A hypothesis-driven plan to replace COVLOOP", experiment E0 (retrospective only: Python/C on saved fields and
saved models; no CFD, no training, no new sampling). Pre-registered predictions: `docs/experiments/LOG.md` (E0-a..d).
This README reports what was computed and found; it draws no conclusions about the hypotheses.

Code: `e0/` (this branch). Per-cell outputs: `/home/ubuntu/runs/e0/cells/` on sim1 (not committed; npz). Summary
CSVs: here and in `/home/ubuntu/runs/e0/`. Everything ran with `nice -n 19`, OMP_NUM_THREADS=1: 2 compute processes while
the load was 16-20, 4 after it fell to about 1 (6 Dec ~16:30); no COVLOOP job, unit, tmux session or file was touched.

Status: all five steps done (6 Dec 2026). Files here: `outcomes.csv` (step 1), `band_bias.csv` (step 2),
`jacobian_summary.csv` (step 3), `distance_error.csv`, `distance_fit.csv`, `distance_training_sets.csv` (step 4),
`posthoc.csv` (step 5).

## How the one-step maps are evaluated

* **Surrogate**: the userChemStep C core itself (`fluent/udf/chemmanifold_core.c` + `chemmanifold_ensemble.c`,
  compiled with the ARC22 kernel and SUNDIALS CVODES into `e0/libe0_v2.so` by `e0/build.sh`), loaded from each
  model's `chemmanifold_model.txt`, so every model is treated as in the coupled run: T_freeze 450 K, sub-steps only
  beyond dt_max = 1 ms (never at the saved dt of 5.6-6.4 us in Case B and 20 us in Case A), element projection
  inside the step, blend-mean ensembles (each member advanced, mean of the projected Y), OOD flag-only (no fallback;
  the legs ran with `oodFallback false`). Check: C output = `CPUFastMoE.step` with projection to 1.4e-17.
* **ARC22**: the ARC22 C kernel (`arc_rhs`) integrated by CVODES BDF (dense, rtol 1e-8, atol 1e-14, as scripts/34
  with scipy; difference to scripts/34 `_arc` 3e-11 on 30 test cells), then `arc_project` of max(Y, 0) to the start
  element masses with the non-negative fallback (as `general_sampling.ARC.project`). Check: on caseB_smoke50 at
  48 ms the ARC22 one-step Qdot summed over the domain is 0.2270 W per depth slice vs the solver's own Qdot field
  0.22698 W.
* **dt**: each save's flow step (`deltaT` in `uniform/time`); OpenFOAM uses one dt for all cells, and the plug-in
  takes one surrogate step per call at these dt, so the cell's chemistry dt is the flow dt.
* Fields are read directly from the decomposed binary saves (`processor*/<t>`, gathered with cellProcAddressing;
  `e0/foam.py`); nothing was reconstructed or written into the run directories.

## Models and legs found

All 23 models named in the brief have at least one saved leg (`/home/ubuntu/runs/covloop/caseB_moe_*`,
`caseA_moe_*`, `caseA25_moe_*`):

| model (dir under runs/covloop) | Case B legs | Case A legs |
| --- | --- | --- |
| ablate/ignmix_s0 (iter0 ignmix_s0) | caseB_moe_ignmix (10 ms) | - |
| iter1/rel05_hrr_s0 | caseB_moe_hrr (2 ms) | - |
| iter2/elem, iter2/proj | caseB_moe_elem, caseB_moe_proj (2 ms) | - |
| iter3/elem | caseB_moe_iter3elem (2 ms), _10ms | - |
| iter3/elem_g_s0, elem_g_s1 | caseB_moe_elem_g_s0 (2 ms); elem_g_s1 2 ms + 10 ms | - |
| iter4/elem_s0, elem_s1 | caseB_moe_iter4_s0_10ms, _s1_10ms | - |
| iter4b/seed_s0..s3, g10_s0 | caseB_moe_4b_* (2 ms; seed_s1 also 10 ms) | - |
| iter4b/ens_s0123 | 2 ms + 10 ms | caseA_moe_ens_s0123 (7.5 ms), caseA25_moe_ens_s0123 (25 ms, FIXWALL) |
| iter4b/ens_s123 | 2 ms + 10 ms | - |
| iter5/nox_s1, nox_s2, ens_nox_s0123 | 2 ms (nox_s1 also 10 ms) | - |
| iter5/ens_mix8 | 2 ms + 10 ms | - |
| iter5b/ens_noxb_s0123 | 2 ms + 10 ms | caseA_moe_ens_noxb_s0123 (7.5 ms), caseA25_moe_ens_noxb_s0123 (25 ms) |
| iter6/ens_iter6, ens_iter6n2 | 2 ms | caseA_moe_6_* (7.5 ms), caseA25_moe_* (25 ms, finished 6 Dec) |

Not used as legs: `caseA_diag` (diagnostic re-run of ens_s0123; no decomposed fields left), `caseA_fpe_test` (restart
at 0.31 s, not from the 0.3 s start), `caseA25_moe_ens_noxb_s0123_killed`, `_killed2` (killed attempts, rc 137;
listed in outcomes.csv with status `excluded`). Derived copies `*_ascii`, `*_full` were skipped. Missing: none.

## Commands (in this order; each is resumable and skips finished field sets)

    cd /home/ubuntu/e0-wt && bash e0/build.sh            # e0/libe0_v2.so (core.py loads it)
    P="nice -n 19 env OMP_NUM_THREADS=1 /home/ubuntu/pc_moe_nox/.venv/bin/python -u"
    $P e0/s1_outcomes.py --out /home/ubuntu/runs/e0/outcomes.csv
    $P e0/s2_bands.py --np 1        # (--np 2 once the load fell below 14)
    $P e0/s3_jacobian.py --np 1
    $P e0/s3_excess.py              # LOG amendment metric added to jacobian_summary.csv
    $P e0/s4_distance.py
    $P e0/s5_posthoc.py

Definitions are in each script's docstring; the essentials follow.

## Step 1: outcomes.csv (166 rows)

* Case B (legs start from caseB_smoke50 at 50 ms): rows at 0.5, 1, 2, 10 ms after the start where saved (ignmix has
  no 0.5 ms save). Front = first y with T > 1500 K on the lines x = 0, 1.0, 1.8 mm (as tools/leg_gate.py); shifts vs
  the ARC22 flame at 50 ms (3.975 / 2.675 / 1.225 mm). HRR_ratio = sum(Qdot V) / ARC22 (0.22698 W per slice =
  4540 W/m, the gate's HREF). NO_outlet_ratio from the outletNOxMean monitor (phi-weighted NO); NO_hot_ratio =
  volume-weighted mean NO over T > 1500 K. flame_lost = no T > 1500 K on the axis or HRR_ratio < 0.1. The gate values
  are reproduced (ens_s0123 2 ms: max shift 0.05 mm, HRR 1.043 at 2 ms).
* Case A (legs start from flame_ext at 0.3 s): every save (2.5 ms spacing) vs the ARC22 control at the same time:
  caseA_moe_* vs caseA_arc22_ctrl, caseA25_moe_* (FIXWALL) vs caseA_arc22_ctrl_fix. base_shift (lowest axial x with
  T > 1500 K), Vhot_change (V(T > 1500 K) / control - 1), HRR_ratio, dTmax, NO_hot_ratio, NO_outlet_ratio (exhaust
  monitor `outletNOx_wall-fff-fluid-exhaust`). Cold pocket, two definitions: `cold_pocket_t_rel_ms` = first monitor
  time with domain min T < 295 K (start field 300 K); `cold_pocket_in_flame_t_rel_ms` = first save where the leg is
  below 1000 K in more than 1 % of the control's hot volume (`quenched_in_ctrl_hot_cm3`).

## Step 2: band_bias.csv

One row per model, case, field set, time and band (plus band `all`): cells, mass, HRR_model_W, HRR_arc_W,
beta_HRR = HRR_model / HRR_arc - 1, ratio_<sp> = sum_band(model source) / sum_band(ARC22 source) for CH4 O2 CO CO2
H2O H2 NO NO2, and R_<sp>_arc (the ARC22 band sum, to judge small denominators). All cells with T >= 300 K
(< 450 K the surrogate is frozen, so beta = -1 there by construction). field_set `ref`: every one of the 23 models on
caseB_smoke50 at 48, 49, 50 ms and on flame_ext at 0.3 s (`in_leg_case` says whether the model has a leg in that
case). field_set `own`: 91 sets (Case B 0.5/1/2/10 ms; Case A 2.5/5/10 ms, from the 25 ms FIXWALL legs, since no
Case A save exists before 2.5 ms). ARC22 failures: 0 on every set; surrogate failures: 0.

## Step 3: jacobian_summary.csv

Per model, case, time and band: cells, failures (0 everywhere), mass fraction with spurious growth (rho_model > 1.001
and rho_ARC22 < 1.001), with rho_model > 1.001, with rho_ARC22 > 1.001, the LOG-amendment metric
mass_frac_excess_0p01 (rho_model - rho_ARC22 > 0.01), radius median / p95 / max, and for spurious cells the median
and range of x, y [mm] and the top 3 species of the leading eigenvector. Sampling: 2000 cells per set, equal count per
T band present, mass-weighted draw within the band, weight = band mass / band count. Jacobians in the 22 mass
fractions at fixed (h, p), compressed onto null(A) (18 dims) before the eigenvalues; surrogate by central differences
through the C core (step max(1e-6 Y, 1e-14), T re-solved from h), ARC22 by CVODES sensitivities (rtol 1e-6, radii
equal to rtol 1e-8 to 6 digits on test cells; the 1 ms ignmix set used rtol 1e-8). Per-cell files
`cells/s3_*.npz` hold T, Z (Bilger, CH4 / air), x, y, band, weight, both radii, leading eigenvalues, mode species and
the one-step errors used in step 4.

## Step 4: distance_error.csv, distance_fit.csv, distance_training_sets.csv

Training set of each model rebuilt from its training command and log (`subset:` line; the files are general/pairs.npz
plus the seeded iter1.. files whose row count matches; the subset drawn with the model's seed as scripts/27 does;
the reconstructed counts match the logs, e.g. rel05_hrr_s0 300000). Ensembles: the members' sets pooled; members with
no general subset share the same rows, so `train_rows` counts duplicates (distinct rows: 1524768 for iter4b / iter5 /
iter5b seeded-only, 2184110 for iter6). Random 1M-row subsample where larger. Space: the network input
([T, BoxCox(Y)] - x_mu) / x_sd plus the scaled log10 dt (24 dims), scaler of the model (member 0 of an ensemble).
d1 = nearest neighbour, d5 = mean of 5. Errors per cell: err_hrr = |Qdot_model - Qdot_ARC22| / (|Qdot_ARC22| +
1e-3 max|Qdot_ARC22|), err_state = ||(BC(Y'_model) - BC(Y'_ARC22)) / x_sd||. distance_error.csv bins d1 (edges
0 0.01 0.02 0.05 0.1 0.2 0.5 1 2 5 inf); distance_fit.csv fits log10 err = a + b log10 d1 per model, case and time
(b, Pearson r). The fit is over all bands together; per-band fits can be made from `cells/s3_*` + `cells/s4_*`.

## Step 5: posthoc.csv

iter2/proj, iter4b/ens_s0123, iter5b/ens_noxb_s0123 on the four reference field sets, variants raw (Y + dt R),
clip (max(., 0)) and plugin (element projection, = the C core; its totals equal step 2's), beta per band and
beta_minus_plugin. Cells < 450 K frozen in all variants.

## Things that looked odd (reported, not interpreted)

* ignmix (iter0) leg: the solver's own HRR ratio is negative at 1 and 2 ms (-0.69, -0.31; flagged flame_lost) and
  1.45 at 10 ms with the axial front 0.85 mm upstream; on its own fields ARC22 gives 25-50x the reference HRR while
  the model gives about 0 (beta_HRR about -1 in every band above 450 K).
* rel05_hrr_s0, iter2 elem/proj, iter3 elem have beta_HRR between -0.5 and -0.96 on their own fields although their
  reference-field beta is a few percent: their own states are far from the ARC22 flame.
* iter2/proj with the projection switched off: beta +5.4 (Case B) and +12 (Case A), i.e. the raw network increment
  is far from element-conserving; the two ensembles move by 0.01-0.03 in Case B bands above 1000 K and by 0.03-0.45
  in Case A, with large relative moves in the 450-800 K bands where the ARC22 denominator is tiny.
* Case A HRR of the iter6 25 ms legs swings sign late in the leg (ens_iter6 ratio -0.19 at 22.5 ms, ens_iter6n2
  -2.4 / +5.4 / -9.1 at 15 / 17.5 / 20 ms) while the control stays at 330-344 W; hot-zone NO ratios reach 47-143.
  ens_iter6n2 is the only leg with a cold pocket inside the control's flame (from 20 ms).
* The pre-registered E0-b text mentions a cold pocket for ens_s0123 in Case A after 15 ms. With both definitions
  above, the 25 ms FIXWALL ens_s0123 leg shows none (min T >= 299.99 K, 0 cm3 quenched in the flame); the 7.5 ms
  non-FIXWALL leg has min T < 295 K from 5 ms, and so does its ARC22 control (the known lab-outlet wall collapse).
* Case A spurious-growth mass fractions are about 0.001-0.002 for all models over all bands because most of the mass
  is air below 450 K (identity map); use the per-band rows.
* ARC22 itself has rho > 1.001 in 0-61 % of the mass depending on the field set (iter4 elem_s1 at 1 ms: 0.61).
* The leading surrogate mode in spurious cells is mostly a major species (CO2 in 595 band rows, O2 141, H2O 55).
* Finite-difference radii of the surrogate depend on the step by up to about 1e-2 in some cells (kinks of the
  max(., 0) / active-set projection); at the threshold 1.001 this matters only for cells near the threshold.
* Case A NO_outlet_ratio stays at 1.00-1.01 for all legs: the exhaust NO has not responded within 25 ms.
* sim1's root disk was at 100 % during the run (COVLOOP outputs); E0 used about 250 MB.

