# H9 radical pool: results (2026-12-09)

Pre-registration: docs/experiments/LOG.md, section "H9 radical pool" (2026-12-09 15:10 CET). Code:
scripts/42_h9_radicals.py. Analysis only: no training, no new CFD legs except a rerun of the ARC22 bench reference
(below). Wall time: ARC22 bench rerun 34 min (1 core, nice 19), analysis 20 s (bench) + 30 s (Case B) on 3 cores.

## States and numbers used

- **bench**: ARC22 1D premixed phi 1.0 at COVLOOP numerics (800 cells at 25 um, maxDeltaT 1e-5, maxCo 0.4). The
  fields of the E1 run (/home/ubuntu/runs/bench1d/arc22_p10) had been deleted, so I reran the same setup in
  /home/ubuntu/runs/h9/arc22_p10_ref (12 MB, fields kept). It reproduces the E1 run exactly: S_L 0.35631 m/s and the
  front at 8.24548 mm at 10 ms. State: t = 0.01 s, cell dt 3.72e-6 s. ARC22 one step: core.arc_onestep, 0 failures.
- **caseB**: caseB_smoke50 at 0.05 s (16388 cells, dt ~1e-5 s). ARC22 one step reused from the E0 cache
  (/home/ubuntu/runs/e0/cells/arc_B_ref_0.05.npz).
- Models: the 23 E1-a models (abundance projection, the default) plus `uniform` for the 7 P-2 models (e0/libe0_v3.so).
- Outcomes: bench |S_L/S_L,ARC22 - 1| from results/e1/bench_models.csv and projection.csv. Case B 2 ms max shift is
  max(|shift_axis|, |shift_x1mm|, |shift_x1p8mm|) at t_rel 2 ms (results/e0/outcomes.csv). It is the same as
  h1_table maxshift.
- s_k: ARC22 phi 1.0 (results/e0/sk_runs, as in scripts/41). Reaction-zone weights: 1400-1600 0.100, 1600-1800 0.293,
  1800-2000 0.086.

## Files

| file | content |
| --- | --- |
| bands.csv | per state, model, projection and T band (plus `all`): cells, mass, gamma, gamma_<s> and e_<s> for H O OH HO2 CH3 CH2O, pooled e, beta (HRR), ARC22 net/gross pool increment |
| models.csv | per state, model and projection: R, P, e_RZ, R_<s>, e_RZ_<s>, bench S_L error, Case B 2 ms max shift |
| scores.csv | H9-a/b/c/x statistics per state, with bootstrap 95 % CI (2000 resamples of models) |
| species_rank.csv | H9-x: Spearman of each single-species R_s (and e_s) against bench S_L error |

## Scores and verdicts (thresholds as pre-registered)

The pre-registration defines the metric on both reference states. It does not say which one decides, so I give a
verdict for each state separately.

| ID | bench state | Case B state |
| --- | --- | --- |
| H9-a: rho(\|R\|, \|S_L err\|) | 0.37 [-0.14, 0.69] | 0.59 [0.27, 0.80] |
| H9-a: rho(\|P\|, \|S_L err\|) | 0.43 [-0.00, 0.72] | 0.42 [-0.00, 0.73] |
| H9-a: difference | -0.06 [-0.50, 0.41] | +0.17 [-0.21, 0.55] |
| **H9-a verdict** | **Refuted** (rho < 0.5, and <= rho(\|P\|)) | **Inconclusive** (0.5 <= rho < 0.8, > rho(\|P\|)) |
| H9-b: sign(R) = sign(S_L err) | 12/23 = 52 % | 16/23 = 70 % |
| **H9-b verdict** | **Refuted** (< 60 %) | **Inconclusive** (60-80 %) |
| H9-c: \|R\| rises with `uniform`, among the 6 P-2 models that got worse | 6 of 6 | 1 of 6 (only elem_s0) |
| **H9-c verdict** | **Supported** (>= 5) | **Refuted** (<= 3) |

Overall: **H9 is not supported.** H9-a reaches the >= 0.8 threshold on neither state. The two states disagree on
H9-c, and on the sign of R for every good model (bench R > 0, Case B R < 0; see models.csv).

## H9-x (exploratory, no verdict)

- Case B snapshot |R| vs Case B 2 ms max shift: rho 0.72 [0.46, 0.87], against 0.36 for |P|. This is the strongest
  association in this analysis. Bench-state |R| vs max shift: 0.27.
- Single species, Spearman(|R_s|, |S_L err|), bench / Case B: CH3 0.61 / 0.70, OH 0.25 / 0.56, H 0.28 / 0.50,
  CH2O 0.42 / 0.30, O 0.16 / 0.49, HO2 0.07 / 0.37. **Top 3 (mean of both states): CH3 (0.66), OH (0.40), H (0.39).**
  CH3 is not a pool radical. CH3 ranking best points to the fuel-breakdown channel rather than the H/O/OH pool.
- Unsigned error instead of signed bias: on the bench, e_RZ (mass-weighted median relative |error| of H, O, OH) gives
  rho 0.61 against |S_L err|, better than |R| (0.37) or |P| (0.43). e_H 0.66 and e_OH 0.66; on Case B e_HO2 is 0.71.
  This was not pre-registered. It is a candidate for a fresh pre-registration, not a result.

## Caveats (measurement quality, not post-hoc changes to the metric)

- On the bench state the reaction-zone bands have only 2 / 4 / 25 cells (1400-1600 / 1600-1800 / 1800-2000 K, 25 um
  grid). In 1600-1800 K the ARC22 net pool increment is only 0.15 of its gross value: production and consumption
  nearly cancel. gamma there is a ratio with a near-zero denominator (e.g. +21 for rel05_hrr_s0, +2.8 for ens_s0123),
  and it carries the largest s_k, so it dominates R. Bench-state R is therefore noisy. On Case B the same bands have
  759 / 1661 / 3349 cells and net/gross 0.65-0.91.
- The Case B snapshot is a 2D burner state at dt ~1e-5. The bench S_L error is measured in 1D at its own dt. The
  two states differ in strain and curvature as well as resolution.
