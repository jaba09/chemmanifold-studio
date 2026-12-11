# E2: training-run scatter vs shared bias (sim1, 9-11 Dec 2026)

Pre-registered in docs/experiments/LOG.md section "E2" (commit fee72da). Recipe frozen before training:
configs/e2/recipe_D6.sh (commit bb78bc4; D6 = iter6 nox0: iter1-4 + iter6 seeded pairs, 6 experts, 15 + 20 epochs,
w-hrr 20, w-elem 10, w-nox 0), seeds 1000-1007 (r0..r7), 3 threads. Bench: premixed phi 1.0 at COVLOOP numerics,
x = S_L / 0.356314 - 1 (ARC22 at the same numerics). Case B: 2 ms leg from the 50 ms ARC22 field (4 MPI ranks;
fail = max front shift > 1 mm or HRR ratio < 0.5). Ensembles: plug-in `blend mean`, abundance projection.
Analysis: scripts/43_e2_scatter.py (E2-d/E2-e use the one-step metrics of scripts/42_h9_radicals.py).

Files: progress.tsv (run log rows), subsets.csv (107 benches: 8 singles, 28 pairs, 70 quartets, the 8-member
ensemble), models.csv (8 singles + 8-member ensemble: bench, leg, one-step metrics), bands.csv (scripts/42 band
metrics on the bench and Case B reference states), scores.csv (E2-a..E2-e).

## Single models and the 8-member ensemble

| model | S_L (m/s) | x | Case B max shift (mm) | HRR ratio | Case B | bench gate (|x| > 0.35 -> fail) |
|---|---|---|---|---|---|---|
| r0 | 0.2885 | -0.190 | 0.45 | 0.818 | pass | right |
| r1 | 0.2950 | -0.172 | 0.70 | 0.711 | pass | right |
| r2 | 0.3664 | +0.028 | 0.05 | 0.947 | pass | right |
| r3 | 0.2244 | -0.370 | 0.60 | 0.814 | pass | wrong |
| r4 | 0.0975 | -0.726 | 0.10 | 1.000 | pass | wrong |
| r5 | 0.2052 | -0.424 | 1.10 | 0.551 | fail | right |
| r6 | 0.2627 | -0.263 | 0.80 | 0.691 | pass | right |
| r7 | 0.4621 | +0.297 | 0.50 | 1.202 | pass | right |
| e01234567 | 0.3221 | -0.096 | 0.30 | 0.937 | pass | right |

(leg_gate.py's own PASS/FAIL uses HRR 0.8-1.25 and calls r1, r5, r6 FAIL; the E2 rule above is the pre-registered one.)
Every leg's MoE/DI NO increment is flagged low (0.17-0.57; w-nox 0), as in ablation 7.

## Subset benches

| M | n | mean x | sd x | min | max | mean x^2 |
|---|---|---|---|---|---|---|
| 1 | 8 | -0.228 | 0.306 | -0.726 | +0.297 | 0.1335 |
| 2 | 28 | -0.105 | 0.098 | -0.266 | +0.128 | 0.0204 |
| 4 | 70 | -0.098 | 0.049 | -0.196 | +0.016 | 0.0119 |
| 8 | 1 | -0.096 | - | - | - | 0.0092 |

## Scores (pre-registered thresholds)

| ID | value | verdict |
|---|---|---|
| E2-a | R^2 0.892 [0.853, 0.981]; sb^2 -0.025 [-0.063, 0.0004], ss^2 0.147 [0.047, 0.295] | supported by the R^2 threshold (>= 0.8), but the fit is unphysical (sb^2 < 0) |
| E2-b | sb^2 - ss^2/8 = -0.043 [-0.100, -0.006] | refuted by the threshold (CI excludes 0), see caveat |
| E2-c | 7 / 9 correct | inconclusive (8/9 needed; refuted at <= 6/9) |
| E2-d | Spearman(|R_CH3| Case B, |x|) 0.17 [-0.85, 0.92] | refuted (< 0.3) |
| E2-e | Spearman(e_RZ bench, |x|) -0.05 [-0.83, 0.92] | refuted (< 0.3) |

## Caveat on E2-a / E2-b (not part of the verdicts)

The ensemble's S_L is not the mean of its members' S_L. Singles average x = -0.228, but every pair/quartet/octet
averages -0.10; the mean-of-members prediction correlates with the measured subset x only at 0.63 (M = 2) and 0.69
(M = 4) and is 0.12-0.13 too low on average. The spread falls faster than 1/sqrt(M) (sd 0.306 -> 0.098 -> 0.049, a
factor 3.1 and then 2 instead of 1.41 each time). So the pre-registered model E[x_M^2] = sb^2 + ss^2/M fits with
R^2 0.89 only by taking a negative sb^2: the M = 1 group carries a member-scatter term the ensembles do not inherit.
Read directly, the M >= 2 subsets sit at x ~ -0.10 with a spread that vanishes by M = 8 (x_8 = -0.096 vs the
M = 4 sd 0.049), i.e. a common bias of about -0.10 dominates the 8-member ensemble. That is the opposite of the
E2-b verdict produced by the pre-registered estimator; the estimator, not the data, drives that verdict.
