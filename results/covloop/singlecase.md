# COVLOOP single-case test: one network for two flames? (sim1, 10 Dec 2026)

Question (Javier, 10 Dec): is training one network for both flames (Case A non-premixed burner, Case B premixed slit)
the problem? Same recipe as D6 for every set: seeded-only pairs (0 % general), elem recipe, w-hrr 20, w-nox 0, 6 experts,
15 + 20 epochs, seeds 0-3, 4-seed mean ensemble.

Case-pure data: the iter1/iter2 starts mixed both cases (73-74 % Case A reference-flame cells). They were split by their
case label and resampled with scripts/28 (same settings, --seed 0; S3 mixing and the S4 bin box now use same-case starts
only). Check: iter1 A 55,368 + B 19,134 = 74,502 (original 74,502); iter2 A 130,852 + B 48,336 = 179,188 (original 179,168).

| Set | Pairs | Data |
|---|---|---|
| A-only | 845,562 | iter1A + iter2A + iter6 (Case A reference cells + Case A MoE-leg states) |
| B-only | 1,338,568 | iter1B + iter2B + iter3 + iter4 (Case B reference cells + Case B MoE-leg states) |
| Bsub | 845,562 | B-only randomly subsampled to the A-only size (rng 7) |
| D6 (mixed, reference) | 2,184,110 | iter1 + iter2 + iter3 + iter4 + iter6 (ablation 7) |

| | A-only | B-only | Bsub | D6 mixed |
|---|---|---|---|---|
| P_ref Case B | 0.972 | 0.989 | 0.986 | 0.987 |
| P_ref Case A | 0.974 | 0.984 | 0.982 | 0.984 |
| P_ref A, 1500-1900 / >1900 K | 0.620 / 0.052 | 0.882 / 0.082 | 0.845 / 0.083 | 0.887 / 0.093 |
| G0c HRR, Case A test cells (4 seeds) | 0.43-0.60 | 0.73-0.91 | 0.55-1.03 | 0.86-0.89 |
| G0c HRR, Case B leg cells | 0.47-0.59 | 0.77-0.84 | 0.81-0.89 | 0.76-0.91 |
| Case B 2 ms, single seeds passing | 0/4 (1.10-2.65 mm, HRR 0.31-0.53) | 2/4 (0.15-0.90, 0.58-1.00) | 2/4 (0.20-0.90, 0.70-1.12) | 3/4 (0.05-0.85, 0.64-1.02) |
| Ensemble Case B 2 ms | FAIL 0.90 mm, HRR 0.53 | PASS 0.10, 0.986 | PASS 0.15, 1.006 | PASS 0.10, 0.976 |
| Case B 10 ms front at 60 ms (axis/x1/x1.8) | - | +0.35/+0.30/+0.25 | +0.35/+0.40/+0.25 | +0.25/+0.15/+0.10 |
| Case B 10 ms HRR, Tmax, outlet NO 51 -> 60 ms | - | 82-116 %, 2224-2261 K, +15 % | 96-110 %, 2187-2229 K, +15 % | 98-102 %, 2177-2247 K, +7 % |
| Case A 25 ms: hot mean abs dT at 5/15/25 ms | 23 / 90 / crash (289 K at 20 ms) | 21 / 32 / 35 K | 23 / 1262 K (extinct at 15 ms) / crash | 12 / 12 / 12 K |
| Case A HRR at 5/15/25 ms | 0.92 / 0.66 / - | 0.82 / 0.88 / 0.89 | 0.71 / - / - | 1.00 / 1.00 / 1.01 |
| Case A hot-gas NO at 5/15/25 ms | 1.9 / 6.8 / - | 1.3 / 3.3 / 7.3 | 1.9 / 300 / - | 0.75 / 0.53 / 0.49 |
| Case A leg end | shadow-DI integrator FatalError at 0.3222 s in a collapsing flame | 25 ms, rc 0 | solver FPE (GAMG pressure) at 0.3173 s after extinction | 25 ms, rc 0 |

Reading: the mixed set is best or equal on both cases. The single-case sets are worse on their own case: A-only fails its
own Case A by 15-20 ms (and Case B entirely); B-only is not better than D6 on Case B and degrades on Case A (35 K, NO 7x).
At equal size B-only (Bsub) is as good on B but collapses on A. Training on both flames is not the problem; for Case A the
Case B states (premixed flame fronts) are needed too, and the union (largest, most diverse set) is the only stable one.
Caveats: the sets differ in size (A-only < B-only < D6; Bsub controls B only); one recipe; 4 seeds.
Fix after this test: shadow DI now also catches the ODE solver's FatalError (with FP traps held an overflow became NaN and
seulex stopped the run); library rebuilt 10 Dec 21:34.
