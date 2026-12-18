# Experiment log (pre-registered)

Plan: "A hypothesis-driven plan to replace COVLOOP" (Claude Doc, 6 Dec 2026,
https://claude.ai/artifact/JuVBQFsVaGvfGYKL6MK23D). Rules: one recipe field changed per comparison; predictions
and thresholds are written here BEFORE the run; results and verdicts (supported / refuted / inconclusive) are
added after it and never edited away. Training data only from physics exploration with ARC22 labels; CFD
states only as starting states; DI and shadow DI only for comparison.

Notation: s_k = d ln S_L / d ln omega_k (ARC22, band k); beta_k = band-k heat-release bias of a model on its
own coupled states (one-step, same states, cell dt); predicted flame-speed error P = sum_k s_k beta_k.
T bands [K]: 300-450-600-800-1000-1200-1400-1600-1800-2000-2400.

| ID | Date (CET) | Hypothesis | Prediction (fixed before the run) | Runs / data | Result | Verdict |
| --- | --- | --- | --- | --- | --- | --- |
| E0-a | 2026-12-06 11:30 | H1 | Spearman rho(P, observed Case B front drift at 2 ms and 10 ms) >= 0.8 over all models with saved legs; sign of P matches the drift direction in >= 90 % of models; rho(mean one-step HRR error on reference fields, drift) < 0.5. Refuted if rho(P) < 0.5. | saved COVLOOP legs on sim1 (results/e0/) | Case B, 22-23 legs, P from own fields at 0.5/1/2 ms vs axis shift at 2 ms: Spearman -0.54/-0.56/-0.60 (|rho| 0.54-0.60); sign match 74-78 %; reference-field mean |beta| vs |shift| 0.23-0.26. P < 0 for every model (-0.01 to -0.47), so upstream movers cannot match in sign. The s_k weighting does no better than total own-field beta (|rho| 0.41-0.51) or the 1400-2000 K beta alone (0.50-0.57). Own-field beta partly reflects drift already under way (states moved). results/e0/h1_table.csv. | **Inconclusive** (0.5 <= |rho| < 0.8; sign 74-78 % < 90 %). Supported part: own-field bias predicts much better than reference-field error (0.55 vs 0.25). |
| E0-b | 2026-12-06 11:30 | H2 | Mass fraction of visited states with spurious growth (rho(J_model) > 1.001 where rho(J_ARC22) < 1.001, conserved directions removed) is >= 10x higher for models that lost the flame (iter4 s0/s1, rel05_hrr_s0) or formed a cold pocket (ens_s0123 Case A after 15 ms) than for models that held; growth cells sit where the loss starts. Refuted if the distributions overlap. | same | Case B, 22-23 legs; "bad" = shift > 1 mm or HRR < 0.5 by 2 ms (8-9 legs). Primary (spurious mass fraction, all bands) at 0.5 ms: bad median 0.51 (0.19-0.75) vs holding 0.33 (0.15-0.77), ratio 1.6, Spearman vs 2 ms shift 0.19; at 1 ms ratio 1.2. Secondary (excess > 0.01): ratio 2.8 (0.5 ms, Mann-Whitney p 0.05, Spearman 0.62) and 1.9 (1 ms); ranges overlap (iter4_s0 lost the flame at 0.08; seed_s0 holds-ish at 0.57). ARC22 own growth fraction is higher on bad legs (0.13-0.61 vs 0.02-0.13): drifted fields visit explosive states, a consequence. Case A: < 0.002 everywhere (mass is cold air). | **Refuted** as pre-registered (no 10x separation, distributions overlap). Weak association of the excess metric remains; not a gate. |
| E0-c | 2026-12-06 11:30 | H3 (partial) | One-step error vs distance d to the nearest training input follows c d^p with p equal within +-0.3 across T bands and models. Refuted if the error is flat in d within a band. | same | Case B: state error slope b median 1.17 (IQR 0.87-1.32), Pearson r median 0.81, 86 fits; HRR error slope 0.56 (IQR 0.31-0.85), r 0.32. Case A (12 fits): slopes scattered or negative (state 0.27, IQR -0.40-1.27; HRR about -17, an artefact of near-zero HRR in cold air). | **Supported for the state error in Case B** (IQR half-width 0.23 < 0.3); inconclusive for HRR error; refuted/undetermined for Case A. |
| E0-d | 2026-12-06 11:30 | H6 | With the projection in the loss, switching post-hoc projection/clipping off moves every beta_k by < 2 % (iter2 proj, ens_s0123, ens_noxb_s0123). Refuted if any band moves > 2 %. | same | Plug-in (projection + clipping) minus raw network, Case B hot bands 1200-1800 K: -1.2 to -3.5 pp for ens_s0123 and ens_noxb (all-band -0.6 to -1.4 pp); Case A 1000-1600 K: -15 to -45 pp. iter2/proj raw +5.4 (B), +12 (A): its projection was doing the fitting. The projection always lowers heat release. | **Refuted** (moves > 2 % in several bands; large in Case A). Systematic negative bias from the post-hoc projection is a candidate cause of the all-negative P. |
| E0-s | 2026-12-06 11:30 | (input to H1) | s_k from ARC22 1D flames (scripts/40): sum over bands ~ 0.5 (ZFK); most weight in the 1400-2000 K reaction-zone bands; preheat bands (< 1000 K) small but nonzero. No pass/fail: these are measured constants. | cloud, results/e0/sk_sensitivity_*.csv | pending | - |
| E1-a | (not started) | bench predicts burners | Rank correlation between 1D-bench front drift (premixed phi 1.0) and Case B 2 ms front drift >= 0.8 over the existing models. Refuted if < 0.5. | openfoam/bench1d | - | - |
| E1-b | (not started) | H8 | Bench front drift per ms changes by less than the seed spread when the CFD time step is halved or doubled (maxDeltaT and maxCo x0.5, x2). | openfoam/bench1d | - | - |

## Amendments (written before the results they concern)

- 2026-12-06 12:20 CET, E0-b (H2): sim1 reports that ARC22 itself has spectral radius > 1.001 in about 23 % of the
  mass (physical explosive modes in the preheat/reaction zone), so the pre-registered definition is kept as the
  primary metric and one secondary metric is added before any H2 result is seen: excess growth
  rho(J_model) - rho(J_ARC22) > 0.01 per cell, mass-weighted, same comparison (collapsed vs holding >= 10x).
- 2026-12-06 12:20 CET, E0-s: base flames reproduce VALIDATION.md (phi 0.7 / 1.0 / 1.3: 19.086 / 37.013 /
  22.910 cm/s). Perturbed flames restart from these and run 3 ms; s_k from the second half of each run.
- 2026-12-06 evening, correction: the E0-b prediction text names an ens_s0123 Case A cold pocket after 15 ms. The
  E0 outcome table finds none in the 25 ms FIXWALL leg (min T >= 299.99 K); only ens_iter6n2 has an in-flame cold
  pocket (from 20 ms). The earlier note came from the HRR swing, not from T.

## E1 and projection test (pre-registered 2026-12-06 21:50 CET, before any run)

| ID | Hypothesis | Prediction | Refuted if |
| --- | --- | --- | --- |
| E1-v | bench valid | ARC22 premixed S_L from the OpenFOAM bench within 2 % of 19.09 / 37.01 / 22.91 cm/s (phi 0.7 / 1.0 / 1.3) | any phi off by > 2 % (bench not usable until fixed) |
| E1-v RESULT | | At COVLOOP numerics (25 um, maxDeltaT 1e-5, maxCo 0.4): phi 0.7 -1.3 %, phi 1.0 -3.7 %, phi 1.3 -5.8 %. phi 1.0 time-step series x1/x0.5/x0.25: 35.63/36.10/36.32 cm/s (first order, Richardson limit 36.54, -1.3 %); grid 12.5 um +0.20 -> about -0.8 %. phi 1.3 limit about -3.5 % (no grid run). Residual consistent with OpenFOAM Sutherland/Eucken conductivity (burnt side -1.4..-4.4 %) vs the lambda fit of the own solver. | **Refuted at COVLOOP numerics** (time-splitting error ~4 % in S_L at phi 1.0); passes for phi 0.7-1.0 once extrapolated. Decision: surrogate comparisons use the bench ARC22 run at the same numerics as reference (relative), which is what the burner legs do too. Side finding: the Case B ARC22 reference itself carries this first-order time error. |
| E1-a | bench predicts burners | Spearman(bench premixed phi 1.0 front drift, Case B 2 ms axis shift) >= 0.8 over the 23 models; bench mixlayer peak-T error ranks Case A legs the same way (rho >= 0.6, fewer models) | rho < 0.5 |
| E1-a RESULT | | 23 models, bench premixed phi 1.0 at COVLOOP numerics vs Case B 2 ms legs: Spearman(bench drift, axis shift) 0.87; (bench drift, max shift) 0.82; (|S_L/S_L,ARC22 - 1|, max shift) 0.92; (drift, HRR ratio) -0.72. The threshold |S_L error| > 0.35 separates all 9 failing legs (shift > 1 mm or HRR < 0.5; errors -1.32..-0.42 and ignmix +0.68) from all 14 holding legs (-0.27..+0.30). Bench cost 3-24 min per model vs hours per 2 ms leg. Mixlayer vs Case A: only 4 ensemble models have Case A legs; ens_iter6 extinguishes on the bench (Q 0.08) and its Case A HRR collapses at 22.5 ms; ens_iter6n2 bench HRR(10 ms) 0.38, Case A collapse at 15 ms; ens_s0123 / ens_noxb bench Q 0.74 / 0.77, Case A HRR 0.89-0.99 to 25 ms. Single models seed_s0/s1/s3, nox_s1, iter2-4 elem extinguish the 1D diffusion flame (never tested in Case A). | **Supported for Case B** (rho 0.87 >= 0.8). **Inconclusive for Case A** (n = 4, ordering consistent). The bench premixed |S_L error| becomes the candidate gate; it must hold on new models (E2-E7) before it is trusted. |
| E1-b | H8 | bench front drift per ms changes by less than the 4-member spread of seed_s0..s3 when maxDeltaT and maxCo are halved or doubled, for both ARC22 and ens_s0123 | change > that spread for the surrogate only |
| E1-b RESULT | | Bench premixed phi 1.0, time-step scale x0.5/x1/x2: ARC22 S_L 0.3610/0.3563/0.3533 (+1.3 %/-0.8 % vs x1); ens_s0123 0.3999/0.3647/0.3447 (+9.7 %/-5.5 %); ratio ens/ARC22 1.108/1.024/0.976. Drift change for ens_s0123 -0.035/+0.020 m/s vs seed_s0..s3 drift spread (SD) about 0.10 m/s. | **Supported as pre-registered** (change < seed spread). Caveat: the threshold was loose. The surrogate S_L moves 4-7x more with the CFD time step than ARC22 does, so about +-5-10 % of S_L error comes from the dt input or sub-stepping, not from the chemistry fit. This is not enough to explain failures (gate 35 %), but it is comparable to the differences between the good ensembles. Follow-up: the dt-dependence of the surrogate at fixed state (one-step) is a separate test. |
| P-1 | H6 (projection bias) | with `uniform` or `clip` instead of `abundance`, the one-step Case B beta in the 1200-1800 K bands rises by 1-4 pp and the Case A 1000-1600 K beta by > 10 pp, for all 6 models | rise < 1 pp in Case B for the majority of models |
| P-1 RESULT | | Case B reference fields, 1200-1800 K one-step beta_HRR, uniform minus abundance: +0.6 (seed_s1), +1.7, +3.1, +3.5, +4.5, +6.5, +21.2 pp (elem_s0); clip minus abundance 0 to +3.6 pp. Case A not measured (no Case A fields in this stage). | **Supported for Case B** (6 of 7 rise >= 1 pp; 3 exceed the 1-4 pp range). Case A part untested. |
| P-2 | projection -> drift | on the bench, `uniform` reduces the |front drift| of the 6 models relative to `abundance` (median reduction > 0, at least 5 of 6) | reduction in 3 or fewer of 6 |
| P-2 RESULT | | Bench premixed |S_L/S_L,ARC22 - 1|, abundance -> uniform: ens_s0123 0.02->0.61, ens_noxb 0.01->0.21, seed_s0 0.26->0.51, seed_s1 0.10->0.40, seed_s2 0.30->0.74, seed_s3 0.27->0.08, elem_s0 0.87->1.09. Mixlayer Q/ARC22: ensembles 0.74/0.77 -> 0.06/0.09 (extinguish). clip: S_L errors +0.38/+0.14 for the ensembles, mixlayer overshoots (Q 2.1-2.8); element drift 2-5e-3 per ms (C, H). | **Refuted** (drift reduced in 1 of 7). Removing the projection heat-release bias makes the coupled flames much worse. The one-step heat-release bias is therefore not the controlling quantity. Working explanation, to be tested: the unit-weight correction moves minor species (H, O, OH) by amounts comparable to major ones, corrupting the radical pool and speeding chain branching; the abundance weighting protects them. |

## H9 radical pool (pre-registered 2026-12-09 15:10 CET, before any run)

Javier approved 2026-12-09 15:01 CET: H9 analysis on sim1 now, E2 after it; the bench becomes the first screen with a
prospective check of the 0.35 threshold on the next batch (all of E2 still gets 2 ms Case B legs).

H9: the coupled flame speed is set by the error in the radical pool (H, O, OH) in the reaction zone, not by the
one-step heat-release error. Metric (fixed now): on fixed ARC22 reference states (the converged ARC22 bench premixed
phi 1.0 flame at COVLOOP numerics, and the Case B reference snapshot caseB_smoke50 at 50 ms), at the cell dt of those
runs, for each model and T band k: gamma_k = sum_cells m (dY_H/W_H + dY_O/W_O + dY_OH/W_OH)_model / same for ARC22 - 1
(signed mole-increment bias of the pool), and e_k = mass-weighted median |dY_s,model - dY_s,ARC22| / |dY_s,ARC22| over
s in {H, O, OH}. Reaction-zone value R = mean of gamma over 1400-1600, 1600-1800, 1800-2000 K weighted by s_k (phi 1.0).
Models: the 23 with bench and Case B 2 ms results (E1-a), plus the 7 projection variants of P-2 (uniform, abundance).

| ID | Prediction | Refuted if |
| --- | --- | --- |
| H9-a | Spearman(|R|, bench |S_L/S_L,ARC22 - 1|) >= 0.8 over the 23 models, and larger than the same rho for the s_k-weighted heat-release bias P on the same states | rho < 0.5, or rho(|R|) <= rho(|P|) |
| H9-b | sign(R) = sign(S_L error) in >= 80 % of the 23 models | sign match < 60 % |
| H9-c | uniform minus abundance projection: |R| rises in the models whose bench |S_L error| rose (>= 5 of the 6 that got worse in P-2) | |R| rises in 3 or fewer of them |
| H9-x | exploratory (no verdict): which single species (H, O, OH, also HO2, CH3, CH2O) best ranks S_L error; Case B reference-snapshot R vs Case B 2 ms max shift | - |
| H9-a RESULT | 23 models, results/h9/ (scripts/42_h9_radicals.py). Bench state (ARC22 phi 1.0 rerun at COVLOOP numerics, t 10 ms, dt 3.7e-6): Spearman(\|R\|, \|S_L err\|) 0.37 [95 % CI -0.14, 0.69], (\|P\|) 0.43 [-0.00, 0.72]. Case B snapshot 50 ms: 0.59 [0.27, 0.80] vs 0.42 [-0.00, 0.73]. Caveat: on the bench the 1400-1800 K bands hold 2-4 cells, and in 1600-1800 K the ARC22 net pool increment is 0.15 of its gross value (near-zero denominator). | **Refuted on the bench state** (0.37 < 0.5, and below rho(\|P\|)); **inconclusive on Case B** (0.59). Not supported on either. |
| H9-b RESULT | sign(R) = sign(S_L err): bench 12/23 (52 %), Case B 16/23 (70 %). R has opposite signs on the two states for every good model (bench > 0, Case B < 0). | **Refuted on bench** (< 60 %); **inconclusive on Case B**. |
| H9-c RESULT | \|R\| uniform > abundance among the 6 P-2 models whose \|S_L err\| rose: bench 6/6, Case B 1/6 (only elem_s0). | **Supported on bench, refuted on Case B**: contradictory, so inconclusive overall. |
| H9-x RESULT | Case B snapshot \|R\| vs Case B 2 ms max shift: 0.72 [0.46, 0.87] (\|P\| 0.36); bench-state \|R\| 0.27. Single species \|R_s\| vs \|S_L err\| (bench / Case B): CH3 0.61/0.70, OH 0.25/0.56, H 0.28/0.50, CH2O 0.42/0.30, O 0.16/0.49, HO2 0.07/0.37; top 3: CH3, OH, H. Unsigned bench e_RZ (median relative \|error\| of H, O, OH) 0.61; e_H 0.66, e_OH 0.66. Not pre-registered: candidate for a new prediction. | exploratory |

## E2 training-run scatter vs shared bias (pre-registered 2026-12-09 22:20 CET, before any run)

Javier approved 2026-12-09 22:12 CET ("Start now", on the 4 cores free beside his pc_moe_nox training).
H9 is recorded as not supported (rows above); its exploratory leads become E2-d/E2-e here.

Frozen recipe (one file, committed before training, never edited during E2): the ablation2 "D6" recipe
(iter1-4 + iter6 seeded data, --w-hrr 20, --w-nox 0, same epochs and architecture as ablation2), 8 training runs
r0..r7 that differ only in the network random seed. Ensembles: every member subset of size M = 1, 2, 4, 8
(plug-in `blend mean`, default `abundance` projection). Screening: bench premixed phi 1.0 at the CFD dt (COVLOOP
numerics). Every single model AND the 8-member ensemble also get a 2 ms Case B leg (tools/leg_gate.py), whatever
the bench says. fail = axis shift > 1 mm or HRR ratio < 0.5 at 2 ms (same as E1-a).

| ID | Hypothesis | Prediction | Refuted if |
| --- | --- | --- | --- |
| E2-a | H5 | bench S_L error x_M of the mean of M members: E[x_M^2] = sb^2 + ss^2/M, fitted over M = 1, 2, 4, 8 (all subsets) with R^2 >= 0.8; sb, ss reported with bootstrap CI | R^2 < 0.5 |
| E2-b | H5 | shared bias dominates for the 8-member ensemble: sb^2 > ss^2/8 | sb^2 < ss^2/8 with CI excluding equality |
| E2-c | bench gate (prospective) | bench |S_L/S_L,ARC22 - 1| > 0.35 classifies Case B 2 ms pass/fail of the 9 new models with >= 8/9 correct | <= 6/9 correct |
| E2-d | exploratory from H9 | Spearman(CH3 one-step bias on the Case B reference snapshot, bench |S_L err|) >= 0.6 over the 8 single models | rho < 0.3 |
| E2-e | exploratory from H9 | Spearman(unsigned H/O/OH one-step error on the bench reference state, bench |S_L err|) >= 0.6 over the 8 single models | rho < 0.3 |
| E2-a RESULT | | 107 benches (8 singles, 28 pairs, 70 quartets, 8-member). Fit of mean x_M^2 = sb^2 + ss^2/M over M = 1, 2, 4, 8: R^2 0.892 [0.853, 0.981], sb^2 -0.025 [-0.063, 0.0004], ss^2 0.147 [0.047, 0.295]. mean x_M^2: 0.1335 / 0.0204 / 0.0119 / 0.0092. The fit is unphysical (sb^2 < 0): ensemble S_L is not the mean of member S_L (singles mean x -0.228, every M >= 2 group -0.10; spread falls faster than 1/sqrt(M)). | **Supported by the R^2 threshold (0.89 >= 0.8)**, with the misspecification noted. |
| E2-b RESULT | | sb^2 - ss^2/8 = -0.043 [-0.100, -0.006] from the E2-a fit. Read directly, the 8-member ensemble sits at x = -0.096 with the M = 4 spread already 0.049, i.e. a common bias of about -0.10 dominates; the negative value comes from the misspecified fit. | **Refuted by the threshold** (CI excludes 0); the verdict reflects the estimator, not the direct reading. |
| E2-c RESULT | | Bench |x| > 0.35 vs Case B 2 ms (fail = shift > 1 mm or HRR < 0.5) on r0..r7 + 8-member: 7/9 correct. r5 x -0.424 fails (1.10 mm, HRR 0.551), predicted. Misses: r3 x -0.370 (0.60 mm, 0.814) and r4 x -0.726 (0.10 mm, 1.000) pass. Single-seed x spans -0.726..+0.297 at one frozen recipe. | **Inconclusive** (7/9: neither >= 8/9 nor <= 6/9). The 0.35 gate is not trustworthy on its own: a -0.73 bench error held perfectly in Case B. |
| E2-d RESULT | | Spearman(|R_CH3| on the Case B reference snapshot, |x|) = 0.17 [-0.85, 0.92], 8 singles. | **Refuted** (< 0.3). |
| E2-e RESULT | | Spearman(e_RZ unsigned H/O/OH one-step error on the bench reference state, |x|) = -0.05 [-0.83, 0.92], 8 singles. | **Refuted** (< 0.3). |

## E2f converged joint training (pre-registered 2026-12-11 09:30 CET, before any run)

Javier approved 2026-12-11 09:25 CET ("Converged runs only": the 4 converged-training runs, one factor at a time).
Motivation: the E2 seed-noise diagnostics (results/e2/diag, 11 Dec) found every E2 run still descending when the cosine
schedule ended (state term -10 to -29 %/epoch over joint epochs 15-20), equal full-data losses across seeds that do not
rank the bench (r4: lowest loss, worst x), a router that drifts from the K-means partition, and own flames 3-20x further
from the training data than the ARC22 flame. E2f tests the single factor "under-training".

Frozen recipe: configs/e2/recipe_D6_conv.sh = configs/e2/recipe_D6.sh with ONLY --epochs-joint 20 -> 60 (cosine
schedule scales with it). Runs c0..c3 with seeds 1000..1003 (= E2 r0..r3, paired). Evaluation as E2: bench premixed
phi 1.0 at COVLOOP numerics, x = S_L / 0.356314 - 1; 2 ms Case B leg (fail = max shift > 1 mm or HRR ratio < 0.5);
4-member ensemble c0123 (plug-in blend mean, abundance projection) bench + leg.
E2 reference values (r0..r3): x = -0.190, -0.172, +0.028, -0.370; mean |x| 0.190; sample sd(x) 0.163.
Note on the threshold (written before any E2f result): the approved plan gives 0.227 as "mean |x| of r0..r3". The
measured r0..r3 mean |x| is 0.190 (0.227 is close to the signed mean x of r0..r7, -0.228; r0..r7 mean |x| is 0.309).
The verdict applies the threshold as approved (0.227); the paired comparison with r0..r3 (0.190) is reported beside it.

| ID | Hypothesis | Prediction | Refuted if |
| --- | --- | --- | --- |
| E2f-a | under-training drives run scatter | sample sd of bench x over c0..c3 <= 0.15 AND mean |x| of c0..c3 < 0.227 | sd >= 0.25 or mean |x| >= 0.227 (otherwise inconclusive) |
| E2f-b | convergence check (reported as measured) | full-subset loss (scorer of results/e2/diag d1b: 200k pairs, rng 0, total = glob + 0.05 state + 20 hrr + 10 elem) of c_i lower than r_i for each pair; state term changes < 3 %/epoch at the end of the joint stage, measured from train.log as ln(state_ep60 / state_ep55) / 5 (27_train_moe.py logs only epochs 1, 7, ..., 55, 60, last mini-batch values) | - |
| E2f-c | own-flame drift (reported) | own-flame median NN distance to the 200k training states, 1400-2400 K (scorer of results/e2/diag d3b), c_i vs r_i | - |
| E2f-a RESULT | | c0..c3 bench x = +0.060, -0.279, -0.028, -0.078 (r0..r3: -0.190, -0.172, +0.028, -0.370). Sample sd 0.144 (r: 0.163), mean abs x 0.111 (r: 0.190), mean x -0.081 (r: -0.176). All four Case B legs pass (shift 0.25-0.70 mm, HRR 0.65-1.15). Ensemble c0123 x -0.045, leg 0.05 mm / 1.006. n = 4; pair 1 got worse (-0.17 -> -0.28). results/e2f. | **Supported as pre-registered** (sd <= 0.15 and mean abs x < 0.227). Weak: the r0..r3 sd was already 0.163; the clearer effect is the shared bias, which halved. |
| E2f-b RESULT | | Full-subset loss (200k pairs) lower in all 4 pairs: total 0.375-0.402 vs 0.607-0.622 (-36 %), glob -50 %. End-of-training state rate ln(ep60/ep55)/5: c0 -1.9 %, c1 -10.7 %, c2 +4.0 %, c3 +0.1 %/epoch (last-mini-batch values). | As measured: better fit in every pair; the < 3 %/epoch criterion is met by 2 of 4 (noisy measure). |
| E2f-c RESULT | | Own-flame median NN distance (1400-2400 K), c vs r: 3.23/1.97, 3.95/4.53, 2.75/1.60, 1.41/5.16 (mean 2.84 vs 3.32; ARC22 flame 0.066). Router top-1 = K-means 40-54 % (r: 48-54 %). | As measured: no systematic reduction of own-flame drift; router drift persists. |

## E6 separate NOx model (pre-registered 2026-12-11 09:45 CET, before any run)

Javier chose E6 on 2026-12-11 09:33 CET ("Run E6"). Context from E2: a 4-member ensemble is the unit "model" from
now on; the D6 recipe (w-nox 0) holds Case B but makes too little NO (MoE/ARC22 0.17-0.57); NOx loss terms inside
the main model hurt HRR/front in Case B and broke Case A (COVLOOP history). H7: NOx can be predicted by a separate
model without changing the flame.

Design (one factor): BASE = 4-member ensemble of E2 runs r0..r3 (frozen, `blend mean`, `abundance`). E6 = BASE for
all non-nitrogen species + T, plus a separate NOx network that replaces the increments of every N-containing
species except N2 (NO, NO2, N2O and the other ARC22 N species); N2 takes up the N-element balance. NOx network:
same physics training data as D6 (iter1-4 + iter6 seeded pairs, ARC22 labels, no CFD data), inputs = full state +
dt, loss only on N-species increments (scaled per species), 4 training runs (seeds 2000-2003) -> `blend mean`.
Recipe file committed before training. Legs: Case B 2 ms + 10 ms and Case A 25 ms (FIXWALL setup) for BASE and E6,
same numerics. NO metrics as before: outlet NO vs reference, mass-weighted NO source (T > 1500 K) vs ARC22 on the
leg's own fields (scripts/34), and NO source on ARC22 reference fields.

| ID | Prediction | Refuted if |
| --- | --- | --- |
| E6-a | Case B 10 ms: E6 hot-zone NO source 0.8-1.25x ARC22 and outlet NO at 10 ms within +-20 % of the ARC22 reference; BASE stays below 0.6x | E6 NO source outside 0.5-2x |
| E6-b | flame unchanged: E6 minus BASE |front shift| change < 0.1 mm and HRR ratio change < 2 pp at 2 and 10 ms (Case B), hot |dT| change < 5 K at 25 ms (Case A) | any change > 2x these limits |
| E6-c | Case A 25 ms: E6 NO source 0.5-2x ARC22 on ARC22 reference fields and the leg does not break down (hot |dT| < 30 K at 25 ms) | NO source outside 0.25-4x, or breakdown absent in BASE but present in E6 |
| E6-d | one-step on ARC22 reference fields (Case B and A): NOx network NO-increment median relative error < 0.3 in T > 1500 K, and 4-run scatter (sd of member NO source ratio) < 0.2 | median error > 0.6 |
| E6-a RESULT | | Case B 10 ms, hot-zone (T > 1500 K) NO source on the leg's own fields / ARC22 one-step: E6 0.050x, BASE 3.54x (all cells: 0.041x / 15.8x). Outlet NO at 10 ms vs the ARC22 reference 6.77e-5: E6 -0.4 %, BASE +10.1 % (both still close to the start field: the outlet is not yet renewed in 10 ms). One-step on the ARC22 50 ms field: E6 0.125x, BASE 1.08x. results/e6. | **Refuted** (E6 0.05x is outside 0.5-2x). BASE is not below 0.6x on its own fields either. |
| E6-b RESULT | | E6 minus BASE, Case B: |max front shift| change 0.05 mm (2 ms), 0.40 mm (10 ms; fronts 4.93/3.53/1.78 vs 4.53/3.13/1.53 mm); HRR ratio change 3.6 pp (2 ms: 0.883 vs 0.919), 0.4 pp (10 ms). Case A 25 ms: hot |dT| vs the ARC22 control E6 21.0 K, BASE 23.2 K, change 2.2 K (< 5 K). | **Refuted** (10 ms shift change 0.40 mm > 2 x 0.1 mm). |
| E6-c RESULT | | Case A, one-step on the ARC22 control field at 0.31 s, hot NO source: E6 -0.13x (net NO consumption), BASE 0.33x. No breakdown: hot |dT| at 25 ms E6 21.0 K, BASE 23.2 K (both < 30 K). On the legs' own Case A fields at 0.31 s the hot NO source is 0.04x (E6) and 0.001x (BASE). | **Refuted** (-0.13x is outside 0.25-4x). |
| E6-d RESULT | | One-step on the ARC22 reference fields, T > 1500 K: E6 NO-increment median relative error 0.97 (Case B), 0.83 (Case A); BASE 0.39 / 0.74. Member hot NO source ratios: Case B 0.17/0.04/0.23/0.05 (sd 0.09), Case A sd 0.31. The NOx networks also miss NO on their own hot training pairs (n0: sum 0.15x, median error 0.98): the recipe did not learn NO. | **Refuted** (median error > 0.6 in both cases). |

## E2g drift-direction exploration (pre-registered 2026-12-12 00:10 CET, before any sampling or training)

Javier said "Proceed" on 2026-12-11 23:35 CET to the follow-up of E2f (push, then test the off-data drift fix).
Hypothesis (from results/e2/diag and E2f-c): run scatter comes from each model's own flame drifting into trace-species
directions absent from the training data (own-flame NN distance 1.4-5.2 vs 0.066 for the ARC22 flame; drift carried by
HO2, H2O2, N2O, NO2, HCN, H2). Adding physics-labelled states along those directions should reduce both drift and scatter.

Data (physics only; no CFD/DI states, no model-generated labels): scripts/45_drift_sampling.py. Starting states are
ARC22 reference flame states: the ARC22 OpenFOAM bench flame phi 1.0 (/home/ubuntu/runs/h9/arc22_p10_ref/0.01) and
Cantera skel43 free flames phi 0.7 and 1.3 (Tu 298 K, projected to the 22 ARC species; the phi 0.7/1.3 and
mixing-layer bench fields were deleted after their runs, so they are not available). Drift directions = per-species
log10 offsets of the own bench flames of E2 r0..r7 and E2f c0..c3 against the ARC22 phi 1.0 profile at the same T;
each new state applies a bootstrapped offset vector (own-flame cell within +-100 K) times U(0, 1.5) to a reference
state, N2 closes the mass sum, same T and p. Labels: ARC22 kernel at 2 log-uniform dt in [1e-6, 1e-3] s (as
scripts/28). Target 125k states -> ~250k pairs, /home/ubuntu/runs/e2g/pairs_drift.npz. Coverage check: NN distance of
the own flames to the 200k training subsample + the drift states, reported.
Recipe: configs/e2/recipe_D6_conv_drift.sh = recipe_D6_conv.sh (60 joint epochs) + pairs_drift.npz appended
(subset NS = all seeded + drift pairs, 0 general pairs). Runs g0..g3, seeds 1000..1003 (paired with r0..r3, c0..c3).
Evaluation exactly as E2f: bench premixed phi 1.0, 2 ms Case B leg, d1b loss (on the same 200k original pairs),
d3b own-flame distance (to the same 200k original pairs), ensemble g0123 bench + leg.

| ID | Hypothesis | Prediction | Refuted if |
| --- | --- | --- | --- |
| E2g-a | drift directions drive run scatter | sample sd of bench x over g0..g3 <= 0.10 (c0..c3: 0.144) | sd >= 0.144 (otherwise inconclusive) |
| E2g-b | the added states pull the own flames back | mean own-flame median NN distance (d3b, 1400-2400 K) of g0..g3 <= 1.42 (half of c0..c3, 2.84) | mean >= 2.84 (otherwise inconclusive) |
| E2g-c | reported | mean abs x of g0..g3 (c0..c3: 0.111), Case B 2 ms legs, ensemble g0123 | - |

SUPERSEDED by E8 (bf00c44) before any sampling or training; E2g never ran.

## E6b NOx loss rescaled (pre-registered 2026-12-12 03:10 CET, before any run)

Reason: E6 refuted on all four rows because the frozen NOx recipe did not learn NO (on its own hot training pairs
0.15x the ARC22 NO increment, median error 0.98): the per-species standardised loss is dominated by flame-front
spikes, so post-flame thermal-NO rates are invisible. Javier left the order of next steps to Claude ("Proceed as
you wish", 11 Dec 23:34 CET). One factor changes vs E6: the NOx loss. Everything else (data, inputs, architecture,
epochs, seeds 2000-2003, BASE, plug-in override, legs, metrics) is identical.

E6b loss: per sample and N species s, e = (dY_model - dY_ARC22) / (|dY_ARC22| + eps_s), eps_s = 1e-3 x the median
|dY_ARC22,s| over the training pairs, Huber(1) on e; pairs re-weighted so that each T band (bands as in the LOG
notation) carries equal total weight. Recipe file committed before training.

Offline gate (checked BEFORE any CFD leg; legs are run only if it passes): on held-out hot pairs (T > 1500 K) the
4-run NOx ensemble gives sum NO increment / ARC22 in 0.8-1.25 and median relative NO error < 0.3. If the gate fails,
E6b is scored "refuted at L0" and no legs are run.

Predictions E6b-a..E6b-d: same wording and thresholds as E6-a..E6-d above, with E6b in place of E6.

| ID | Prediction | RESULT | Verdict |
| --- | --- | --- | --- |
| E6b gate RESULT | held-out hot pairs: ensemble sum NO / ARC22 0.8-1.25 and median rel. error < 0.3 | 50 000 T > 1500 K pairs of general/pairs.npz (never drawn in training): 4-run ensemble sum ratio 0.0014, median relative NO error 1.000 (members 4e-5..0.004). Same set, E6 nets: 0.24 / 0.999. Training loss of b0 (2.63) is worse than an all-zero prediction (0.42): optimisation failure, the per-sample gradient scale dt R_sd/(abs(dY)+eps_s) spans decades. results/e6b. | **Gate failed: E6b refuted at L0.** No legs run (as pre-registered). |
| E6b-a..d RESULT | as E6-a..d | not run (gate failed) | **Refuted at L0.** |

## E8 physics coverage of the own-flame drift directions (pre-registered 2026-12-12 05:30 CET, before any run)

Javier left the next steps to Claude (11 Dec 23:34 CET, "Proceed as you wish"); the coordinator relayed the order
E6 -> this exploration -> E7. E6 and E6b are refuted (rows above); the NOx network is set aside as an offline (L0)
engineering task, to be re-tested only once a NOx net passes the E6b offline gate.

H10: the run-to-run scatter and part of the shared bias come from the closed-loop flames drifting off the training
data along trace-species directions (results/e2/diag finding 5: own flames 2-35x farther from the data than the ARC22
flame, carried by HO2, H2O2, N2O, NO2, HCN, H2; E2f-c: converged training does not reduce the drift). Physics-only
data that cover those directions should pull the drift back and cut the scatter.

Exploration (labels ARC22 only, never CFD data; model/bench states used ONLY as starting states, excluded from
training): starting states = the own bench flames (premixed phi 1.0) of E2 r0..r7 and E2f c0..c3, cells with
600-2400 K. Families, each from every starting state: (X1) ARC22 0D constant-pressure trajectories (dt grid as D6
pairs); (X2) trace perturbation: multiply each of HO2, H2O2, N2O, NO2, HCN, H2 by a log-uniform factor in [0.1, 10]
(one or several at a time), re-close H/O/N/C element balance on H2O/O2/N2/CO2, then X1 from the perturbed state;
(X3) random-pair mixing of a starting state with an ARC22 bench-flame state, then X1. Total new pairs N_new =
300,000 (equal thirds), balanced over T bands. Fixed pair count: the training set is D6 with 300,000 D6 pairs
removed at random (rng 0) and the new pairs added, so the size equals D6 (2,184,110).

Recipe: configs/e2/recipe_D6_conv.sh (E2f) with ONLY the data set changed (configs/e8/recipe.sh, committed before
training). Runs e0..e3 with seeds 1000..1003, paired with E2f c0..c3. Evaluation as E2f: bench x, own-flame median NN
distance 1400-2400 K (scorer of results/e2/diag d3b, against the run's own training states), 2 ms Case B legs
(fail = shift > 1 mm or HRR ratio < 0.5), 4-member ensemble bench + leg. E2f reference: x = +0.060, -0.279, -0.028,
-0.078 (sd 0.144, mean |x| 0.111), ensemble -0.045, own-flame distance mean 2.84.

| ID | Prediction | Refuted if |
| --- | --- | --- |
| E8-a | own-flame median NN distance (1400-2400 K) mean over e0..e3 <= 1.4 (half of E2f) | mean >= 0.8 x 2.84 = 2.27 |
| E8-b | sample sd of bench x over e0..e3 <= 0.07 | sd >= 0.144 |
| E8-c | mean |x| over e0..e3 < 0.111 and ensemble |x| <= 0.045 | mean |x| >= 0.15 |
| E8-d | reference fit not degraded: one-step band HRR bias on the ARC22 bench flame within 2 pp of the paired c_i in 1400-2000 K | > 4 pp worse in any of those bands for >= 2 runs |
| E8-e | (reported) Case B 2 ms legs of e0..e3 and the ensemble; Spearman(own-flame distance, |x|) over the 12 runs r0..r7, c0..c3 plus e0..e3 | - |
| E8-a RESULT | | Own-flame median NN distance 1400-2400 K (vs each run's own training set): e0..e3 2.47 / 2.58 / 3.07 / 4.87, mean 3.25 (E2f 2.84). Ensemble 2.13 (E2f 2.33). Exploration: 300,000 ARC22 pairs from 5,358 own-flame cells; X3 band-balanced, X1/X2 not (2000-2400 K holds 66 % / 55 %: trajectories burn out fast; deviation). results/e8. | **Refuted** (3.25 >= 2.27). |
| E8-b RESULT | | Bench x e0..e3 = -0.118, -0.755, -0.176, -0.114 (E2f c: +0.060, -0.279, -0.028, -0.078); sd 0.311. e1's flame is too slow (front drifts at +0.28 m/s). | **Refuted** (sd 0.311 >= 0.144). |
| E8-c RESULT | | mean abs x 0.290 (E2f 0.111), mean x -0.290; ensemble e0123 x -0.026 (E2f -0.045). | **Refuted** (mean abs x >= 0.15); only the ensemble improved. |
| E8-d RESULT | | One-step band HRR bias on the ARC22 bench flame, abs(beta_e) - abs(beta_c): 1800-2000 K +5.0 / +6.0 / +9.3 / +12.1 pp (e runs +7 to +14 % hot); 1400-1600 K better in 3 of 4 pairs (-15.7 to +1.1 pp). | **Refuted** (> 4 pp worse in 1800-2000 K for all 4 runs). |
| E8-e RESULT | | Case B 2 ms: e0 0.50 mm / 0.750, e1 0.15 / 0.964, e2 0.60 / 0.668, e3 1.05 / 1.032 (fail: shift > 1 mm), ensemble 0.30 / 0.854. Spearman(dNN, abs x) over r0..r7, c0..c3, e0..e3 = 0.29 (n 16, p 0.27). | Reported. |

## E9 long-run check of the E2f ensemble (pre-registered 2026-12-13 09:00 CET, before any run)

Javier chose "Long-run check of E2f ensemble" on 2026-12-13 08:52 CET. Question: is the converged 4-run ensemble
c0123 (E2f, configs/e2/recipe_D6_conv.sh, seeds 1000-1003; short-run x -0.045, Case B 2 ms 0.05 mm / HRR 1.006) a
usable model over longer coupled runs? Paired baseline (one factor = converged training): BASE = E2 ensemble r0..r3
legs already run in E6 (results/e6/caseB_base_10ms.json, caseA25_base.json), same numerics and scripts
(openfoam/e6/run_leg_e6.sh with `noxModel` off). E9 legs: Case B from caseB_smoke50 0.05 s to 0.06 s (10 ms, 4 ranks)
and Case A 25 ms FIXWALL (8 ranks). Metrics as in earlier legs: axis front shift vs ARC22 reference, HRR ratio,
Tmax change, hot |dT| (Case A), outlet NO and hot NO source ratio (scripts/34).

| ID | Prediction | Refuted if |
| --- | --- | --- |
| E9-a | Case B 10 ms: |axis front shift| <= 0.3 mm at 10 ms and still <= 0.3 mm between 5 and 10 ms (no steady drift), HRR ratio 0.9-1.1 at every saved ms | shift > 0.6 mm, or HRR ratio outside 0.8-1.2 at any saved ms |
| E9-b | Case A 25 ms: hot |dT| <= 20 K at 25 ms and no growth trend over 15-25 ms (slope < 0.5 K/ms); base and Vhot within 2 % of ARC22 | hot |dT| > 30 K or breakdown (Vhot < 0.9) |
| E9-c | converged training helps in long runs: E9 is no worse than BASE in both cases (|shift| B 10 ms and hot |dT| A 25 ms each <= BASE + 10 %) | worse than BASE + 25 % in either case |
| E9-d | (reported, no verdict) NO: outlet NO at 10 ms vs reference, hot NO source ratio on own fields and on ARC22 reference fields (w-nox 0, expected low) | - |
| E9-a RESULT | | Case B 0.05 -> 0.06 s, c0123: axis front shift -0.05..0.00 mm at every ms (0.05 mm at 10 ms, max shift over 3 x 0.05 mm), HRR ratio 1.005-1.033. BASE e0123 drifts steadily 0.05 -> 0.55 mm from 4 ms, HRR 0.891-1.036. results/e9. | **Supported** (<= 0.3 mm throughout, HRR within 0.9-1.1). |
| E9-b RESULT | | Case A FIXWALL vs ARC22 control: hot abs(dT) 22.2 / 26.3 / 28.2 / 30.2 / 32.8 K at 5 / 10 / 15 / 20 / 25 ms (slope 0.46 K/ms over 15-25 ms); flame base lifted 0.25 mm (+18 %) from 5 ms; Vhot ratio 0.969 -> 0.910. | **Refuted** (hot abs(dT) 32.8 K > 30 K); Vhot is approaching the 0.9 breakdown line. |
| E9-c RESULT | | B: abs(axis shift) at 10 ms 0.05 vs BASE 0.55 mm (x0.09). A: hot abs(dT) at 25 ms 32.8 vs BASE 23.2 K (x1.42). | **Refuted** (Case A worse than BASE + 25 %), although Case B is 11x better. |
| E9-d RESULT | | NO (w-nox 0): Case B own fields hot source 0.63x ARC22 at 10 ms, outlet NO +4.3 %; Case A own fields 0.016x at 0.31 s; one-step on ARC22 reference fields B 1.02x, A 0.47x. | Reported. |

## E10 Case A coverage (pre-registered 2026-12-14 08:50 CET, before any run)

Javier chose "Yes, Case A coverage" on 2026-12-14 08:40 CET. Motivation: E9 found the converged E2f ensemble c0123
holds Case B for 10 ms (front <= 0.05 mm) but slowly loses the Case A flame (hot |dT| 22 -> 33 K over 25 ms, base
lifted 0.25 mm, Vhot 0.91). Earlier COVLOOP work placed Case A failures in the rich core (CH4 0.1-0.25, 1050-1400 K)
and the lean nozzle preheat. E8 differs: its starting states were the models' own drifted flames; here they are
ARC22 (DI) Case A states. H11: the Case A loss comes from thin physics coverage of Case A states.

Exploration (labels ARC22 only; DI states used ONLY as starting states, never as training pairs): starting states =
cells of the ARC22 Case A control (FIXWALL, the reference fields E9 compares against, several saved times between
0.30 and 0.325 s), 450-2400 K, sampled uniformly over a (T band x mixture-fraction band) grid with extra weight
(x2) on the two failure regions above. Families (same machinery as scripts/45_e8_explore.py): (X1) ARC22 0D
constant-pressure trajectories from each start; (X3) random-pair mixing of two Case A starting states, then X1; (X4)
mixing of a Case A starting state with pure fuel or pure air stream (Z 0-1 line), then X1. N_new = 300,000 (X1
150k, X3 75k, X4 75k), balanced over the (T band x Z band) grid as far as the trajectories allow; any imbalance is
reported. Fixed pair count: D6 minus 300,000 random pairs (rng 0) plus the new pairs = 2,184,110.

Recipe: configs/e2/recipe_D6_conv.sh with ONLY the data changed (configs/e10/recipe.sh, committed before training).
Runs a0..a3, seeds 1000-1003, paired with E2f c0..c3. Unit = 4-member ensemble a0123. Legs exactly as E9.

| ID | Prediction | Refuted if |
| --- | --- | --- |
| E10-a | Case A 25 ms (a0123): hot |dT| <= 20 K at 25 ms, slope over 15-25 ms < 0.2 K/ms, Vhot >= 0.95, base within 0.1 mm | hot |dT| >= 30 K at 25 ms, or Vhot < 0.92 |
| E10-b | Case B kept: 10 ms front shift <= 0.15 mm and HRR ratio 0.9-1.1 at every saved ms | front > 0.55 mm (E2 BASE level) or HRR outside 0.8-1.2 |
| E10-c | bench kept: ensemble |x| <= 0.10 | ensemble |x| > 0.20 |
| E10-d | (reported) single-run bench x and 2 ms Case B legs of a0..a3; Case A NO on own fields | - |
| E10-a RESULT | | Case A FIXWALL, a0123 vs ARC22 control: hot abs(dT) 95.6 / 358.9 / 515.6 / 624.8 / 755.9 K at 5 / 10 / 15 / 20 / 25 ms (slope 24.0 K/ms over 15-25 ms); Vhot ratio 0.916 / 0.397 / 0.258 / 0.154 / 0.061; flame base +0.25 mm from 5 ms, +0.75 mm at 25 ms; Tmax 1969 vs 2111 K. The flame extinguishes progressively (the solver ran cleanly). E9 c0123: 32.8 K, Vhot 0.910, base +0.25 mm. results/e10. | **Refuted** (hot abs(dT) 755.9 K >= 30 K; Vhot < 0.92 from 10 ms). |
| E10-b RESULT | | Case B 0.05 -> 0.06 s, a0123: axis front shift +0.10 / +0.20 / +0.45 / +0.70 / +1.35 / +2.40 / +2.85 mm at 1 / 2 / 4 / 5 / 7 / 9 / 10 ms (max over 3 x 4.90 mm at 10 ms); HRR ratio 0.876 at 1 ms falling to 0.090-0.100 at 9-10 ms. E9 c0123: shift <= 0.05 mm, HRR 1.005-1.033. | **Refuted** (shift > 0.55 mm from 5 ms; HRR < 0.8 from 3 ms). |
| E10-c RESULT | | Bench premixed phi 1.0: a0123 S_L 0.3091 m/s, x -0.133 (E2f c0123 -0.045). | **Not supported** (0.10 < abs(x) <= 0.20). |
| E10-d RESULT | | Singles bench x: a0 -0.126 (c0 +0.060), a1 -0.307 (c1 -0.279), a2 -0.102 (c2 -0.028), a3 -0.166 (c3 -0.078); mean abs(x) 0.175 vs E2f 0.111; all four are slower than their pairs. Case B 2 ms legs (leg_gate): a0 0.25 mm / HRR 1.020 PASS, a1 0.70 / 0.668 FAIL, a2 0.35 / 0.831 PASS, a3 0.35 / 0.865 PASS, a0123 0.35 / 0.820 PASS (E2f c0123 0.05 / 1.006). NO (w-nox 0): one-step on ARC22 reference fields hot source B 1.11x, A 0.55x (E9 1.02x, 0.47x); Case A own fields 0.045x at 0.31 s (E9 0.016x); Case B own fields at 10 ms -0.23x, outlet NO -116 % (flame lost). | Reported. |

## E10b Case A data added, nothing removed (pre-registered 2026-12-14 20:35 CET, before any run)

Javier chose "Add Case A data, remove nothing" on 2026-12-14 20:27 CET. E10 changed two things at once: it added
300,000 Case A pairs (61 % at 450-1000 K, 2 % above 2000 K) and removed 300,000 random D6 pairs to keep the size
fixed. E10b keeps the E10 new pairs (runs/e10 pairs file, unchanged) and removes nothing: training set = full D6
(2,184,110) + 300,000 = 2,484,110 pairs. Everything else = configs/e10/recipe.sh (E2f converged recipe, same epochs,
so about 14 % more optimiser steps; this is part of the factor and is stated here). Runs b0..b3, seeds 1000-1003,
paired with E2f c0..c3 and E10 a0..a3. Recipe configs/e10b/recipe.sh committed before training. Legs exactly as E9/E10.

Two hypotheses, each read against its own pair:
- H12 (removal caused the E10 collapse): E10b vs E10 isolates the removal.
- H11' (Case A data helps when it replaces nothing): E10b vs E2f (E9) isolates the added data.

| ID | Hypothesis | Prediction | Refuted if |
| --- | --- | --- | --- |
| E10b-a | H12 | Case B 10 ms (b0123): front shift <= 0.15 mm and HRR ratio 0.9-1.1 at every saved ms; bench ensemble |x| <= 0.10 | front > 0.55 mm at any saved ms, or HRR outside 0.8-1.2 |
| E10b-b | H11' | Case A 25 ms (b0123): hot |dT| <= 20 K at 25 ms, Vhot >= 0.95, base within 0.1 mm | hot |dT| >= 32.8 K (E9) or Vhot < 0.91 (E9) |
| E10b-c | (reported) | single-run bench x and 2 ms Case B legs of b0..b3; Case A/B NO on own and reference fields | - |
| E10b-a RESULT | | Case B 0.05 -> 0.06 s, b0123: axis front shift +0.05 / +0.10 / +0.20 / +0.30 / +0.45 / +0.55 / +0.55 mm at 1 / 2 / 4 / 5 / 7 / 9 / 10 ms, a steady drift (max over 3 x 0.55 mm); HRR ratio 0.913-1.017 (min 0.913 at 2 ms). Bench premixed phi 1.0: b0123 S_L 0.2849 m/s, x -0.200. E10 a0123: +2.85 mm, HRR 0.090-0.876, x -0.133; E9 c0123: +0.05 mm, HRR 1.005-1.033; E2f x -0.045. The flame is kept (H12 partly holds: removal of D6 pairs was what lost Case B in E10), but the drift equals the E2 BASE level (0.55 mm) and the bench is worse than E10 and E2f. results/e10b. | **Not supported** (shift 0.55 mm and abs(x) 0.200 miss the support limits 0.15 mm / 0.10; shift 0.55 mm is not > 0.55 mm and HRR stays within 0.8-1.2, so not refuted; the automatic score of 912a034 said "refuted" only through float noise 0.5500000000000003 > 0.55, fixed in scripts/50). |
| E10b-b RESULT | | Case A FIXWALL, b0123 vs ARC22 control: hot abs(dT) 21.7 / 31.3 / 40.8 / 200.9 / 455.6 K at 5 / 10 / 15 / 20 / 25 ms (slope 41.5 K/ms over 15-25 ms); Vhot ratio 0.976 / 0.954 / 0.925 / 0.731 / 0.404; flame base +0.25 / +0.50 / +0.50 / +1.25 / +1.75 mm; Tmax 1992 vs 2111 K at 25 ms. The flame holds to 15 ms (close to E9) and then extinguishes progressively, more slowly than E10 (Vhot 0.061 at 25 ms). E9 c0123: 32.8 K, Vhot 0.910, base +0.25 mm. results/e10b. | **Refuted** (hot abs(dT) 455.6 K >= 32.8 K; Vhot 0.404 < 0.91 from 20 ms). Case A data added on top of D6 does not help Case A (H11' refuted). |
| E10b-c RESULT | | Singles bench x: b0 -0.317 (c0 +0.060, a0 -0.126), b1 -0.403 (c1 -0.279, a1 -0.307), b2 -0.081 (c2 -0.028, a2 -0.102), b3 -0.160 (c3 -0.078, a3 -0.166); mean abs(x) 0.240 vs E10 0.175 vs E2f 0.111; all four slower than their E2f pairs, b0/b1 also clearly slower than their E10 pairs. Case B 2 ms legs (leg_gate): b0 0.40 mm / HRR 0.786 FAIL, b1 0.30 / 0.844 PASS, b2 0.15 / 0.954 PASS, b3 0.25 / 0.955 PASS, b0123 0.20 / 0.913 PASS (E10 a0123 0.35 / 0.820). NO (w-nox 0): one-step on ARC22 reference fields hot source B 1.12x, A 0.54x (E10 1.11x / 0.55x, E9 1.02x / 0.47x); Case A own fields 0.055x at 0.31 s (E10 0.045x, E9 0.016x); Case B own fields at 10 ms 0.72x, outlet NO +3.1 % (E9 0.63x, +4.3 %). Run notes: the first b0123 legs (04:50) aborted at start because the ensemble dir lacked its selftest file (driver bug, fixed 09b6c7f, recipe and models unchanged); all three b0123 legs were rerun from 07:46 (failed copies kept in runs/e10b/failed_legs_20261215). | Reported. |

## E11 mixed-architecture ensemble (pre-registered 2026-12-16 07:45 CET, before any run)

Javier said "Go ahead" on 2026-12-16 07:24 CET to the write-up's suggested direction 2 (mixed ensemble). Three data
changes in a row (E8, E10, E10b) made the models worse, so E11 changes no data and trains nothing. It combines models
that already exist:
- E2f MoE members c0..c3 (D6, recipe_D6_conv, seeds 1000-1003; E9: Case B 10 ms front <= 0.05 mm, Case A 25 ms hot
  |dT| 32.8 K growing, Vhot 0.91);
- ANNBENCH S3 ResNet-FiLM members f0..f3 (`bench_resfilm`, D6 90 % split, seeds 1000-1003; S5 ens_resfilm: Case B
  10 ms front 0.65 mm, HRR 1.02, Case A 25 ms hot |dT| 26.3 K flat, Vhot 0.97).

Hypothesis H13: the two architectures fail in different places (MoE slowly loses the Case A flame; ResNet-FiLM lets
the Case B front drift), so their errors are partly independent and a mean blend keeps the strength of each.

Models (blend mean, equal weights, member 0 = an E2f member so T is solved with the same NASA tables as E9):
- M4a = c0, c1, f0, f1 (primary; members taken by seed order, not by their scores);
- M4b = c2, c3, f2, f3 (replicate).
Plug-in: chemmanifold_core.c from ANNBENCH (fdc88fb: `bench_resfilm` arch + silu overflow guard) merged into this
branch; nothing else changes (noxModel off, projection default). Selftest vectors for each mixed ensemble are written
before the legs; the on-load selftest must pass. Legs exactly as E9: Case B 0.05 -> 0.06 s (4 ranks), Case A 25 ms
FIXWALL (8 ranks, saves every 2.5 ms), bench premixed phi 1.0 at COVLOOP numerics, NO budgets as E9.

| ID | Hypothesis | Prediction | Refuted if |
| --- | --- | --- | --- |
| E11-a | H13 | Case A 25 ms (M4a): hot \|dT\| <= 26.3 K at 25 ms (ens_resfilm), slope over 15-25 ms < 0.2 K/ms, Vhot >= 0.95 | hot \|dT\| >= 32.8 K (E9) or Vhot < 0.91 (E9) at any saved time |
| E11-b | H13 | Case B 10 ms (M4a): front shift <= 0.15 mm and HRR ratio 0.9-1.1 at every saved ms | front > 0.65 mm (ens_resfilm) at any saved ms, or HRR outside 0.8-1.2 |
| E11-c | H13 | bench (M4a): ensemble \|x\| <= 0.10 | \|x\| > 0.20 |
| E11-d | replicate | M4b gets the same verdicts as M4a on E11-a and E11-b | a verdict flips (supported <-> refuted) |
| E11-e | (reported) | Case A/B NO on own fields and one-step on reference fields; shadow DI; members' bench x for f0..f3; wall time per leg | - |

Between the prediction and the refutation threshold = inconclusive. If E11-a and E11-b both hold, the next test is
whether the gain is the architecture mix or only larger diversity (M4 of two MoE recipes); if Case A holds but Case B
does not, weights other than equal come next, pre-registered separately.

| ID | | Result | Verdict |
| --- | --- | --- | --- |
| E11-a RESULT | | Case A FIXWALL, M4a (c0, c1, f0, f1) vs ARC22 control: hot abs(dT) 15.7 / 19.6 / 23.6 / 26.6 / 24.4 K at 5 / 10 / 15 / 20 / 25 ms (slope 0.09 K/ms over 15-25 ms); Vhot ratio 0.979 / 0.968 / 0.957 / 0.943 / 0.941; flame base +0.25 mm (as E9). E9 c0123: 32.8 K, slope 0.46 K/ms, Vhot 0.910; S5 ens_resfilm: 26.3 K, 0.06 K/ms, Vhot 0.966. results/e11. | **Inconclusive** (abs(dT) and slope meet the prediction, but Vhot 0.941 < 0.95; not refuted: abs(dT) < 32.8 K and Vhot >= 0.91 at every saved time). |
| E11-b RESULT | | Case B 0.05 -> 0.06 s, M4a: axis front shift +0.05 / +0.10 / +0.25 / +0.40 / +0.70 / +1.05 / +1.20 mm at 1 / 2 / 4 / 5 / 7 / 9 / 10 ms, a steady drift (max over 3 x 1.25 mm); HRR ratio 0.783-0.962 (0.798 / 0.783 / 0.787 at 2 / 3 / 4 ms). E9 c0123: <= 0.05 mm, HRR 1.005-1.033; S5 ens_resfilm: 0.65 mm, HRR 0.921-1.029. | **Refuted** (shift > 0.65 mm from 7 ms; HRR < 0.8 at 2-4 ms). M4a drifts further than either parent. |
| E11-c RESULT | | Bench premixed phi 1.0: M4a S_L 0.2829 m/s, x -0.206 (M4b -0.079; E2f c0123 -0.045, and -0.045 again through the E11 lib; S4 ens_resfilm -0.116). | **Refuted** (abs(x) 0.206 > 0.20). |
| E11-d RESULT | | Replicate M4b (c2, c3, f2, f3): Case A hot abs(dT) 18.3 / 23.3 / 25.7 / 26.4 / 26.0 K, slope 0.03 K/ms, Vhot >= 0.952 (0.953 at 25 ms), base shift 0 at 25 ms -> supported; Case B shift +0.05 ... +0.30 mm, flat from 7 ms, HRR 0.970-1.027 -> inconclusive (0.30 mm > 0.15 mm); bench x -0.079. M4a: A inconclusive, B refuted. | **Inconclusive** (the verdicts differ on both cases, but neither flips between supported and refuted). The two equal-weight draws differ more than either differs from its parents: the member draw decides Case B. |
| E11-e RESULT | | Singles bench x: f0 -0.100, f1 -0.105, f2 -0.118, f3 -0.238 (mean abs(x) 0.140, sd 0.066). NO (w-nox 0): one-step on the ARC22 reference fields, hot source B / A: M4a 0.92x / 0.62x, M4b 0.99x / 0.64x (E9 1.02x / 0.47x). Own fields: Case A at 0.31 s M4a 0.0001x, M4b 0.11x (E9 0.016x); Case B at 10 ms M4a 0.12x, M4b 0.22x (E9 0.63x); Case B outlet NO M4a +8.3 %, M4b +22 % (E9 +4.3 %). Shadow DI NO ratio, all four legs FLAGGED: A 0.001 / 0.48, B -0.006 / 0.20 (M4a / M4b). Solver wall time: Case A 2.1 h each (E9 2.0 h), Case B 1.25 h / 1.15 h (E9 0.8 h). Run notes: ANNBENCH S8 held all cores 07:26-10:12 (8-15) and until 15:30 (0-7), and E11 used idle cores only (openfoam/e11/cpuguard.py --keep none). Both Case B legs first aborted (rc=1) because decomposePar segfaulted while the guard held it stopped. They were rerun unchanged once a block had been idle for 2 min (openfoam/e11/rerun_caseB.sh; failed copies in runs/e11/failed_legs_20261216). Lib checks: c0123 and ens_resfilm bit-identical to the E9 / S5 libs; mixed C ensemble vs Python member mean max abs(dY) 1.4e-13. | Reported. |

## E11b 8-member mixed ensemble (pre-registered 2026-12-16 20:35 CET, before any run)

Javier chose "8-member mix, all c0-c3 + f0-f3" on 2026-12-16 20:30 CET. E11 showed the equal 2 + 2 mix holds Case A
in both draws (24.4 / 26.0 K, flat) but Case B depends on which members are drawn (M4a 1.20 mm, M4b 0.30 mm). E11b
removes the draw: M8 = all E2f members c0..c3 + all ResNet-FiLM members f0..f3, blend mean, equal weights, member 0 = c0.
Same lib (runs/e11/lib), models, legs, scorer (scripts/51_e11_score.py) and numerics as E11; Case B legs started only on
an idle 4-core block (openfoam/e11/rerun_caseB.sh logic). Nothing is trained. Selftest as E11 (member 0 file on load,
averaged ensemble vectors checked offline).

Hypothesis H13' (the gain is the architecture mix, not the draw): with all members, Case A keeps the E11 gain and Case B
sits no worse than the better E11 draw.

| ID | Hypothesis | Prediction | Refuted if |
| --- | --- | --- | --- |
| E11b-a | H13' | Case A 25 ms (M8): hot \|dT\| <= 26.3 K at 25 ms, slope over 15-25 ms < 0.2 K/ms, Vhot >= 0.95 | hot \|dT\| >= 32.8 K (E9) or Vhot < 0.91 (E9) at any saved time |
| E11b-b | H13' | Case B 10 ms (M8): front shift <= 0.30 mm (M4b) and HRR ratio 0.9-1.1 at every saved ms | front > 0.65 mm (ens_resfilm) at any saved ms, or HRR outside 0.8-1.2 |
| E11b-c | H13' | bench (M8): ensemble \|x\| <= 0.10 | \|x\| > 0.20 |
| E11b-d | (reported) | NO on own fields and one-step on reference fields; shadow DI; wall time per leg vs E11 | - |

Between prediction and refutation threshold = inconclusive.

| ID | | Result | Verdict |
| --- | --- | --- | --- |
| E11b-a RESULT | | Case A FIXWALL, M8 (c0..c3 + f0..f3) vs ARC22 control: hot abs(dT) 17.6 / 22.0 / 23.6 / 24.6 / 24.8 K at 5 / 10 / 15 / 20 / 25 ms (slope 0.11 K/ms over 15-25 ms); Vhot ratio 0.981 / 0.962 / 0.955 / 0.948 / 0.947; base +0.25 mm at 5-20 ms, 0 at 25 ms. E9 32.8 K, Vhot 0.910; S5 26.3 K, 0.966; M4a 24.4 K, 0.941; M4b 26.0 K, 0.953. results/e11b. | **Inconclusive** (abs(dT) and slope meet the prediction, Vhot < 0.95 from 20 ms; not refuted: abs(dT) < 32.8 K, Vhot >= 0.91 at every saved time). |
| E11b-b RESULT | | Case B 0.05 -> 0.06 s, M8: axis front shift +0.05 / +0.15 / +0.30 / +0.40 / +0.45 mm at 2 / 4 / 6 / 8 / 10 ms (max 0.45 mm, 9-10 ms); HRR ratio 0.948-1.012. M4a 1.20 mm, M4b 0.30 mm, S5 0.65 mm, E9 <= 0.05 mm. | **Inconclusive** (0.45 mm > 0.30 mm predicted but <= 0.65 mm; HRR inside 0.9-1.1). |
| E11b-c RESULT | | Bench premixed phi 1.0: M8 x -0.097 (M4a -0.206, M4b -0.079, E2f c0123 -0.045, S4 ens_resfilm -0.116). | **Supported** (abs(x) <= 0.10). |
| E11b-d RESULT | | NO one-step on ARC22 reference fields, hot ratio B / A 0.95x / 0.63x (E9 1.02x / 0.47x). Own fields: Case A at 0.31 s 0.011x, Case B at 10 ms 0.135x, Case B outlet NO +14 % (E9 0.016x, 0.63x, +4.3 %). Shadow DI NO ratio flagged: A 0.007, B 0.096. Wall time (no pausing, legs concurrent): Case A 3.2 h (E11 2.1 h), Case B 3.0 h (E11 1.15-1.25 h). Ensemble check: C vs Python member mean max abs(dY) 6.8e-14, selftest 306/306. Start-up: a mistaken double launch 20:32-20:34 was killed before any saved time; the clean 20:34 run is the one scored. | Reported. |

## E12 stronger chained-step (rollout) training (pre-registered 2026-12-17 08:00 CET, before any run)

Javier: "Start training over several chained steps" (2026-12-17 07:24 CET). The E2f recipe already has a light
closed-loop loss: the model is stepped 24 times on its own output (Y + dt R, element projection, T from h) along ARC22
0D constant-(h, p) segments (general/segments.npz, 4000 x 24) and compared with ARC22 at every step; weight 0.1, one
32-segment batch every 25 joint batches, from 10 % of the joint epochs. E12 changes only that strength: weight 1.0,
one batch every RE joint batches (RE = 5; RE = 10 if a timing smoke shows one joint epoch at RE = 5 costs more than
3x an E2f joint epoch; the smoke is 1 joint epoch of d0 and is discarded). About 50x (25x at RE = 10) more rollout
signal per epoch. Recipe configs/e12/recipe.sh, committed before training. Runs d0..d3, seeds 1000-1003, paired with
E2f c0..c3; ensemble d0123 (blend mean), lib runs/e11/lib. Legs exactly as E9/E11: Case B 0.05 -> 0.06 s, Case A 25 ms
FIXWALL, bench phi 1.0, 2 ms Case B gate per single run, NO budgets.

Hypothesis H14: the long-run drift (E9 Case A growth, single-run scatter in E2/E2f) is error built up over many
chained steps off the training data; a loss on chained steps reduces it, at some cost in one-step accuracy.
Prior evidence against (stated here): COVLOOP round 2 (2 Dec) a stronger 24-step rollout did not change 0D ignition;
0.5 every 2nd batch raised one-step MSE 8-14x (iter0).

| ID | Hypothesis | Prediction | Refuted if |
| --- | --- | --- | --- |
| E12-a | H14 | Case A 25 ms (d0123): hot \|dT\| <= 20 K at 25 ms, slope over 15-25 ms < 0.2 K/ms, Vhot >= 0.95 | hot \|dT\| >= 32.8 K (E9) or Vhot < 0.91 (E9) at any saved time |
| E12-b | H14 | Case B 10 ms (d0123): front shift <= 0.15 mm and HRR ratio 0.9-1.1 at every saved ms | front > 0.55 mm at any saved ms, or HRR outside 0.8-1.2 |
| E12-c | H14 | bench ensemble \|x\| <= 0.10 | \|x\| > 0.20 |
| E12-d | H14 | single-run scatter: sd of bench x over d0..d3 <= 0.10 (E2f 0.144) | sd >= 0.144 |
| E12-e | (reported) | held-out one-step loss and 24-step rollout loss vs E2f; own-flame distance; 2 ms Case B per run; NO on own and reference fields; training time | - |

Between prediction and refutation threshold = inconclusive.

| ID | Hypothesis | Measured | Verdict |
| --- | --- | --- | --- |
| E12-a RESULT | | Case A FIXWALL, d0123 vs ARC22 control: hot abs(dT) 14.2 / 17.9 / 19.5 / 20.5 / 21.7 K at 5 / 10 / 15 / 20 / 25 ms (slope 0.22 K/ms over 15-25 ms); Vhot ratio 0.987 / 0.970 / 0.957 / 0.951 / 0.944; base -0.25 mm at 5-10 ms, 0 from 15 ms. E9 32.8 K, 0.46 K/ms, Vhot 0.910; M8 24.8 K, 0.947. results/e12. | **Inconclusive** (lowest Case A error of any ensemble so far, but 21.7 K > 20 K, slope 0.22 >= 0.2 and Vhot < 0.95 from 25 ms; not refuted: < 32.8 K, Vhot >= 0.91 at every saved time). |
| E12-b RESULT | | Case B 0.05 -> 0.06 s, d0123: axis front shift +0.05 / +0.05 / +0.10 / +0.15 / +0.25 / +0.35 / +0.45 / +0.50 / +0.60 / +0.65 mm at 1-10 ms (steady downstream drift, the flame is slow); HRR ratio 0.903-0.989. E9 <= 0.05 mm, HRR 1.005-1.033; M8 0.45 mm. | **Refuted** (0.65 mm > 0.55 mm at 10 ms; HRR inside 0.8-1.2). |
| E12-c RESULT | | Bench premixed phi 1.0: d0123 x -0.176 (E2f c0123 -0.045, M8 -0.097). | **Inconclusive** (0.10 < abs(x) <= 0.20). |
| E12-d RESULT | | Bench x d0 -0.148, d1 -0.323, d2 -0.240, d3 -0.153 (paired c_i +0.060, -0.279, -0.028, -0.078): sd 0.083 (E2f 0.144), but every run is slow, mean abs(x) 0.216 (E2f 0.111). | **Supported** on the pre-registered measure (sd <= 0.10); the scatter shrank because all four runs moved to a common slow bias. |
| E12-e RESULT | | RE = 5 (smoke: 2.39x an E2f joint epoch). Offline, mean over runs, d vs c: held-out one-step feature MSE (all of general/pairs.npz, 200k) 0.312 vs 0.401 (0.78x), T >= 1400 K 0.78x, one-step abs(dT) 12.9 vs 15.2 K; 24-step rollout loss on the training segments 0.236 vs 0.828 (0.28x), held-out long segments 0.319 vs 0.923 (0.35x), held-out ignition segments 0.290 vs 0.659 (0.44x), 200-step long 0.373 vs 1.541 (0.24x; abs(dT) at step 200 29 vs 117 K). One-step accuracy did not get worse. Own-flame dNN d0..d3 1.79 / 2.47 / 2.06 / 1.45 (c 3.23 / 3.95 / 2.75 / 1.41), d0123 0.97 (c0123 2.33). Case B 2 ms: d0 0.20 mm HRR 0.937, d1 0.60 mm 0.760, d2 0.35 mm 0.831, d3 0.15 mm 0.985, all pass the gate (c: 0.40, 0.70, 0.30, 0.25 mm). NO: reference fields hot ratio B 1.35x, A 1.25x (E9 1.02x, 0.47x); own Case B 10 ms 0.21x, outlet NO -5.8 %; own Case A at 0.31 s the MoE NO source has the opposite sign to ARC22 (ratio -1.74; E9 0.016); shadow DI NO flagged on both legs (A -0.10, B 0.24). Training 14.7-15.7 h per run (E2f 6.7-7.0 h). Ensemble check: C vs Python max abs(dY) 2.1e-15, selftest 306/306; no selftest retries. Legs 1.7 h (A), 0.74 h (B). | Reported. |
