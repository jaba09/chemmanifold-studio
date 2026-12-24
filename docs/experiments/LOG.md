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

## ANNBENCH: which ANN family is best for ARC22 chemistry on D6 (pre-registered 2026-12-12 08:40 CET, before any run)

Javier (12 Dec 08:17 CET): take the best COVLOOP data set and train as many supervised ANN families as possible to
find the best model for chemical kinetics; run on sim1 in parallel with the current simulations, using idle cores
(08:18 CET). Plan doc: https://claude.ai/artifact/DyG1k6rt377n5a93JXK5V8

Data: D6 (iter1-4 + iter6 seeded ARC22 pairs, physics exploration only; CFD states were starting states only).
Code: chemmanifold/annbench.py, scripts/50 (split), 51 (train), 52 (score). Every family outputs the substep-mean rate
in the MoE's standardised units, so the D6 loss terms are identical (w_rate 1, w_state 0.05 rel, w_hrr 20, w_elem 10,
rollout 0.1 on general/segments.npz).

Families (all ~0.1-0.3 M parameters unless noted): mlp (4x256), resfilm (3 FiLM blocks x 192), pgmoe (6 experts,
fixed T partition of unity), deeponet (branch 3x256 x 32, trunk on log dt), node (neural ODE in Box-Cox feature
space, RK4 x 4, no dt input), latent (8-dim latent ODE), kan (RBF KAN 2x128), fourier (96 random Fourier features +
3x256), transformer (one token per input, d 32, 2 layers, 19k params), hetero (mlp with log-variance), wide
(1 x 4096), output forms mlp_dy (O2) and mlp_state (O1) against mlp (O3, rate x dt), COVLOOP MoE (reference, E2 D6
recipe flags) and a gradient-boosted-tree floor (gbt, offline only).

Stage S1 (screen): configs/annbench/s1.sh, 400k-pair subset (rng 0) -> 360k train / 40k held-out, one seed (1000),
30 epochs max, 3 h cap. PRIMARY STATE SET: the 40k held-out D6 pairs (never used in training or early stopping).
Metrics (scripts/52): nrmse_all, dT_hot_K, hrr_med_rel, |sk_bias| (s_k-weighted band HRR bias), us_per_state; G0
reported as a diagnostic only.
Selection rule (fixed now): rank every ANN family on each of nrmse_all, dT_hot_K, hrr_med_rel, |sk_bias|; the 4
families with the best mean rank go to S3 together with the MoE reference (if the MoE is in the top 4, the 5th goes
too). Output form: the best of mlp / mlp_dy / mlp_state by the same mean rank is applied in S2 to the best two
backbones.
Stage S3: 4 seeds (1000-1003) per selected family on full D6, ensemble = unit (blend mean); same L0 on a held-out
10 % of D6. Stage S4: C plug-in export, bench S_L (phi 0.7/1.0/1.3) + 2 ms Case B leg (fail = shift > 1 mm or HRR
< 0.5) for the 5 ensembles, Case A 25 ms for the top 3.

| ID | Prediction | Refuted if |
| --- | --- | --- |
| AB-a | the MoE is NOT the best S1 family by mean rank (a plain dense family matches it at equal parameters) | MoE has the best mean rank |
| AB-b | ODE cores (node, latent) have the lowest |sk_bias| and G0 tau error (dt-exact by construction) | neither is in the best 3 on |sk_bias| |
| AB-c | output form O3 (rate x dt) beats O1 and O2 on dT_hot_K and hrr_med_rel | mlp_dy or mlp_state better on both |
| AB-d | every S1 ANN beats the gbt floor on nrmse_all | any ANN worse than gbt |
| AB-e | (S3/S4, reported) Spearman between S1 mean rank and Case B 2 ms HRR ratio of the ensembles | - |

### ANNBENCH S1 and S3 results (13 Dec 2026)

S1 (12 Dec 12:52-14:59 CET, results/annbench/s1, commit 181b7dc): mean rank latent 1.50, resfilm 1.75, node 2.75,
deeponet = hetero 6.0, moe = pgmoe = mlp 6.25, fourier 9.5, mlp_state 9.75, kan 10.5, mlp_dy 11.5, transformer 13.25,
wide 13.75; gbt far worse (nrmse 4.75). AB-a SUPPORTED (MoE not best), AB-b SUPPORTED on |sk_bias| (latent, resfilm,
node best 3), AB-c SUPPORTED (rate x dt best form), AB-d SUPPORTED. G0: 10/14 nets never ignite. Tie at rank 4
(deeponet, hetero) not covered by the rule: both taken (Claude's call, extra family). S2 skipped: AB-c says the
current form is best, so S2 would not change any backbone.

S3 (12 Dec 15:01 - 13 Dec 09:01 CET, full D6 1,965,699 train / 218,411 held-out, results/annbench/s3, commit 00d837d
local on sim1): 4-member ensembles, mean rank latent 1.25 (nrmse 0.579, dT 1.25 K, HRR 0.045, sk_bias +0.0036,
G0 6/6 ignite, 44 % delay error), node 2.5 (754 us/state, G0 595 %), resfilm 2.5 (best HRR 0.022, G0 0/6), moe 4.5
(nrmse_NO 1.7-3.5 in 3/4 seeds, G0 0/6), hetero 5.0, deeponet 5.25 (G0 6/6, 61 %). node hit the 7 h cap (kept epochs
23/25/17/25).

S4 (pre-registered here before any S4 run): CFD check of ens_latent, ens_resfilm and ens_moe (S3 members) with
configs/annbench/s4.sh: 2 ms Case B leg (fail = shift > 1 mm or HRR < 0.5) and bench premixed phi 0.7/1.0/1.3 +
mixing layer. node is left out (2.4x the latent cost, worse on every metric). Reference: E2f ensemble c0123
(x = -0.045, Case B shift 0.05 mm, HRR 1.006).

| ID | Prediction | Refuted if |
| --- | --- | --- |
| AB-f | ens_latent passes Case B 2 ms and has bench phi 1.0 |x| <= 0.10 | fails Case B or |x| > 0.20 |
| AB-g | ens_latent bench |x| (phi 1.0) <= ens_moe |x| | ens_latent |x| > ens_moe |x| + 0.05 |
| AB-h | ens_resfilm passes Case B 2 ms (one-step HRR best, ignition irrelevant in the burner states) | fails Case B |
| AB-i | (reported) does the S3 offline mean rank order the 3 ensembles as Case B HRR ratio and bench |x| do? | - |

### ANNBENCH S4 results (13 Dec 2026 11:04 CET, results/annbench/s4/summary.md)

| ID | RESULT | Verdict |
| --- | --- | --- |
| AB-f | ens_latent Case B 2.10 mm, HRR 0.288; bench phi 1.0 x = -0.84, phi 0.7/1.3 flame not held, mixlayer extinguishes | **REFUTED** |
| AB-g | ens_latent |x| 0.84 vs ens_moe 0.129 | **REFUTED** |
| AB-h | ens_resfilm Case B 0.30 mm, HRR 0.921 | **SUPPORTED** |
| AB-i | S3 offline rank latent 1 < resfilm 2 < moe 4; CFD order resfilm ~ moe >> latent. Offline one-step rank does not predict closed-loop CFD (again, as G0c in COVLOOP) | reported |

Best ANN in CFD: ResNet-FiLM (passes Case B with HRR 0.92, mean |S_L error| 8.7 % over phi 0.7/1.0/1.3, mixing layer
close to ARC22, 125 us/state = 2.3x faster than the MoE). Both ResNet-FiLM and MoE S3 ensembles under-predict S_L at
phi 1.0 by ~12 % (shared bias, as E2). Latent ODE: best on held-out pairs, worst in CFD.

### ANNBENCH S5: long legs ResNet-FiLM vs MoE (pre-registered 13 Dec 2026 12:05 CET, before any run; Javier 11:58 CET "Please do")

ens_resfilm and ens_moe (S4 ensembles, lib2): Case B 10 ms leg (covloop protocol, front + HRR + outlet NO) and Case A
25 ms leg (covloop tools/run_legA.sh from flame_ext 0.3 s, frozen outlet-lab-026 T; hot-zone |dT|, Vhot, HRR, NO).
References: D6 ensemble (ablation7) Case B 10 ms front +0.25 mm, Case A 25 ms hot |dT| 12 K flat.

| ID | Prediction | Refuted if |
| --- | --- | --- |
| AB-j | ens_resfilm holds Case B 10 ms: max front shift <= 0.5 mm and HRR ratio 0.8-1.25 at 10 ms | shift > 1 mm or HRR outside 0.5-2 |
| AB-k | ens_resfilm Case A 25 ms hot-zone mean |dT| <= ens_moe's + 5 K, and no flame collapse (Vhot >= 0.8) | |dT| > ens_moe + 15 K or Vhot < 0.5 |

### ANNBENCH S5 results (13 Dec 2026 15:52 CET, results/annbench/s5/summary.md on sim1 commit edc1420)

| ID | RESULT | Verdict |
| --- | --- | --- |
| AB-j | ens_resfilm Case B 10 ms: max shift 0.65 mm (+0.65/+0.40/+0.20 mm axis/x1/x1.8), HRR 1.017, outlet NO +73 % (1.18e-4 vs 6.77e-5). ens_moe: 0.70 mm, HRR 1.004, NO +8 % | **inconclusive** (between 0.5 confirm and 1 mm refute) |
| AB-k | Case A 25 ms hot |dT| ens_resfilm 25-26 K flat, Vhot 0.97, HRR 0.93-0.95, hot NO 0.92 -> 0.73; ens_moe 33 -> 356 K, Vhot 0.36, NO 105x (collapse) | **SUPPORTED** |

ens_resfilm is the only S3 ensemble that holds both long legs, but it is worse than the COVLOOP D6 ensemble of ablation 7
(Case B +0.25 mm, Case A 12 K) and carries no NO chemistry (flame-zone NO increment 5-9 % of DI). The S3 MoE
ensemble (3/4 members with large NO errors offline) collapses in Case A through a NO runaway.

### ANNBENCH S6: element conservation built into the network (pre-registered 2026-12-15 12:55 CET, before any run)

Javier (15 Dec 12:31 CET, paper thread): can element conservation be imposed by the network itself instead of the
correction after the step? 12:33 CET: "Please start that test". Question (paper 10, Sec. 7.1, hypothesis 1): does the
latent ODE lose the flames because its raw increments violate element conservation 2.5x more than ResNet-FiLM's
(elem_raw 0.035 vs 0.014), so that the post-step projection distorts every step?

Method: `--elem-head` (chemmanifold/annbench.py, commit of this entry): the network's rate R is multiplied by the fixed
matrix P = I - D A^T (A D A^T)^-1 A, D = diag(R_sd^2), A the mass-based element matrix (projection onto A R = 0,
orthogonal in standardised-rate units), INSIDE the network, in training and inference (C core: optional array
`bench.elem_P`, absent = bit-identical). Everything else as S3: full D6 split of S3, seeds 1000-1003, 30 epochs, 7 h
cap, same loss (L_el is then ~0 by construction), ensembles = blend mean of 4. The plug-in's abundance-weighted
projection still runs after the step but has no element imbalance to remove (only the Y >= 0 active set).
Cloud smoke test: |A P| 1.4e-15, output imbalance <= 5e-13 relative, C vs PyTorch parity dY <= 1.4e-17.
CFD: as S4 (bench premixed phi 0.7/1.0/1.3 + mixing layer, then 2 ms Case B leg), library lib3 (this C core).
Driver configs/annbench/s6.sh. Primary comparison: ens_latent_eh vs S4 ens_latent; control: ens_resfilm_eh vs S4
ens_resfilm.

| ID | Prediction | Refuted if |
| --- | --- | --- |
| EH-a | (primary) ens_latent_eh holds the 3 premixed bench flames with phi 1.0 |S_L err| <= 0.20 and the mixing layer does not extinguish (Tmax at 10 ms >= 1800 K) | phi 1.0 |S_L err| > 0.50, or any premixed flame not held, or mixing-layer Tmax at 10 ms < 1500 K |
| EH-b | ens_latent_eh passes Case B 2 ms (shift <= 1 mm, HRR >= 0.5) | fails |
| EH-c | control: ens_resfilm_eh is not worse than ens_resfilm: mean |S_L err| <= 8.7 % + 3 pp and Case B passes | mean |S_L err| > 15 % or Case B fails |
| EH-d | the constraint costs little offline: nrmse_all of each eh ensemble within 5 % of its S3 counterpart (latent 0.579, resfilm 0.731) | > 15 % worse |
| EH-e | (reported) elem_raw of the eh models ~1e-12 or below; offline mean rank of the two eh ensembles vs S3 | - |

If EH-a is refuted, hypothesis 1 is dropped for the latent ODE and the next candidate is hypothesis 2 (latent
dimension 8/12/16, not pre-registered here).

### ANNBENCH S7: NO after the network step (pre-registered 2026-12-15 13:20 CET, before any S7 run)

Javier (15 Dec 13:01 CET, paper thread): "what ideas could be tried to improve NO predictions?"; 13:02 CET "Please
do!" for: write down predictions for a physics NO sub-model after each network step, with the existing NOx loss
term switched on as a cheap side test, run on sim1 after S6. E6/E6b (above) already refuted separate NO networks
(NO-only net 0.05-0.15x the ARC22 NO source; relative NO loss: optimisation failure, 0.0014x), so the main test is
not a network. Offline (S3 test pairs, T > 1500 K): S3/S4 ens_resfilm has nrmse_NO 0.97 (all pairs); its Case B
10 ms outlet NO is +73 % and its Case A hot-zone NO ratio falls 0.92 -> 0.73 over 25 ms (S5); the S5 one-step
shadow puts its hot NO increment at 5-9 % of direct integration.

**S7a, NOx sub-model ("noxsub").** After the network step (T0, Y0) -> (T1, Y1) over dt, only the N-species set
K = {NO, NO2, N2O, HCN, N2} is re-integrated with the ARC22 kernel (mechanisms/arc_gri30_nox22, arc_wdot incl. its
QSS species), the other 17 species frozen at the midpoint Ym = (Y0 + Y1)/2, T frozen at Tm = (T0 + T1)/2, density
from the ideal gas at p, Tm and the mixture. The N species start from Y0[K]; backward Euler + Newton (5x5
finite-difference Jacobian), substeps so that the largest relative NO change per substep is below 10 % (min 1,
max 50). Y1[K] is replaced by the result, then arc_project onto the element totals of Y0, then T from the enthalpy
of Y0/T0 as usual. The network's own N-species increments are discarded. Python: chemmanifold/noxsub.py (numpy +
general_sampling.ARC ctypes), used for offline scoring. C: openfoam/userChemStep (USERCHEMSTEP_ARC builds), coeffs
switch `noxSubModel on|off`, default off = bit-identical (checked with an S4/S5 self-test); Python vs C parity on
300 test states, relative |dY_NO| < 1e-8. Library /home/ubuntu/runs/annbench/lib4 (-arc).
Offline (L0): S3 test pairs (s3/split/heldout.npz) with T > 1500 K; metric = hot NO-equivalent increment ratio
sum(dNO_pred + 30/46 dNO2_pred) / sum(dNO_ref + 30/46 dNO2_ref), for (i) ens_resfilm alone (baseline), (ii)
ens_resfilm + noxsub, (iii) noxsub fed with the reference end state of the 17 non-N species and reference T1
(upper bound of the freezing approximation); also per T band (1500-1800, 1800-2100, > 2100 K) and the median
per-pair relative error. CFD with ens_resfilm (S4 ensemble s4/ens/ens_resfilm) + noxsub: 1D bench (premixed phi
0.7/1.0/1.3 + mixing layer; post-flame NO vs the ARC22 bench where the bench writes NO), Case B 10 ms and Case A
25 ms legs exactly as S5 (same drivers, references and scoring).

**S7b, NOx loss on (side test).** w_nox / nox_tmin / nox_eps added to annbench.BenchConfig and scripts/51
(`--w-nox`), reusing chemmanifold.moe._NoxLoss on the rate output (as in the MoE recipe). resfilm retrained with
--w-nox 10 (nox_tmin 1500, nox_eps 0.05), seeds 1000-1003, S3 split, 30 epochs, everything else as S3; name
resfilm_nox, ensemble ens_resfilm_nox (blend mean of 4). Scored with scripts/52 (+ the hot NO ratio above);
exported; bench + Case B 2 ms as S4.

Order and cores: S6 has priority. Implementation, parity and the offline S7a scoring at once on <= 2 cores, nice 19;
S7b training and all S7 CFD only after S6 training ends, on cores 8-15 (S6 CFD uses 0-7). Disk >= 5 GB before each
leg. Outputs /home/ubuntu/runs/annbench/s7; summary results/annbench/s7/summary.md.

| ID | Prediction | Refuted if |
| --- | --- | --- |
| NS-a | (primary) ens_resfilm + noxsub: hot NO increment ratio on test pairs in 0.8-1.25 | outside 0.5-2 |
| NS-b | (reported) upper-bound ratio with reference non-N species; baseline ens_resfilm alone | - |
| NS-c | Case B 10 ms: outlet NO within +-20 % of ARC22 (S5: +73 %); front shift and HRR ratio within 0.1 mm / 0.02 of S5 | outlet NO error > 50 %, or front/HRR change beyond 0.3 mm / 0.05 |
| NS-d | Case A 25 ms: hot NO ratio 0.8-1.25 at 25 ms (S5: 0.73 and falling); hot abs dT within 2 K of S5 (26.3 K) | NO ratio < 0.6 or > 1.6 at 25 ms |
| NS-e | (reported) cost per state with and without noxsub | - |
| WN-a | ens_resfilm_nox hot NO increment ratio >= 0.5 | < 0.2 |
| WN-b | ens_resfilm_nox nrmse_all within 5 % of ens_resfilm (0.731) and bench mean abs S_L error within 3 pp of 8.7 % | nrmse > 10 % worse or S_L error > 15 % |
| WN-c | ens_resfilm_nox passes Case B 2 ms | fails |

If the baseline ens_resfilm alone gives a test-pair ratio far from the 5-9 % S5 shadow number, that is reported and
the predictions stay unchanged.

### ANNBENCH S6 and S7 results (15 Dec 2026, results/annbench/s6/summary.md, results/annbench/s7/summary.md)

S6 (element head): EH-a **supported** (ens_latent_eh holds all bench flames, phi 1.0 S_L +11.9 %, mixing layer 2006 K
at 10 ms); EH-b **supported** (Case B 2 ms 0.15 mm, HRR 0.956); EH-c **supported** (resfilm_eh mean |S_L err| 6.8 %,
Case B 0.20 mm / 0.903); EH-d **refuted** for latent (nrmse_all 0.687 vs 0.579, +18.6 %), holds for resfilm (-0.4 %);
EH-e elem_raw 5e-13 / 5e-15.
S7: NS-a inconclusive (test-pair hot NO ratio 1.27; upper bound 1.63, baseline 0.71); NS-c **supported** (Case B
10 ms outlet NO -1.5 %, flame unchanged); NS-d inconclusive (Case A hot NO ratio 1.39 at 25 ms, hot |dT| 26.0 K);
NS-e offline 442 us/state; WN-a **supported** (1.31); WN-b **refuted** (bench flames lost, S_L error 120 %); WN-c
**refuted** (Case B 2 ms 2.60 mm, HRR 0.145).

### ANNBENCH S8: long legs of the element-head ensembles (pre-registered 2026-12-16 07:25 CET, commit 743eab7, before any S8 run)

Javier (16 Dec 07:24 CET, decision card): "Yes, both networks, overnight" for Case B 10 ms and Case A 25 ms of the S6
ensembles. Models: s6/ens/ens_latent_eh and s6/ens/ens_resfilm_eh (S6, a20eeab), library lib3 (2f78574, -arc; the
S6 build). Legs exactly as S5 (725fe57): Case B 10 ms from the ARC22 caseB_smoke50 field at 50 ms to 60 ms, 4 ranks,
covloop protocol, leg_gate.py; Case A 25 ms from flame_ext 0.3 s to 0.325 s, 8 ranks, FIXWALL, scoreA.py against
caseA_arc22_ctrl_fix_ascii at 0.305 / 0.31 / 0.315 / 0.32 / 0.325 s; shadow DI as S5. Scripts openfoam/annbench/s8/
= copies of the S5 scripts with case root /home/ubuntu/runs/annbench/s8/legs and lib3 (diffs: paths, library only).
Cores: machine idle at registration; Case B legs on 0-3 / 4-7, resfilm_eh Case A on 8-15, latent_eh Case A on 0-7
after both Case B legs (as S5). Disk >= 5 GB before each leg; time dirs removed after scoring (logs, anal/, gate,
shadow, ASCII score fields kept). Comparison: S5 ens_resfilm (Case B 0.65 mm / HRR 1.017; Case A hot |dT| 26.3 K,
Vhot 0.966 at 25 ms), S5 ens_moe, S4/S6 2 ms legs.

| ID | Prediction (primary metric, time) | Refuted if |
| --- | --- | --- |
| EL-a | ens_latent_eh holds Case B 10 ms: max front shift (axis / x1 / 1.8 x1, leg_gate.py) <= 1 mm and HRR ratio >= 0.5 at every written time (0.1 ms) from 50 to 60 ms | shift > 1 mm or HRR < 0.5 at any written time |
| EL-b | ens_resfilm_eh holds Case B 10 ms with max front shift <= 0.65 mm (S5 ens_resfilm) and final HRR 0.8-1.25 | shift > 1 mm or HRR < 0.5 at any written time |
| EL-c | ens_latent_eh holds Case A 25 ms: at 0.325 s hot mean abs dT <= 50 K and Vhot ratio >= 0.8 | hot abs dT > 100 K or Vhot < 0.5 at 0.325 s |
| EL-d | ens_resfilm_eh Case A 25 ms: hot mean abs dT at 0.325 s <= 26.3 K (S5 ens_resfilm) and Vhot >= 0.8 | hot abs dT > 40 K or Vhot < 0.8 at 0.325 s |
| EL-e | (reported) per-ms shift / HRR, hot dT / HRR / Vhot / hot NO ratio at 5-25 ms, outlet NO (Case B), shadow DI fail and hot NO increment ratio, wall time, offline us/state | - |

### ANNBENCH S8 results (16 Dec 2026 15:30 CET, results/annbench/s8/summary.md)

EL-a **supported** (latent_eh Case B 10 ms: max shift 0.15 mm, HRR 0.917-1.028); EL-b **supported** (resfilm_eh
0.55 mm, final HRR 1.026); EL-c not supported, not refuted (latent_eh Case A at 25 ms: hot |dT| 96.3 K rising from
40.8 K, Vhot 0.808, hot NO 1.66x and rising); EL-d not supported, not refuted (resfilm_eh hot |dT| 33.0 K vs 26.3 K,
HRR 0.72, Vhot 0.967).

### ANNBENCH S9: latent_eh + NOx sub-model, Case A 25 ms (pre-registered 2026-12-16, before any S9 run; time = commit time)

Javier (16 Dec 16:20 CET, paper thread): "Go ahead" to ens_latent_eh with the S7 NOx sub-model on Case A. Question:
does the S7 sub-model stop the NO runaway of S8 latent_eh (hot NO 1.66x and rising at 25 ms, NO max 890 ppm, NO
increment of the wrong sign), and does the flame drift (hot |dT| 41 -> 96 K) change with it (does NO feed back)?
Setup: exactly the S8 latent_eh Case A leg (flame_ext 0.3 s -> 0.325 s, 8 ranks, FIXWALL, shadow DI, scoreA.py vs
caseA_arc22_ctrl_fix_ascii at 0.305-0.325 s), model s6/ens/ens_latent_eh; only difference: library lib4 (S7 build,
6141446: S6 C core with bench.elem_P + arc_noxsub; switch off byte-identical to lib3, S7 bitcheck) with
`noxSubModel on`. The leg's on-load selftest (301 cases vs PyTorch, element head included) must pass. Script
openfoam/annbench/s8/run_legA_s8.sh with CHEMLIB/NOXSUB support (copy: openfoam/annbench/s9/). Cores 0-7 (free at
registration), nice 19, disk >= 5 GB, time dirs removed after scoring. Outputs /home/ubuntu/runs/annbench/s9.

| ID | Prediction (metric, time) | Refuted if |
| --- | --- | --- |
| NX-a (primary) | hot-zone NO mean ratio (scoreA) at 0.325 s within 0.7-1.5, and not rising monotonically above 1.5 over 0.305-0.325 s | ratio > 2.0 or < 0.5 at 0.325 s |
| NX-b | flame unchanged vs S8 latent_eh: hot mean abs dT, HRR ratio and Vhot ratio each within 10 % of S8 at 0.305 / 0.31 / 0.315 / 0.32 / 0.325 s (NO does not feed back) | any of them differs by > 25 % from S8 at any of these times |
| NX-c | NO max at 0.325 s <= 506 ppm (2x ARC22 253 ppm; S8 890 ppm) | > 760 ppm (3x) |
| NX-d | (reported) NO2 max, OH max/position, shadow DI fail and hot NO increment vs DI, wall time vs S8 (3 h 25 min) | - |

Reading rule: NX-b supported -> the S8 Case A temperature drift of latent_eh is not caused by its NO runaway.

### ANNBENCH S9 results (16 Dec 2026 19:52 CET, results/annbench/s9/summary.md)

NX-a **supported** (hot NO ratio 1.41 at 25 ms, leveling off; S8 1.66 and rising); NX-b **supported** (hot |dT|, HRR,
Vhot within 7 % of S8 at every 5 ms: the latent_eh Case A drift is not caused by NO); NX-c **supported** (NO max
424 ppm vs S8 890, ARC22 253). Reported: hot |dT| 101.4 K at 25 ms; shadow hot NO increment -0.22 (wrong sign);
wall +3 %.

### ANNBENCH S10: converged, effort-matched training (pre-registered 2026-12-17, before any S10 run; time = commit time)

Javier (17 Dec 15:35 CET, decision card): "Full plan" of the paper 10 strengthening plan (Claude Docs "Paper 10
strengthening plan": sweep + converged training + element-head variants + at least six ensembles in the flow).
Question: does offline rank predict flow rank when every family is trained to convergence with matched effort?

**Families.** latent, resfilm, node, deeponet, hetero (the S3 families), plus latent_eh and resfilm_eh (--elem-head,
S6). The MoE reference (S3 ens_moe, 15 + 60 epochs, already converged) is not retrained; its offline scores are the S3
ones and its flow results the S4 ones (bench + Case B 2 ms; lib2, bit-identical to lib3/lib4 for that model).

**Step 1, sweep (validation only, frozen before any flow run).** For latent, resfilm, node, deeponet, hetero:
lr in {3e-4, 1e-3, 3e-3} (0.3x / 1x / 3x the default) x width in {1, 2} (multiplier of every hidden width of the S3
core, `--width`; latent dimension and depths unchanged), seed 1000, 20 epochs, S3 split and flags (--segments
general/segments.npz, rollout as S3, cosine schedule over the 20 epochs), 20 h cap. Selection rule: the configuration
with the lowest best validation loss (the training script's own 5 % validation share of train.npz; the S3 test pairs
are not looked at); ties within 0.5 % go to the smaller width, then to lr 1e-3. latent_eh and resfilm_eh use the
configuration chosen for latent and resfilm. The chosen configurations are written to s10/sweep/chosen.json and
committed before the converged training starts.

**Step 2, converged training.** Chosen configuration x seeds 1000-1003, same D6 90/10 split as S3 (s3/split), same loss
(Eq. 1, L_NO off), same output forms as S3; `--epochs 75 --plateau-epochs 10 --plateau-tol 0.005`: stop when the best
validation loss improved by less than 0.5 % over the last 10 epochs, cap 75 epochs (cosine schedule over 75), best-val
checkpoint kept; wall cap 20 h per member (all families). Stopping epoch and reason recorded per member.

**Step 3, scoring and flow.** scripts/52 (S3 metrics, 0D ignition test, us/state) on s3/split/heldout.npz; ensembles =
blend mean of the 4 members. C export with scripts/53 (C vs PyTorch parity; must pass). Every converged ensemble except
node gets the S4 flow gate (bench premixed phi 0.7 / 1.0 / 1.3 + mixing layer, Case B 2 ms, lib3 build); node only if
its offline mean rank is in the top 3 of the S10 ensembles. Then Case B 10 ms and Case A 25 ms (S5/S8 setup) for the top
2-3 by flow rank. Outputs /home/ubuntu/runs/annbench/s10, results/annbench/s10/summary.md.

**Definitions.** Offline mean rank: over the ensembles in the flow set (converged ensembles that got the flow gate +
S3 ens_moe), rank on each of the four L0 metrics (nrmse_all, dT_hot_K, hrr_med_rel, |sk_bias|; 1 = best), mean of the
four ranks. Flow rank: by Case B 2 ms max front shift (smaller = better), ties (equal shift at the 0.05 mm resolution)
broken by mean |S_L err| over the three bench flames; a failing leg (Case B gate fail, i.e. shift > 1 mm or HRR < 0.5,
or flame lost on the bench) ranks below all passing ones, ordered among themselves by shift. Spearman rho between the two
rankings over that set (n = 7, or 8 with node).

| ID | Prediction | Supported if | Refuted if |
| --- | --- | --- | --- |
| CV-a (primary) | offline mean rank does not predict flow rank | Spearman rho < 0.5 over the n >= 6 ensembles of the flow set | rho >= the one-sided p < 0.05 critical value for that n (0.829 for n = 6, 0.714 for n = 7, 0.643 for n = 8) |
| CV-b | the converged latent ODE (no element head) still fails the flow | bench mixing layer extinguishes (Tmax at 10 ms < 1500 K) or Case B 2 ms max shift > 0.55 mm | it passes both: mixing-layer Tmax at 10 ms >= 1800 K and Case B 2 ms shift <= 0.55 mm with HRR 0.8-1.2 |
| CV-c | the converged ResNet-FiLM still passes Case B 2 ms | shift <= 0.55 mm and HRR ratio 0.8-1.2 | fails either |
| CV-d | convergence lowers offline error | ensemble nrmse_all falls by >= 10 % vs its S3 ensemble for at least 4 of the 5 retrained S3 families (S3: latent 0.579, resfilm 0.731, node 0.720, deeponet 0.807, hetero 0.796) | falls by >= 10 % for <= 2 of them |
| CV-e | convergence shrinks the shared S_L deficit | mean over the converged flow-set ensembles that hold the phi 1.0 flame of |S_L err| at phi 1.0 below 8 % (S4: resfilm 11.6 %, MoE 12.9 %) | above 12 % |
| CV-f | training effort does not change the flow order of the three original ensembles | Case B 2 ms order of converged latent, converged resfilm and S3 MoE (flow-rank rule) is the S4 order: MoE (0.25 mm) < resfilm (0.30 mm) < latent (fail) | the order changes |

Cores: start only on cores the other thread's E12 training does not need (its cpuguard yields to other jobs, so in
practice after E12 ends); nice 19; disk >= 5 GB before each CFD unit.

#### ANNBENCH S10 amendment 1 (2026-12-19, before any converged member finished, any scoring or any flow run)

Reason: the converged training started 18 Dec 23:02 with the sweep choice (b61eb90: latent lr 3e-3 w1, node 3e-3 w2,
hetero 3e-3 w1, deeponet 3e-3 w2, resfilm 1e-3 w2). In the first 2 h every latent, latent_eh and node member diverged
(training loss up to 1e+300, validation NaN); latent s1000/s1001 were stopped by the plateau rule at epochs 12/14 with
the epoch-2/4 checkpoints (val 1.88 / 1.37 vs 0.71 in the sweep). The lr 3e-3 sweep winners had been unstable in the
sweep too (training loss spikes to 1e+139 for latent, 1e+289 for node) and only recovered because the 20-epoch cosine
schedule annealed; over 75 epochs the learning rate stays high far longer. The selection rule did not test training
stability. I stopped the run at 01:05; the aborted members are kept in s10/models_aborted_lr3e-3 (not used).
Javier chose (19 Dec 06:58 CET, decision card "Default rate, swept width"):

- learning rate 1e-3 (the S3 default) for every family; width chosen from the sweep at lr 1e-3 only, by the same
  lowest-validation rule (s10/sweep/chosen_amended.json): latent 2x, resfilm 2x, node 1x, deeponet 2x, hetero 1x;
  latent_eh / resfilm_eh follow latent / resfilm;
- divergence guard (`--div-guard`): when the validation loss of an epoch is non-finite or above best + 9|best| (10x the
  best for a positive loss), the best checkpoint so far (or the initial weights) is reloaded, the optimiser state is
  reset and the learning rate halved (also the cosine base); every guard event is recorded per member;
- the plateau rule ignores non-finite epochs and measures the 0.5 % improvement relative to |best| (the hetero loss is
  negative).

Everything else in "ANNBENCH S10" (seeds, 75-epoch cap, plateau 10 epochs / 0.5 %, 20 h cap, scoring, flow gate,
definitions, CV-a..f and their thresholds) is unchanged.

### ANNBENCH S10 results (22 Dec 2026, results/annbench/s10/summary.md)

CV-a **supported** (Spearman rho offline mean rank vs flow rank 0.071, n = 7; -0.36 if resfilm_eh's 2 ms leg is
counted failing under the 0.8 HRR rule of leg_gate.py instead of the pre-registered 0.5 rule); CV-b **supported**
(converged latent loses all bench flames, mixing layer breaks down, Case B 2 ms 1.35 mm); CV-c **supported** (converged
resfilm Case B 2 ms 0.25 mm, HRR 0.935); CV-d **refuted** (nrmse -10 % for 1 of 5 families); CV-e **refuted** (mean
abs S_L error at phi 1.0 15.2 %, median 5.2 %); CV-f **refuted** (resfilm now ahead of the MoE on a 0.25 mm tie broken
by bench error). Flow rank: deeponet, resfilm_eh, latent_eh, resfilm, MoE, latent, hetero; node not gated (offline 5/7).
Deviations, all logged in the summary: stopping mostly at the 75-epoch / 20 h cap; C core archs added for hetero,
deeponet, node (a332285; existing archs byte-identical); latent mixing-layer bench aborted after numerical breakdown
(flame not held); gate collision on the latent leg (rerun). Long legs: deeponet Case B 10 ms 0.10 mm / HRR 1.00, Case A
25 ms 11-13 K flat; resfilm_eh 0.25 mm / 0.96 and 15-18 K; latent_eh legs running (addendum).
S10 addendum (22 Dec 19:50): converged latent_eh long legs: Case B 10 ms PASS but drifting (0.60 mm at 10 ms vs 0.15 mm
for the S6 ensemble), Case A 25 ms 36 -> 96 K (as S8). Long-leg order deeponet > resfilm_eh > latent_eh.

### ANNBENCH S11: one ResNet-FiLM per species (pre-registered 2026-12-22, before any S11 training; time = commit time)

Javier (22 Dec): "single species in the ANN output: train ResNet-FiLM this way and carry out CFD tests". Reading: every
network sees the full state (T, 22 species, dt) and returns the rate of ONE species; 22 such networks share no weight.
Question: does the shared trunk of the all-outputs ResNet-FiLM cost or bring accuracy in the flow?

**One factor.** Family `ssfilm`: 22 ResNet-FiLMs, hidden 79, 3 blocks, 910,734 parameters in total, against the S10
resfilm ensemble (hidden 384, 3 blocks, 912,022). Same D6 split (physics exploration pairs only), inputs, rate output,
loss, lr 1e-3, 75 epochs, plateau rule, guard, seeds 1000-1003, blend mean of 4. T is not an output: it follows from the
enthalpy, as for every S10 network. No element head (it would mix the outputs again). The plug-in's element projection is
the same for both.
**What stays coupled.** The HRR, element and rollout losses and the global gradient clipping see all 22 outputs together,
so the networks are separate but not trained in isolation. Training each on its own loss is a different test.
**Known differences.** No lr/width sweep for ssfilm; wall cap 45 h instead of 20 h, so that it gets the 75 epochs that
all 4 control members completed.
**Flow.** S10 gate (bench phi 0.7/1.0/1.3 + mixing layer, Case B 2 ms), then Case B 10 ms and Case A 25 ms whatever the
gate says. The control gets the same two long legs, which S10 did not run. Library lib_s11 (new C arch bench_ssfilm; C vs
PyTorch 1e-16; the resfilm test output of the C core is byte-identical before and after the change).

| ID | Prediction | Supported if | Refuted if |
| --- | --- | --- | --- |
| SS-a | separate nets lower the offline error | ensemble nrmse_all <= 0.638 (control 0.672, -5 %) | >= 0.672 |
| SS-b | they lose element balance before projection | ensemble elem_raw >= 1.5x control | <= 1.0x |
| SS-c (primary) | they hold the slit flame | Case B 2 ms shift <= 0.55 mm and final HRR 0.8-1.2 | either fails |
| SS-d | they do not improve flame speed | bench mean abs S_L error >= 6.1 % or a flame lost (control 5.1 %) | <= 4.1 % |
| SS-e | NO stays wrong | Case B outlet NO at 60 ms outside 0.67-1.5x ARC22 | inside 0.8-1.25x |
| SS-f | Case A is no better than the control | hot mean abs dT at 25 ms >= control - 2 K | <= control - 5 K |

Between the two thresholds = inconclusive. One ensemble and one run per leg: differences of the size of the training-run
scatter are not evidence. Outputs /home/ubuntu/runs/annbench/s11, results/annbench/s11. Driver configs/annbench/s11.sh.

### ANNBENCH S11 results (24 Dec 2026, results/annbench/s11/summary.md)

4 members, 75 of 75 epochs each, no guard event; CFD done 24 Dec 03:02, no failed leg. One relaunch at the start (seed-claim
race, 7cdf2d5). All six predictions **supported**: SS-a nrmse_all 0.551 (control 0.672); SS-b elem_raw 2.59x control; SS-c
(primary) Case B 2 ms 0.20 mm, HRR 0.977; SS-d mean abs S_L error 22.8 % (+28.8 / -6.6 / +32.9 %; control 5.1 %); SS-e outlet
NO 2.63x ARC22 (control 1.48x); SS-f Case A 26.2 K at 25 ms (control 25.2 K). Case B 10 ms: 0.40 mm / 0.999 (control 0.60 /
0.967). Case A NO max 1009 ppm (ARC22 253, control 185). CFD cost 7-24 % more per solver step than the control. Separate networks
fit the held-out pairs better but do not improve the flow overall. One ensemble and one run per leg.
