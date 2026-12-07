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
| E1-b | H8 | bench front drift per ms changes by less than the 4-member spread of seed_s0..s3 when maxDeltaT and maxCo are halved or doubled, for both ARC22 and ens_s0123 | change > that spread for the surrogate only |
| P-1 | H6 (projection bias) | with `uniform` or `clip` instead of `abundance`, the one-step Case B beta in the 1200-1800 K bands rises by 1-4 pp and the Case A 1000-1600 K beta by > 10 pp, for all 6 models | rise < 1 pp in Case B for the majority of models |
| P-2 | projection -> drift | on the bench, `uniform` reduces the |front drift| of the 6 models relative to `abundance` (median reduction > 0, at least 5 of 6) | reduction in 3 or fewer of 6 |
