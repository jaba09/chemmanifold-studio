# E2f: converged joint training (sim1, 11 Dec 2026)

Pre-registered in docs/experiments/LOG.md, section "E2f converged joint training" (commit 02601fb). The recipe is
configs/e2/recipe_D6_conv.sh, which is the E2 D6 recipe with one change: --epochs-joint 20 -> 60. There are 4 runs, c0..c3, with seeds 1000..1003; these are
the seeds of E2 r0..r3, so each c_i is compared with its r_i. The 4 runs trained in parallel, 3 threads each, at nice 10 on cores 4-15. Each took 7.0 h
(25,300 s) and all finished at about 16:30 CET.
Each model was evaluated as in E2:
- bench premixed phi 1.0 (openfoam/e2f/run_bench_keep.sh = run_bench.sh, keeping the 0.01 s fields);
- 2 ms Case B leg (openfoam/e2f/run_leg_e2f.sh, 4 ranks) + leg_gate.py;
- 4-member ensemble c0123 (blend mean).

Loss, distance and gate numbers come from scripts/scores.py, which reuses the scorers of results/e2/diag d1b/d3b on the same 200k pairs (rng 0).

## c_i vs r_i (same seed)

| pair | x r_i | x c_i | Case B shift r / c (mm) | HRR ratio r / c | full loss r / c | glob r / c | own-flame dNN r / c | router top-1 = K-means r / c |
|---|---|---|---|---|---|---|---|---|
| 0 (seed 1000) | -0.190 | +0.060 | 0.45 / 0.40 | 0.818 / 0.989 | 0.613 / 0.395 | 0.319 / 0.164 | 1.97 / 3.23 | 0.50 / 0.54 |
| 1 (seed 1001) | -0.172 | -0.279 | 0.70 / 0.70 | 0.711 / 0.653 | 0.618 / 0.402 | 0.324 / 0.154 | 4.53 / 3.95 | 0.48 / 0.43 |
| 2 (seed 1002) | +0.028 | -0.028 | 0.05 / 0.30 | 0.947 / 1.145 | 0.607 / 0.379 | 0.323 / 0.149 | 1.60 / 2.75 | 0.54 / 0.42 |
| 3 (seed 1003) | -0.370 | -0.078 | 0.60 / 0.25 | 0.814 / 0.982 | 0.622 / 0.375 | 0.317 / 0.137 | 5.16 / 1.41 | 0.48 / 0.40 |
| summary | mean x -0.176, mean abs 0.190, sd 0.163 | mean x -0.081, mean abs 0.111, sd 0.144 | all pass | all pass | -36 % in every pair | -50 % | mean 3.32 / 2.84 (ARC22 flame 0.066) | |

Here x = S_L / 0.356314 - 1, sd is the sample sd, and dNN is the median standardised nearest-neighbour distance from flame states at 1400-2400 K to the 200k training
states. The Case B rule is fail = shift > 1 mm or HRR < 0.5, so no leg fails. leg_gate's own 0.8-1.25 rule calls c1 FAIL (HRR 0.653), as it did for r1.

Ensemble c0123: S_L 0.3402 m/s, x = -0.045 (the E2 e0123 of r0..r3 had x = -0.064). Case B shift 0.05 mm, HRR 1.006, pass.
Its own-flame dNN is 2.33.

End-of-training state-term rate, ln(state_last / state_prev) / epochs, from the last mini-batch values in train.log:
- c0 -1.9 %/epoch, c1 -10.7 %, c2 +4.0 %, c3 +0.1 %;
- for comparison, r0..r3 at epochs 19-20: -12 %, -7 %, -12 %, -24 %.

## Verdicts

- **E2f-a: supported as pre-registered.** The sample sd of x over c0..c3 is 0.144 (threshold 0.15), and mean |x| is 0.111, below both 0.227
  and the paired r0..r3 value of 0.190. Caveats: with n = 4 the sd has a wide CI, and r0..r3 already had sd 0.163, so the sd part of the test is weak.
  The gain in mean |x| comes from pairs 0 and 3, pair 2 is unchanged, and pair 1 got worse (-0.17 -> -0.28). The clearer effect
  is that the shared bias halved (mean x -0.176 -> -0.081).
- **E2f-b (as measured):** the full-subset loss is lower in all 4 pairs (total -36 %, rate term glob -50 %, hrr -21 %, state -15 %). The
  < 3 %/epoch criterion holds for c0 and c3 but not for c1 (-10.7 %) or c2 (+4.0 %). Only last-mini-batch values are logged, so this
  measure is noisy. Against r_i the end-of-training descent is much flatter.
- **E2f-c (as measured):** the own flames are not systematically closer to the training data. dNN went down for pairs 1 and 3 and up for pairs 0 and 2,
  mean 3.32 -> 2.84. They are still 20-60x further from the data than the ARC22 flame (0.066). The router still drifts from the K-means
  partition (top-1 = K-means in 40-54 % of states), and the gate still blends 89-91 % of states.

Reading: longer joint training fits the data better and roughly halves the common S_L bias. The scatter shrinks only a little (sd 0.163 -> 0.144) and
does not disappear. One of four seeds (c1) is still off by -0.28, and own-flame drift off the training manifold persists. Under-training is part of
the bias, not the whole of the scatter.

## Incident: selftest files of c0 and c2

27_train_moe.py writes the model, then calls 29_export_moe_tests.py for the plug-in's on-load selftest. For c0 and c2 that step exited
with "C core and numpy disagree". dY agreed to 1e-16. The mismatch was dT on one drawn state, case 50: T0 665 K, dt 3.2e-5 s. There c0 and
c2 predict an unphysical step: the projected Y has a Cantera HP temperature of 85 K (c0) or 158 K (c2). The C core clamps that to 280 K and flags the step,
so the C core is correct and the check compares against an unclamped Cantera temperature. With no tests file the Case B legs aborted
(self-test failed (-1)); the benches were unaffected. I regenerated the selftest files with another state draw (29_export_moe_tests.py --seed 1 for c0;
--seed 2 for c2, because --seed 1 hit another such state and Cantera did not converge) and re-ran the c0, c2 and c0123 legs. The models themselves were not changed.
These unphysical preheat steps are a property of the c0/c2 models, worth checking in later runs (scripts/check_tests.py lists such cases).
