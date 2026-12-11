# E2 seed-noise diagnostics (sim1, 11 Dec 2026)

Light diagnostics only: no training, and no existing run was changed. Everything ran at nice 19 with 2 threads. Scripts are in /home/ubuntu/runs/e2/diag.
Models: /home/ubuntu/runs/e2/models/r0..r7 (seeds 1000-1007, frozen D6 recipe). Data: covloop iter{1,2,3,4,6}/pairs_seeded.npz
(2,184,110 pairs); "200k" = rng(0) subsample of those pairs. Own flames: the 8 single-model benches were re-run from their
case setups into diag/bench, because run_bench.sh had deleted the fields. The re-run S_L matches the original to 4 digits for all 8
(bench/rerun_SL.txt), so the bench is deterministic. Inference: numpy MoE (= CPUFastMoE.rate), abundance projection, T < 450 K frozen.
ARC22 one-step references: (a) the pair's own dY/dt; (b) the H9 cache at the bench dt of 3.717e-6 s; (c) core.arc_onestep at each own flame's
last dt (2.9-4.7e-6 s).

| file | content |
|---|---|
| d1_losses.csv, d1_epochs.csv, d1_params.json | D1: stage-end losses from train.log (last mini-batch only), parameter count |
| d1b_losses_200k.csv | D1b: final-model loss terms on the same 200k pairs, compared with the bench x |
| d2_ari_router_top1.csv, d2_ari_kmeans.csv, d2_router_vs_kmeans.csv, d2_centroid_shift.csv | D2: partition agreement |
| d2_gate_blend_fraction.csv, d2_gate_stats_train.csv | D2: top-2 blending (u < 1) by T band, gate margins |
| d3_bands.csv | D3: per-run error vs ARC22 and across-run cv per band, for sets a, b and c_own_r* |
| d3_own_model_on_own_flame.csv | D3: each model's one-step error on its own flame |
| d3_distance_to_train.csv, d3b_ood_features.csv | D3: NN distance from flame states to the 200k training states, and which features carry it |

## Findings

**1. Seed noise is not a bad local minimum of the training loss.** The model has 236,298 parameters (router 1,926 plus 6 experts of 39,062 each).
It trains on 48.1 M targets, about 203 per parameter, so it is not over-parameterised. On the same 200k pairs the final total loss is
0.56-0.62 for r0-r6 and 0.76 for r7. That ranking does not predict the bench: Spearman(total, |x|) = -0.26, and r4 has the
lowest loss (0.558) but the worst bench (x = -0.73). The seeds reach equally good minima of the objective, and those minima differ in
the states the flame actually visits.

**2. Training stopped mid-descent.** Joint-stage values in train.log are the last 256-pair mini-batch of every second epoch, so they are noisy
(for example r4 glob 2.52 at epoch 15). Even so, the state term falls monotonically in all 8 runs from epoch 13 to epoch 20, by -10 to -29 % per epoch over
epochs 15-20, while the cosine learning rate reaches 0. The stage-1B expert losses after 15 epochs vary by up to 20x between seeds
(expert 4: 0.34-7.3). Where each run stops therefore depends on its trajectory.

**3. The partition is identical across seeds, but the router abandons it.** The K-means labels on the 200k pairs agree with ARI 0.988-0.998 between runs,
and the centroids move by at most 0.03 against a median inter-centroid distance of 6.1. The seed effect on K-means is negligible. After joint training,
each router's top-1 expert matches its own K-means label in only 48-54 % of states (ARI 0.19-0.24), against 99.5 % after stage 1A.
Between runs the router top-1 ARI is 0.76-0.88 (median 0.81). The top-2 gate is effectively dense: the median logit margin is 1.2 against tau = 2.5,
84-88 % of training states are blended (u < 1), and the mean second-expert weight is 0.19. On flame states 1200-2400 K the blending
is 85-100 %. Each seed therefore assigns the expert roles differently, and that assignment is not identifiable from the loss.

**4. On reference states the seeds agree, and the dominant error is a bias they share.** On the 200k pairs the one-step HRR bias β per band is
-0.25 (450-600 K), -0.17 (800-1200 K), -0.15 (1200-1400 K), -0.13 (1400-1600 K) and -0.08 (1600-1800 K). The across-run sd of β is only 0.004-0.026.
Averaging the 8 models does not remove it (the run-average model's β is the same). On the ARC22 bench flame the per-band β of the runs differ by about 0.02-0.05 (sd),
and the across-run cv of band-summed HRR is 0.015-0.05.

**5. In closed loop each model's flame leaves the training manifold, and that is where the seeds diverge.** The median distance from a flame state to the nearest training state,
in standardised [T, BoxCox Y] units, is 0.24-0.40 for the ARC22 flame at 1000-2000 K (0.4-0.9x the training self-NN spacing). For the models' own flames it is
0.9-4.9 (2-20x the spacing), and in 2000-2400 K it is 1.6-5.2 against 0.07 for ARC22 (11-35x). The features that carry the distance are trace species (HO2, H2O2, N2O, NO2, HCN, H2), and each seed drifts
along different ones. On these own-flame states the 8 models disagree far more than on ARC22 states: the per-state HRR cv is 0.05-0.11 at 1000-2000 K and 0.70 at 2000-2400 K,
against 0.02-0.05 on the ARC22 flame. The OH/O/CH3 rate cv is 0.4-1.3. Spearman of the own-flame distance (1400-2400 K) with |x| is 0.48 (n = 8, weak).

**Reading.** The seed noise is closed-loop amplification of small one-step differences, not a trap set by too many weights. The seeds fit the
training pairs equally well and share the same one-step bias. Their functions differ by a few % on reference states, mostly because expert roles are
re-assigned under a nearly dense gate. In the flame each model feeds its own output back in, drifts in trace-species space to states 3-20x further
from the data than the ARC22 flame, and there the extrapolations of the 8 models disagree by tens of %. That spread becomes the S_L spread of -0.73 to +0.30. Things that
would attack this directly, none of them run here: a sharper or anchored gate (larger w_anchor or smaller tau), longer or converged joint training, rollout or
consistency losses on own-trajectory states, and coverage of the drift directions in trace species.
