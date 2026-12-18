# E12: stronger chained-step (rollout) training

Pre-registered in docs/experiments/LOG.md, section "E12 stronger chained-step (rollout) training" (f5651b5).
Frozen recipe: configs/e12/recipe.sh. Run on sim1 from 17 Dec 2026.

## Timing smoke and the choice of RE (rule written before the smoke finished)

- Smoke: 1 joint epoch of d0 at RE = 5 (otherwise the recipe: seed 1000, 3 threads, cores 4-6), output
  /home/ubuntu/runs/e12/smoke (discarded). With --epochs-joint 1 the rollout loss is on from joint epoch 1.
- Reference "E2f joint epoch": E2f c0 (/home/ubuntu/runs/e2f/models/c0/train.log), whole stage 2 averaged:
  09:53:30 (end of stage 1B) -> 16:29:55 (epoch 60/60) = 396.4 min / 60 = **6.61 min per joint epoch**
  (epoch 1 without the rollout loss 3.9 min; epochs 7-60 with it 6.92 min).
- Rule: RE = 10 if the smoke's joint epoch takes more than 3 x 6.61 = 19.8 min, else RE = 5.
- **Result:** the smoke's joint epoch ran 07:51:52 -> 08:07:38 CET = **15.8 min = 2.39 x** the E2f reference
  (2.28 x the rollout-on E2f epochs), below 3 x, so **RE = 5** (/home/ubuntu/runs/e12/RE). The smoke finished on its own
  (export and selftest done, rc 0 at 08:07:42) and is not used further (kept in runs/e12/smoke). Expected training time per run: 24 min stage 1 + 60 x 15.8 min,
  about 16.5 h (E2f 7 h).

## Training run

- Driver openfoam/e12/run_e12.sh started 08:07:48 CET (unit e12-driver; driver pid 3448174 in runs/e12/driver.pid),
  guard openfoam/e11/cpuguard.py --keep none (unit e12-guard). Start-up slip: the first guard was given the
  `bash -c` wrapper pid, so it saw one unit and pinned all four trainings to cores 0-3 for about 15 s (08:08:51-08:09:06);
  I re-pinned them to 0-3 / 4-7 / 8-11 / 12-15 and restarted the guard on the real driver pid. From 08:10:06 each
  training sits alone in its block. Cost: about 1.5 min of stage 1A, no effect on the recipe.

- Trainings ended 22:50-23:51 CET (14.7-15.7 h each). The guard paused single units 7 times for a minute or two when
  other jobs started (e12.walltime). No selftest file needed a retry. Singles 23:52-00:09, ensemble legs 00:09-01:50
  (driver done 01:50:27, 18 Dec). Scoring was delayed to 23:00 CET 18 Dec by a pause on my side; nothing ran in between.

## Results (x = S_L / 0.356314 - 1)

| run | x (E12) | x (E2f c_i) | own-flame dNN 1400-2400 K (E12 / c_i) | Case B 2 ms shift, HRR (E12 / c_i) |
|---|---|---|---|---|
| 0 | -0.148 | +0.060 | 1.79 / 3.23 | 0.20 mm, 0.937 / 0.40 mm, 0.989 |
| 1 | -0.323 | -0.279 | 2.47 / 3.95 | 0.60 mm, 0.760 / 0.70 mm, 0.653 |
| 2 | -0.240 | -0.028 | 2.06 / 2.75 | 0.35 mm, 0.831 / 0.30 mm, 1.145 |
| 3 | -0.153 | -0.078 | 1.45 / 1.41 | 0.15 mm, 0.985 / 0.25 mm, 0.982 |
| ensemble | -0.176 | -0.045 | 0.97 / 2.33 | - |

Offline losses (scripts/52, e12_offline.csv; mean over the 4 runs, E12 / E2f):

| loss | E12 | E2f | ratio |
|---|---|---|---|
| one-step feature MSE, held out (general/pairs.npz) | 0.312 | 0.401 | 0.78 |
| one-step abs(dT), K | 12.9 | 15.2 | 0.85 |
| 24-step rollout, training segments | 0.236 | 0.828 | 0.28 |
| 24-step rollout, held-out long segments | 0.319 | 0.923 | 0.35 |
| 24-step rollout, held-out ignition segments | 0.290 | 0.659 | 0.44 |
| 200-step rollout, held-out long segments | 0.373 | 1.541 | 0.24 |

Ensemble legs (e12_caseA.csv, e12_caseB.csv): Case A hot abs(dT) 21.7 K at 25 ms, Vhot 0.944 (E9 32.8 K, 0.910;
M8 24.8 K, 0.947). Case B front drifts steadily downstream to +0.65 mm at 10 ms, HRR 0.90-0.99 (E9 0.05 mm).

## Verdicts

| Prediction | Result | Threshold |
|---|---|---|
| E12-a | inconclusive: 21.7 K, slope 0.22 K/ms, Vhot min 0.944 | supported <= 20 K, < 0.2 K/ms, >= 0.95; refuted >= 32.8 K or < 0.91 |
| E12-b | **refuted**: 0.65 mm at 10 ms | refuted > 0.55 mm |
| E12-c | inconclusive: x -0.176 | supported <= 0.10, refuted > 0.20 |
| E12-d | supported: sd x 0.083 | supported <= 0.10, refuted >= 0.144 |

## Reading

- The stronger chained-step loss did what it targets offline: rollout losses fell 3-4x, on held-out segments as
  well, and one-step accuracy improved too (0.78x) instead of paying for it (the H14 cost did not appear).
- In the CFD the gain shows up only partly. Case A is the best ensemble so far (21.7 K, Vhot 0.944), and every own
  flame sits closer to the training data (ensemble dNN 0.97 vs 2.33). But all four runs give a slow flame (x -0.15 to
  -0.32), so the ensemble's Case B front drifts downstream (0.65 mm) where E2f held at 0.05 mm. The single-run
  scatter shrank (sd 0.083) because the runs share this slow bias, not because they got closer to S_L.
- NO is worse on the legs' own fields (Case B 0.21x, Case A source of the wrong sign), consistent with the rollout
  loss weighting major species and T (the feature MSE) and not the NOx trace species.

Files: e12_models.csv, e12_offline.csv, e12_caseA.csv, e12_caseB.csv, e12_metrics.json, e12_verdicts.csv,
make_d0123.log, offline_*.log, e12.walltime, progress.tsv. Models stay in /home/ubuntu/runs/e12/models/d0-3.
