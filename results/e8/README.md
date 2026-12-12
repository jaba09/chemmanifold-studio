# E8: physics coverage of the own-flame drift directions

Pre-registered in docs/experiments/LOG.md, section "E8" (bf00c44). Run on sim1 on 12 Dec 2026, 04:55-13:00 CET.

## What ran
- **Exploration.** scripts/45_e8_explore.py took 4:57-05:27 (32 min) on 14 processes.
  - Starting states: 5,358 cells at 600-2400 K from the own bench flames (premixed, phi 1.0, t = 0.01 s) of E2 r0..r7 and E2f c0..c3. These were starting states only (starts.npz, excluded) and were never used as pairs.
  - Trajectories: 48,222 ARC22 0D trajectories (3 repeats x 3 families), none failed.
  - Pairs: 100,000 per family, ARC22-labelled at 2 dt each, log-uniform in 1e-6 to 1e-3 s. There were 0 label failures. The file is /home/ubuntu/runs/e8/pairs_e8.npz (sha256 in configs/e8/pairs_e8.sha256); see explore_summary.json.
  - Pairs per T band (300-450 ... 2000-2400 K):

| Family | 300-450 | 450-600 | 600-800 | 800-1000 | 1000-1200 | 1200-1400 | 1400-1600 | 1600-1800 | 1800-2000 | 2000-2400 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| X1 | 0 | 0 | 4,900 | 3,407 | 2,798 | 2,198 | 2,564 | 4,359 | 13,374 | 66,400 |
| X2 | 532 | 1,021 | 4,291 | 3,238 | 2,586 | 2,449 | 3,007 | 6,811 | 20,931 | 55,134 |
| X3 | 10,023 | 9,992 | 10,005 | 10,001 | 9,997 | 9,984 | 10,020 | 9,986 | 9,988 | 10,004 |

  - **Deviation:** X1 and X2 are NOT band-balanced. Every available mid-band state was taken by water-filling, but ARC22 trajectories from flame states burn out within microseconds, so the pool sits mostly at 2000-2400 K. X3 is balanced.
- **Training.** The recipe is configs/e8/recipe.sh (3c80019, committed before training): the E2f recipe with only the data changed (`--drop 300000 --drop-seed 0 --add pairs_e8.npz`, total 2,184,110 pairs). It produced e0..e3 (seeds 1000-1003), 6.9-7.1 h each, run in parallel at 05:28-12:33.
- **Evaluation.** As E2f:
  - bench (openfoam/e2f/run_bench_keep.sh);
  - 2 ms Case B leg (openfoam/e8/run_leg_e8.sh = E2f leg) + leg_gate;
  - ensemble e0123 (blend mean);
  - scripts/46_e8_score.py, which writes e8_models.csv, e8_bands.csv, e8_metrics.json and e8_verdicts.csv.

## Results (x = S_L / 0.356314 - 1)

| run | x (E8) | x (E2f c_i) | own-flame dNN 1400-2400 K (E8 / c_i) | Case B 2 ms shift, HRR |
|---|---|---|---|---|
| 0 | -0.118 | +0.060 | 2.47 / 3.23 | 0.50 mm, 0.750 |
| 1 | -0.755 | -0.279 | 2.58 / 3.95 | 0.15 mm, 0.964 |
| 2 | -0.176 | -0.028 | 3.07 / 2.75 | 0.60 mm, 0.668 |
| 3 | -0.114 | -0.078 | 4.87 / 1.41 | 1.05 mm, 1.032 (FAIL) |
| ensemble | -0.026 | -0.045 | 2.13 / 2.33 | 0.30 mm, 0.854 |

- **e1's flame is too slow.** Its front drifts downstream at +0.28 m/s over 5-10 ms.
- **Band HRR bias on the ARC22 bench flame (e8_bands.csv).** In 1800-2000 K, every e_i runs +7 to +14 % hot, against +1.5 to +5.5 % for c_i. In 1400-1600 K, the E8 runs are closer to zero than c_i.
- **Spearman(dNN, |x|).** Over r0..r7, c0..c3 and e0..e3 (n = 16) it is 0.29, with p = 0.27.

## Verdicts
All four predictions are refuted, and E8-e is reported.

| Prediction | Result | Threshold |
| --- | --- | --- |
| E8-a | mean own-flame dNN 3.25 | refuted at >= 2.27 (E2f 2.84) |
| E8-b | sd x 0.311 | refuted at >= 0.144 |
| E8-c | mean abs x 0.290 | refuted at >= 0.15 |
| E8-d | 1800-2000 K band 5.0-12.1 pp worse than the paired c_i in all 4 runs | refuted at > 4 pp in >= 2 runs |

The only gain is the ensemble's |x|, which is 0.026 against E2f's 0.045.

## Caveat
dNN for the e_i uses their own training set as the reference (E2f used D6), as the LOG specifies.
