# ANNBENCH S7: NO after the network step (sim1, 15 Dec 2026)

Pre-registration: docs/experiments/LOG.md "ANNBENCH S7" (cd96b3d, before any S7 run). Implementation 6141446,
driver configs/annbench/s7.sh (started 16:23 CET with NOWAIT=1 once only the 4 S6 latent jobs were left, 3436ce0),
cores 8-15, nice 19. S7 done 21:57. Library lib4 (-arc, `noxSubModel on|off`).

- **S7a ("noxsub")**: after every network step, NO NO2 N2O HCN N2 re-integrated with ARC22 (backward Euler, frozen
  midpoint non-N state; mechanisms/arc_gri30_nox22/arc_noxsub.c, numpy twin chemmanifold/noxsub.py), applied to the S4
  ens_resfilm ensemble. C vs numpy parity on 300 test states: identical (0 difference). lib4 with the switch off is
  byte-identical to lib3 in all 28 fields (Case B, 20 steps, 2 ranks; bitcheck.log).
- **S7b ("resfilm_nox")**: resfilm retrained with the MoE NOx loss (--w-nox 10, nox_tmin 1500, nox_eps 0.05), S3
  split and flags, seeds 1000-1003, 1 thread each (169-172 min, all kept epoch 30, val 0.78 / 0.74 / 0.57 / 0.53).

Files: offline_s7a.json/.log, offline_s7b.json/.log, scores_s7b.csv, bench/*.json, gate_*.txt, shadow_*.txt,
score_caseA25_ab_ens_resfilm_noxsub.txt, outletNOxMean_caseB_noxsub_10ms.dat, progress.tsv, walltime.log, bitcheck.log.

## Offline (S3 test pairs with T > 1500 K, 84 720 pairs; q = NO + 30/46 NO2; ratio = sum dq_pred / sum dq_ref)

| Variant | ratio | median per-pair rel. err | 1500-1800 K | 1800-2100 K | > 2100 K |
| --- | --- | --- | --- | --- | --- |
| ens_resfilm alone (baseline) | 0.71 | 0.83 | 1.10 | 0.78 | 0.18 |
| ens_resfilm + noxsub | 1.27 | 0.073 | 0.03 | 1.69 | 1.65 |
| noxsub on the reference end state (upper bound) | 1.63 | 0.032 | 1.02 | 1.99 | 1.52 |
| ens_resfilm_nox alone (S7b) | 1.31 | 0.39 | 1.50 | 1.41 | 0.91 |
| ens_resfilm_nox + noxsub | 1.22 | 0.080 | -0.06 | 1.72 | 1.49 |

By time step (dt bands 1e-6..1e-5 / 1e-5..1e-4 / 1e-4..1e-3 s, 1.5 / 15 / 83 % of the reference total): base 0.88 / 0.66 /
0.72, noxsub 0.19 / 0.80 / 1.37, upper 0.58 / 1.01 / 1.76. Re-integrating the worst upper-bound pairs with full ARC22
reproduces the labels exactly: the error is the frozen-midpoint approximation, on off-manifold high-NO states whose
radical pool relaxes within the step. Cost (ctypes, offline pairs): 442 us/state mean (median 1 substep, 0.6 % at the
50-substep cap, 54 Newton non-convergences in 84 720), vs 125 us/state for the 4-member ensemble.
The baseline ratio (0.71) is far from the 5-9 % S5 CFD shadow number: the test pairs contain many perturbed high-NO
states; reported as pre-registered, predictions unchanged.

S7b offline (scripts/52): nrmse_all 0.781 (S3 ens_resfilm 0.731, +6.8 %), nrmse_NO 0.717 (0.973), dT_hot 1.78 K
(1.40), hrr_med_rel 0.027 (0.022), sk_bias -0.0077, elem_raw 0.015, 121 us/state; 0D ignition test: 6 no-ignition.

## 1D bench (lib4)

S_L (m/s) and error vs ARC22:

| | phi 0.7 | phi 1.0 | phi 1.3 | mean abs | mixing layer Tmax at 1/2/5/10 ms (K) |
| --- | --- | --- | --- | --- | --- |
| ARC22 | 0.1884 | 0.3563 | 0.2157 | - | 2039 / 2046 / 2061 / 2039 |
| S4 ens_resfilm | 0.2122 (+12.6 %) | 0.3151 (-11.6 %) | 0.2113 (-2.1 %) | 8.8 % | 2001 / 2005 / 2016 / 2037 |
| ens_resfilm + noxsub | 0.2137 (+13.5 %) | 0.3080 (-13.6 %) | 0.2001 (-7.2 %) | 11.4 % | 2000 / 2001 / 2014 / 2038 |
| ens_resfilm_nox (S7b) | -0.0505 (not held) | -0.0193 (not held) | -0.0589 (not held) | 120 % | 1779 / 1621 / 1369 / 1170 (extinction) |

NO at the outlet (y = 20 mm, 10 ms; mixing layer: peak NO), mass fraction:

| | phi 0.7 | phi 1.0 | phi 1.3 | mixing layer peak |
| --- | --- | --- | --- | --- |
| ARC22 | 4.81e-6 | 1.00e-4 | 9.24e-5 | 2.01e-4 |
| S4 ens_resfilm | 3.23e-5 (6.7x) | 7.46e-5 (-25 %) | 9.90e-6 (-89 %) | 6.58e-5 (-67 %) |
| ens_resfilm + noxsub | 5.91e-6 (+23 %) | 2.24e-4 (+124 %) | 1.96e-4 (+112 %) | 2.73e-4 (+36 %) |
| ens_resfilm_nox (flames lost) | 3.6e-7 | 3.0e-6 | 8.5e-7 | 4.4e-6 |

Post-flame T of the network is high (phi 1.0: 2254 K vs ARC22 2217 K); thermal NO is very T-sensitive (about +30 %
for +35 K), which with the midpoint-freezing overshoot (offline 1.5-2x above 1800 K) is consistent with the 2x
post-flame NO. The O-atom level was not checked.

## Case B (S7a 10 ms as S5; S7b 2 ms as S4)

| | ens_resfilm + noxsub, 10 ms | S5 ens_resfilm, 10 ms | ens_resfilm_nox, 2 ms |
| --- | --- | --- | --- |
| gate | PASS, max shift 0.70 mm, HRR 1.008 | PASS, 0.65 mm, 1.017 | FAIL, 2.60 mm, HRR 0.145 |
| outlet NO (flux-weighted) 50 -> 60 ms, ARC22 6.77e-5 | 6.77e-5 -> 6.67e-5 (-1.5 %) | 6.78e-5 -> 1.175e-4 (+73 %) | - |
| shadow DI fail / hot NO increment vs DI | 71.7 % / 1.090 | 74.6 % / 0.088 | - |
| wall time (4 ranks) | 2 h 28 min | 2 h 14 min | - |

## Case A 25 ms (FIXWALL, scoreA.py vs caseA_arc22_ctrl_fix_ascii)

| t after 0.3 s | 5 ms | 10 ms | 15 ms | 20 ms | 25 ms |
| --- | --- | --- | --- | --- | --- |
| noxsub hot mean abs dT (K) | 24.7 | 25.5 | 25.4 | 25.7 | 26.0 |
| noxsub HRR / Vhot ratio | 0.928 / 0.977 | 0.927 / 0.973 | 0.933 / 0.970 | 0.942 / 0.970 | 0.949 / 0.965 |
| noxsub hot NO ratio | 1.141 | 1.266 | 1.328 | 1.366 | 1.389 |
| S5 ens_resfilm hot abs dT (K) / hot NO ratio | 25.3 / 0.922 | 25.9 / 0.861 | 25.8 / 0.810 | 26.0 / 0.768 | 26.3 / 0.734 |

noxsub: NO max 516 ppm at 25 ms (ARC22 253), NO2 max 32 ppm (43); Tmax 2144 K (2111); shadow DI 35.5 % fail (S5 41.3 %),
hot NO increment vs DI 0.672 (S5 0.053). Wall 2 h 11 min on 8 ranks (S5 2 h 37 min, under different machine load,
so not a cost measure).

## Verdicts

| ID | Result | Verdict |
| --- | --- | --- |
| NS-a (primary) | test-pair hot NO ratio 1.27 (predicted 0.8-1.25; refuted outside 0.5-2) | **not supported, not refuted** (inconclusive) |
| NS-b (reported) | upper bound 1.63, baseline 0.71 | - |
| NS-c | Case B 10 ms outlet NO -1.5 % (within +-20 %); shift 0.70 vs 0.65 mm (change 0.05 <= 0.1), HRR 1.008 vs 1.017 (change 0.009 <= 0.02) | **supported** |
| NS-d | Case A hot NO ratio 1.389 at 25 ms (predicted 0.8-1.25; refuted < 0.6 or > 1.6), rising 1.14 -> 1.39 but flattening; hot abs dT 26.0 vs 26.3 K (within 2 K) | **not supported, not refuted** (inconclusive) |
| NS-e (reported) | offline 442 us/state (ensemble 125); Case B leg wall +10 %; 20-step Case B check +28 % solver time | - |
| WN-a | ens_resfilm_nox hot NO ratio 1.31 (>= 0.5) | **supported** |
| WN-b | nrmse_all +6.8 % (between 5 and 10 %); bench mean abs S_L error 120 % (> 15 %) | **refuted** |
| WN-c | Case B 2 ms: 2.60 mm, HRR 0.145 | **refuted** |

## Reading

The physics sub-model is the first NO treatment in this project that moves NO the right way in the flow without
touching the flame: Case B outlet NO goes from +73 % to -1.5 % with front and HRR unchanged, and the Case A hot-zone NO
ratio no longer decays (0.73 -> 1.39 at 25 ms) while the temperature error stays at 26 K. It overshoots in the hot
post-flame zone (1D bench phi 1.0 / 1.3 about 2x, Case A 1.4x, NO max 2x): the frozen-midpoint approximation
overshoots by itself (offline upper bound 1.5-2x above 1800 K), and the network's post-flame T is 30-35 K high.
Natural next steps: integrate the N subset with the radical pool interpolated across the step (or a time-averaged
pool), and test whether the T bias alone explains the bench overshoot (noxsub on the ARC22 bench fields).
The NOx loss inside the network (S7b) learns NO offline (median error 0.39) but loses every flame, as in COVLOOP
history; it is not a usable route.
