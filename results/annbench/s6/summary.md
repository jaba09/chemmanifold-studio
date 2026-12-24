# ANNBENCH S6: element conservation built into the network (sim1, 15 Dec 2026)

Pre-registration: docs/experiments/LOG.md "ANNBENCH S6" (2f78574). Driver configs/annbench/s6.sh, run as
`s6.sh 8 2` (8 jobs x 2 threads; machine otherwise idle at start), start 12:40 CET, training end 18:07, S6 done 20:17.
Plug-in lib3 (2f78574, -arc). Smoke parity before the run: |A P| 7e-16, C vs PyTorch max |dY| 1.8e-16.
Every member logged "element head on: |A P| max 4.33e-16". Export parity (scripts/53): max |dY| <= 1.2e-15 for all
8 members. Files here: scores_s6.csv, progress.tsv, walltime.log, bench/*.json (1D bench summaries), gate_*.txt.

Training: resfilm_eh members 30/30 epochs (kept epoch 30, val 0.58 / 0.51 / 0.35 / 0.30, 133-136 min).
latent_eh members 30/30 epochs (5.5 h). Two latent members (s1002, s1003) had large train-loss spikes in
epochs 2-9 (up to 4.6e11; val unaffected, best-val epoch kept); S3's latent runs had none.

## Offline (S3 test pairs, scripts/52)

| Ensemble | nrmse_all | nrmse_NO | dT_hot (K) | hrr_med_rel | sk_bias | elem_raw | us/state | 0D ign. tau err / no ign. / spurious |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ens_latent_eh | 0.687 | 0.843 | 1.43 | 0.045 | -0.0037 | 5.1e-13 | 395 | 5.2 % / 5 / 0 |
| ens_resfilm_eh | 0.728 | 0.978 | 1.15 | 0.020 | -0.0117 | 5.3e-15 | 129 | 384 % / 5 / 0 |
| S3 ens_latent | 0.579 | 1.074 | 1.25 | 0.045 | +0.0036 | 0.035 | 310 | 44 % / 0 / 2 |
| S3 ens_resfilm | 0.731 | 0.973 | 1.40 | 0.022 | -0.0098 | 0.014 | 125 | - / 6 / 0 |

## 1D bench (lib3; S_L error vs ARC22 on the same mesh)

| Ensemble | phi 0.7 | phi 1.0 | phi 1.3 | mean abs S_L err |
| --- | --- | --- | --- | --- |
| ARC22 | 0.1884 | 0.3563 | 0.2157 | - |
| S6 ens_latent_eh | 0.2279 (+21.0 %) | 0.3989 (+11.9 %) | 0.2182 (+1.1 %) | 11.3 % |
| S4 ens_latent | -0.0898 (not held) | 0.0557 (-84.4 %) | -0.0835 (not held) | 124 % |
| S6 ens_resfilm_eh | 0.2026 (+7.6 %) | 0.3191 (-10.5 %) | 0.2103 (-2.5 %) | 6.8 % |
| S4 ens_resfilm | 0.2122 (+12.6 %) | 0.3151 (-11.6 %) | 0.2113 (-2.1 %) | 8.8 % |

Mixing layer, Tmax (K) / integrated HRR at 1 / 2 / 5 / 10 ms:

| | 1 ms | 2 ms | 5 ms | 10 ms |
| --- | --- | --- | --- | --- |
| ARC22 | 2039 / 1.96e5 | 2046 / 1.83e5 | 2061 / 2.44e5 | 2039 / 1.15e5 |
| S6 ens_latent_eh | 1997 / 1.77e5 | 1990 / 1.29e5 | 1992 / 1.33e5 | 2006 / 9.39e4 |
| S4 ens_latent | 1767 / -1.5e3 | 1601 / 447 | 1355 / 375 | 1171 / 478 (extinction) |
| S6 ens_resfilm_eh | 2014 / 1.87e5 | 2026 / 1.74e5 | 2050 / 1.26e5 | 2071 / 9.84e4 |
| S4 ens_resfilm | 2001 / 1.90e5 | 2005 / 1.70e5 | 2016 / 1.36e5 | 2037 / 1.28e5 |

## Case B 2 ms (leg_gate.py; fail = front shift > 1 mm or HRR ratio < 0.5)

| Ensemble | max front shift | HRR ratio at 2 ms | gate |
| --- | --- | --- | --- |
| S6 ens_latent_eh | 0.15 mm | 0.956 | PASS |
| S6 ens_resfilm_eh | 0.20 mm | 0.903 | PASS |
| S4 ens_latent | 2.10 mm | 0.288 | FAIL |
| S4 ens_resfilm | 0.30 mm | 0.921 | PASS |

## Verdicts

| ID | Result | Verdict |
| --- | --- | --- |
| EH-a (primary) | all 3 premixed flames held, phi 1.0 S_L err +11.9 % (<= 20 %), mixing layer Tmax 2006 K at 10 ms (>= 1800 K) | **supported** |
| EH-b | Case B 2 ms: shift 0.15 mm, HRR 0.956 | **supported** |
| EH-c (control) | resfilm_eh mean abs S_L err 6.8 % (<= 11.7 %), Case B passes (0.20 mm, 0.903) | **supported** |
| EH-d | nrmse_all latent_eh 0.687 vs 0.579 (+18.6 %, > 15 %); resfilm_eh 0.728 vs 0.731 (-0.4 %) | **refuted** for latent (holds for resfilm) |
| EH-e (reported) | elem_raw 5e-13 (latent_eh), 5e-15 (resfilm_eh), vs 0.035 / 0.014 in S3 | - |

## Reading

Building exact element conservation into the network output turns the latent ODE from the worst flow model of the
benchmark (every flame lost in S4) into one that holds every bench flame and passes Case B 2 ms with the smallest
front shift of all ANN ensembles so far (0.15 mm). Hypothesis 1 of paper 10 (the latent ODE's raw increments violate
element conservation, and the post-step projection then distorts every step) is supported. The constraint costs the
latent ODE 19 % offline increment error, yet it is far better in the flow: offline accuracy and flow behaviour
diverge again. For ResNet-FiLM the head is neutral offline and slightly better in the flow (mean S_L error 6.8 vs
8.8 %, Case B shift 0.20 vs 0.30 mm). Not yet tested: long legs (Case B 10 ms, Case A 25 ms) of the eh ensembles.
