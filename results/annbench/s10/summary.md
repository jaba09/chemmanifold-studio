# ANNBENCH S10: converged, effort-matched training (sim1, 17-22 Dec 2026)

Pre-registration: docs/experiments/LOG.md "ANNBENCH S10" (18e7dde, 17 Dec 15:38 CET) and "amendment 1" (fea6c34,
19 Dec, before any converged member, score or flow run). Javier chose the "Full plan" (17 Dec) and option A of the
amendment (19 Dec). Drivers: configs/annbench/s10.sh (sweep, converged training, scores), s10_early_gate.sh /
s10_gate_one.sh (flow gate, same functions as s10.sh), s10_long.sh (long legs). Data: /home/ubuntu/runs/annbench/s10.
Files here: chosen.json / chosen_amended.json / select.txt (sweep), members_table.md, scores_s10.csv, bench/*.json,
gate_caseB_2ms_*.txt, long/ (Case B 10 ms and Case A 25 ms: gates, scores, shadow, outlet NO), progress.tsv,
walltime.log, bitcheck_lib5.log. latent_eh long legs are still running; they will be added as an addendum.

## 1. What was run, and deviations

- **Sweep** (18 Dec 01:55-19:57): 5 families x lr {3e-4, 1e-3, 3e-3} x width {1, 2}, seed 1000, 20 epochs, all 30 runs
  completed. The selection script first crashed on the negative hetero NLL loss (tie band 0.5 % of vmin); fixed to
  0.5 % of |vmin| (a6a2841), rule otherwise unchanged; first choice committed b61eb90.
- **Amendment 1** (19 Dec): the lr 3e-3 sweep winners (latent, node, hetero) diverged over 75 epochs (training loss to
  1e+300, validation NaN; they had been unstable in the sweep as well and only recovered because the 20-epoch cosine
  schedule annealed). Before any converged member finished, any score or flow run, the rule was changed (Javier, option
  A): lr 1e-3 for every family, width from the sweep at lr 1e-3 (latent 2x, resfilm 2x, node 1x, deeponet 2x, hetero
  1x; eh variants follow), a divergence guard (reload best checkpoint, reset optimiser, halve lr when the epoch's
  validation loss is non-finite or > 10x best), plateau rule ignoring non-finite epochs. Aborted members kept in
  s10/models_aborted_lr3e-3, not used.
- **Converged training** (19 Dec 07:03 - 21 Dec 11:03): 28 members, 8 jobs x 2 threads, nice 19, no failures.
- **Stopping: mostly the effort cap, not convergence.** Per member (members_table.md): deeponet, hetero, resfilm,
  resfilm_eh: all 16 ran the full 75 epochs (75-epoch cap, best epoch = 75, still improving). latent: all 4 hit the
  20 h cap at epoch 54 (kept 45-54). latent_eh: 3 at the 20 h cap, 1 plateau (s1001, epoch 49). node: 2 plateau
  (s1000, s1002), 2 at the 20 h cap. So "converged" in the paper should read "trained to a matched effort cap" (75
  epochs or 20 h per member). Divergence-guard events: 0 for deeponet, hetero, resfilm, resfilm_eh; 1-7 per member for
  latent, latent_eh and node.
- **C core additions** (a332285): the plug-in's C core only had the latent ODE, ResNet-FiLM and MoE archs, so the
  pre-registered flow gate for deeponet and hetero (and node) could not run. I added bench_hetero (MLP, mean head),
  bench_deeponet (branch MLP x trunk MLP) and bench_node (MLP field, RK4). C vs PyTorch single-step parity (295 cases):
  max |dY| 7.8e-17 (hetero), 5.6e-17 (deeponet), 6.7e-16 (node); max |dT| ~2e-6 K. Re-exports of existing resfilm /
  latent_eh members are byte-identical; the rebuilt plug-in gives byte-identical Case B fields (56 field files, 2 ranks,
  bitcheck_lib5.log); it replaced lib3/libuserChemStep.so (original kept as .orig_2f78574) so every S10 leg uses one
  library. (The S4 flow set had only three ensembles for this reason.)
- **Latent mixing layer aborted:** the converged latent ODE's mixing-layer bench broke down numerically (T clipped at
  the solver's 200 K floor, time step 7e-15 s, 0.32 ms reached after 8 h). I stopped it and count it as flame not held.
- **Gate collision:** the main driver and my early-gate script both started the latent Case B 2 ms leg (same case dir).
  I stopped both, kept the partial leg as legs/aborted_caseB_ab_ens_latent_s10_2ms_*, and reran the latent, hetero and
  resfilm_eh gates with s10_gate_one.sh (same functions and library). No finished result was affected.
- **node** is offline rank 5 of 7, so (pre-registered) it gets no flow gate; flow set = 6 converged ensembles + S3 MoE
  (n = 7; MoE flow results from S4, not retrained).

## 2. Offline (S3 test pairs, 4-member ensembles; scripts/52)

| Ensemble | width | mean rank (flow set) | nrmse_all | S3 nrmse | nrmse_NO | dT_hot (K) | hrr_med | s_k bias | us/state | 0D ign. err / no ign. |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| resfilm_eh | 2 | 1.75 | 0.692 | - | 0.955 | 1.01 | 0.0145 | -0.0055 | 348 | - / 6 |
| resfilm | 2 | 2.25 | 0.672 | 0.731 | 0.939 | 1.14 | 0.0156 | -0.0064 | 345 | - / 6 |
| latent | 2 | 3.50 | 1.508 | 0.579 | 1.058 | 1.19 | 0.0403 | +0.0017 | 916 | - / 6 |
| hetero | 1 | 4.50 | 0.733 | 0.796 | 0.887 | 0.96 | 0.0459 | -0.0212 | 85 | 292 % / 2 |
| deeponet | 2 | 4.75 | 0.719 | 0.807 | 0.824 | 2.22 | 0.0446 | -0.0137 | 256 | - / 6 |
| latent_eh | 2 | 5.00 | 202 | - | 0.894 | 1.46 | 0.0433 | -0.0102 | 1062 | 97 % / 4 |
| MoE (S3) | - | 6.25 | 1.277 | - | 1.992 | 2.60 | 0.0630 | -0.0198 | 290 | |
| node (not in flow set) | 1 | (4.75 of 7 S10) | 2.070 | 0.720 | 0.981 | 1.18 | 0.0550 | -0.0032 | 855 | 204 % / 0 |

nrmse_all of latent, node and latent_eh is dominated by a few outlier members on a few test pairs (latent_eh s1003:
808, s1002: 6.0; node s1003: 6.3; latent s1002: 4.5; the other members 0.6-0.85); dT_hot and hrr_med stay normal.
Cost: us/state measured while training jobs were running (about 15-20 % high in absolute terms, as in the S3 timing
check); per member: resfilm/resfilm_eh 2x ~90, deeponet 2x ~66, hetero ~21, latent/latent_eh 2x ~270, node ~230.
The 2x widths raise the cost 2.5-3x over S3 (S3: resfilm 125, deeponet 100, latent 310 per 4-member ensemble).

## 3. Flow gate (bench: S_L error vs ARC22 on the same mesh; Case B 2 ms, lib3 = S10 build)

| Flow rank | Ensemble | phi 0.7 | phi 1.0 | phi 1.3 | mean | mixing layer Tmax 1/2/5/10 ms (K) | Case B 2 ms shift / final HRR | offline rank |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | deeponet | +2.3 % | -0.3 % | +12.3 % | 5.0 % | 2046 / 2058 / 2089 / 2118 | 0.05 mm / 1.070 | 4.75 |
| 2 | resfilm_eh | +0.9 % | -5.2 % | +10.0 % | 5.4 % | 2050 / 2065 / 2089 / 2115 | 0.10 mm / 0.728 (*) | 1.75 |
| 3 | latent_eh | +3.9 % | -2.3 % | -44.3 % | 16.8 % | 2019 / 2026 / 2033 / 2012 | 0.10 mm / 0.864 | 5.00 |
| 4 | resfilm | -0.8 % | -10.7 % | -3.8 % | 5.1 % | 2047 / 2039 / 2059 / 2075 | 0.25 mm / 0.935 | 2.25 |
| 5 | MoE (S4) | -9.5 % | -12.9 % | +9.7 % | 10.7 % | - / - / - / 2103 | 0.25 mm / 0.858 | 6.25 |
| 6 | latent | not held | not held | not held | - | breakdown at 0.32 ms | 1.35 mm / 0.299 (fail) | 3.50 |
| 7 | hetero | -23.0 % | -57.4 % | -42.0 % | 40.8 % | 2083 / 2104 / 2158 / 2208 | 1.40 mm / 0.492 (fail) | 4.50 |

ARC22: S_L 0.1884 / 0.3563 / 0.2157 m/s; mixing layer 2039 / 2046 / 2061 / 2039 K. (*) **HRR threshold**: leg_gate.py
(and the plan doc) pass a leg only with final HRR 0.8-1.25, so it prints FAIL for resfilm_eh (final 0.728, front shift
0.10 mm). The pre-registered flow-rank rule counts a leg as failing only for shift > 1 mm or HRR < 0.5 (or a lost bench
flame), so resfilm_eh ranks as passing. With the stricter 0.8 rule resfilm_eh would rank 5th (first of the failing
legs, ordered by shift) and Spearman rho would be -0.36 (two-sided p = 0.43) instead of 0.07; CV-a is supported under
both.

## 4. Long legs, top 3 by flow rank (Case B 10 ms 4 ranks, Case A 25 ms 8 ranks FIXWALL; as S5/S8)

Case B 10 ms:

| | deeponet | resfilm_eh | S5 resfilm | S8 latent_eh (S6) | ablation7 D6 MoE |
| --- | --- | --- | --- | --- | --- |
| gate | PASS, 0.10 mm, HRR 1.002 | PASS, 0.25 mm, HRR 0.961 | 0.65 mm, 1.017 | 0.15 mm, 0.938 | 0.25 mm, 0.98-1.02 |
| shift 51/52/54/56/58/60 ms (mm) | 0.05/0.05/0.10/0.10/0.10/0.10 | 0.05/0.10/0.15/0.20/0.20/0.25 | | | |
| HRR range over the leg | 1.00-1.08 | 0.67-1.02 | | 0.92-1.03 | |
| outlet NO 60 ms (ARC22 6.77e-5) | 2.63e-4 (3.9x) | 1.40e-4 (2.1x) | +73 % | +0.4 % | |
| shadow fail / hot NO increment vs DI | 84.6 % / 0.19 | 56.8 % / 0.36 | 74.6 % / 0.088 | 76.7 % / 0.060 | |
| wall (4 ranks) | 12 h 17 min | 11 h 43 min | 2 h 14 min | 4 h 38 min | |

Case A 25 ms (scoreA.py vs ARC22 control; 5 / 10 / 15 / 20 / 25 ms):

| | hot mean abs dT (K) | HRR ratio | Vhot ratio | hot NO ratio |
| --- | --- | --- | --- | --- |
| deeponet | 12.5 / 11.4 / 10.9 / 11.3 / 12.8 | 0.967 / 1.006 / 1.014 / 1.009 / 1.013 | 0.988 / 0.986 / 0.991 / 0.996 / 0.997 | 0.98 / 0.99 / 1.00 / 1.03 / 1.07 |
| resfilm_eh | 18.5 / 16.8 / 15.9 / 15.6 / 15.4 | 0.946 / 0.944 / 0.955 / 0.960 / 0.965 | 0.986 / 0.993 / 0.995 / 1.002 / 1.001 | 0.97 / 0.97 / 0.97 / 0.97 / 0.96 |
| S5 resfilm | 25.3 / 25.9 / 25.8 / 26.0 / 26.3 | 0.93-0.95 | 0.97 | 0.92 -> 0.73 |
| S8 resfilm_eh (S6) | 25.6 -> 33.0 | 0.64-0.72 | 0.97 | 0.91 -> 0.59 |
| S8 latent_eh (S6) | 40.8 -> 96.3 | 0.87 | 0.93 -> 0.81 | 0.97 -> 1.66 |
| ablation7 D6 MoE | ~12 | | | 0.75 -> 0.49 |

deeponet: Tmax 2134-2140 K (ARC22 2111), flame base 1.395 mm (1.644 mm at 5-10 ms), OH max 0.0030 (ARC22 0.0035), NO
max 321 ppm at 25 ms (ARC22 253), shadow 46.8 % fail, hot NO increment vs DI -0.002; wall 8 h 42 min. resfilm_eh: Tmax
2134-2142 K, base 1.395 mm, OH max 0.0027, NO2 max rising to 71 ppm (ARC22 43), shadow 44.5 % fail, hot NO increment
0.034; wall 6 h 11 min. Neither network forms NO (hot NO increment 0.0-0.4 of DI): their Case A NO ratios near 1 are
carried NO, and Case B outlet NO grows 2-4x.

## 5. Verdicts

| ID | Result | Verdict |
| --- | --- | --- |
| CV-a (primary) | Spearman rho(offline mean rank, flow rank) = 0.071 over n = 7 (two-sided p = 0.88); < 0.5 (refuted at >= 0.714); -0.36 under the 0.8 HRR rule | **supported** |
| CV-b | converged latent: mixing layer breaks down (flame not held), Case B 2 ms shift 1.35 mm, all premixed flames lost | **supported** |
| CV-c | converged resfilm Case B 2 ms: 0.25 mm, HRR 0.935 | **supported** |
| CV-d | nrmse falls >= 10 % for 1 of 5 (deeponet -10.9 %; resfilm -8.0 %, hetero -7.9 %, latent +160 %, node +187 %) | **refuted** |
| CV-e | mean abs S_L error at phi 1.0 over the flow-set ensembles holding that flame: 15.2 % (14.8 % with the MoE); median 5.2 % | **refuted** (> 12 %) |
| CV-f | order converged resfilm < S3 MoE (tie at 0.25 mm, broken by bench error 5.1 vs 10.7 %) < converged latent; S4 had MoE < resfilm < latent | **refuted** (rests on a tie-break) |

## 6. Reading

Matched-effort training does not make offline rank predictive: the two best offline ensembles (resfilm_eh, resfilm)
are flow ranks 2 and 4, the flow best (deeponet) is 5th of 7 offline, and the offline-mid hetero fails the flow. The
"under-trained" objection does not explain the S3/S4 reversal. Longer training lowered the typical member's offline
error by 8-11 % in three families but produced a few catastrophic outlier members in the ODE families (latent, node,
latent_eh), which an nrmse mean exposes and the flow-relevant metrics do not. In the flow, training effort mattered
for the families that already held flames: converged deeponet is the best network of the project in both long legs
(Case B 0.10 mm with HRR 1.00 over 10 ms; Case A 11-13 K flat over 25 ms, on par with the COVLOOP D6 MoE ensemble),
and converged resfilm_eh improved from 33 K (S8) to 15 K in Case A. NO remains untreated by every network (outlet NO
2-4x ARC22 in Case B); the S7 NOx sub-model is the obvious addition for the best ensemble.

## Addendum (22 Dec 19:50): latent_eh long legs

| | Case B 10 ms (01:02-15:04, 14 h 2 min, 4 ranks) | Case A 25 ms (10:48-19:50, 9 h 2 min, 8 ranks) |
| --- | --- | --- |
| converged latent_eh | PASS (gate), max shift 0.60 mm, final HRR 0.877 (0.83-1.09); shift 51/52/54/56/58/60 ms 0.10/0.10/0.20/0.35/0.50/0.60 mm (still growing) | hot abs dT 36.5 / 51.9 / 66.2 / 80.5 / 95.7 K; HRR 0.887 / 0.886 / 0.887 / 0.884 / 0.840; Vhot 0.950 / 0.904 / 0.876 / 0.854 / 0.831; hot NO 0.81 / 0.61 / 0.49 / 0.47 / 0.54 |
| S8 latent_eh (S6, 30 epochs) | 0.15 mm flat, HRR 0.92-1.03 | 40.8 -> 96.3 K, Vhot 0.81, NO 0.97 -> 1.66 |

latent_eh Case B: outlet NO 6.80e-5 at 60 ms (ARC22 6.77e-5, carried; hot NO increment vs DI 0.007), shadow 83.3 % fail.
Case A: Tmax falls 2125 -> 2039 K (ARC22 2111), OH max 0.0032 -> 0.0018 and moves upstream (15.6 -> 5.1 mm), NO2 max
rises to 156 ppm (ARC22 43); shadow 47.9 % fail, hot NO increment -0.016.

Reading: the longer training did not help the element-head latent ODE in the long legs. Its Case B front drifts
(0.60 mm at 10 ms and growing, vs 0.15 mm flat for the 30-epoch S6 ensemble) and its Case A error grows at the same rate
as in S8 (96 K at 25 ms), with the radical pool collapsing (OH -48 %). Among the three long-leg ensembles the order is
deeponet (Case B 0.10 mm, Case A 11-13 K flat) > resfilm_eh (0.25 mm, 15-18 K) > latent_eh (0.60 mm, 36 -> 96 K). The
flow-rank gate (Case B 2 ms) ordered them the same way, but it did not see the latent_eh drift, which starts after 3 ms.
