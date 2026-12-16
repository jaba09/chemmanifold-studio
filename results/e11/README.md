# E11: mixed MoE + ResNet-FiLM ensemble (16 Dec 2026)

Pre-registration: docs/experiments/LOG.md, section "E11 mixed-architecture ensemble" (437d36e). Scorer:
`scripts/51_e11_score.py`. Driver: `openfoam/e11/run_e11.sh` (a copy of run_e9.sh with only the model and the lib
changed), plus `openfoam/e11/rerun_caseB.sh` (see the run notes).

The two ensembles are equal-weight blend means. Member 0 is an E2f member, so T is solved with the same NASA tables as
in E9.
- **M4a** = E2f c0, c1 + ANNBENCH S3 ResNet-FiLM seeds 1000, 1001 (primary).
- **M4b** = E2f c2, c3 + ResNet-FiLM seeds 1002, 1003 (replicate).

## Verdicts

| ID | Verdict | Key numbers |
| --- | --- | --- |
| E11-a (M4a, Case A) | **inconclusive** | hot abs(dT) at 25 ms 24.4 K (max 26.6 K), slope 0.09 K/ms, Vhot 0.941 (< 0.95) |
| E11-b (M4a, Case B) | **refuted** | front +1.20 mm at 10 ms (> 0.65 mm from 7 ms on); HRR 0.783-0.962 (< 0.8 at 2-4 ms) |
| E11-c (M4a, bench) | **refuted** | x = -0.206 (abs(x) > 0.20) |
| E11-d (M4b, replicate) | **inconclusive** | M4b: Case A supported (26.0 K, slope 0.03 K/ms, Vhot >= 0.952); Case B inconclusive (+0.30 mm, HRR 0.970-1.027). Neither verdict flips between supported and refuted, but neither matches M4a either. |
| E11-e | reported | see below |

## Comparison with E9 (E2f c0123) and ANNBENCH S5 (ens_resfilm)

| Metric | M4a | M4b | E9 c0123 | S5 ens_resfilm |
| --- | --- | --- | --- | --- |
| Case A hot abs(dT), 5 / 10 / 15 / 20 / 25 ms [K] | 15.7 / 19.6 / 23.6 / 26.6 / 24.4 | 18.3 / 23.3 / 25.7 / 26.4 / 26.0 | 22.2 / 26.3 / 28.2 / 30.2 / 32.8 | 25.3 / 26.0 / 25.8 / 26.0 / 26.3 |
| Case A slope 15-25 ms [K/ms] | 0.09 | 0.03 | 0.46 | 0.06 |
| Case A Vhot ratio at 25 ms (min) | 0.941 (0.941) | 0.953 (0.952) | 0.910 | 0.966 |
| Case A flame base shift at 25 ms | +0.25 mm | 0 | +0.25 mm | 0 |
| Case B axis front shift, 2 / 4 / 6 / 8 / 10 ms [mm] | +0.10 / +0.25 / +0.55 / +0.90 / +1.20 | +0.05 / +0.15 / +0.25 / +0.30 / +0.30 | <= 0.05 | +0.20 / +0.40 / +0.55 / +0.65 / +0.65 |
| Case B HRR ratio (range over 1-10 ms) | 0.783-0.962 | 0.970-1.027 | 1.005-1.033 | 0.921-1.029 |
| Bench x (premixed phi 1.0) | -0.206 | -0.079 | -0.045 (E2f) | -0.116 (S4) |

The c0123 bench run through the E11 lib gives x = -0.045, the same as E2f, so the lib does not move the bench.

**Reading.** In Case A, both mixed ensembles hold the flame with a flat error. Their hot abs(dT) at 25 ms is below
both E9 and S5, so the ResNet-FiLM half of the mix carries over to Case A as hoped. In Case B and the bench, the two
replicates disagree strongly:
- M4b (c2, c3, f2, f3) drifts 0.30 mm and stops at 7 ms. Its HRR stays within 3 %, and its bench x is -0.079.
- M4a (c0, c1, f0, f1) drifts steadily to 1.20 mm, further than either parent ensemble. Its bench x is -0.206.

The equal-weight mix is therefore not reliably better than its parts. Which members are drawn decides Case B. Among
the M4a members, E2f c1 has the slowest bench flame of the E2f runs (x -0.279).

## E11-e (reported)

- **Bench x of the ResNet-FiLM singles:** f0 -0.100, f1 -0.105, f2 -0.118, f3 -0.238 (mean abs(x) 0.140, sd 0.066).
- **One-step NO on the ARC22 reference fields** (hot-source ratio to ARC22):

  | | Case B | Case A |
  | --- | --- | --- |
  | M4a | 0.92 | 0.62 |
  | M4b | 0.99 | 0.64 |
  | E9 | 1.02 | 0.47 |

- **NO on the legs' own fields:**

  | | Case A hot ratio at 0.31 s | Case B hot ratio at 10 ms | Case B outlet NO |
  | --- | --- | --- | --- |
  | M4a | 0.0001 | 0.12 | +8.3 % |
  | M4b | 0.11 | 0.22 | +22 % |
  | E9 | 0.016 | 0.63 | +4.3 % |

- **Shadow DI** (sum of model NO increments / sum of DI increments, T0 > 1500 K): all four legs are flagged as outside
  0.5-2.0. Case A: M4a 0.001, M4b 0.48. Case B: M4a -0.006, M4b 0.20.
- **Wall time** (solver running, excluding the time spent paused behind ANNBENCH S8):

  | Leg | M4a | M4b | E9 |
  | --- | --- | --- | --- |
  | Case A 25 ms, 8 ranks | 2.1 h (10:12-12:16) | 2.1 h (12:58-15:02) | 2.0 h |
  | Case B 10 ms, 4 ranks | 1.25 h | 1.15 h | 0.8 h |

  Each bench took about 5-8 min. The scorer's `wall_h_*` values include the paused time.

## Checks before the runs

- **Lib.** `/home/ubuntu/runs/e11/lib` was built from the branch's merged core (`./Allwmake -arc`). Checked with
  `openfoam/e11/ens_dump.py` on 1525 states:
  - E2f c0123: outputs bit-identical to the E9 lib (runs/e6/lib), and the selftest report string is identical.
  - ens_resfilm: outputs bit-identical to the S5 lib (annbench/lib2).
- **Mixed ensembles.** Checked with `openfoam/e11/make_mixed.py` (logs make_M4a.log, make_M4b.log). The C
  `cme_advance` matches the mean of the members' Python references (CPUFastMoE / BenchSurrogate, element projection)
  on 1139 and 1135 single-step states: max abs(dY) 1.4e-13 and 6.7e-16, max abs(dT) 2e-6 K.
  - The plug-in's on-load selftest only checks member 0. So, as for every earlier ensemble, `chemmanifold_tests.txt` is
    member 0's file, and it passes 306/306 in every leg log.
  - The vectors of the full mixed ensemble are in `chemmanifold_tests_ens.txt`, and replaying them through
    cme_advance gives the same outputs exactly.
- **NO budget.** `scripts/34_no_budget.py` now loads members without moe.npz as `chemmanifold.annbench.BenchSurrogate`
  (the module is copied from the ANNBENCH branch).

## Run notes

- **Waiting for cores.** ANNBENCH S8 (another thread) started at 07:26 and held all 16 cores until 10:12 (8-15) and
  15:30 (0-7). E11 used idle cores only, through `openfoam/e11/cpuguard.py --keep none`.
- **Case B legs crashed at start.** The guard SIGSTOPped both Case B legs while decomposePar was running, and
  decomposePar then crashed (signal 11). With no `processor*/0.05`, the solver aborted after 1 min (rc=1). The failed
  directories are kept in `/home/ubuntu/runs/e11/failed_legs_20261216`.
- **Reruns.** `openfoam/e11/rerun_caseB.sh` reran both legs unchanged, each started only on a 4-core block that had
  been idle for 2 min: M4a at 11:34 and M4b at 15:04, both on the first try.
- **Other outputs.** The benches and the one-step NO ran on the first try.
- The LOG heading gives 07:45 CET as the pre-registration time, but the commit (437d36e) predates the start of the
  first leg (07:32 CET).
