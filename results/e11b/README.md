# E11b: 8-member mixed ensemble M8 (16 Dec 2026)

Pre-registration: docs/experiments/LOG.md, section "E11b 8-member mixed ensemble" (4a58032). Driver:
`openfoam/e11/run_e11b.sh` (run_e11.sh with only the model changed; Case B started only on a 4-core block idle for
2 min). Scorer: `scripts/51_e11_score.py --e11b`. Setup commit a7f9a65.

**M8** = equal-weight blend mean of all E2f MoE members c0..c3 and all ANNBENCH S3 ResNet-FiLM members f0..f3 (the
same model files as M4a/M4b), member 0 = c0, lib `/home/ubuntu/runs/e11/lib` (unchanged from E11). Nothing trained.

## Verdicts

| ID | Verdict | Key numbers |
| --- | --- | --- |
| E11b-a (Case A 25 ms) | **inconclusive** | hot abs(dT) at 25 ms 24.8 K (max 24.8), slope 0.11 K/ms, but Vhot 0.948 at 20 ms and 0.947 at 25 ms (< 0.95); not refuted (< 32.8 K, Vhot >= 0.91) |
| E11b-b (Case B 10 ms) | **inconclusive** | front +0.45 mm at 9-10 ms (> 0.30 mm predicted, <= 0.65 mm); HRR 0.948-1.012 (inside 0.9-1.1) |
| E11b-c (bench) | **supported** | x = -0.097 (abs(x) <= 0.10) |
| E11b-d | reported | see below |

## Comparison with E9, S5 ens_resfilm, M4a, M4b

| Metric | M8 | M4a | M4b | E9 c0123 | S5 ens_resfilm |
| --- | --- | --- | --- | --- | --- |
| Case A hot abs(dT), 5 / 10 / 15 / 20 / 25 ms [K] | 17.6 / 22.0 / 23.6 / 24.6 / 24.8 | 15.7 / 19.6 / 23.6 / 26.6 / 24.4 | 18.3 / 23.3 / 25.7 / 26.4 / 26.0 | 22.2 / 26.3 / 28.2 / 30.2 / 32.8 | 25.3 / 26.0 / 25.8 / 26.0 / 26.3 |
| Case A slope 15-25 ms [K/ms] | 0.11 | 0.09 | 0.03 | 0.46 | 0.06 |
| Case A Vhot ratio, 5 / 10 / 15 / 20 / 25 ms | 0.981 / 0.962 / 0.955 / 0.948 / 0.947 | 0.979 / 0.968 / 0.957 / 0.943 / 0.941 | min 0.952, 0.953 at 25 ms | 0.910 at 25 ms | 0.966 at 25 ms |
| Case A flame base shift | +0.25 mm at 5-20 ms, 0 at 25 ms | +0.25 mm | 0 | +0.25 mm | 0 |
| Case B axis front shift, 2 / 4 / 6 / 8 / 10 ms [mm] | +0.05 / +0.15 / +0.30 / +0.40 / +0.45 | +0.10 / +0.25 / +0.55 / +0.90 / +1.20 | +0.05 / +0.15 / +0.25 / +0.30 / +0.30 | <= 0.05 | +0.20 / +0.40 / +0.55 / +0.65 / +0.65 |
| Case B HRR ratio (1-10 ms) | 0.948-1.012 | 0.783-0.962 | 0.970-1.027 | 1.005-1.033 | 0.921-1.029 |
| Bench x (premixed phi 1.0) | -0.097 | -0.206 | -0.079 | -0.045 (E2f) | -0.116 (S4) |

**Reading.** Using all 8 members lands between the two E11 draws on every metric, closer to M4b:
- Case A: flat and below both E9 and S5 in abs(dT) (24.8 K, slope 0.11 K/ms), but the hot volume shrinks slowly to
  0.947, just under the 0.95 line (as M4a, 0.941; M4b held 0.952).
- Case B: the front drifts about 0.05 mm/ms from 3 ms and is still moving slowly at 9-10 ms (0.45 mm, flat over the
  last ms). That is better than M4a (1.20 mm) and S5 (0.65 mm) but worse than M4b (0.30 mm) and far from E9 (<= 0.05 mm).
  HRR stays within 5 %.
- Bench: x -0.097, between M4b and M4a and better than the ResNet-FiLM ensemble alone.

So removing the draw does not give the best of both parents: the 8-member mix still drifts in Case B where the E2f
ensemble alone does not. H13' ("the gain is the architecture mix") is neither supported nor refuted on Case A/B.

## E11b-d (reported)

- **One-step NO on the ARC22 reference fields** (hot-source ratio to ARC22): Case B 0.95, Case A 0.63 (M4a 0.92 / 0.62,
  M4b 0.99 / 0.64, E9 1.02 / 0.47).
- **NO on the legs' own fields:** Case A hot ratio at 0.31 s 0.011 (M4a 0.0001, M4b 0.11, E9 0.016); Case B hot ratio
  at 10 ms 0.135 (M4a 0.12, M4b 0.22, E9 0.63); Case B outlet NO +14 % (M4a +8.3 %, M4b +22 %, E9 +4.3 %).
- **Shadow DI** NO ratio (T0 > 1500 K), both legs flagged (outside 0.5-2.0): Case A 0.007, Case B 0.096.
- **Wall time** (no pausing: sim1 was otherwise idle, Case A on 8 cores and Case B on 4 ran at the same time):
  Case A 25 ms 3.2 h (E11 2.1 h, E9 2.0 h), Case B 10 ms 3.0 h (E11 1.15-1.25 h, E9 0.8 h). The 8-member blend costs
  about 1.5x (Case A) and 2.5x (Case B) the 4-member ensembles. Bench about 37 min (E11 5-8 min, run at the same time as the legs).

## Checks and run notes

- **Ensemble check** (`openfoam/e11/make_mixed.py`, make_M8.log): 2428 states, 2274 single-step for all members; C
  ensemble vs the mean of the members' Python references max abs(dY) 6.8e-14, max abs(dT) 1.9e-6 K; replay of
  `chemmanifold_tests_ens.txt` exact; on-load selftest (member 0 = c0) 306/306 passed, also in both leg logs.
- **Start-up mix-up (20:32-20:34).** The first launch from my shell survived, but I took it for killed and started a
  second copy, and the CPU guard got the wrong pid and exited. Both copies were stopped and every E11b process killed
  before any leg had saved a time; the scripts recreate the leg and bench dirs, so the clean restart at 20:34
  (systemd-run units e11b-driver / e11b-guard) is the only run scored. A bogus failed M8 line from the mix-up remains in
  `/home/ubuntu/runs/e11/bench/bench1d_summary.jsonl` (rc=1, 20:33); progress_e11b.tsv also shows it.
- Idle cores only (`openfoam/e11/cpuguard.py --keep none`, nice 19); nothing else ran on sim1, no unit was paused.
  Case B started on the idle block 0-3 at 20:36 and decomposePar passed at the first try.
- Disk: 37 GB free at the end; only the legs' own intermediate times were removed (cleanleg).
