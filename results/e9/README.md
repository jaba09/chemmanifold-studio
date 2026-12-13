# E9: long-run check of the E2f ensemble c0123

E9 is pre-registered in docs/experiments/LOG.md, section "E9" (2bd41cd). It ran on sim1 on 13 Dec 2026 from 08:53 to 11:02 CET.

**Setup**

- Model: the E2f ensemble /home/ubuntu/runs/e2f/ens/c0123 (blend mean of c0..c3).
- Legs: run with exactly the E6 BASE scripts and numerics (openfoam/e9/run_e9.sh, which uses openfoam/e6/run_leg_e6.sh with noxModel off).
  - Case B: caseB_smoke50, 0.05 -> 0.06 s on 4 ranks, 47 min.
  - Case A: 25 ms FIXWALL on 8 ranks, 0.3 -> 0.325 s. cpuguard held this leg until about 09:40, while an annbench job held core 15, so it finished at 10:53.
- BASE: the E2 ensemble e0123 legs of E6 (results/e6).
- Scoring: scripts/47_e9_long.py writes e9_caseB.csv (every saved ms), e9_caseA.csv (ARC22 control times), e9_metrics.json and e9_verdicts.csv. The NO budgets come from scripts/34 (*.json here).

## Case B, 10 ms

| | axis front shift | max front shift | HRR ratio | Tmax vs start |
|---|---|---|---|---|
| E9 c0123 | -0.05..0.00 mm every ms (0.05 at 10 ms) | 0.05 mm | 1.005-1.033 | +22..+41 K |
| BASE e0123 | grows 0.05 -> 0.55 mm (steady drift from 4 ms) | 0.55 mm | 0.891-1.036 | +40 -> -36 K |

## Case A, 25 ms (vs the ARC22 control)

| t (ms) | hot abs(dT) E9 (K) | hot abs(dT) BASE (K) | Vhot ratio E9 | flame base E9 |
|---|---|---|---|---|
| 5 | 22.2 | - | 0.969 | 1.644 mm (control 1.395) |
| 10 | 26.3 | 18.2 | 0.939 | same |
| 15 | 28.2 | - | 0.926 | same |
| 20 | 30.2 | 22.6 | 0.920 | same |
| 25 | 32.8 | 23.2 | 0.910 | same |

- In E9, hot abs(dT) grows at 0.46 K/ms over 15-25 ms.
- E9's flame base is lifted by 0.25 mm (+18 %) from 5 ms on.
- The E9 hot volume shrinks steadily and approaches the 0.9 breakdown line.
- BASE's base matches the control, with Vhot 0.95.

## NO (E9-d; reported, w-nox 0)

| | Case B, 10 ms | Case A |
|---|---|---|
| Own-field hot NO source / ARC22 | 0.63 | 0.016 (at 0.31 s) |
| One-step on the ARC22 reference fields | 1.02 | 0.47 |
| Outlet NO vs reference | +4.3 % | - |

## Verdicts

- **E9-a supported.**
  - Axis shift is 0.05 mm or less at every ms (0.3 mm limit).
  - HRR ratio stays at 1.005-1.033 (0.9-1.1 required).
- **E9-b refuted.**
  - Hot abs(dT) reaches 32.8 K at 25 ms, over the 30 K refutation line.
  - The base is +18 % off the control (2 % allowed).
  - Vhot is 0.91, not yet below 0.9.
- **E9-c refuted.**
  - Case B is 11x better than BASE (0.05 vs 0.55 mm).
  - Case A is 1.42x worse than BASE (32.8 vs 23.2 K), over the BASE + 25 % line.

Converged training gives a model that holds Case B over 10 ms but degrades in Case A.
