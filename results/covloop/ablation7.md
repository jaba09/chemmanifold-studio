# COVLOOP ablation 7: nested data and capacity at one fixed recipe (sim1, 6-7 Dec 2026)

Recipe for every model: seeded-only pairs (0 % general), elem recipe, w-rate 1, w-state 0.05 (rel), w-hrr 20, w-elem 10, w-nox 0,
15 + 20 epochs, 6 experts (D6x12: 12), top-2 routing. 4 seeds per data set; ensembles = mean of the 4 (plug-in `blend mean`).
D3 = iter1-3 seeded (913k pairs), D4 = iter1-4 (1.52M), D6 = iter1-4 + iter6 Case A seeds (2.18M; = iter6 nox0), D6x12 = D6 with 12 experts.

| | D3 | D4 | D6 | D6x12 |
|---|---|---|---|---|
| P_ref Case B (fixed ARC22 50 ms snapshot) | 0.990 | 0.988 | 0.987 | 0.985 |
| P_ref Case A (fixed ARC22 0.31 s snapshot) | 0.982 | 0.981 | 0.984 | 0.979 |
| P_ref A, 1500-1900 / >1900 K | 0.855 / 0.041 | 0.816 / 0.025 | 0.887 / 0.093 | 0.784 / 0.004 |
| G0c HRR, Case B leg cells (4 seeds) | 0.91-0.97 | 0.81-0.85 | 0.76-0.91 | 0.75-0.83 |
| Case B 2 ms, single seeds passing | 2/4 | 4/4 | 3/4 | 1/4 |
| single-seed front / HRR range | 0.60-1.20 mm / 0.53-0.83 | 0.15-0.35 / 0.84-0.93 | 0.05-0.85 / 0.64-1.02 | 0.35-1.15 / 0.54-0.83 |
| Ensemble Case B 2 ms | FAIL 0.85 mm, 0.725 | PASS 0.20, 0.916 | PASS 0.10, 0.976 | FAIL 0.65, 0.698 |
| Ensemble Case B 10 ms: front at 60 ms (axis/x1/x1.8) | - | +0.60/+0.40/+0.20 | +0.25/+0.15/+0.10 | - |
| 10 ms: HRR, Tmax, outlet NO 51 -> 60 ms | - | 96-104 %, 2179-2209 K, 6.77 -> 6.78e-5 | 98-102 %, 2177-2247 K, 6.80 -> 7.26e-5 | - |
| Ensemble Case A 25 ms: hot mean abs dT at 5/15/25 ms | 27 / 28 / 28 K | 13 / 14 / 24 K | 12 / 12 / 12 K | 14 / 19 / 21 K |
| Case A HRR, Vhot at 25 ms | 0.99, 0.98 | 0.90, 0.95 | 1.01, 0.98 | 1.00, 0.97 |
| Case A hot-gas NO at 5/15/25 ms | 0.96 / 0.99 / 1.07 | 1.01 / 1.48 / 3.01 | 0.75 / 0.53 / 0.49 | 0.98 / 1.00 / 1.01 |
| Case A shadow fail (25 ms) | 59.5 % | 54.6 % | 36.8 % | 40.9 % |

Controls: ARC22 Case B 50 ms front 3.98/2.68/1.23 mm, Tmax 2174 K, outlet NO 6.77e-5; ARC22 Case A control (frozen lab wall)
0.3 -> 0.325 s, Tmax 2111 K, hot-gas NO 152-154 ppm. Earlier models: iter0 P_ref 0/0, iter3 0.988/0.982, iter4b 0.989/0.985.
Tools: scripts/36_coverage_eval.py (P_ref), openfoam/covloop/caseA/ (Case A legs, scoring), openfoam/covloop/run_ablation_chain.sh.
