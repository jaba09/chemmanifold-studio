# ANNBENCH S4: CFD check of the S3 ensembles (sim1, 13 Dec 2026)

Ensembles = blend mean of the 4 S3 members (seeds 1000-1003, full D6). Library /home/ubuntu/runs/annbench/lib (-arc);
the latent leg re-ran with lib2 (fdc88fb silu guard) after a selftest SIGFPE. All runs on cores 4-7, nice 19 (E9 of
another thread held the other 12 cores), driver copy s4_block47.sh (ensembles in sequence, science unchanged).

## Case B 2 ms leg (fail = front shift > 1 mm or HRR ratio < 0.5)

| Ensemble | Max front shift (mm) | HRR ratio at 2 ms | Verdict |
| --- | --- | --- | --- |
| ResNet-FiLM | 0.30 | 0.921 | pass |
| MoE (S3 members, E2f recipe) | 0.25 | 0.858 | pass |
| Latent ODE | 2.10 | 0.288 | FAIL (HRR 0.89 -> 0.42 within 0.5 ms; selftest 301/301 with lib2) |

## 1D bench, premixed S_L (m/s; COVLOOP numerics)

| phi | ARC22 | ResNet-FiLM | MoE | Latent ODE |
| --- | --- | --- | --- | --- |
| 0.7 | 0.1884 | 0.2122 (+12.6 %) | 0.1705 (-9.5 %) | -0.090 (not held) |
| 1.0 | 0.3563 | 0.3151 (-11.6 %) | 0.3105 (-12.9 %) | 0.056 (-84 %) |
| 1.3 | 0.2157 | 0.2113 (-2.0 %) | 0.2367 (+9.7 %) | -0.084 (not held) |
| mean abs error | | 8.7 % | 10.7 % | fails |

## 1D mixing layer (1 / 2 / 5 / 10 ms)

| | Tmax (K) | integrated HRR (1e5) |
| --- | --- | --- |
| ARC22 | 2039 / 2046 / 2061 / 2039 | 1.96 / 1.83 / 2.44 / 1.15 |
| ResNet-FiLM | 2001 / 2005 / 2016 / 2037 | 1.90 / 1.70 / 1.36 / 1.28 |
| MoE | 2036 / 2036 / 2059 / 2103 | 1.63 / 1.86 / 1.35 / 1.08 |
| Latent ODE | 1767 / 1601 / 1355 / 1171 (extinction) | ~0 |

Cost (offline, 1 thread): ResNet-FiLM 125, MoE 290, latent 310 us/state (4-member ensembles).
Reference: E2f ensemble c0123 (trained on all of D6) bench phi 1.0 x = -0.045, Case B 0.05 mm, HRR 1.006.
Sim1 paths: legs /home/ubuntu/runs/annbench/legs/caseB_ab_ens_*_2ms, benches /home/ubuntu/runs/annbench/s4/bench.
