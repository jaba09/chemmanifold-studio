# ANNBENCH S5: long CFD legs, ResNet-FiLM vs MoE ensembles (sim1, 13 Dec 2026)

Pre-registration: docs/experiments/LOG.md "ANNBENCH S5" (725fe57). Models: the S4 ensembles (blend mean of 4 S3
members) ens_resfilm and ens_moe, plug-in lib2 (fdc88fb, silu guard). Driver `s5.sh` (copy here); legs in
/home/ubuntu/runs/annbench/s5/legs. E9 had finished (11:01), so each leg had its own core block at nice 19:
Case B 10 ms on 0-3 / 4-7 (4 ranks), Case A 25 ms on 8-15 then 0-7 (8 ranks, FIXWALL). Scripts are copies of
openfoam/annbench/run_leg_ab.sh and covloop tools/run_legA.sh, prepA.sh, differing only in case root, library, nice 19.
On-load selftest passed in all four legs.

## Case B 10 ms (from the ARC22 50 ms field; covloop protocol)

| | ens_resfilm | ens_moe | ref: ablation7 D6 ensemble |
| --- | --- | --- | --- |
| wall time (4 ranks) | 2 h 14 min | 56 min | - |
| gate (leg_gate.py) | PASS, max shift 0.65 mm, HRR 1.017 | PASS, max shift 0.70 mm, HRR 1.004 | - |
| front at 60 ms vs ARC22 50 ms (axis/x1/x1.8) | +0.65 / +0.40 / +0.20 mm | +0.70 / +0.65 / +0.40 mm | +0.25 / +0.15 / +0.10 mm |
| HRR ratio 51 / 52 / 54 / 56 / 58 / 60 ms | 0.98 / 0.92 / 0.96 / 0.95 / 1.03 / 1.02 | 0.87 / 0.86 / 0.88 / 0.94 / 0.98 / 1.00 | 98-102 % |
| Tmax over the leg (ARC22 2174 K) | 2174-2216 K | 2167-2180 K | 2177-2247 K |
| outlet NO, flux-weighted mean, 50 -> 60 ms (ARC22 6.77e-5) | 6.78e-5 -> 1.175e-4 (+73 %) | 6.77e-5 -> 7.30e-5 | 6.80e-5 -> 7.26e-5 |
| shadow DI fail / hot NO increment vs DI | 74.6 % / 0.088 | 68.7 % / 0.204 | - |

Front shift vs time: resfilm 0.20 / 0.30 / 0.40 / 0.55 / 0.65 / 0.65 mm at 51 / 52 / 54 / 56 / 58 / 60 ms (stops after
58 ms); moe 0.15 / 0.25 / 0.45 / 0.60 / 0.65 / 0.70 mm.

## Case A 25 ms (from flame_ext 0.3 s, outlet-lab-026 T frozen; scoreA.py vs caseA_arc22_ctrl_fix_ascii)

| t after 0.3 s | 5 ms | 10 ms | 15 ms | 20 ms | 25 ms |
| --- | --- | --- | --- | --- | --- |
| resfilm hot mean abs dT [K] | 25.3 | 25.9 | 25.8 | 26.0 | 26.3 |
| resfilm HRR / Vhot ratio | 0.929 / 0.976 | 0.934 / 0.972 | 0.934 / 0.969 | 0.943 / 0.971 | 0.950 / 0.966 |
| resfilm hot NO ratio | 0.922 | 0.861 | 0.810 | 0.768 | 0.734 |
| moe hot mean abs dT [K] | 33.4 | 63.9 | 103.5 | 321.5 | 355.5 |
| moe HRR / Vhot ratio | 0.814 / 0.959 | 0.855 / 0.891 | 0.412 / 0.830 | 0.519 / 0.371 | 0.187 / 0.355 |
| moe hot NO ratio | 3.15 | 12.4 | 54.3 | 82.2 | 105 |
| ref ablation7 D6 ensemble abs dT / NO ratio | 12 K / 0.75 | - | 12 K / 0.53 | - | 12 K / 0.49 |

resfilm: Tmax 2145-2149 K (ARC22 2111-2113 K), flame base 1.395 mm as ARC22, OH max 0.0021 vs 0.0035 and its position
upstream (8-11 mm vs 13-16 mm); shadow DI 41.3 % fail, hot NO increment ratio 0.053. Wall 2 h 37 min (8 ranks).
moe: NO runaway from the start (hot NO x3 at 5 ms, x105 at 25 ms, NO max 2e5 ppm), then flame collapse (Vhot 0.36,
HRR 0.19 at 25 ms); shadow DI 66.2 % fail, hot NO increment ratio -0.169. Wall 1 h 38 min. This S3 MoE ensemble
(90 % D6 split, 60 joint epochs) is not the ablation7 D6 ensemble: 3 of its 4 members already had large NO errors
offline (S3 nrmse_NO 1.7-3.5).

## Predictions

- AB-j (ens_resfilm holds Case B 10 ms: shift <= 0.5 mm and HRR 0.8-1.25): NOT CONFIRMED and NOT REFUTED. HRR 1.017 is
  inside the band, but the shift is 0.65 mm (> 0.5 mm, < the 1 mm refutation threshold).
- AB-k (ens_resfilm Case A hot abs dT <= ens_moe + 5 K and Vhot >= 0.8): HOLDS (26.3 K vs 355.5 K; Vhot 0.966).

## Reading

ens_resfilm is the only ANN of this benchmark that holds both long legs: Case B front within 0.65 mm with HRR 1.02,
Case A stable for 25 ms with a flat 26 K hot error and HRR 0.95. It is still worse than the COVLOOP D6 MoE ensemble
(ablation 7: 0.25 mm, 12 K) on front and temperature, and it does not carry NO chemistry (hot-zone NO increments
5-9 % of DI; Case B outlet NO +73 %, Case A hot NO -27 % at 25 ms). The S3 MoE reference fails Case A by NO runaway.
