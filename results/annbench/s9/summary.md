# ANNBENCH S9: latent_eh + NOx sub-model, Case A 25 ms (sim1, 16 Dec 2026)

Pre-registration: docs/experiments/LOG.md "ANNBENCH S9" (4c34a1f, 16:21:17 CET, before the run). Driver
configs/annbench/s9.sh, scripts openfoam/annbench/s9/ (39dd726). Model s6/ens/ens_latent_eh, library lib4 (S7 build:
S6 C core with the element head + arc_noxsub) with `noxSubModel on`; everything else as the S8 latent_eh Case A leg
(flame_ext 0.3 -> 0.325 s, 8 ranks, FIXWALL, shadow DI, scoreA.py). On-load selftest 301/301 (element head included),
log confirms the sub-model on. Cores 0-7, nice 19, machine otherwise idle. Run 16:21-19:52 (3 h 31 min; S8 3 h 25 min).
Files: score_caseA25_ab_ens_latent_eh_noxsub.txt, shadow_*.txt, walltime.log, progress.tsv.

## Case A 25 ms vs S8 latent_eh (same leg without the sub-model) and ARC22

| t after 0.3 s | 5 ms | 10 ms | 15 ms | 20 ms | 25 ms |
| --- | --- | --- | --- | --- | --- |
| S9 hot mean abs dT (K) | 43.4 | 61.2 | 76.9 | 90.4 | 101.4 |
| S8 hot mean abs dT (K) | 40.8 | 57.2 | 72.3 | 85.7 | 96.3 |
| S9 / S8 HRR ratio | 0.862 / 0.872 | 0.855 / 0.867 | 0.858 / 0.865 | 0.870 / 0.869 | 0.881 / 0.876 |
| S9 / S8 Vhot ratio | 0.929 / 0.932 | 0.874 / 0.881 | 0.838 / 0.848 | 0.817 / 0.825 | 0.804 / 0.808 |
| S9 hot NO mean ratio | 1.050 | 1.212 | 1.329 | 1.385 | 1.410 |
| S8 hot NO mean ratio | 0.973 | 0.990 | 1.053 | 1.250 | 1.656 |
| S9 / S8 / ARC22 NO max (ppm) | 368 / 219 / 254 | 418 / 231 / 254 | 428 / 346 / 254 | 428 / 579 / 253 | 424 / 890 / 253 |
| S9 / S8 / ARC22 NO2 max (ppm) | 29.9 / 25.4 / 44.0 | 29.8 / 22.7 / 43.9 | 27.2 / 25.4 / 43.7 | 24.0 / 42.0 / 43.2 | 17.1 / 52.8 / 42.7 |
| S9 / S8 / ARC22 Tmax (K) | 2112 / 2113 / 2111 | 2096 / 2097 / 2112 | 2093 / 2101 / 2113 | 2092 / 2097 / 2112 | 2088 / 2087 / 2111 |
| S9 / ARC22 OH max | 0.00263 / 0.00347 | 0.00253 / 0.00347 | 0.00243 / 0.00347 | 0.00241 / 0.00345 | 0.00239 / 0.00344 |

S9 vs S8 relative difference: hot abs dT +5.3 to +7.0 %; HRR -1.4 to +0.6 %; Vhot -1.2 to -0.3 %.
Shadow DI: 61.0 % fail (S8 52.7 %); hot NO increment vs DI -0.219 (S8 -0.083): with the sub-model the one-step NO
increment on the leg's own states is still of the wrong sign against direct integration of the same states.
Cost: wall +3 % vs S8 (same cores, idle machine).

## Verdicts

| ID | Result | Verdict |
| --- | --- | --- |
| NX-a (primary) | hot NO ratio 1.410 at 0.325 s (within 0.7-1.5); rising 1.05 -> 1.41 but flattening (+0.025 over the last 5 ms) and below 1.5 | **supported** |
| NX-b | hot abs dT, HRR, Vhot within 10 % of S8 at every 5 ms (largest difference +7.0 %, dT at 10 ms) | **supported** |
| NX-c | NO max 424 ppm at 0.325 s (<= 506; S8 890) | **supported** |
| NX-d | reported above | - |

## Reading

The sub-model removes the NO runaway of latent_eh in Case A (NO max held at about 425 ppm instead of rising to 890;
hot NO ratio levels off at 1.4 instead of 1.66 and climbing), while the flame metrics are unchanged within 7 %: the
temperature drift of latent_eh in Case A (41 -> 101 K over 25 ms, Vhot 0.80) is not caused by its NO runaway; it is
the network's own drift. NO stays 1.4x high in the hot zone (S7 resfilm: 1.39x), consistent with the S7 overshoot
(frozen-midpoint approximation + hot-zone state errors), and the one-step shadow NO increment remains of the wrong
sign, so on latent_eh's states the sub-model limits NO rather than reproducing ARC22's NO source. Note: hot abs dT
reaches 101.4 K at 25 ms, above the 100 K level that S8's EL-c would have counted as refuted.
