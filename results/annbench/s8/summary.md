# ANNBENCH S8: long legs of the element-head ensembles (sim1, 16 Dec 2026)

Pre-registration: docs/experiments/LOG.md "ANNBENCH S8" (743eab7, 07:25:41 CET, before the run; header time corrected
in 78e00a3). Models: the S6 ensembles s6/ens/ens_latent_eh and ens_resfilm_eh (a20eeab), library lib3 (S6 build).
Driver configs/annbench/s8.sh, scripts openfoam/annbench/s8/ (S5 copies: root s8/legs, lib3). Start 07:26, S8 done
15:30. Selftest 301/301 in every leg. Case B legs on 0-3 (latent_eh) / 4-7 (resfilm_eh), resfilm_eh Case A on 8-15
(shared from 07:33 with another thread's E11a leg on the same cores, so its wall time is not a cost measure),
latent_eh Case A on 0-7 after both Case B legs. Time dirs removed after scoring.
Files: gate_*.txt, score_*.txt, shadow_*.txt, outletNOxMean_*.dat, progress.tsv, walltime.log.

## Case B 10 ms (from the ARC22 50 ms field; leg_gate.py)

| | ens_latent_eh | ens_resfilm_eh | S5 ens_resfilm | S5 ens_moe | ablation7 D6 MoE ensemble |
| --- | --- | --- | --- | --- | --- |
| gate | PASS, max shift 0.15 mm, HRR 0.938 | PASS, 0.55 mm, 1.026 | PASS, 0.65 mm, 1.017 | PASS, 0.70 mm, 1.004 | 0.25 mm, 0.98-1.02 |
| min HRR ratio over the leg | 0.917 | 0.823 | - | - | - |
| outlet NO 60 ms (ARC22 6.77e-5) | 6.80e-5 (+0.4 %) | 7.80e-5 (+15 %) | 1.175e-4 (+73 %) | 7.30e-5 | 7.26e-5 |
| shadow DI fail / hot NO increment vs DI | 76.7 % / 0.060 | 58.3 % / 0.015 | 74.6 % / 0.088 | 68.7 % / 0.204 | - |
| wall time (4 ranks) | 4 h 38 min | 2 h 17 min | 2 h 14 min | 56 min | - |

Front shift (mm) / HRR ratio per ms:

| t (ms) | 51 | 52 | 53 | 54 | 55 | 56 | 57 | 58 | 59 | 60 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| latent_eh shift | 0.10 | 0.15 | 0.10 | 0.15 | 0.15 | 0.15 | 0.15 | 0.15 | 0.10 | 0.15 |
| latent_eh HRR | 1.028 | 0.956 | 0.932 | 0.921 | 0.917 | 0.918 | 0.923 | 0.928 | 0.934 | 0.938 |
| resfilm_eh shift | 0.15 | 0.20 | 0.30 | 0.35 | 0.40 | 0.45 | 0.45 | 0.50 | 0.50 | 0.55 |
| resfilm_eh HRR | 0.950 | 0.903 | 0.861 | 0.866 | 1.003 | 0.985 | 0.926 | 0.964 | 1.048 | 1.026 |
| S5 resfilm shift | - | 0.30 | - | 0.40 | - | 0.55 | - | 0.65 | - | 0.65 |

Outlet NO: latent_eh 6.78e-5 -> 6.80e-5 flat over 51-60 ms; resfilm_eh rises 6.88e-5 -> 7.80e-5. Both networks carry
little NO formation (hot NO increment 0.06 / 0.015 of DI), so the outlet mostly carries the inflow / initial NO.

## Case A 25 ms (from flame_ext 0.3 s, FIXWALL; scoreA.py vs caseA_arc22_ctrl_fix_ascii)

| t after 0.3 s | 5 ms | 10 ms | 15 ms | 20 ms | 25 ms |
| --- | --- | --- | --- | --- | --- |
| latent_eh hot mean abs dT (K) | 40.8 | 57.2 | 72.3 | 85.7 | 96.3 |
| latent_eh HRR / Vhot ratio | 0.872 / 0.932 | 0.867 / 0.881 | 0.865 / 0.848 | 0.869 / 0.825 | 0.876 / 0.808 |
| latent_eh hot NO ratio | 0.973 | 0.990 | 1.053 | 1.250 | 1.656 |
| resfilm_eh hot mean abs dT (K) | 25.6 | 29.3 | 31.2 | 32.0 | 33.0 |
| resfilm_eh HRR / Vhot ratio | 0.651 / 0.977 | 0.642 / 0.969 | 0.669 / 0.965 | 0.709 / 0.969 | 0.722 / 0.967 |
| resfilm_eh hot NO ratio | 0.909 | 0.823 | 0.740 | 0.664 | 0.594 |
| S5 resfilm abs dT / HRR / Vhot / NO | 25.3 / 0.929 / 0.976 / 0.922 | 25.9 / 0.934 / 0.972 / 0.861 | 25.8 / 0.934 / 0.969 / 0.810 | 26.0 / 0.943 / 0.971 / 0.768 | 26.3 / 0.950 / 0.966 / 0.734 |
| S5 moe abs dT / HRR / Vhot / NO | 33.4 / 0.814 / 0.959 / 3.15 | 63.9 / 0.855 / 0.891 / 12.4 | 103.5 / 0.412 / 0.830 / 54.3 | 321.5 / 0.519 / 0.371 / 82.2 | 355.5 / 0.187 / 0.355 / 105 |

latent_eh: Tmax 2113 -> 2087 K (ARC22 2111-2113), flame base 1.395 mm as ARC22, OH max 0.0033 -> 0.0029 (ARC22
0.0035, closest of all ANNs) but upstream (5.6-8.6 vs 13-16 mm); NO max 219 -> 890 ppm (ARC22 253) and hot NO ratio
rising from 15 ms (runaway onset, as the MoE in S5 but slower); shadow DI 52.7 % fail, hot NO increment vs DI -0.083
(wrong sign). Wall 3 h 25 min (8 ranks, cores 0-7 alone).
resfilm_eh: Tmax 2155 -> 2120 K, base 1.395 mm, OH max 0.0024; shadow DI 58.2 % fail, hot NO increment 0.067.
Wall 2 h 45 min (8 ranks, shared cores).

Offline cost (S6, 1 thread, 4-member ensembles): latent_eh 395 us/state, resfilm_eh 129 us/state (S3 latent 310,
resfilm 125). In Case B the latent_eh leg took 2.0x the resfilm_eh wall time.

## Verdicts

| ID | Result | Verdict |
| --- | --- | --- |
| EL-a | latent_eh Case B 10 ms: max shift 0.15 mm (<= 1 mm), HRR >= 0.917 at every written time | **supported** |
| EL-b | resfilm_eh Case B 10 ms: max shift 0.55 mm (<= 0.65), final HRR 1.026 (0.8-1.25) | **supported** |
| EL-c | latent_eh Case A at 0.325 s: hot abs dT 96.3 K (predicted <= 50; refuted > 100), Vhot 0.808 (>= 0.8; refuted < 0.5) | **not supported, not refuted** (inconclusive; error rising 41 -> 96 K, NO runaway onset) |
| EL-d | resfilm_eh Case A at 0.325 s: hot abs dT 33.0 K (predicted <= 26.3; refuted > 40), Vhot 0.967 | **not supported, not refuted** (inconclusive) |
| EL-e | reported above | - |

## Reading

In Case B (the burner the networks' data cover best) both element-head ensembles hold 10 ms, and latent_eh holds the
front within 0.15 mm, flat over the whole leg: the best Case B result of any ANN in this project, better than the
COVLOOP D6 MoE ensemble (0.25 mm). In Case A neither improves on S5 ResNet-FiLM: resfilm_eh keeps the flame (Vhot
0.97) with heat release 28-35 % low and a slowly growing error (26 -> 33 K), latent_eh's error grows steadily (41 ->
96 K at 25 ms, Vhot 0.81) and its NO starts to run away after 15 ms (hot NO 1.66x, max 3.5x ARC22, NO increment of the
wrong sign), the same failure order as the S5 MoE but slower. The element head fixes the short-term flame loss of the
latent ODE; it does not by itself make Case A stable, and NO remains untreated (S7 sub-model not applied here).
