# ANNBENCH S11: one ResNet-FiLM per species (sim1, 22-24 Dec 2026)

Pre-registration: docs/experiments/LOG.md "ANNBENCH S11" (daca3bd, before any S11 training). Driver configs/annbench/s11.sh.
Data /home/ubuntu/runs/annbench/s11. Family ssfilm = 22 single-output ResNet-FiLMs (910,734 parameters) against the S10
all-outputs ResNet-FiLM (912,022); both are 4-seed mean ensembles. The control's two long legs were run here for the first time.

## 1. Run and deviations

- Training 22 Dec 12:29 - 23 Dec 09:46: 4 members, all 75 of 75 epochs, best epoch = 75 (effort cap, not convergence), no
  divergence-guard event, no failure. Final validation loss 0.363 / 0.355 / 0.214 / 0.216 (seeds 1000-1003).
- First launch aborted after about 1 min: both slots took seed 1000 because uutils mkdir is not atomic on sim1. Claim fixed
  (7cdf2d5) and relaunched from zero; nothing of the aborted launch is used (s11/aborted_launch1).
- lib_s11 against lib3 with ens_resfilm: all field files byte-identical over 5 steps (only the profiling files differ).
- CFD done 24 Dec 03:02, all legs rc = 0. Predictions and thresholds unchanged.

## 2. Offline (S3 held-out pairs, same scoring run)

| | ssfilm | resfilm (control) |
| --- | --- | --- |
| nrmse_all / radicals / majors | 0.551 / 0.620 / 0.334 | 0.672 / 0.503 / 0.351 |
| nrmse NO / CH3 / CH2O | 0.647 / 0.566 / 0.703 | 0.939 / 0.657 / 0.897 |
| dT_hot (K) | 0.90 | 1.14 |
| hrr_med_rel | 0.0243 | 0.0156 |
| elem_raw | 0.0269 | 0.0104 |
| us/state | 1824 | 315 |

## 3. Flow

| | ssfilm | resfilm (control) |
| --- | --- | --- |
| S_L error, phi 0.7 / 1.0 / 1.3 | +28.8 / -6.6 / +32.9 % | -0.8 / -10.7 / -3.8 % |
| mean abs S_L error | 22.8 % | 5.1 % |
| mixing layer Tmax at 10 ms (ARC22 2039 K) | 2095 K | 2075 K |
| Case B 2 ms: shift / final HRR | 0.20 mm / 0.977 | 0.25 mm / 0.935 |
| Case B 10 ms: shift / final HRR (HRR range) | 0.40 mm / 0.999 (0.971-1.065) | 0.60 mm / 0.967 (0.918-1.198) |
| Case B outlet NO at 60 ms (ARC22 6.77e-5) | 1.78e-4 (2.63x) | 1.00e-4 (1.48x) |
| Case B shadow fail / hot NO increment vs DI | 54.0 % / 0.867 | 84.0 % / 0.536 |
| Case A hot mean abs dT, 5/10/15/20/25 ms (K) | 16.5 / 21.4 / 23.6 / 25.2 / 26.2 | 23.6 / 25.7 / 25.9 / 25.6 / 25.2 |
| Case A HRR ratio, same times | 0.902 / 0.917 / 0.938 / 0.952 / 0.949 | 0.998 / 1.004 / 0.999 / 0.999 / 0.996 |
| Case A Vhot ratio at 25 ms | 0.946 | 0.994 |
| Case A hot NO ratio at 25 ms | 0.896 | 0.733 |
| Case A NO max at 25 ms (ARC22 253 ppm) | 1009 ppm, rising | 185 ppm |
| Case A shadow fail / hot NO increment vs DI | 62.8 % / -0.379 | 35.7 % / 0.030 |
| wall Case B 10 ms (4 ranks) / Case A (8 ranks) | 13 h 38 min / 9 h 00 min | 12 h 19 min / 7 h 44 min |

## 4. Verdicts (pre-registered thresholds)

| ID | Result | Verdict |
| --- | --- | --- |
| SS-a separate nets lower the offline error | nrmse_all 0.551 (<= 0.638) | **supported** |
| SS-b they lose element balance before projection | elem_raw 2.59x control (>= 1.5x) | **supported** |
| SS-c (primary) they hold the slit flame | 2 ms: 0.20 mm, HRR 0.977 | **supported** |
| SS-d they do not improve flame speed | mean abs error 22.8 % (>= 6.1 %) | **supported** |
| SS-e NO stays wrong | outlet NO 2.63x ARC22 (outside 0.67-1.5x) | **supported** |
| SS-f Case A is no better than the control | 26.2 K vs control 25.2 K (>= control - 2 K) | **supported** |

## 5. Reading

One network per species fits the held-out pairs better on average, but not the radicals or the heat release, and that
gain does not carry over to the flow as a whole. Slit flame: slightly closer to ARC22 than the control (0.40 against
0.60 mm over 10 ms). 1D flame speeds: much worse at phi 0.7 and 1.3. Case A: same temperature error at 25 ms, but still
growing, where the control is flat; lower HRR; and a local NO runaway the control does not have. It costs 5.8x more per
state in the PyTorch scoring; the CFD legs were only 11-16 % longer in wall time.
Offline error is again a poor guide to flow behaviour, as in S10. Losing the shared trunk is a possible cause of the
radical, element and flame-speed errors, but S11 does not test the mechanism. The networks were still trained with
losses that see all outputs together. One ensemble and one run per leg: small differences (0.20 against 0.25 mm, 26.2
against 25.2 K) are within what training scatter could give and are not evidence.
