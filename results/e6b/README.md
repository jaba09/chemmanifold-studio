# E6b: NOx loss rescaled to a per-sample relative error

Pre-registered in docs/experiments/LOG.md, section "E6b" (d7a839a). The recipe is configs/e6/recipe_nox_b.sh (61a6cd5), committed before training. Training ran on sim1 on 12 Dec 2026 from 02:44 to 04:50 CET, 65-126 min per run.

The loss is e = (dY_model - dY_ARC22) / (|dY_ARC22| + eps_s) with eps_s = 1e-3 x median |dY_s|, Huber(1), and T-band-balanced pair weights. It replaces all of E6's N-species rate terms.

**Offline gate** (`python scripts/44_e6_nox.py gate`): 50 000 held-out hot pairs (T > 1500 K) from general/pairs.npz, a set that D6 training never draws.

| Model | Sum NO increment / ARC22 | Median relative NO error |
| --- | --- | --- |
| 4-run ensemble (gate.json) | 0.0014 | 1.000 |
| Single members | 4e-5 to 0.004 | ~1.000 |
| E6 nets on the same set (gate_same_set_e6_nets.json) | 0.24 | 0.999 |

The gate thresholds are 0.8-1.25 for the ratio and < 0.3 for the error, so the gate fails. E6b is therefore **refuted at L0**, and, as pre-registered, no legs were run.

**Diagnosis.** This is an optimisation failure, not the loss minimum. On 60 000 training pairs, b0 reaches a weighted loss of 2.63, while an all-zero prediction scores 0.42. The per-sample gradient scale dt R_sd / (|dY| + eps_s) spans many decades. A few near-zero-increment pairs stay in the Huber linear region with large e, and they drive all outputs toward zero.
