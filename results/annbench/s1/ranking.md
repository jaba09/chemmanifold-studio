# ANNBENCH S1 ranking (12 Dec 2026)

Run: configs/annbench/s1.sh on sim1, JOBS 7 (2 threads each, nice 19), started 12:52 CET after E8 ended, done 14:59 CET.
15/15 models trained, none failed. Scored by scripts/52 on the 40,000 held-out D6 pairs (`scores_s1.csv`; its
`score_s` column is the scoring wall time, not a metric).

Selection rule (pre-registered): rank every ANN family on nrmse_all, dT_hot_K, hrr_med_rel and |sk_bias| (lower is
better), mean of the 4 ranks; gbt is the floor and is not ranked.

| rank | model | nrmse_all | dT_hot_K | hrr_med_rel | abs sk_bias | mean rank | us/state | G0 tau err % | G0 no-ignition (of 6) | params |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | latent | 0.7285 | 2.089 | 0.0826 | 0.0002 | 1.50 | 82.9 | nan | 6 | 126,574 |
| 2 | resfilm | 0.8142 | 2.026 | 0.0437 | 0.0262 | 1.75 | 27.1 | nan | 6 | 234,838 |
| 3 | node | 0.7512 | 2.145 | 0.0882 | 0.0340 | 2.75 | 187.1 | 325.2 | 0 | 143,662 |
| 4= | deeponet | 0.9064 | 4.188 | 0.1206 | 0.0635 | 6.00 | 25.6 | nan | 6 | 325,046 |
| 4= | hetero | 0.8950 | 3.884 | 0.1369 | 0.0867 | 6.00 | 19.1 | 1264.9 | 3 | 215,084 |
| 6= | moe (reference) | 0.9148 | 3.958 | 0.1308 | 0.0686 | 6.25 | 43.9 | nan | 6 | 236,298 |
| 6= | pgmoe | 0.8895 | 3.991 | 0.1537 | 0.0801 | 6.25 | 25.2 | 136.1 | 0 | 234,372 |
| 6= | mlp | 0.9331 | 4.080 | 0.1203 | 0.0641 | 6.25 | 17.4 | 2017.5 | 5 | 209,430 |
| 9 | fourier | 0.9475 | 4.611 | 0.1937 | 0.0959 | 9.50 | 17.0 | nan | 6 | 192,790 |
| 10 | mlp_state | 0.9056 | 8.388 | 0.2007 | 0.0959 | 9.75 | 18.6 | nan | 6 | 209,430 |
| 11 | kan | 0.9934 | 6.043 | 0.1841 | 0.0996 | 10.50 | 47.3 | nan | 6 | 178,758 |
| 12 | mlp_dy | 0.9622 | 7.389 | 0.2115 | 0.1068 | 11.50 | 17.9 | 622.7 | 2 | 209,430 |
| 13 | transformer | 1.1393 | 9.872 | 0.2541 | 0.1310 | 13.25 | 253.6 | nan | 6 | 18,657 |
| 14 | wide | 1.0722 | 11.783 | 0.8524 | 0.3686 | 13.75 | 78.7 | nan | 6 | 192,534 |
| floor | gbt | 4.749 | 8.448 | 0.1462 | 0.0009 | - | 100.2 | 64.5 | 0 (3 spurious) | - |

Selected for S3: latent, resfilm, node, deeponet and hetero (tied 4th, both taken) + the MoE reference (6.25, outside
the top 4). Output form (mlp / mlp_state / mlp_dy mean rank 1.25 / 2.00 / 2.75): rate x dt (O3) wins.

## Predictions

- AB-a holds: the MoE is not the best family (mean rank 6.25, behind latent, resfilm and node).
- AB-b holds on |sk_bias|: the best 3 are latent, resfilm and node. On G0 tau (diagnostic only), node ignites all 6
  cases but with 325 % delay error; latent ignites none.
- AB-c holds: O3 (mlp) beats O1 (mlp_state) and O2 (mlp_dy) on both dT_hot_K and hrr_med_rel.
- AB-d holds: every ANN beats the gbt floor on nrmse_all (worst ANN 1.14 vs gbt 4.75).

## Caveat (G0)

10 of the 14 ANNs fail to ignite all 6 G0 cases, and the ignitors have large delay errors (best: pgmoe 136 %, node
325 %). Held-out one-step accuracy does not imply correct ignition in a reactor rollout; S3/S4 test that.
