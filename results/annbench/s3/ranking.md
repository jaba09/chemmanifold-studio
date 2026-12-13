# ANNBENCH S3 ensemble ranking (13 Dec 2026)

S3 (configs/annbench/s3.sh 6 2 node latent moe resfilm deeponet hetero): 4 seeds (1000-1003) per family on full D6
(1,965,699 train / 218,411 held-out, rng 0), started 12 Dec 15:01 CET, 24/24 members trained, 0 failed; scoring
done 13 Dec 09:01 CET. node hit the 7 h wall cap (kept epochs 23/25/17/25); all others ran 30 epochs.
Ensemble = blend mean of 4 members. Mean rank over nrmse_all, dT_hot_K, hrr_med_rel, |sk_bias| (lower better).

| rank | ensemble | nrmse_all | dT_hot_K | hrr_med_rel | abs sk_bias | mean rank | us/state | G0 tau err % | G0 no-ignition (of 6) | G0 spurious |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | ens_latent | 0.5794 | 1.253 | 0.0454 | 0.0036 | 1.25 | 310.4 | 44.0 | 0 | 2 |
| 2= | ens_node | 0.7202 | 1.326 | 0.0651 | 0.0085 | 2.50 | 753.9 | 594.5 | 0 | 0 |
| 2= | ens_resfilm | 0.7306 | 1.400 | 0.0215 | 0.0098 | 2.50 | 124.9 | nan | 6 | 0 |
| 4 | ens_moe (reference) | 1.2767 | 2.601 | 0.0630 | 0.0198 | 4.50 | 289.9 | nan | 6 | 0 |
| 5 | ens_hetero | 0.7957 | 1.607 | 0.0735 | 0.0329 | 5.00 | 72.4 | nan | 6 | 0 |
| 6 | ens_deeponet | 0.8074 | 2.909 | 0.0727 | 0.0255 | 5.25 | 100.3 | 60.7 | 0 | 2 |

Notes: ens_moe nrmse_all is inflated by NO (nrmse_NO 1.99; 3 of 4 moe seeds 1.28-1.80 nrmse_all). Only ens_latent
and ens_deeponet ignite all 6 G0 cases with moderate delay error; ens_node ignites all 6 but 595 % delay error;
resfilm, moe and hetero ensembles never ignite in G0.
