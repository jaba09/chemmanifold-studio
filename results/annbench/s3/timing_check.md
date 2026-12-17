# ANNBENCH timing check: why does ens_moe cost 6.6x the S1 MoE? (sim1, 17 Dec 2026)

Script scripts/55_annbench_timing.py: us_per_state exactly as scripts/52 (1 thread, the first 4096 active pairs (T >= 450 K)
of s3/split/heldout.npz, one warm-up call, 3 timed calls of model.rate), repeated 5 times; the same batch for every model
(the S1 MoE was originally timed on the S1 held-out file). Pinned to core 3 at normal priority. sim1 was NOT idle: the
E12 training (4 jobs, nice 19) held all 16 cores, so absolute numbers are 15-20 % above the original ones (ens_resfilm
150 vs 125 us); all models were measured under the same conditions, so the ratios hold. Raw: timing_check.json.

| Model | median us/state | min - max | path |
| --- | --- | --- | --- |
| S3 moe_s1000 | 76.1 | 75.6 - 76.4 | numpy CPUFastMoE (moe.npz) |
| S3 moe_s1001 | 75.5 | 75.4 - 75.8 | numpy |
| S3 moe_s1002 | 72.6 | 72.4 - 73.0 | numpy |
| S3 moe_s1003 | 72.0 | 71.9 - 72.3 | numpy |
| S3 ens_moe (mean of 4) | 291.1 | 286.2 - 297.3 | 4 x numpy |
| S3 resfilm_s1000..s1003 | 37.4 - 37.5 | 37.4 - 37.7 | torch (BenchSurrogate) |
| S3 ens_resfilm | 150.4 | 150.2 - 150.6 | 4 x torch |
| S1 moe (single) | 49.3 | 49.2 - 49.4 | numpy |

Ratios: ens_moe / mean S3 moe member = 291.1 / 74.0 = 3.9; ens_resfilm / member = 4.0. The ensemble itself costs 4x its own
members, as for every family. The 6.6x of the paper compares ens_moe with the S1 MoE, whose single model is 1.5x cheaper than
an S3 MoE member (49.3 vs 74.0 us here).

Why the S3 members are slower (same architecture, K = 6 experts, top-2 routing, gate tau 2.5):

| | S1 moe | S3 moe members |
| --- | --- | --- |
| top-1 split over 6 experts (4096 states) | 429 / 61 / 1611 / 484 / 162 / 1349 | e.g. 578 / 0 / 2109 / 189 / 0 / 1220 (2 experts unused) |
| boundary states (w2 > 0: second expert evaluated) | 2119 (52 %) | 3205 - 3424 (78 - 84 %) |
| batched expert calls per rate call | 12 | 10 - 11 |
| per-state expert calls of the discrepancy diagnostic | 2119 | 3205 - 3424 |
| us/state full / without the discrepancy loop | 49.1 / 18.7 | 71.6 - 75.3 / 24.9 - 25.7 |

CPUFastMoE.rate computes, besides the blended rate, the trust diagnostics of the tri-modal gate; the inter-expert discrepancy
re-evaluates expert 1 for every boundary state one state at a time (a Python loop of single-row matrix products). This loop
is two thirds of the MoE's offline time (S3 members: 47-50 of 72-76 us; S1: 30 of 49 us), it does not change the rate, and its
cost scales with the boundary share. The S3 members (converged recipe, 60 joint epochs) blend two experts in 78-84 % of the
test states vs 52 % for the S1 model, so they make 1.5-1.6x more single-state calls. Without the loop an S3 member costs
about 25 us/state and the ensemble about 100 us/state. The C plug-in cost was not measured here.
