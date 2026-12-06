# E0: retrospective analysis of the COVLOOP models (in progress)

Plan: "A hypothesis-driven plan to replace COVLOOP", experiment E0 (retrospective only: Python/C on saved fields and
saved models, no CFD, no training, no new sampling). Code in `e0/`; per-cell outputs in `/home/ubuntu/runs/e0/cells`
on sim1 (not committed).

Status: step 1 (outcomes.csv) done; steps 2-5 running. This README is completed at the end.

## Step 1: outcomes.csv

    nice -n 19 ~/pc_moe_nox/.venv/bin/python -u e0/s1_outcomes.py --out /home/ubuntu/runs/e0/outcomes.csv

Read from the decomposed binary fields of each leg (processor*/<t>, gathered with cellProcAddressing) and the
postProcessing monitors. Definitions are in the docstring of `e0/s1_outcomes.py`. The Case B HRR ratio and front
shifts reproduce tools/leg_gate.py (for example ens_s0123 2 ms leg: max shift 0.05 mm, HRR 1.043 at 2 ms).
