# E12: stronger chained-step (rollout) training

Pre-registered in docs/experiments/LOG.md, section "E12 stronger chained-step (rollout) training" (f5651b5).
Frozen recipe: configs/e12/recipe.sh. Run on sim1 from 17 Dec 2026.

## Timing smoke and the choice of RE (rule written before the smoke finished)

- Smoke: 1 joint epoch of d0 at RE = 5 (otherwise the recipe: seed 1000, 3 threads, cores 4-6), output
  /home/ubuntu/runs/e12/smoke (discarded). With --epochs-joint 1 the rollout loss is on from joint epoch 1.
- Reference "E2f joint epoch": E2f c0 (/home/ubuntu/runs/e2f/models/c0/train.log), whole stage 2 averaged:
  09:53:30 (end of stage 1B) -> 16:29:55 (epoch 60/60) = 396.4 min / 60 = **6.61 min per joint epoch**
  (epoch 1 without the rollout loss 3.9 min; epochs 7-60 with it 6.92 min).
- Rule: RE = 10 if the smoke's joint epoch takes more than 3 x 6.61 = 19.8 min, else RE = 5.
- **Result:** the smoke's joint epoch ran 07:51:52 -> 08:07:38 CET = **15.8 min = 2.39 x** the E2f reference
  (2.28 x the rollout-on E2f epochs), below 3 x, so **RE = 5** (/home/ubuntu/runs/e12/RE). The smoke finished on its own
  (export and selftest done, rc 0 at 08:07:42) and is not used further (kept in runs/e12/smoke). Expected training time per run: 24 min stage 1 + 60 x 15.8 min,
  about 16.5 h (E2f 7 h).

## Training run

- Driver openfoam/e12/run_e12.sh started 08:07:48 CET (unit e12-driver; driver pid 3448174 in runs/e12/driver.pid),
  guard openfoam/e11/cpuguard.py --keep none (unit e12-guard). Start-up slip: the first guard was given the
  `bash -c` wrapper pid, so it saw one unit and pinned all four trainings to cores 0-3 for about 15 s (08:08:51-08:09:06);
  I re-pinned them to 0-3 / 4-7 / 8-11 / 12-15 and restarted the guard on the real driver pid. From 08:10:06 each
  training sits alone in its block. Cost: about 1.5 min of stage 1A, no effect on the recipe.
