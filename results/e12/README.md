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
  (2.28 x the rollout-on E2f epochs), below 3 x, so **RE = 5** (/home/ubuntu/runs/e12/RE). The smoke was stopped after
  its joint epoch (no export) and is not used further. Expected training time per run: 24 min stage 1 + 60 x 15.8 min,
  about 16.5 h (E2f 7 h).
