# E6: separate NOx model on top of the E2 4-member ensemble

Pre-registered in docs/experiments/LOG.md, section "E6" (66d3517). Run on sim1 between 11 Dec 2026 23:15 and 12 Dec 03:55 CET.

- **Plug-in.** `userChemStepCoeffs.noxModel` (an ensemble file) calls `cme_nox_apply` (fluent/udf/chemmanifold_ensemble.c). The NOx members' mean rate replaces the increments of NO, NO2, N2O and HCN. N2 closes the N balance, the non-N species are rescaled to sum 1, and T is solved at the input enthalpy.
- **Checks.** `parity_smoke.json` and `parity.json` (the E6 nets): C against the numpy twin `chemmanifold.moe.nox_override` on 2000 pairs gives max |dY| 2.2e-16. With the override off, the core is bit-identical to 66d3517. `plugin_offcheck.txt` covers 6 Case B plug-in steps: old lib against new lib without noxModel gives byte-identical fields.
- **Recipe.** configs/e6/recipe_nox.sh (D6 data, N-species losses only, seeds 2000-2003). Training took 75-83 min per run on 3 threads.
- **Legs.** openfoam/e6/run_e6.sh and run_leg_e6.sh. BASE is E2 e0123. Case B runs from caseB_smoke50 at 0.05 s to 0.06 s on 4 ranks. Case A runs 25 ms with FIXWALL on 8 ranks. BASE and E6 legs differ only in `noxModel`.
- **NO budgets.** scripts/34_no_budget.py with `--nox`; the JSON files hold the output. `caseB_*` and `caseA25_*` are the legs' own fields. `ref_B_*` is the ARC22 caseB_smoke50 field at 50 ms; `ref_A_*` is the ARC22 control caseA_arc22_ctrl_fix at 0.31 s. Hot means T > 1500 K.
- **Scores.** `python scripts/44_e6_nox.py score` writes e6_metrics.{json,csv} and e6_verdicts.csv.

All four predictions are refuted. The NOx networks did not learn NO: on their own hot training pairs they reach 0.15x with a median error of 0.98. The per-species standardised rate loss is dominated by flame-front spikes. E6b (results/e6b) is the follow-up.

Incident: the first BASE Case B leg failed in decomposePar because the coded inlet BC's wmake broke while the guard held the unit stopped. I moved the leg to legs/failed_caseB_base_10ms_20261212 and re-ran it with openfoam/e6/rerun_baseB.sh.
