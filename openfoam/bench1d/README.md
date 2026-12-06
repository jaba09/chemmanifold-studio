# 1D test bench (experiment E1)

Same solver, species, thermo, Lewis numbers and chemistry plug-ins as COVLOOP Case A/B, in 1D, so a surrogate
leg costs minutes instead of hours. See docs/experiments/LOG.md for the pre-registered predictions.

    python3 make_case_1d.py OUT --mode premixed --phi 1.0 [--model arc22|MODEL_DIR]
    python3 make_case_1d.py OUT --mode mixlayer            [--model arc22|MODEL_DIR]
    cd OUT && ./Allrun            # serial, needs OpenFOAM v2412 + rhoReactingBuoyantLeFoam + arcChemStep/userChemStep
    python3 bench1d_analyse.py OUT [OUT_REF]

premixed: inlet at the ARC22 speed of the own 1D solver (VALIDATION.md); with ARC22 the front should stay put,
so the front velocity in the lab frame is u_in - S_L(model) (corrected for the inlet density; see the script).
Validation step before any surrogate: ARC22 S_L from this case within 2 % of Cantera/own-solver values.
mixlayer: lit 1D diffusion flame between pure CH4 (wall side) and air; peak T and integrated heat release vs time.
