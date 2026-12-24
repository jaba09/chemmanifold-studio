#!/usr/bin/env python3
"""1D test bench (plan "A hypothesis-driven plan to replace COVLOOP", experiment E1).

Two 1D OpenFOAM cases with the same solver (rhoReactingBuoyantLeFoam, constant Lewis), species, thermo and
chemistry plug-ins as the COVLOOP burners, so that a surrogate runs here exactly as it runs in Case A/B:

  premixed : freely propagating CH4/air flame. Inlet y = 0 with fresh gas at u_in (default = ARC22 S_L of the
             own 1D solver), outlet y = Ly. Start: tanh profile fresh -> HP equilibrium (majors only, NOx = 0)
             at y0. With ARC22 the front stays near y0; a surrogate's S_L error shows as a front drift
             dy_f/dt = u_in - S_L(model) (both at the fresh side).
  mixlayer : time-developing 1D diffusion flame. Closed end y = 0 (wall, adiabatic), outlet y = Ly. Mixture
             fraction Z(y) = 0.5 erfc((y - y0)/delta0) (fuel at the wall side), each cell started at the
             Burke-Schumann state of its Z (complete combustion, no radicals, NOx = 0), so the flame is lit at
             t = 0 and then thickens by diffusion: a non-premixed analogue for Case A (peak T, integrated HRR
             vs time). (An HP-equilibrium start is wrong on the rich side: the equilibrium of pure CH4 has no
             CH4 left, and dropping the non-major species leaves pure H2 there.)

Chemistry: --model arc22 (DI, arcChemStep) or --model DIR (userChemStep with DIR/chemmanifold_model.txt, pure
surrogate, T_freeze 450, no OOD fallback, as openfoam/covloop/caseA/run_legA.sh).
Gravity is off. Fields are written in ASCII every --write seconds; analyse with bench1d_analyse.py.

Usage: python3 make_case_1d.py OUT --mode premixed|mixlayer [--phi 1.0] [--uin auto] [--res 25e-6]
                                   [--Ly 0.02] [--y0 8e-3|6e-3] [--delta0 3e-3] [--end 0.01] [--write 2e-4] [--model arc22|DIR]
                                   [--maxDeltaT 1e-5] [--maxCo 0.4]
"""
import argparse, os, shutil, sys, warnings
warnings.filterwarnings("ignore", message=".*outside valid range.*")
import numpy as np
import cantera as ct
from scipy.special import erfc

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "slitBurner"))
from make_case import hdr, SPECIES, MAJORS, ARC_CASE  # noqa: E402

SKEL = os.path.join(HERE, "..", "..", "mechanisms", "arc_gri30_nox22", "gri30_skel43.yaml")
AIR = "O2:0.21, N2:0.79"
SL_ARC = {0.7: 0.1909, 1.0: 0.3701, 1.3: 0.2291}  # own 1D solver, constant Lewis (VALIDATION.md)


def mix_state(g, Z, T_fuel=298.0, T_ox=298.0, burnt=True):
    """Return (T, Y dict) of the fuel/air mixture at mixture fraction Z; burnt: Burke-Schumann state (complete
    combustion CH4 + 2 O2 -> CO2 + 2 H2O of the deficient reactant, adiabatic at the mixing enthalpy, no
    dissociation: fuel + products on the rich side, air + products on the lean side)."""
    fuel = ct.Solution(SKEL); fuel.TPX = T_fuel, ct.one_atm, "CH4:1"
    ox = ct.Solution(SKEL); ox.TPX = T_ox, ct.one_atm, AIR
    Y = Z * fuel.Y + (1 - Z) * ox.Y
    h = Z * fuel.enthalpy_mass + (1 - Z) * ox.enthalpy_mass
    if burnt:
        W = g.molecular_weights; i = g.species_index
        n = Y / W                                    # kmol/kg
        e = min(n[i("CH4")], 0.5 * n[i("O2")])       # reaction extent
        n[i("CH4")] -= e; n[i("O2")] -= 2 * e; n[i("CO2")] += e; n[i("H2O")] += 2 * e
        Y = np.maximum(n * W, 0.0); Y /= Y.sum()
    g.HPY = h, ct.one_atm, Y
    out = {s: g.Y[g.species_index(s)] for s in SPECIES}
    tot = sum(out.values())
    return g.T, {s: v / tot for s, v in out.items()}


def nonuniform(name, dims, values, bc, cls="volScalarField"):
    s = hdr(cls, name, "0") + "dimensions %s;\n\ninternalField nonuniform List<scalar>\n%d\n(\n" % (dims, len(values))
    s += "\n".join("%.10g" % v for v in values) + "\n)\n;\n\nboundaryField\n{\n"
    for patch, body in bc.items():
        s += "    %s\n    {\n%s    }\n" % (patch, "".join("        %s\n" % l for l in body))
    return s + "}\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--mode", choices=("premixed", "mixlayer"), required=True)
    ap.add_argument("--phi", type=float, default=1.0)
    ap.add_argument("--uin", default="auto")
    ap.add_argument("--Tu", type=float, default=298.0, help="premixed fresh-gas temperature [K]")
    ap.add_argument("--res", type=float, default=25e-6)
    ap.add_argument("--Ly", type=float, default=0.02)
    ap.add_argument("--y0", type=float, default=None, help="front / mixing-layer centre [m] (8 mm premixed, 6 mm mixlayer)")
    ap.add_argument("--delta0", type=float, default=3e-3, help="mixlayer initial erfc thickness [m]")
    ap.add_argument("--end", type=float, default=0.01)
    ap.add_argument("--write", type=float, default=None, help="field write interval (default: end time only)")
    ap.add_argument("--profiles", type=float, default=1e-3, help="line-sample interval of T/Qdot/species [s]")
    ap.add_argument("--model", default="arc22")
    ap.add_argument("--maxDeltaT", type=float, default=1e-5)
    ap.add_argument("--maxCo", type=float, default=0.4)
    ap.add_argument("--projection", choices=("abundance", "uniform", "clip"), default=None,
                    help="userChemStep projection entry (needs the E1 build of libuserChemStep; omitted = default)")
    ap.add_argument("--noxsub", action="store_true",
                    help="ANNBENCH S7a: noxSubModel on (needs the lib4 build of libuserChemStep, -arc)")
    ap.add_argument("--outlet", choices=("fixed", "wave"), default="wave",
                    help="p_rgh outlet: fixed 101325 (reflecting) or waveTransmissive (default)")
    ap.add_argument("--lInf", type=float, default=0.02, help="waveTransmissive relaxation length [m]")
    a = ap.parse_args()
    if a.y0 is None:
        a.y0 = 0.008 if a.mode == "premixed" else 0.006
    if a.write is None:
        a.write = a.end
    out = a.out
    for d in ("0.orig", "constant", "system"):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    N = int(round(a.Ly / a.res)); dz = a.res
    y = (np.arange(N) + 0.5) * a.res
    g = ct.Solution(SKEL)

    if a.mode == "premixed":
        g.TP = a.Tu, ct.one_atm; g.set_equivalence_ratio(a.phi, "CH4", AIR)
        fresh = {s: g.Y[g.species_index(s)] for s in SPECIES}; Tu = a.Tu
        g.equilibrate("HP"); Tb = g.T
        burnt = {s: (g.Y[g.species_index(s)] if s in MAJORS else 0.0) for s in SPECIES}
        tb = sum(burnt.values()); burnt = {s: v / tb for s, v in burnt.items()}
        w = 0.5 * (1 + np.tanh((y - a.y0) / 1.5e-4))  # 0 fresh -> 1 burnt
        T = Tu + (Tb - Tu) * w
        Yf = {s: fresh[s] + (burnt[s] - fresh[s]) * w for s in SPECIES}
        uin = SL_ARC.get(round(a.phi, 2), 0.3) if a.uin == "auto" else float(a.uin)
        lo = ["type fixedValue;", "value uniform %g;"]
        bcT = {"inlet": ["type fixedValue;", "value uniform %g;" % Tu],
               "outlet": ["type inletOutlet;", "inletValue uniform %g;" % Tb, "value uniform %g;" % Tb],
               "frontAndBack": ["type empty;"]}
        bcY = lambda s: {"inlet": ["type fixedValue;", "value uniform %.10g;" % fresh[s]],
                         "outlet": ["type inletOutlet;", "inletValue uniform %.10g;" % burnt[s], "value uniform %.10g;" % burnt[s]],
                         "frontAndBack": ["type empty;"]}
        Ubc = "    inlet { type fixedValue; value uniform (0 %g 0); }\n" % uin
        inlet_type = "patch"
        info = "premixed phi %g, u_in %.4f m/s, Tu %g K, Tb %.1f K, Y_CH4_u %.8f" % (a.phi, uin, Tu, Tb, fresh["CH4"])
    else:
        Zs = 0.5 * erfc((y - a.y0) / a.delta0)
        T = np.empty(N); Yf = {s: np.empty(N) for s in SPECIES}
        for i, Z in enumerate(Zs):
            Ti, Yi = mix_state(g, Z)
            T[i] = Ti
            for s in SPECIES:
                Yf[s][i] = Yi[s]
        bcT = {"inlet": ["type zeroGradient;"],
               "outlet": ["type inletOutlet;", "inletValue uniform 298;", "value uniform 298;"],
               "frontAndBack": ["type empty;"]}
        _, airY = mix_state(g, 0.0, burnt=False)
        bcY = lambda s: {"inlet": ["type zeroGradient;"],
                         "outlet": ["type inletOutlet;", "inletValue uniform %.10g;" % airY[s], "value uniform %.10g;" % airY[s]],
                         "frontAndBack": ["type empty;"]}
        Ubc = "    inlet { type noSlip; }\n"
        inlet_type = "wall"
        info = "mixlayer y0 %g m, delta0 %g m, peak T0 %.1f K" % (a.y0, a.delta0, T.max())

    o = os.path.join(out, "0.orig")
    open(os.path.join(o, "T"), "w").write(nonuniform("T", "[0 0 0 1 0 0 0]", T, bcT))
    for s in SPECIES:
        open(os.path.join(o, s), "w").write(nonuniform(s, "[0 0 0 0 0 0 0]", Yf[s], bcY(s)))
    open(os.path.join(o, "Ydefault"), "w").write(hdr("volScalarField", "Ydefault", "0") +
        "dimensions [0 0 0 0 0 0 0];\n\ninternalField uniform 0;\n\nboundaryField\n{\n    \".*\" { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n")
    for nm, typ in (("p", "calculated;\n        value $internalField"), ("p_rgh", None)):
        body = hdr("volScalarField", nm, "0") + "dimensions [1 -1 -2 0 0 0 0];\n\ninternalField uniform 101325;\n\nboundaryField\n{\n"
        if nm == "p":
            body += "    \".*\" { type calculated; value $internalField; }\n"
        else:
            body += "    inlet { type fixedFluxPressure; value $internalField; }\n"
            if a.outlet == "fixed":
                body += "    outlet { type prghPressure; p uniform 101325; value $internalField; }\n"
            else:   # partially non-reflecting (advective wave) outlet: damps the duct's quarter-wave mode
                body += ("    outlet { type waveTransmissive; field p_rgh; phi phi; rho rho; psi thermo:psi; "
                         "gamma 1.3; fieldInf 101325; lInf %g; value $internalField; }\n" % a.lInf)
        body += "    frontAndBack { type empty; }\n}\n"
        open(os.path.join(o, nm), "w").write(body)
    open(os.path.join(o, "U"), "w").write(hdr("volVectorField", "U", "0") +
        "dimensions [0 1 -1 0 0 0 0];\n\ninternalField uniform (0 0 0);\n\nboundaryField\n{\n" + Ubc +
        "    outlet { type pressureInletOutletVelocity; value uniform (0 0 0); }\n    frontAndBack { type empty; }\n}\n")

    s = os.path.join(out, "system")
    open(os.path.join(s, "blockMeshDict"), "w").write(hdr("dictionary", "blockMeshDict", "system") + f"""scale 1;
vertices ( (0 0 0) ({dz} 0 0) ({dz} {a.Ly} 0) (0 {a.Ly} 0) (0 0 {dz}) ({dz} 0 {dz}) ({dz} {a.Ly} {dz}) (0 {a.Ly} {dz}) );
blocks ( hex (0 1 2 3 4 5 6 7) (1 {N} 1) simpleGrading (1 1 1) );
boundary
(
    inlet  {{ type {inlet_type}; faces ((0 1 5 4)); }}
    outlet {{ type patch; faces ((3 7 6 2)); }}
    frontAndBack {{ type empty; faces ((0 3 2 1) (4 5 6 7) (0 4 7 3) (1 2 6 5)); }}
);
""")
    c = os.path.join(out, "constant")
    for f in ("reactions", "thermo.compressibleGas", "speciesDiffusion"):
        shutil.copy(os.path.join(ARC_CASE, f), os.path.join(c, f))
    open(os.path.join(c, "g"), "w").write(hdr("uniformDimensionedVectorField", "g", "constant") +
                                          "dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n")
    open(os.path.join(c, "turbulenceProperties"), "w").write(hdr("dictionary", "turbulenceProperties", "constant") + "simulationType laminar;\n")
    open(os.path.join(c, "combustionProperties"), "w").write(hdr("dictionary", "combustionProperties", "constant") +
                                                            "combustionModel laminar;\nlaminarCoeffs { }\n")
    shutil.copy(os.path.join(HERE, "thermophysicalProperties"), os.path.join(c, "thermophysicalProperties"))
    if a.model == "arc22":
        chem = """chemistryType { solver arcChemStep; method standard; }
chemistry           on;
initialChemicalTimeStep 1e-08;
arcChemStepCoeffs { kernel original; solver Rosenbrock34; absTol 1e-9; relTol 1e-4; T_freeze 0; project true; reportCalls 0; }
"""
        libs = "arcChemStep"
    else:
        mdl = os.path.abspath(a.model)
        proj = "\n    projection   %s;" % a.projection if a.projection else ""
        if a.noxsub:
            proj += "\n    noxSubModel  on;"
        chem = f"""chemistryType {{ solver userChemStep; method standard; }}
chemistry           on;
initialChemicalTimeStep 1e-07;
odeCoeffs {{ solver Rosenbrock34; absTol 1e-9; relTol 1e-4; }}
userChemStepCoeffs
{{
    model        "{mdl}/chemmanifold_model.txt";
    T_freeze     450;
    maxSubsteps  50;
    oodAction    0;
    checkOOD     true;
    oodFallback  false;
    reportCalls  0;
    shadowEvery  0;{proj}
}}
"""
        libs = "userChemStep"
    open(os.path.join(c, "chemistryProperties"), "w").write(hdr("dictionary", "chemistryProperties", "constant") + chem)
    open(os.path.join(s, "controlDict"), "w").write(hdr("dictionary", "controlDict", "system") + f"""application rhoReactingBuoyantLeFoam;
libs ({libs});
startFrom latestTime;
startTime 0;
stopAt endTime;
endTime {a.end};
deltaT 1e-8;
adjustTimeStep yes;
maxCo {a.maxCo};
maxDeltaT {a.maxDeltaT};
writeControl adjustable;
writeInterval {a.write};
purgeWrite 0;
writeFormat ascii;
writePrecision 10;
timeFormat general;
timePrecision 8;
runTimeModifiable true;

functions
{{
    integ
    {{
        type            volFieldValue;
        libs            ( fieldFunctionObjects );
        writeControl    timeStep;
        writeInterval   1;
        writeFields     false;
        log             false;
        regionType      all;
        operation       volIntegrate;
        fields          ( Qdot CH4 T );
    }}
    Tmax
    {{
        type            fieldMinMax;
        libs            ( fieldFunctionObjects );
        writeControl    timeStep;
        writeInterval   1;
        log             false;
        location        true;
        mode            magnitude;
        fields          ( T );
    }}
    profiles
    {{
        type            sets;
        libs            ( sampling );
        writeControl    adjustableRunTime;
        writeInterval   {a.profiles};
        log             false;
        setFormat       raw;
        interpolationScheme cell;
        fields          ( T Qdot CH4 O2 CO NO OH );
        sets
        {{
            line {{ type midPoint; axis y; start ({dz/2} 0 {dz/2}); end ({dz/2} {a.Ly} {dz/2}); }}
        }}
    }}
}}
""")
    shutil.copy(os.path.join(HERE, "fvSchemes"), os.path.join(s, "fvSchemes"))
    shutil.copy(os.path.join(HERE, "fvSolution"), os.path.join(s, "fvSolution"))
    open(os.path.join(out, "Allrun"), "w").write("""#!/bin/sh
# 1D bench case (openfoam/bench1d). Serial.
cd "${0%/*}" || exit 1
set -e
blockMesh > log.blockMesh 2>&1
rm -rf 0 && cp -r 0.orig 0
rhoReactingBuoyantLeFoam > log.solver 2>&1
""")
    os.chmod(os.path.join(out, "Allrun"), 0o755)
    open(os.path.join(out, "CASE_INFO.txt"), "w").write("%s; cells %d at %g m; model %s%s; end %g s; outlet %s lInf %g; maxDeltaT %g maxCo %g\n"
                                                        % (info, N, a.res, a.model, " projection " + a.projection if a.projection else "", a.end, a.outlet, a.lInf, a.maxDeltaT, a.maxCo))
    print(open(os.path.join(out, "CASE_INFO.txt")).read().strip())


if __name__ == "__main__":
    main()
