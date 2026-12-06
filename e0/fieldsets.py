"""E0 field sets: reference ARC22 fields and each model's own coupled fields; state loading (read-only)."""
import os
import numpy as np
import foam, core
from legs import R, SP, legs, CASEB_REF, CASEA_START

BANDS = np.array([300, 450, 600, 800, 1000, 1200, 1400, 1600, 1800, 2000, 2400], float)
BAND_NAMES = [f"{int(a)}-{int(b)}" for a, b in zip(BANDS[:-1], BANDS[1:])]
RU = 8314.462618
W = np.array([core._L.arc_species_W(k) for k in range(22)]) if hasattr(core._L, "arc_species_W") else None
core._L.arc_species_W.restype = core.ctypes.c_double
W = np.array([core._L.arc_species_W(k) for k in range(22)])
HF = core.arc_h_cp(298.15)[0]                     # J/kg formation enthalpies at 298.15 K (the solver's Qdot)
A22 = core.arc_A22.A                              # kmol element / kg, rows C H O N
B_REL = (0.5, 1.0, 2.0, 10.0)                     # Case B times after the 50 ms start [ms]
A_REL = (2.5, 5.0, 10.0)                          # Case A saves after the 0.3 s start [ms] (no earlier saves exist)


def band_of(T):
    b = np.searchsorted(BANDS, T, side="right") - 1
    b[(T >= BANDS[-1])] = len(BANDS) - 2           # T >= 2400 K goes to the top band
    b[T < BANDS[0]] = -1
    return b


def bilger(Y):
    """Bilger mixture fraction, fuel = pure CH4, oxidiser = air (O2 0.233, N2 0.767)."""
    el = Y @ A22.T                                # kmol/kg C H O N
    beta = 2 * el[:, 0] + 0.5 * el[:, 1] - el[:, 2]
    bf = 2 * (1 / 16.043) + 0.5 * (4 / 16.043)
    bo = -2 * 0.233 / 31.998
    return (beta - bo) / (bf - bo)


def mesh(case):
    if case == "B":
        return (foam.read_scalar(f"{R}/caseB_anal/0.001/Cx"), foam.read_scalar(f"{R}/caseB_anal/0.001/Cy"),
                foam.read_scalar(f"{R}/caseB_moe_hrr/anal/0.052/V"))
    return (foam.read_scalar(f"{R}/caseA_diag/0.3075/Cx"), foam.read_scalar(f"{R}/caseA_diag/0.3075/Cy"),
            foam.read_scalar(f"{R}/caseA_diag/0.3075/V"))


def load_state(case_dir, t):
    c = foam.Case(case_dir)
    T = c.field(t, "T")
    p = c.field(t, "p")
    Y = np.maximum(np.stack([c.field(t, s) for s in SP], 1), 0.0)
    rho = p / (RU * T * (Y / W).sum(1))
    return {"T": T, "p": p, "Y": Y, "rho": rho, "dt": c.dt(t)}


def reference_sets():
    """(case, field_set, label, dir, time)"""
    out = [("B", "ref", f"ref_{t}", CASEB_REF, t) for t in ("0.048", "0.049", "0.05")]
    out.append(("A", "ref", "ref_0.3", CASEA_START, "0.3"))
    return out


def own_sets(include_running=False):
    """per model and case: the coupled field saves to use, (model, model_file, case, leg, dir, time, t_rel_ms).
    Case B: 0.5/1/2 ms from the model's 2 ms leg when it has one (else its 10 ms leg), 10 ms from its 10 ms leg."""
    by = {}
    for L in legs():
        if L["status"] in ("excluded", "no_fields") or (L["status"] == "running" and not include_running):
            continue
        by.setdefault((L["model"], L["case"]), []).append(L)
    out = []
    for (model, case), Ls in sorted(by.items()):
        if case == "B":
            for rel in B_REL:
                t = f"{0.05 + rel * 1e-3:.6g}"
                cand = [L for L in Ls if os.path.isdir(os.path.join(L["dir"], "processor0", t))
                        and os.path.exists(os.path.join(L["dir"], "processor0", t, "CH4"))]
                cand.sort(key=lambda L: ("10ms" in L["leg"]))      # prefer the 2 ms leg
                if cand:
                    L = cand[0]
                    out.append((model, L["model_file"], case, L["leg"], L["dir"], t, rel))
        else:
            for rel in A_REL:
                t = f"{0.3 + rel * 1e-3:.6g}"
                cand = [L for L in Ls if os.path.exists(os.path.join(L["dir"], "processor0", t, "CH4"))]
                cand.sort(key=lambda L: (not L["leg"].startswith("caseA25")))   # prefer the 25 ms (FIXWALL) leg
                if cand:
                    L = cand[0]
                    out.append((model, L["model_file"], case, L["leg"], L["dir"], t, rel))
    return out


def models_with_legs():
    m = {}
    for L in legs():
        if L["status"] not in ("excluded", "no_fields"):
            m.setdefault(L["model"], (L["model_file"], set()))[1].add(L["case"])
    return m
