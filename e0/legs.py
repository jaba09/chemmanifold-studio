"""E0 inventory: COVLOOP coupled legs (read-only scan of /home/ubuntu/runs/covloop) and their models."""
import glob, os, re, subprocess

R = "/home/ubuntu/runs/covloop"
SP = ['H2', 'H', 'O', 'O2', 'OH', 'H2O', 'HO2', 'H2O2', 'CH4', 'CH3', 'CO', 'CO2', 'CH2O', 'CH3OH', 'C2H2', 'C2H4',
      'C2H6', 'N2', 'NO', 'NO2', 'N2O', 'HCN']
# derived copies of a leg (ASCII conversions, partial reconstructions) and diagnostic runs, not legs of their own
SKIP = re.compile(r"(_ascii|_full)$")
DIAG = {"caseA_diag": "diagnostic re-run of the ens_s0123 Case A leg (same model, same start)",
        "caseA_fpe_test": "FPE test restart at 0.31 s, not a leg from the 0.3 s start",
        "caseA25_moe_ens_noxb_s0123_killed": "killed attempt (rc 137), superseded by caseA25_moe_ens_noxb_s0123",
        "caseA25_moe_ens_noxb_s0123_killed2": "killed attempt (rc 137), superseded by caseA25_moe_ens_noxb_s0123"}
CASEB_REF = f"{R}/caseB_smoke50"          # ARC22, steady flame at 50 ms (the start of every Case B leg)
CASEA_START = "/opt/ofb/runs/arc22/flame_ext"   # ARC22 converged flame, 0.3 s (the start of every Case A leg)
CASEA_CTRL = {"caseA_moe": f"{R}/caseA_arc22_ctrl", "caseA25_moe": f"{R}/caseA_arc22_ctrl_fix"}


def model_of(case):
    f = os.path.join(case, "constant", "chemistryProperties")
    if not os.path.exists(f):
        return None
    m = re.search(r'^\s*model\s+"([^"]+)"', open(f).read(), re.M)
    return m.group(1) if m else None


def label_of(model_path):
    d = os.path.dirname(model_path)
    return os.path.relpath(d, R)          # e.g. iter4b/ens_s0123


def running_cases():
    out = set()
    for pid in os.listdir("/proc"):
        if not pid.isdigit():
            continue
        try:
            cmd = open(f"/proc/{pid}/cmdline", "rb").read()
            if b"Foam" in cmd:
                out.add(os.path.realpath(os.readlink(f"/proc/{pid}/cwd")))
        except OSError:
            pass
    return out


def legs():
    run = running_cases()
    res = []
    for c in sorted(glob.glob(f"{R}/caseB_moe_*") + glob.glob(f"{R}/caseA_moe_*") + glob.glob(f"{R}/caseA25_moe_*")
                    + [f"{R}/caseA_diag", f"{R}/caseA_fpe_test"] + glob.glob(f"{R}/caseA25_moe_*_killed*")):
        name = os.path.basename(c)
        if SKIP.search(name) or not os.path.isdir(c):
            continue
        m = model_of(c)
        if m is None:
            continue
        case = "B" if name.startswith("caseB") else "A"
        status = "running" if os.path.realpath(c) in run else ("excluded" if name in DIAG else "done")
        if not glob.glob(os.path.join(c, "processor*")):
            status = "no_fields"
        res.append({"leg": name, "dir": c, "case": case, "model_file": m, "model": label_of(m), "status": status,
                    "note": DIAG.get(name, "")})
    seen = set()
    for r in res:                          # unique, in case of the duplicated killed globs
        if r["leg"] not in seen:
            seen.add(r["leg"])
            yield r
