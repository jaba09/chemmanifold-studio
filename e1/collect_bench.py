#!/usr/bin/env python3
"""E1: collect the 1D bench runs (/home/ubuntu/runs/bench1d/bench1d_summary.jsonl + each case's bench1d.csv) into
  results/e1/bench_validation.csv  ARC22 premixed phi 0.7/1.0/1.3 (S_L vs own-solver) and ARC22 mixlayer
  results/e1/bench_models.csv      stage 2: per model, premixed phi 1.0 (drift, S_L) and mixlayer (peak T, HRR)
                                   each against the ARC22 runs of the same setup
  results/e1/bench_dt.csv          stage 2 H8: ARC22 and ens_s0123 premixed phi 1.0 at dt x0.5 / x1 / x2
  results/e1/projection.csv        stage 3: bench rows per model x projection (abundance = the stage-2 run)
                                   joined with the one-step band bias (projection_bands.csv, band 'all')
  results/e1/bench_mix_hrr.csv     integrated HRR [W/m2] and peak T of every mixlayer run on a 0.1 ms grid
Times: the premixed drift is fitted over the late half (t >= 5 ms) of each 10 ms run; mixlayer metrics at 1, 2, 5,
10 ms and the time integral of HRR over 0-10 ms (Q_int)."""
import json, os, re, sys
import numpy as np
import pandas as pd

B = "/home/ubuntu/runs/bench1d"; OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "e1")
SL_OWN = {0.7: 0.1909, 1.0: 0.3701, 1.3: 0.2291}


def load():
    rows = {}
    for f in (f"{B}/bench1d_summary.jsonl", f"{B}/smoke/bench1d_summary.jsonl"):
        if os.path.exists(f):
            for line in open(f):
                d = json.loads(line); rows[d["case"]] = d   # last entry per case wins
    return rows


def model_of(info):
    m = re.search(r"model (\S+?)(?: projection (\w+))?; end", info)
    mdl = m.group(1); mdl = "arc22" if mdl == "arc22" else os.path.relpath(mdl, "/home/ubuntu/runs/covloop")
    return mdl, (m.group(2) or "abundance")


def flat(d):
    out = {k: v for k, v in d.items() if k != "info"}
    mdl, proj = model_of(d.get("info", "model ?; end"))
    out.update(model=mdl, projection=proj)
    return out


def main():
    S = load(); os.makedirs(OUT, exist_ok=True)
    val = []
    for c in sorted(S):
        if c.startswith("arc22_") or c.startswith("diag_arc22") or c.startswith("dt_arc22"):
            r = flat(S[c])
            if "S_L" in r:
                phi = float(re.search(r"phi ([\d.]+)", S[c]["info"]).group(1))
                late = {}
                f = f"{B}/{c}/bench1d.csv"
                if os.path.exists(f):
                    x = np.loadtxt(f, delimiter=",", skiprows=1)
                    for a in range(2, int(round(x[-1, 0] * 1e3)), 2):
                        m = (x[:, 0] >= a * 1e-3) & (x[:, 0] <= (a + 2) * 1e-3)
                        late[f"S_L_{a}_{a + 2}ms"] = r["uin"] - np.polyfit(x[m, 0], x[m, 1], 1)[0]
                dt = re.search(r"maxDeltaT ([\d.eE+-]+) maxCo ([\d.eE+-]+)", S[c]["info"])
                tu = re.search(r"Tu ([\d.]+) K", S[c]["info"])
                r.update(phi=phi, S_L_own=SL_OWN[phi], S_L_rel_err=r["S_L"] / SL_OWN[phi] - 1,
                         res_m=float(re.search(r"cells \d+ at ([\d.eE+-]+) m", S[c]["info"]).group(1)),
                         maxDeltaT=float(dt.group(1)), maxCo=float(dt.group(2)), Tu=float(tu.group(1)) if tu else 298.0, **late)
            val.append(r)
    pd.DataFrame(val).to_csv(f"{OUT}/bench_validation.csv", index=False, float_format="%.6g")
    ref_p, ref_m = S.get("arc22_p10"), S.get("arc22_mix")
    mods = []
    for c, d in sorted(S.items()):
        if not c.startswith("m_"):
            continue
        r = flat(d); r["bench"] = "premixed" if c.endswith("_p10") else "mixlayer"
        if r["bench"] == "premixed" and ref_p and "S_L" in r:
            r.update(drift_arc22=ref_p["drift"], S_L_arc22=ref_p["S_L"], S_L_rel_to_arc22=r["S_L"] / ref_p["S_L"] - 1)
        if r["bench"] == "mixlayer" and ref_m and "Tmax_peak" in r:
            for k in ("Tmax_1ms", "Tmax_2ms", "Tmax_5ms", "Tmax_10ms"):
                r["d" + k] = r[k] - ref_m[k]
            for k in ("HRR_int_1ms", "HRR_int_2ms", "HRR_int_5ms", "HRR_int_10ms", "Q_int_J_m2"):
                r[k + "_ratio"] = r[k] / ref_m[k]
        mods.append(r)
    pd.DataFrame(mods).to_csv(f"{OUT}/bench_models.csv", index=False, float_format="%.6g")
    dts = []
    for c, d in sorted(S.items()):
        if c.startswith("dt_") or c in ("arc22_p10", "m_iter4b__ens_s0123_p10"):
            r = flat(d)
            r["dt_scale"] = 0.5 if c.endswith("_x05") else (2.0 if c.endswith("_x2") else 1.0)
            dts.append(r)
    pd.DataFrame(dts).to_csv(f"{OUT}/bench_dt.csv", index=False, float_format="%.6g")
    pj = []
    for c, d in sorted(S.items()):
        if not (c.startswith("pj_") or c.startswith("m_")):
            continue
        r = flat(d)
        if r["model"] not in ("iter4b/ens_s0123", "iter5b/ens_noxb_s0123", "iter4b/seed_s0", "iter4b/seed_s1",
                              "iter4b/seed_s2", "iter4b/seed_s3", "iter4/elem_s0"):
            continue
        r["bench"] = "premixed" if c.endswith("_p10") else "mixlayer"
        if r["bench"] == "premixed" and ref_p and "S_L" in r:
            r["S_L_rel_to_arc22"] = r["S_L"] / ref_p["S_L"] - 1
        if r["bench"] == "mixlayer" and ref_m and "Tmax_peak" in r:
            r["dTmax_10ms"] = r["Tmax_10ms"] - ref_m["Tmax_10ms"]
            r["Q_int_ratio"] = r["Q_int_J_m2"] / ref_m["Q_int_J_m2"]
        pj.append(r)
    pj = pd.DataFrame(pj)
    fb = os.path.join(OUT, "projection_bands.csv")
    if len(pj) and os.path.exists(fb):
        b = pd.read_csv(fb); b = b[b.band == "all"]
        piv = {}
        for (m, p), g in b.groupby(["model", "projection"]):
            ref = g[g.field_set == "ref"]; own = g[g.field_set == "own"]
            piv[(m, p)] = {"onestep_beta_HRR_ref_mean": ref.beta_HRR.mean(), "onestep_ratio_NO_ref_mean": ref.ratio_NO.mean(),
                           "onestep_beta_HRR_own1ms_s3sample": own.beta_HRR.mean() if len(own) else np.nan,
                           **{f"onestep_elem_abs_{e}_per_ms_ref": ref[f"elem_abs_{e}_per_ms"].mean() for e in "CHON"},
                           **{f"onestep_elem_net_{e}_per_ms_ref": ref[f"elem_net_{e}_per_ms"].mean() for e in "CHON"}}
        for k in next(iter(piv.values())):
            pj[k] = [piv.get((m, p), {}).get(k, np.nan) for m, p in zip(pj.model, pj.projection)]
    pj.to_csv(f"{OUT}/projection.csv", index=False, float_format="%.6g")
    H = {}
    for c, d in S.items():
        f = f"{B}/{c}/bench1d.csv" if not os.path.exists(f"{B}/smoke/{c}") else f"{B}/smoke/{c}/bench1d.csv"
        if d.get("info", "").startswith("mixlayer") and os.path.exists(f):
            x = pd.read_csv(f); x = x[np.isclose((x.t * 1e4) % 1, 0, atol=1e-3) | np.isclose((x.t * 1e4) % 1, 1, atol=1e-3)]
            for t, h, T in zip(x.t, x.HRR_int_W_m2, x.Tmax):
                H.setdefault(round(t, 6), {})[c + ":HRR"] = h; H[round(t, 6)][c + ":Tmax"] = T
    pd.DataFrame.from_dict(H, orient="index").sort_index().rename_axis("t").to_csv(f"{OUT}/bench_mix_hrr.csv", float_format="%.6g")
    print(f"validation {len(val)}, models {len(mods)}, dt {len(dts)}, projection {len(pj)}")


if __name__ == "__main__":
    main()
