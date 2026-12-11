"""E2f table c_i vs r_i and E2f-a/b numbers -> results/e2f/table.csv (+ printed)."""
import json, re, numpy as np, pandas as pd
SL0 = 0.356314; E = "/home/ubuntu/runs/e2f"; R = "/home/ubuntu/e0-wt/results"
sc = pd.read_csv(f"{E}/diag/scores_models.csv").set_index("model")
dist = pd.read_csv(f"{E}/diag/flame_distance.csv", index_col=0).iloc[:, 0]
e2 = pd.read_csv(f"{R}/e2/models.csv").set_index("name")
def gate(c):
    m = re.search(r"max front shift ([\d.]+) mm, final HRR ratio ([\d.]+)", open(f"{E}/legs/caseB_e2f_{c}_2ms/gate.txt").read().splitlines()[-1])
    return float(m[1]), float(m[2])
def state55_60(log):
    v = {int(m[1]): float(m[2]) for m in re.finditer(r"epoch (\d+)/\d+ .*? state ([\d.eE+-]+)", open(log).read())}
    k = sorted(v); return np.log(v[k[-1]] / v[k[-2]]) / (k[-1] - k[-2])
rows = []
for i in range(4):
    r, c = f"r{i}", f"c{i}"
    sl = json.load(open(f"{E}/bench/{c}_p10/summary.json"))["S_L"]; sh, hr = gate(c)
    rows.append({"pair": i, "seed": 1000 + i,
                 "x_r": e2.loc[r, "x"], "x_c": sl / SL0 - 1, "S_L_c": sl,
                 "shift_r": e2.loc[r, "shift_mm"], "shift_c": sh, "HRR_r": e2.loc[r, "hrr"], "HRR_c": hr,
                 "caseB_fail_c": sh > 1 or hr < 0.5,
                 "loss_r": sc.loc[r, "total"], "loss_c": sc.loc[c, "total"], "glob_r": sc.loc[r, "glob"], "glob_c": sc.loc[c, "glob"],
                 "state_r": sc.loc[r, "state"], "state_c": sc.loc[c, "state"], "hrr_r": sc.loc[r, "hrr"], "hrr_c": sc.loc[c, "hrr"],
                 "dNN_r": dist[r], "dNN_c": dist[c],
                 "top1_eq_kmeans_r": sc.loc[r, "router_top1_eq_kmeans"], "top1_eq_kmeans_c": sc.loc[c, "router_top1_eq_kmeans"],
                 "state_rate_end_r(ep19-20)": state55_60(f"/home/ubuntu/runs/e2/models/{r}/train.log"),
                 "state_rate_end_c(ep55-60)": state55_60(f"{E}/models/{c}/train.log")})
t = pd.DataFrame(rows)
sl = json.load(open(f"{E}/bench/c0123_p10/summary.json"))["S_L"]; sh, hr = gate("c0123")
ens = {"x_c0123": sl / SL0 - 1, "S_L": sl, "shift": sh, "HRR": hr, "dNN": dist["c0123"],
       "x_e0123_E2": pd.read_csv(f"{R}/e2/subsets.csv").set_index("name").loc["e0123", "x"] if "name" in pd.read_csv(f"{R}/e2/subsets.csv").columns else np.nan}
s = {"sd_x_c": t.x_c.std(ddof=1), "mean_abs_x_c": t.x_c.abs().mean(), "sd_x_r": t.x_r.std(ddof=1), "mean_abs_x_r": t.x_r.abs().mean(),
     "mean_x_c": t.x_c.mean(), "mean_x_r": t.x_r.mean()}
t.to_csv(f"{R}/e2f/table.csv", index=False); json.dump({**s, **ens}, open(f"{R}/e2f/summary.json", "w"), indent=1, default=float)
pd.set_option("display.width", 250); print(t.round(3).T.to_string()); print(s); print(ens)
