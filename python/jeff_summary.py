"""Tables S10 and S11 of the Supplementary Material (Study B, second part) from the output of jeff_sim.py.
Usage: python jeff_summary.py out_p5.csv out_p10.csv
Wald intervals use the expected information at the estimate; with an intercept in the design,
var(lambda-hat) = a(lambda) / {n (a v - mu1^2)(lambda)}, read from sjs_logaD_grid.npz."""
import sys, numpy as np, pandas as pd
from scipy.interpolate import CubicSpline

G = np.load("sjs_logaD_grid.npz"); csA = CubicSpline(G["LG"], G["la"]); csD = CubicSpline(G["LG"], G["lD"])
D = pd.concat([pd.read_csv(f) for f in sys.argv[1:]])
M = ["ML", "A", "J", "AJ"]; rows = []
for (p, lam0, n), g in D.groupby(["p", "lam0", "n"]):
    r = dict(p=p, lam=lam0, n=n)
    for m in M:
        est = g[m + "_lam"].to_numpy(float); e = est - lam0; fin = np.isfinite(est)
        r[m + "_medbias"] = np.median(e); r[m + "_mdae"] = np.median(np.abs(e))
        r[m + "_rmse"] = np.sqrt(np.mean(e**2)) if fin.all() else np.inf
        se = np.full(len(est), np.nan); se[fin] = np.sqrt(np.exp(csA(est[fin]) - csD(est[fin])) / n)
        r[m + "_wald"] = np.mean(fin & (np.abs(e) <= 1.96 * se))
        r[m + "_nonex"] = int((~fin).sum())
    rows.append(r)
T = pd.DataFrame(rows); T.to_csv("jeffreys_tables.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(T.round(2).to_string(index=False))
