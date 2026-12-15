"""Study B re-run: ML, adjusted (ell_A), Jeffreys (P_J) and P_AJ estimators of the UTPN shape.
Usage: python jeff_sim.py 5 out_p5.csv ; python jeff_sim.py 10 out_p10.csv
Requires sjs_logaD_grid.npz (python bias_coefficients.py --grid)."""
import numpy as np, time, sys, pandas as pd
from scipy import stats, optimize
from scipy.special import log_ndtr
from scipy.interpolate import CubicSpline
G = np.load("sjs_logaD_grid.npz"); csA = CubicSpline(G["LG"], G["la"]); csD = CubicSpline(G["LG"], G["lD"])
loga = lambda l: float(csA(l)); logD = lambda l: float(csD(l))
LOG2PI = np.log(2 * np.pi)
LGRID = np.r_[np.arange(-400, -60, 10.), np.arange(-60, -20, 2.), np.arange(-20, 10, 0.25), np.arange(10, 40.01, 1.)]

def ll_gl(g, lam, z, X):
    eta = X @ g; v = z * np.exp(-eta)
    return np.sum(-0.5 * (v - lam)**2 - eta) - len(z) * (log_ndtr(lam) + 0.5 * LOG2PI), v

def prof_gamma(lam, z, X, g):
    """Maximize the UTPN log-likelihood over gamma for fixed lambda (damped Newton)."""
    f, v = ll_gl(g, lam, z, X)
    for it in range(100):
        gr = X.T @ ((v - lam) * v - 1); w = 2 * v * v - lam * v
        H = (X * w[:, None]).T @ X
        try:
            ev = np.linalg.eigvalsh(H)
            if ev.min() <= 1e-10: H = H + (abs(ev.min()) + 1e-6 * max(1, ev.max())) * np.eye(len(g))
            step = np.linalg.solve(H, gr)
        except np.linalg.LinAlgError: step = gr * 1e-3
        t = 1.0
        while True:
            gn = g + t * step; fn, vn = ll_gl(gn, lam, z, X)
            if np.isfinite(fn) and fn >= f - 1e-12: break
            t *= 0.5
            if t < 1e-10: return f, g
        dec = fn - f; g, f, v = gn, fn, vn
        if np.max(np.abs(gr)) < 1e-9 or (dec < 1e-13 and t == 1.0): break
    return f, g

def fit_E(z, X):
    """Boundary (exponential) model: delta_E, ell_E(delta_E), R(delta_E), m1(delta_E)."""
    d = np.zeros(X.shape[1] - 1); Xt = X[:, 1:]; n = len(z)
    lE = lambda d: -n * np.log(np.mean(z * np.exp(-Xt @ d))) - n - np.sum(Xt @ d)
    for it in range(200):
        w = z * np.exp(-Xt @ d); pi = w / w.sum(); xb = pi @ Xt
        gr = n * (pi @ Xt) - Xt.sum(0); H = n * ((Xt - xb).T * pi) @ (Xt - xb)
        step = np.linalg.solve(H, gr); t = 1.0; f = lE(d)
        while lE(d + t * step) < f - 1e-12 and t > 1e-10: t *= 0.5
        d = d + t * step
        if np.max(abs(gr)) < 1e-10: break
    w = z * np.exp(-Xt @ d)
    return d, lE(d), np.mean(w**2) / np.mean(w)**2, w.mean()

def mu1f(l): return l + np.exp(stats.norm.logpdf(l) - log_ndtr(l))

def fit_all(z, X, p):
    n, k = X.shape; dE, lE, R, m1 = fit_E(z, X); gE = np.r_[0., dE]
    prof = np.empty(len(LGRID)); gams = [None] * len(LGRID); i0 = np.searchsorted(LGRID, 0.0)
    g = gE.copy(); g[0] = np.log(m1) - np.log(mu1f(LGRID[i0]))
    for i in list(range(i0, len(LGRID))) + list(range(i0 - 1, -1, -1)):
        l = LGRID[i]
        if i == i0 - 1: g = gams[i0].copy()
        f, g = prof_gamma(l, z, X, g.copy())
        g2 = gE.copy(); g2[0] = np.log(m1) - np.log(mu1f(l)); f2, g2 = prof_gamma(l, z, X, g2)
        if f2 > f: f, g = f2, g2
        prof[i] = f; gams[i] = g.copy()
    pf = lambda l: prof_gamma(l, z, X, gams[np.argmin(abs(LGRID - l))].copy())
    pens = {"ML": lambda l: 0.0, "A": lambda l: -p / 2 * loga(l),
            "J": lambda l: p / 2 * loga(l) + 0.5 * logD(l), "AJ": lambda l: -p / 2 * loga(l) + 0.5 * logD(l)}
    out = {"RE": R, "lE": lE}
    for nm, P in pens.items():
        vals = prof + np.array([P(l) for l in LGRID]); i = int(np.argmax(vals))
        lo = LGRID[max(i - 1, 0)]; hi = LGRID[min(i + 1, len(LGRID) - 1)]
        r = optimize.minimize_scalar(lambda l: -(pf(l)[0] + P(l)), bounds=(lo, hi), method="bounded", options=dict(xatol=1e-7))
        val = -r.fun
        exists = (val > lE + 1e-6) if nm in ("ML", "A") else True
        if nm == "ML" and R < 2: exists = True
        out[nm] = dict(lam=r.x if exists else -np.inf, val=val, edge=(i == 0) or (i == len(LGRID) - 1), exists=exists)
    return out

def make_design(n, p, rng):
    Zl = rng.standard_normal((n, p)); nc = int(np.ceil(p / 2)); Xc = Zl.copy(); Xc[:, nc:] = (Zl[:, nc:] > 0) * 1.0
    Xc = Xc - Xc.mean(0)
    d = np.array([(0.5 if j % 2 == 0 else 0.3) * (1 if j % 2 == 0 else -1) for j in range(p)]) / np.sqrt(p); d[nc:] *= 2
    return np.column_stack([np.ones(n), Xc]), d

def rtpn(lam, size, rng):
    u = rng.uniform(size=size); return lam + stats.norm.ppf(stats.norm.cdf(-lam) + u * stats.norm.cdf(lam))

def run(p, seed, reps=300, out=None):
    rows = []
    for lam in [-1, 0.75, 3]:
        for n in [50, 100, 200]:
            rng = np.random.default_rng([seed, p, int(lam * 100) + 1000, n]); X, d = make_design(n, p, rng)
            for r in range(reps):
                z = np.exp(-1 + X[:, 1:] @ d) * rtpn(lam, n, rng); o = fit_all(z, X, p)
                row = dict(p=p, lam0=lam, n=n, rep=r, RE=o["RE"])
                for nm in ["ML", "A", "J", "AJ"]:
                    row[nm + "_lam"] = o[nm]["lam"]; row[nm + "_ex"] = o[nm]["exists"]; row[nm + "_edge"] = o[nm]["edge"]
                rows.append(row)
            print(p, lam, n, time.strftime("%H:%M:%S"), flush=True)
    pd.DataFrame(rows).to_csv(out, index=False)

if __name__ == "__main__":
    run(int(sys.argv[1]), 2026, out=sys.argv[2])
