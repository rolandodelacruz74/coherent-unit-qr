"""Revision analyses (SJS, Dec 2026): (1) joint Wald test of common slopes in linear quantile
regression of loglog(y) (Koenker-Bassett 1982; Hendricks-Koenker 1992 sandwich with Hall-Sheather
bandwidth) and its pairs-bootstrap version; (2) other members of the class for the body fat data;
(3) unit-Weibull log-log model with 1/lambda(x) linear in the covariates."""
import numpy as np, pyreadr
from scipy import stats, optimize
from scipy.optimize import linprog
from scipy.special import log_ndtr, gammaln, ndtri, digamma

D = "../data/"
bf = pyreadr.read_r(D + "bodyfat.rda")["bodyfat"]; sd = pyreadr.read_r(D + "sdac.rda")["sdac"]
wt = pyreadr.read_r(D + "water.rda")["water"]

def rq(y, X, tau):
    n, k = X.shape
    c = np.r_[np.zeros(k), tau * np.ones(n), (1 - tau) * np.ones(n)]
    r = linprog(c, A_eq=np.hstack([X, np.eye(n), -np.eye(n)]), b_eq=y,
                bounds=[(None, None)] * k + [(0, None)] * (2 * n), method="highs")
    assert r.status == 0; return r.x[:k]

def hs_bw(n, tau, alpha=0.05):
    x0 = stats.norm.ppf(tau); f0 = stats.norm.pdf(x0)
    return n**(-1 / 3) * stats.norm.ppf(1 - alpha / 2)**(2 / 3) * ((1.5 * f0**2) / (2 * x0**2 + 1))**(1 / 3)

def contrasts(m, k, slopes):
    C = []
    for i in range(1, m):
        for j in slopes:
            r = np.zeros(m * k); r[j] = -1; r[i * k + j] = 1; C.append(r)
    return np.array(C)

def joint_test(y, X, taus, slopes):
    n, k = X.shape; m = len(taus); B = []; Hinv = []
    for t in taus:
        b = rq(y, X, t); h = min(hs_bw(n, t), t - 1e-3, 1 - t - 1e-3)
        dy = X @ (rq(y, X, t + h) - rq(y, X, t - h)); f = np.maximum(0, 2 * h / np.maximum(dy, 1e-12))
        B.append(b); Hinv.append(np.linalg.inv((X * f[:, None]).T @ X / n))
    J = X.T @ X / n; V = np.zeros((m * k, m * k))
    for i in range(m):
        for j in range(m):
            V[i*k:(i+1)*k, j*k:(j+1)*k] = (min(taus[i], taus[j]) - taus[i] * taus[j]) * Hinv[i] @ J @ Hinv[j] / n
    C = contrasts(m, k, slopes); d = C @ np.concatenate(B); W = d @ np.linalg.solve(C @ V @ C.T, d)
    return np.array(B), W, C.shape[0], stats.chi2.sf(W, C.shape[0])

def boot_test(y, X, taus, slopes, Bn=999, seed=2026):
    rng = np.random.default_rng(seed); n, k = X.shape; m = len(taus)
    th0 = np.concatenate([rq(y, X, t) for t in taus]); S = []
    for b in range(Bn):
        idx = rng.integers(0, n, n); S.append(np.concatenate([rq(y[idx], X[idx], t) for t in taus]))
    C = contrasts(m, k, slopes); d = C @ th0; W = d @ np.linalg.solve(C @ np.cov(np.array(S).T) @ C.T, d)
    return W, C.shape[0], stats.chi2.sf(W, C.shape[0])

def fit_err(y, X, fam):
    """log Z = x'gamma + eps, Z = -log Y, for several laws of eps = log W; y-scale log-likelihood."""
    z = -np.log(y); L = np.log(z); k = X.shape[1]
    g0 = np.linalg.lstsq(X, L, rcond=None)[0]; s0 = np.std(L - X @ g0)
    def logf(e, par):
        if fam == "normal": return stats.norm.logpdf(e, scale=np.exp(par[0]))
        if fam == "logistic": return stats.logistic.logpdf(e, scale=np.exp(par[0]))
        if fam == "gumbelmin": return stats.gumbel_l.logpdf(e, scale=np.exp(par[0]))
        if fam == "loggamma": a = np.exp(par[0]); return a * e - np.exp(e) - gammaln(a)
        if fam == "utpn": w = np.exp(e); return stats.norm.logpdf(w - par[0]) - log_ndtr(par[0]) + e
        if fam == "skewnormal": return stats.skewnorm.logpdf(e, par[1], scale=np.exp(par[0]))
    def cdf(e, par):
        if fam == "normal": return stats.norm.cdf(e, scale=np.exp(par[0]))
        if fam == "logistic": return stats.logistic.cdf(e, scale=np.exp(par[0]))
        if fam == "gumbelmin": return stats.gumbel_l.cdf(e, scale=np.exp(par[0]))
        if fam == "loggamma": return stats.gamma.cdf(np.exp(e), np.exp(par[0]))
        if fam == "utpn": w = np.exp(e); return (stats.norm.cdf(w - par[0]) - stats.norm.cdf(-par[0])) / stats.norm.cdf(par[0])
        if fam == "skewnormal": return stats.skewnorm.cdf(e, par[1], scale=np.exp(par[0]))
    starts = {"normal": [[np.log(s0)]], "logistic": [[np.log(s0 * 0.55)]], "gumbelmin": [[np.log(s0 * 0.78)]],
              "loggamma": [[0.], [1.], [2.], [3.]], "utpn": [[0.], [2.], [6.]],
              "skewnormal": [[np.log(s0), 0.], [np.log(s0), -2], [np.log(s0), 2]]}[fam]
    def nll(t):
        v = logf(L - X @ t[:k], t[k:]); return -np.sum(v - np.log(z) + z) if np.all(np.isfinite(v)) else 1e100
    best = None
    for st in starts:
        g = g0.copy()
        if fam == "utpn":
            g[0] = np.log(np.mean(z * np.exp(-X[:, 1:] @ g0[1:]))) - np.log(st[0] + np.exp(stats.norm.logpdf(st[0]) - log_ndtr(st[0])))
        if fam == "loggamma": g[0] = g0[0] - digamma(np.exp(st[0]))
        r = optimize.minimize(nll, np.r_[g, st], method="BFGS", options=dict(gtol=1e-8, maxiter=20000))
        r = optimize.minimize(nll, r.x, method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-10, maxiter=40000))
        r = optimize.minimize(nll, r.x, method="BFGS", options=dict(gtol=1e-9, maxiter=20000))
        if best is None or r.fun < best.fun: best = r
    t = best.x; res = ndtri(np.clip(cdf(L - X @ t[:k], t[k:]), 1e-15, 1 - 1e-15))
    return dict(family=fam, logLik=-best.fun, SW_p=stats.shapiro(res).pvalue, par=t)

def fit_uw_shape(y, X, S=None):
    """Unit-Weibull log-log with 1/lambda(x) = S nu (S = X: linear; S = 1: common shape)."""
    z = -np.log(y); L = np.log(z); k = X.shape[1]; S = X if S is None else S
    g0 = np.linalg.lstsq(X, L, rcond=None)[0]; s0 = np.std(L - X @ g0) * np.sqrt(6) / np.pi
    def nll(t):
        s = S @ t[k:]
        if np.any(s <= 0): return 1e100
        e = (L - X @ t[:k]) / s
        return -np.sum(e - np.exp(e) - np.log(s) - np.log(z) + z)
    st = np.r_[g0, s0, np.zeros(S.shape[1] - 1)]; st[0] = g0[0] + np.euler_gamma * s0; best = None
    for it in range(3):
        r = optimize.minimize(nll, st, method="Nelder-Mead", options=dict(maxiter=200000, xatol=1e-10, fatol=1e-10))
        r = optimize.minimize(nll, r.x, method="BFGS", options=dict(gtol=1e-9, maxiter=20000))
        if best is None or r.fun < best.fun: best = r
        st = best.x
    return best

Xb = np.column_stack([np.ones(len(bf)), (bf.AGE - bf.AGE.mean()) / 10, bf.BMI - bf.BMI.mean(),
                      (bf.SEX == 2) * 1.0, (bf.IPAQ == 1) * 1.0, (bf.IPAQ == 2) * 1.0]); Xb[:, 3:6] -= Xb[:, 3:6].mean(0)
Xr = np.column_stack([sd.age, (sd.gender == "M") * 1.0, sd.chemo]); Xr = (Xr - Xr.mean(0)) / np.array([10, 1, 1])
Zw = np.column_stack([wt.mhdi, wt.region.astype(float), np.log(wt["pop"])])
DATA = {"bodyfat": (bf.ARMS.to_numpy(float), Xb),
        "stemcell": (sd.rcd.to_numpy(float), np.column_stack([np.ones(len(sd)), Xr])),
        "water": (wt.phpws.to_numpy(float), np.column_stack([np.ones(len(wt)), (Zw - Zw.mean(0)) / Zw.std(0, ddof=1)]))}
taus = [0.1, 0.25, 0.5, 0.75, 0.9]

if __name__ == "__main__":
    for nm, (y, X) in DATA.items():
        ll = -np.log(-np.log(y)); sl = list(range(1, X.shape[1]))
        B, W, df, p = joint_test(ll, X, taus, sl); print(nm, "Wald W=%.2f df=%d p=%.3g" % (W, df, p))
        if nm != "water": print("   bootstrap W=%.2f df=%d p=%.3g" % boot_test(ll, X, taus, sl))
    for fam in ["utpn", "gumbelmin", "loggamma", "normal", "logistic", "skewnormal"]:
        r = fit_err(*DATA["bodyfat"], fam); print("bodyfat", fam, "logLik=%.2f SW p=%.3g" % (r["logLik"], r["SW_p"]))
    for nm in ["water", "stemcell"]:
        y, X = DATA[nm]; r0 = fit_uw_shape(y, X, np.ones((len(y), 1))); r1 = fit_uw_shape(y, X)
        print(nm, "UW common shape %.2f, 1/lambda linear %.2f" % (-r0.fun, -r1.fun))
