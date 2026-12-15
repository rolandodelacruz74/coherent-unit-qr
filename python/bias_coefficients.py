"""Second-order bias coefficients b0, b, bA and Jeffreys terms bJ, bJ0 (high precision).
Usage: python bias_coefficients.py [--grid]   (--grid writes sjs_logaD_grid.npz for jeff_sim.py)"""
import numpy as np, mpmath as mp, sys
mp.mp.dps = 60

def moms(lam, K=8):
    lam = mp.mpf(lam); h = mp.npdf(lam) / mp.ncdf(lam); m = [mp.mpf(1), lam + h]
    for k in range(2, K + 1): m.append(lam * m[k - 1] + (k - 1) * m[k - 2])
    return m, h

def quants(lam):
    m, h = moms(lam); mu1, mu2 = m[1], m[2]; a = 1 + mu2; v = mu2 - mu1**2; D = a * v - mu1**2
    return dict(m=m, h=h, mu1=mu1, mu2=mu2, a=a, v=v, D=D)

def E(poly, m): return sum(c * m[k] for k, c in poly.items())

def pmul(p, q):
    r = {}
    for i, a in p.items():
        for j, b in q.items(): r[i + j] = r.get(i + j, 0) + a * b
    return r

def coxsnell_b0(lam):
    """Cox-Snell second-order bias (times n) of (alpha, lambda) in the homogeneous TPN model."""
    Q = quants(lam); m = Q["m"]; lam = mp.mpf(lam); h = Q["h"]; v = Q["v"]
    lu = {0: {2: 1, 1: -lam, 0: -1}, 1: {1: 1, 0: -Q["mu1"]}}
    l2 = {(0, 0): {2: -2, 1: lam}, (0, 1): {1: -1}, (1, 1): {0: -v}}
    vp = h * (lam + h) * (lam + 2 * h) - h
    l3 = {(0, 0, 0): {2: 4, 1: -lam}, (0, 0, 1): {1: 1}, (0, 1, 1): {0: 0}, (1, 1, 1): {0: -vp}}
    L2 = lambda r, t: l2[tuple(sorted((r, t)))]
    L3 = lambda r, t, u: l3[tuple(sorted((r, t, u)))]
    I = mp.matrix([[Q["a"], Q["mu1"]], [Q["mu1"], v]]); Ii = I**-1
    b = []
    for s in range(2):
        tot = 0
        for r in range(2):
            for t in range(2):
                for u in range(2):
                    tot += Ii[s, r] * Ii[t, u] * (E(pmul(L2(r, t), lu[u]), m) + E(L3(r, t, u), m) / 2)
        b.append(tot)
    return b

def bfun(lam):
    Q = quants(lam); l = mp.mpf(lam); h = Q["h"]; ap = 2 * l + h - l * h * Q["mu1"]
    b = Q["mu1"] * Q["mu2"] / (Q["a"] * Q["D"]); bA = (Q["mu1"] * Q["mu2"] / Q["a"] - ap / 2) / Q["D"]
    Dp = mp.diff(lambda x: quants(x)["D"], l); bJ0 = Q["a"] * Dp / (2 * Q["D"]**2)
    bJ = b + ap / (2 * Q["D"])
    return float(b), float(bA), float(bJ0), float(bJ)

if __name__ == "__main__":
    for lam in [-1, 0.75, 3]:
        b0 = float(coxsnell_b0(lam)[1]); b, bA, bJ0, bJ = bfun(lam)
        print(lam, "b0=%.2f b=%.2f bA=%.2f bJ=%.2f b0+bJ0=%.2f" % (b0, b, bA, bJ, b0 + bJ0))
    if "--grid" in sys.argv:
        mp.mp.dps = 80
        LG = np.r_[np.arange(-500, -60, 0.5), np.arange(-60, 60.0001, 0.01)]
        la = [float(mp.log(quants(l)["a"])) for l in LG]; lD = [float(mp.log(quants(l)["D"])) for l in LG]
        np.savez("sjs_logaD_grid.npz", LG=LG, la=np.array(la), lD=np.array(lD))
