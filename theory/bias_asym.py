# High-precision evaluation of b(lambda), b_A(lambda) (Proposition prop:bias) and of a v - mu1^2
from mpmath import mp, mpf, npdf, ncdf
mp.dps = 80
def h(l): return npdf(l)/ncdf(l)
def parts(l):
    hh = h(l); m1 = l+hh; m2 = 1+l*m1; a = 1+m2; v = m2-m1**2
    ap = 2*l + hh - l*hh*m1          # a'(lambda), using h' = -h*mu1
    d = a*v - m1**2
    return m1, m2, a, v, ap, d
def b(l):
    m1, m2, a, v, ap, d = parts(l); return m1*m2/(a*d)
def bA(l):
    m1, m2, a, v, ap, d = parts(l); return (m1*m2/a - ap/2)/d
print("lambda  det*|l|^6  (det*l^6-4)*l^2  b/|l|^3  bA/|l|  bA/b")
for L in [10, 20, 50, 100, 400]:
    l = -mpf(L); d = parts(l)[5]
    print(L, mp.nstr(d*L**6, 10), mp.nstr((d*L**6-4)*L**2, 8), mp.nstr(b(l)/L**3, 10), mp.nstr(bA(l)/L, 10), mp.nstr(bA(l)/b(l), 6))
print("large positive lambda: b/l, bA*l, (bA/b)*l^2")
for L in [10, 40, 100, 1000]:
    l = mpf(L); print(L, mp.nstr(b(l)/L, 8), mp.nstr(bA(l)*L, 8), mp.nstr(bA(l)/b(l)*L**2, 8))
# grid maxima of |bA/b|
import itertools
def gmax(lo, hi, step):
    best = (0, None); x = mpf(lo)
    while x <= hi:
        r = abs(bA(x)/b(x))
        if r > best[0]: best = (r, x)
        x += step
    return best
for lo, hi, st in [(-60, -8, 0.05), (-8, -3, 0.01), (-3, 10, 0.005), (10, 40, 0.05), (40, 200, 0.5)]:
    r, x = gmax(lo, hi, mpf(st)); print("grid [%g,%g] step %g: max |bA/b| = %s at %s" % (lo, hi, st, mp.nstr(r, 6), mp.nstr(x, 6)))
