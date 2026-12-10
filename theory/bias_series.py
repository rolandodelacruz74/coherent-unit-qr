# Asymptotic expansions as lambda -> -infinity (s = -lambda) of a v - mu1^2, b(lambda), b_A(lambda),
# from the Mills-ratio expansion Phi(-s)/phi(s) = 1/s - 1/s^3 + 3/s^5 - 15/s^7 + 105/s^9 - 945/s^11 + O(s^-13).
import sympy as sp
t = sp.symbols('t', positive=True)   # t = 1/s
R = t - t**3 + 3*t**5 - 15*t**7 + 105*t**9 - 945*t**11 + 10395*t**13
N = 16
h = sp.series(1/R, t, 0, N).removeO()          # h = phi/Phi at lambda = -s
lam = -1/t
m1 = sp.expand(lam + h); m2 = sp.expand(1 + lam*m1); a = 1 + m2; v = m2 - m1**2
ap = sp.expand(2*lam + h - lam*h*m1)           # a'(lambda), using h' = -h mu1
d = sp.expand(a*v - m1**2)
def ser(e, n=12): return sp.series(e, t, 0, n)
print("h      =", ser(h, 9))
print("mu1    =", ser(m1, 9))
print("mu2    =", ser(m2, 9))
print("a'     =", ser(ap, 9))
print("det    =", ser(d, 11))
print("b      =", ser(m1*m2/(a*d), 1))     # in powers of t = 1/|lambda|
print("b_A    =", ser((m1*m2/a - ap/2)/d, 1))
print("b_A/b  =", ser(((m1*m2/a - ap/2)/d)/(m1*m2/(a*d)), 5))
