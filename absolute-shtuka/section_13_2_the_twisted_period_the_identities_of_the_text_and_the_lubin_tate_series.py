"""Exact checks for 13.2.111b, 13.2.111e, 13.2.111k and 13.2.111l (28 December 2026).

This program replaces section_13_2_the_twisted_period_the_identities_of_the_text_first_version.py, whose first run was stopped at the
ten-minute limit (its part (f) expanded untruncated powers). Parts (a) to (e) are the same identities; part (f) uses
truncated power series over the Gaussian rationals, as pairs of Fractions.

Pinned, all exact:
(a) diag(d, 1/d) n-(x) = n-(x/d^2) diag(d, 1/d); hence n-(y^2 z) diag(1/y, y) = diag(1/y, y) n-(z).
(b) diag(1/d, d)^-1 n-(x) diag(1/d, d) = n-(x/d^2): n-(x) fixes diag(1/d, d) L0 exactly when x/d^2 is integral.
(c) near Z, with 1/H = xj' y w and b12 = diag(xj xj', 1/(xj xj')):
    lambda~ = n-(c) diag(H, 1/H) = n-(c) diag(1/y, y) diag(1/xj', xj') diag(1/w, w),
    mu~ = lambda~ b12 = n-(c) diag(1/y, y) diag(xj/w, w/xj).
(d) b0^n n-(U) diag(1/y, y) = n-(U/pi^(4n)) diag(1/y, y) b0^n for b0 = diag(pi^2, pi^-2), n = 1..4.
(e) with y = u xj': n-(s) diag(1/y, y) diag(1/xj', xj') = n-(s) diag(xj'^-2, xj'^2) diag(1/u, u); and
    diag(1/pi^n, pi^n) n-(c) = n-(pi^(2n) c) diag(1/pi^n, pi^n), n = 1..4.
(f) for pi = 1 + i: pi^2 = 2i and pi^4 = -4, of norm 16; with log(X) = sum_k X^(2^k)/pi^k and exp its inverse,
    [pi](X) = exp(pi log X) has coefficients integral at 2, is congruent to X^2 modulo pi and begins pi X,
    through degree 32; the exponents 2(2^k - 1) - k are at least 1 for 1 <= k <= 40.
"""
import sys, time
from fractions import Fraction as Fr
import sympy as sp
from sympy import symbols, Matrix, cancel

t0 = time.time()
out = []
def report(name, ok):
    out.append(ok)
    print(("PASS  " if ok else "FAIL  ") + name + "   [%.1f s]" % (time.time() - t0), flush=True)

def nm(x): return Matrix([[1, 0], [x, 1]])
def dg(a, b): return Matrix([[a, 0], [0, b]])
def zero(M): return all(cancel(e) == 0 for e in M)

d, x, y, z, c, w, xj, xjp, pi_, U, u, s = symbols("d x y z c w xj xjp pi U u s")
report("(a) commutation of diag and n-",
       zero(dg(d, 1/d) * nm(x) - nm(x / d**2) * dg(d, 1/d)) and zero(nm(y**2 * z) * dg(1/y, y) - dg(1/y, y) * nm(z)))
report("(b) stabilizer of diag(1/d, d) L0", zero(dg(1/d, d).inv() * nm(x) * dg(1/d, d) - nm(x / d**2)))
H = 1 / (xjp * y * w)
lam = nm(c) * dg(H, 1/H)
b12 = dg(xj * xjp, 1 / (xj * xjp))
report("(c) the lattices of lambda~ and mu~ near Z",
       zero(lam - nm(c) * dg(1/y, y) * dg(1/xjp, xjp) * dg(1/w, w))
       and zero(lam * b12 - nm(c) * dg(1/y, y) * dg(xj / w, w / xj)))
ok_d = all(zero(dg(pi_**(2*n), pi_**(-2*n)) * nm(U) * dg(1/y, y)
                - nm(U / pi_**(4*n)) * dg(1/y, y) * dg(pi_**(2*n), pi_**(-2*n))) for n in range(1, 5))
report("(d) Frobenius transport of the lattice, n = 1..4", ok_d)
ok_e = zero(nm(s) * dg(1/(u*xjp), u*xjp) * dg(1/xjp, xjp) - nm(s) * dg(xjp**-2, xjp**2) * dg(1/u, u))
ok_e = ok_e and all(zero(dg(pi_**-n, pi_**n) * nm(c) - nm(pi_**(2*n) * c) * dg(pi_**-n, pi_**n)) for n in range(1, 5))
report("(e) position (2, -2) on the twisted diagonal, and the factor pi^(2n)", ok_e)

# (f) Gaussian rationals as pairs (a, b) = a + b i; series as lists of N + 1 coefficients
N = 32
Z0, ONE = (Fr(0), Fr(0)), (Fr(1), Fr(0))
def gadd(p, q): return (p[0] + q[0], p[1] + q[1])
def gsub(p, q): return (p[0] - q[0], p[1] - q[1])
def gmul(p, q): return (p[0]*q[0] - p[1]*q[1], p[0]*q[1] + p[1]*q[0])
def ginv(p):
    n = p[0]*p[0] + p[1]*p[1]
    return (p[0] / n, -p[1] / n)
def gpow(p, k):
    r = ONE
    for _ in range(k): r = gmul(r, p)
    return r
PI = (Fr(1), Fr(1))
def sadd(f, g): return [gadd(a, b) for a, b in zip(f, g)]
def ssub(f, g): return [gsub(a, b) for a, b in zip(f, g)]
def smul(f, g):
    h = [Z0] * (N + 1)
    for i, a in enumerate(f):
        if a == Z0: continue
        for j in range(0, N + 1 - i):
            if g[j] != Z0: h[i + j] = gadd(h[i + j], gmul(a, g[j]))
    return h
def scal(a, f): return [gmul(a, b) for b in f]
def compose(f, g):                       # f(g(X)), g without constant term, by Horner
    h = [Z0] * (N + 1)
    for a in reversed(f):
        h = smul(h, g)
        h[0] = gadd(h[0], a)
    return h
Xs = [Z0, ONE] + [Z0] * (N - 1)
LOG = [Z0] * (N + 1)
k = 0
while 2**k <= N:
    LOG[2**k] = ginv(gpow(PI, k)); k += 1
E = Xs[:]
for _ in range(N + 1):                   # E <- X - (log(E) - E) fixes one more coefficient at each step
    E = ssub(Xs, ssub(compose(LOG, E), E))
report("(f) exp is the inverse of log through degree %d" % N, compose(LOG, E) == Xs and compose(E, LOG) == Xs)
MULPI = compose(E, scal(PI, LOG))
def odd_den(q): return q.denominator % 2 == 1
def integral(p): return odd_den(p[0]) and odd_den(p[1])
def div_by_pi(p):                        # a + b i in Z_(2)[i] is divisible by 1 + i exactly when a + b is even
    t = p[0] + p[1]
    return integral(p) and t.numerator % 2 == 0
report("(f) pi^2 = 2i, pi^4 = -4, norm 16",
       gpow(PI, 2) == (Fr(0), Fr(2)) and gpow(PI, 4) == (Fr(-4), Fr(0)) and Fr(-4)**2 == 16)
report("(f) [pi](X) integral at 2 through degree %d" % N, all(integral(p) for p in MULPI))
report("(f) [pi](X) congruent to X^2 modulo pi through degree %d" % N,
       all(div_by_pi(gsub(p, ONE if n == 2 else Z0)) for n, p in enumerate(MULPI)))
report("(f) [pi](X) = pi X + higher terms", MULPI[0] == Z0 and MULPI[1] == PI)
report("(f) exponents 2(2^k - 1) - k >= 1 for k = 1..40", all(2 * (2**k - 1) - k >= 1 for k in range(1, 41)))
def show(p): return "(%s) + (%s) i" % (p[0], p[1])
print("coefficients of [pi](X), degrees 1 to 6:", "; ".join(show(p) for p in MULPI[1:7]))
print("ALL PASS" if all(out) else "SOME FAIL", " [%.1f s]" % (time.time() - t0))
sys.exit(0 if all(out) else 1)
