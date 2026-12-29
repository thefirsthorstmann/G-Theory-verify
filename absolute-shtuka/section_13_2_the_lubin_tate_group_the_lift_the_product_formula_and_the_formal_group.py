"""Checks for the Lubin-Tate formal group (27 December 2026): the limit that gives the lift of the
coordinate, the product formula for the iterates, and the formal group of f = pi X + X^2, pi = 1 + i
(the setting for 13.2.111a to 13.2.111m).

Exact arithmetic only: Gaussian rationals as pairs of Fractions, truncated series.
None of these checks replaces a proof; each checks one displayed formula.
(Corrected: an earlier form tested in (d) whether the coefficients lie in Z[i] and
failed: they lie in Z_2[i], with odd denominators
such as 5 and 13, as the theory states. The test is now 2-adic integrality.)

 (a) With s = T^(1/2^N): a_n = f^(n)(T^(1/2^n)) satisfies a_(n+1) = a_n modulo
     pi^(n+1), and not modulo pi^(n+2), for n = 0..N-1.
 (b) f^(n+1)(X) = X * prod_{j<=n} g(f^(j)(X)) with g = pi + X, n = 0..5.
 (c) the coefficients pi^(k+1), 2 pi^k, pi^(2k) of f(X + pi^k D) - f(X) lie in pi^(k+1) Z[i].
 (d) The logarithm L with L(f(X)) = pi L(X), L = X + ..., its inverse E, the law
     F = E(L(X) + L(Y)) and [a] = E(a L(X)) to degree DEG: F and [a] have Gaussian
     coefficients in Z_2[i], [pi] = f, and f(F(X, Y)) = F(f(X), f(Y)).
 (e) p = 2: the Witt components x_n of [1 + y] - 1, from the ghost components
     (1 + y)^(2^n) - 1 = sum_k 2^k x_k^(2^(n-k)), are integral with x_n = y mod y^2.
"""
from fractions import Fraction as Fr
from math import comb

OK = True
def report(name, cond, detail=""):
    global OK
    OK = OK and bool(cond)
    print(("PASS " if cond else "FAIL ") + name + ((" : " + detail) if detail else ""))

def gm(u, v): return (u[0]*v[0] - u[1]*v[1], u[0]*v[1] + u[1]*v[0])
def ga(u, v): return (u[0] + v[0], u[1] + v[1])
def gs(u, v): return (u[0] - v[0], u[1] - v[1])
def gdiv(u, v):
    n = v[0]*v[0] + v[1]*v[1]
    return gm(u, (Fr(v[0]) / n, Fr(-v[1]) / n))
def gpow(u, k):
    r = (Fr(1), Fr(0))
    for _ in range(k): r = gm(r, u)
    return r
ZERO, ONE, PI = (Fr(0), Fr(0)), (Fr(1), Fr(0)), (Fr(1), Fr(1))
def integral2(u):                    # is u in Z_2[i], i.e. both denominators odd ?
    return u[0].denominator % 2 == 1 and u[1].denominator % 2 == 1
def divisible(u, k):                 # is u in pi^k Z[i] ?
    w = gdiv(u, gpow(PI, k))
    return w[0].denominator == 1 and w[1].denominator == 1

# polynomials and truncated series in one variable: dict exponent -> Gaussian rational
def padd(a, b):
    r = dict(a)
    for e, c in b.items(): r[e] = ga(r.get(e, ZERO), c)
    return {e: c for e, c in r.items() if c != ZERO}
def pmul(a, b, deg=None):
    r = {}
    for e1, c1 in a.items():
        for e2, c2 in b.items():
            if deg is None or e1 + e2 <= deg: r[e1 + e2] = ga(r.get(e1 + e2, ZERO), gm(c1, c2))
    return {e: c for e, c in r.items() if c != ZERO}
def pscale(c, a): return {e: gm(c, v) for e, v in a.items() if gm(c, v) != ZERO}
def f(a, deg=None): return padd(pscale(PI, a), pmul(a, a, deg))

N = 6
def a_n(n):
    t = {2 ** (N - n): ONE}
    for _ in range(n): t = f(t)
    return t
for n in range(N):
    diff = padd(a_n(n + 1), pscale((Fr(-1), Fr(0)), a_n(n)))
    report("(a) a_%d = a_%d mod pi^%d" % (n + 1, n, n + 1), all(divisible(c, n + 1) for c in diff.values()))
    report("(a) control: not mod pi^%d" % (n + 2), not all(divisible(c, n + 2) for c in diff.values()))

it = [{1: ONE}]
for j in range(6): it.append(f(it[-1]))
for n in range(6):
    prod = {1: ONE}
    for j in range(n + 1): prod = pmul(prod, padd({0: PI}, it[j]))
    report("(b) f^(%d)(X) = X prod g(f^(j)(X))" % (n + 1), prod == it[n + 1])

for k in range(1, 7):
    cs = [gpow(PI, k + 1), gm((Fr(2), Fr(0)), gpow(PI, k)), gpow(PI, 2 * k)]
    report("(c) f(X + pi^%d D) - f(X) in pi^%d" % (k, k + 1), all(divisible(c, k + 1) for c in cs))

DEG = 10
L = {1: ONE}
for k in range(2, DEG + 1):          # coefficient of X^k in L(f(X)) = pi L(X)
    rhs = ZERO
    for j in range((k + 1) // 2, k):
        if j in L: rhs = ga(rhs, gm(L[j], pscale((Fr(comb(j, k - j)), Fr(0)), {0: gpow(PI, 2 * j - k)})[0]))
    L[k] = gdiv(gs(ZERO, rhs), gs(gpow(PI, k), PI))
def compose(outer, inner, deg=DEG):  # outer(inner), inner without constant term
    r, pw = {}, {0: ONE}
    for k in range(0, deg + 1):
        if k in outer: r = padd(r, pscale(outer[k], pw))
        pw = pmul(pw, inner, deg)
    return r
report("(d) L(f(X)) = pi L(X) to degree %d" % DEG, compose(L, f({1: ONE}, DEG)) == pscale(PI, L))
E = {1: ONE}
for _ in range(DEG): E = padd({1: ONE}, pscale((Fr(-1), Fr(0)), padd(compose(L, E), pscale((Fr(-1), Fr(0)), E))))
report("(d) E(L(X)) = X to degree %d" % DEG, compose(E, L) == {1: ONE})
report("(d) [pi] = E(pi L) = f", compose(E, pscale(PI, L)) == f({1: ONE}, DEG))
for aa in ((Fr(0), Fr(1)), (Fr(2), Fr(0)), (Fr(3), Fr(2)), (Fr(-1), Fr(0)), (Fr(1), Fr(-1))):
    ser = compose(E, pscale(aa, L))
    report("(d) [%s + %s i] has coefficients in Z_2[i], not all in Z[i]: %s" % (aa[0], aa[1], not all(divisible(c, 0) for c in ser.values())), all(integral2(c) for c in ser.values()))
# two variables: dict (i, j) -> coefficient, total degree <= DEG
def bmul(a, b):
    r = {}
    for (i1, j1), c1 in a.items():
        for (i2, j2), c2 in b.items():
            if i1 + j1 + i2 + j2 <= DEG:
                key = (i1 + i2, j1 + j2); r[key] = ga(r.get(key, ZERO), gm(c1, c2))
    return {e: c for e, c in r.items() if c != ZERO}
def bcompose(outer, inner):           # one-variable outer, two-variable inner
    r, pw = {}, {(0, 0): ONE}
    for k in range(0, DEG + 1):
        if k in outer:
            for e, c in pw.items(): r[e] = ga(r.get(e, ZERO), gm(outer[k], c))
        pw = bmul(pw, inner)
    return {e: c for e, c in r.items() if c != ZERO}
S = {}
for e, c in L.items(): S[(e, 0)] = c; S[(0, e)] = c
Fg = bcompose(E, S)
report("(d) F has coefficients in Z_2[i] (degree <= %d)" % DEG, all(integral2(c) for c in Fg.values()))
report("(d) control: L does not have coefficients in Z_2[i]", not all(integral2(c) for c in L.values()))
report("(d) F = X + Y mod degree 2", {e: c for e, c in Fg.items() if sum(e) <= 1} == {(1, 0): ONE, (0, 1): ONE})
lhs = bcompose(f({1: ONE}, DEG), Fg)
fX = f({1: ONE}, DEG)
rhs, pwx = {}, {(0, 0): ONE}
powsY = [{(0, 0): ONE}]
for j in range(DEG): powsY.append(bmul(powsY[-1], {(0, e): c for e, c in fX.items()}))
for i in range(DEG + 1):
    for (i0, j0), c in Fg.items():
        if i0 == i:
            for e, v in bmul(pwx, powsY[j0]).items(): rhs[e] = ga(rhs.get(e, ZERO), gm(c, v))
    pwx = bmul(pwx, {(e, 0): c for e, c in fX.items()})
rhs = {e: c for e, c in rhs.items() if c != ZERO}
report("(d) f(F(X, Y)) = F(f(X), f(Y)) to degree %d" % DEG, lhs == rhs)

def imul(a, b):
    r = {}
    for e1, c1 in a.items():
        for e2, c2 in b.items(): r[e1 + e2] = r.get(e1 + e2, 0) + c1 * c2
    return r
def ipow(a, k):
    r = {0: 1}
    for _ in range(k): r = imul(r, a)
    return r
xs = []
for n in range(6):
    acc = ipow({0: 1, 1: 1}, 2 ** n); acc[0] -= 1
    for k in range(n):
        for e, c in ipow(xs[k], 2 ** (n - k)).items(): acc[e] = acc.get(e, 0) - 2 ** k * c
    ok = all(c % 2 ** n == 0 for c in acc.values())
    xn = {e: c // 2 ** n for e, c in acc.items() if c != 0}
    xs.append(xn)
    report("(e) x_%d integral, x_%d = y mod y^2" % (n, n), ok and xn.get(0, 0) == 0 and xn.get(1, 0) == 1)

print("ALL PASS" if OK else "SOME FAIL")
