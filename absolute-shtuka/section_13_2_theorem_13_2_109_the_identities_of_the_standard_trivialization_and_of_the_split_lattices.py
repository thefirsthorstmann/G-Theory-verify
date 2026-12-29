#!/usr/bin/env python3
"""27 December 2026.  The matrix identities used in Theorem 13.2.105 (i), (iii), (iv) and in
Proposition 13.2.104 (i).  Symbolic, exact (sympy).  x stands for the product xi_1 xi_2 of the two generators, so
I = (x), b12 = diag(x, 1/x), Lambda_std = x^-1 e1 + x e2 with basis matrix diag(1/x, x), w0 = [[0, 1], [1, 0]].
A lattice with basis matrix L is carried into itself by g exactly when L^-1 g L has entries without a pole at x = 0;
entries are polynomials in x, y, y1, ... here, so "no pole" is "denominator 1 after cancellation".

(a) n-(y)^-1 b12 n-(y1) - b12 has the single non-zero entry (y1 - x^2 y)/x: the two triples of Theorem 13.2.89 (iv)
    are isomorphic by N = n-(y) exactly when sigma(y) = x^2 y  (y1 stands for sigma(y)).
(b) then sigma(N) = n-(x^2 y) is congruent to 1 modulo x^2, so the standard basis of sigma^*T is kept modulo I^2.
(c) b12^-1 Lambda_0 = Lambda_std and b12 Lambda_0 = w0 Lambda_std.
(d) [[a, b], [c, d]] carries Lambda_std into itself exactly when c is divisible by x^2 (shown: with c = x^2 c2 it
    does, and with c = c0 + x c1 the conjugate has the entry (c0 + x c1)/x^2); a diagonal matrix always does.
(e) n-(y) carries w0 Lambda_std into itself, and does not carry Lambda_std into itself (entry y/x^2).
(f) for N = diag(v, 1/v) and b12' = diag(u x, 1/(u x)): N^-1 b12 sigma(N) = b12' exactly when sigma(v) = u v
    (v1 stands for sigma(v)), and sigma(N) is diagonal.
(g) the inverse of (k, t) -> (k t, k) is (s, k) -> (k, k^-1 s), for 2 x 2 matrices.
(h) Proposition 13.2.104 (i): F^n (X e1 + Y e2) = pi^(4n) X_n e1 + Y_n e2 for F = diag(pi^4, 1) sigma, n = 1, 2, 3,
    with X_n, Y_n standing for sigma^n(X), sigma^n(Y) and sigma(pi) = pi.
"""
import sys
import sympy as sp
x, y, y1, a, b, c, d, c0, c1, c2, u, v, v1, p = sp.symbols("x y y1 a b c d c0 c1 c2 u v v1 pi", nonzero=True)
nm = lambda t: sp.Matrix([[1, 0], [t, 1]])
b12 = sp.diag(x, 1 / x); Lstd = sp.diag(1 / x, x); w0 = sp.Matrix([[0, 1], [1, 0]]); I2 = sp.eye(2)
simp = lambda M: M.applyfunc(sp.cancel)
def nopole(M): return all(sp.denom(sp.cancel(e)).subs(x, 0) != 0 for e in M)
fails = 0
def check(cond, label):
    global fails
    print(("PASS  " if cond else "FAIL  ") + label); fails += not cond
Dm = simp(nm(y).inv() * b12 * nm(y1) - b12)
check(Dm[0, 0] == 0 and Dm[0, 1] == 0 and Dm[1, 1] == 0 and sp.cancel(Dm[1, 0] - (y1 - x**2 * y) / x) == 0,
      "(a) n-(y)^-1 b12 n-(sigma y) - b12 = [[0, 0], [(sigma y - x^2 y)/x, 0]]")
check(simp((nm(x**2 * y) - I2) / x**2) == sp.Matrix([[0, 0], [y, 0]]), "(b) n-(x^2 y) - 1 = x^2 [[0, 0], [y, 0]]")
check(simp(b12.inv() * I2) == Lstd and simp(b12 * I2) == simp(w0 * Lstd * w0),
      "(c) b12^-1 Lambda_0 = Lambda_std; b12 Lambda_0 has the basis matrix w0 diag(1/x, x) w0 = diag(x, 1/x)")
g2 = sp.Matrix([[a, b], [x**2 * c2, d]]); g1 = sp.Matrix([[a, b], [c0 + x * c1, d]])
C2, C1 = simp(Lstd.inv() * g2 * Lstd), simp(Lstd.inv() * g1 * Lstd)
check(nopole(C2) and C2 == sp.Matrix([[a, b * x**2], [c2, d]]), "(d) lower left entry in I^2: Lambda_std is kept")
check(sp.cancel(C1[1, 0] - (c0 + x * c1) / x**2) == 0 and not nopole(C1), "(d) lower left entry c0 + x c1: the conjugate has the entry (c0 + x c1)/x^2, a pole")
check(simp(Lstd.inv() * sp.diag(a, d) * Lstd) == sp.diag(a, d), "(d) a diagonal matrix keeps Lambda_std")
Lw = simp(w0 * Lstd * w0)
check(nopole(simp(Lw.inv() * nm(y) * Lw)) and simp(Lw.inv() * nm(y) * Lw) == nm(x**2 * y), "(e) n-(y) keeps w0 Lambda_std")
check(not nopole(simp(Lstd.inv() * nm(y) * Lstd)), "(e) n-(y) does not keep Lambda_std (entry y/x^2)")
Nf, Nf1 = sp.diag(v, 1 / v), sp.diag(v1, 1 / v1)
Df = simp(Nf.inv() * b12 * Nf1 - sp.diag(u * x, 1 / (u * x)))
check(Df[0, 1] == 0 and Df[1, 0] == 0 and sp.factor(Df[0, 0]) == sp.factor(x * (v1 - u * v) / v) and simp(Df.subs(v1, u * v)) == sp.zeros(2, 2),
      "(f) N^-1 b12 sigma(N) = b12' exactly when sigma(v) = u v, for N = diag(v, 1/v)")
k = sp.Matrix(2, 2, sp.symbols("k0:4")); tt = sp.Matrix(2, 2, sp.symbols("t0:4"))
check(simp(k.inv() * (k * tt)) == tt and simp(k * (k.inv() * tt)) == tt, "(g) (k, t) -> (k t, k) and (s, k) -> (k, k^-1 s) are inverse")
X = sp.symbols("X0:4"); Y = sp.symbols("Y0:4")                           # X_n = sigma^n(X), Y_n = sigma^n(Y)
vec = (X[0], Y[0]); ok = True
for n in (1, 2, 3):
    vec = (p**4 * vec[0].subs({X[j]: X[j + 1] for j in range(3)}, simultaneous=True), vec[1].subs({Y[j]: Y[j + 1] for j in range(3)}, simultaneous=True))
    ok &= sp.expand(vec[0] - p**(4 * n) * X[n]) == 0 and vec[1] == Y[n]
check(ok, "(h) F^n (X e1 + Y e2) = pi^(4n) sigma^n(X) e1 + sigma^n(Y) e2 for n = 1, 2, 3")
print(f"\nsympy {sp.__version__}; checks failed: {fails}")
sys.exit(1 if fails else 0)
