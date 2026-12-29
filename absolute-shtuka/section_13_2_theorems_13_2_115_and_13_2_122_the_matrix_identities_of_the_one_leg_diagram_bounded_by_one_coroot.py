#!/usr/bin/env python3
"""27 December 2026.  The matrix identities used for one leg bounded by alpha (level 9).
Symbolic and exact (sympy).  x stands for a generator xi of the leg, p for pi = 1 + i, h for h_xi, and a symbol
with the suffix 1 for the image under the Frobenius sigma (x1 = sigma(xi), y1 = sigma(y), ...); sigma(p) = p.
b0 = diag(p, 1/p), b = b_xi = diag(x, 1/x), D = diag(h, 1/h), Lambda_std = x^-1 e1 + x e2 (basis matrix diag(1/x, x)).
"A matrix g keeps the lattice with basis matrix L" is tested as: L^-1 g L has no pole at x = 0.

Pinned, all exact:
 (a) D^-1 b0 sigma(D) = b_xi when sigma(h) = h xi / pi.
 (b) n-(c)^-1 b0 n-(c1) - b0 has the single non-zero entry (c1 - p^2 c)/p: n-(c) commutes with b0 sigma exactly
     when sigma(c) = pi^2 c.
 (c) n-(y)^-1 b n-(y1) - b has the single non-zero entry (y1 - x^2 y)/x, and D n-(y) = n-(y/h^2) D.
 (d) P = n+(beta/delta) diag(det P/delta, delta) n-(gamma/delta) for P = [[alpha, beta], [gamma, delta]].
 (e) upper part: the (1,2) entry of n+(-X) b k n+(X1) is x (k11 X1 + k12) - X (k21 X1 + k22)/x, and
     F(t) - F(t') = det(k) (t - t')/((k21 t + k22)(k21 t' + k22)) for F(t) = (k11 t + k12)/(k21 t + k22).
 (f) diagonal part: diag(t1, t2)^-1 b [[u, 0], [g, d]] diag(s1, s2) = b [[u s1/t1, 0], [g s1/t2, d s2/t2]].
 (g) lower part: n-(w)^-1 b n-(z) n-(w1) = b n-(z + w1 - x^2 w).
 (h) g^-1 b0 sigma(g) = b0 is equivalent to sigma(g) = b0^-1 g b0, whose entries are
     g11, p^-2 g12, p^2 g21, g22.
 (i) [[a, 0], [c, d]] = n-(c/a) diag(a, d).
 (j) b^-1 Lambda_0 = Lambda_std and b Lambda_0 = w0 Lambda_std; [[a, b], [c, d]] keeps Lambda_std when c is
     divisible by x^2 and has the entry c/x^2 otherwise; n-(x^2 y) = 1 modulo x^2; n-(y) keeps w0 Lambda_std.
 (k) 1 + x^2 X keeps every lattice between x Lambda_0 and x^-1 Lambda_0 that is generated over x Lambda_0 by one
     vector v/x (shown for the general such lattice with basis matrix [[v1/x, -x q2], [v2/x, x q1]], q1 v1 + q2 v2 = 1).
 (l) F^n (X e1 + Y e2) = pi^(2n) sigma^n(X) e1 + sigma^n(Y) e2 for F = diag(pi^2, 1) sigma, n = 1, 2, 3.
 (m) for idempotents e+ = diag(1, 0), e- = diag(0, 1) in the basis g0 of Proposition 13.2.112:
     (xi e+ + xi^-1 e-) = b_xi, (h e+ + h^-1 e-) = D, and (x/p) e+ (p e+ + e-/p) + (p/x) e- (p e+ + e-/p) = b_xi.
 (n) the inverse of (k, t) -> (k t, k) is (s, k) -> (k, k^-1 s), for 2 x 2 matrices.
"""
import sys
import sympy as sp
x, x1, p, h, c, c1, y, y1, w, w1, z, X, X1, t, tp = sp.symbols("x x1 pi h c c1 y y1 w w1 z X X1 t tp", nonzero=True)
al, be, ga, de, a, b, d, u, g, s1, s2, t1, t2, c2 = sp.symbols("alpha beta gamma delta a b d u g s1 s2 t1 t2 c2", nonzero=True)
k11, k12, k21, k22 = sp.symbols("k11 k12 k21 k22", nonzero=True)
nm = lambda v: sp.Matrix([[1, 0], [v, 1]]); npl = lambda v: sp.Matrix([[1, v], [0, 1]])
simp = lambda M: M.applyfunc(sp.cancel)
b0 = sp.diag(p, 1 / p); bx = sp.diag(x, 1 / x); D = sp.diag(h, 1 / h); Lstd = sp.diag(1 / x, x)
w0 = sp.Matrix([[0, 1], [1, 0]]); I2 = sp.eye(2); Z2 = sp.zeros(2, 2)
def nopole(M): return all(sp.denom(sp.cancel(e)).subs(x, 0) != 0 for e in M)
fails = 0
def check(cond, label):
    global fails
    print(("PASS  " if cond else "FAIL  ") + label); fails += not cond
D1 = sp.diag(h * x / p, p / (h * x))
check(simp(D.inv() * b0 * D1 - bx) == Z2, "(a) D^-1 b0 sigma(D) = b_xi")
M = simp(nm(c).inv() * b0 * nm(c1) - b0)
check(M[0, 0] == 0 and M[0, 1] == 0 and M[1, 1] == 0 and sp.cancel(M[1, 0] - (c1 - p**2 * c) / p) == 0, "(b) n-(c) commutes with b0 sigma exactly when sigma(c) = pi^2 c")
M = simp(nm(y).inv() * bx * nm(y1) - bx)
check(M[0, 0] == 0 and M[0, 1] == 0 and M[1, 1] == 0 and sp.cancel(M[1, 0] - (y1 - x**2 * y) / x) == 0, "(c) n-(y)^-1 b n-(sigma y) - b = [[0, 0], [(sigma y - x^2 y)/x, 0]]")
check(simp(D * nm(y) - nm(y / h**2) * D) == Z2, "(c) D n-(y) = n-(y/h^2) D")
P = sp.Matrix([[al, be], [ga, de]])
check(simp(npl(be / de) * sp.diag(P.det() / de, de) * nm(ga / de) - P) == Z2, "(d) P = n+(beta/delta) diag(det P/delta, delta) n-(gamma/delta)")
k = sp.Matrix([[k11, k12], [k21, k22]])
E = simp(npl(-X) * bx * k * npl(X1))
check(sp.cancel(E[0, 1] - (x * (k11 * X1 + k12) - X * (k21 * X1 + k22) / x)) == 0, "(e) the (1,2) entry of n+(-X) b k n+(sigma X)")
Fm = lambda v: (k11 * v + k12) / (k21 * v + k22)
check(sp.cancel(Fm(t) - Fm(tp) - k.det() * (t - tp) / ((k21 * t + k22) * (k21 * tp + k22))) == 0, "(e) F(t) - F(t') = det(k)(t - t')/((k21 t + k22)(k21 t' + k22))")
kl = sp.Matrix([[u, 0], [g, d]])
check(simp(sp.diag(t1, t2).inv() * bx * kl * sp.diag(s1, s2) - bx * sp.Matrix([[u * s1 / t1, 0], [g * s1 / t2, d * s2 / t2]])) == Z2, "(f) the diagonal conjugation")
check(simp(nm(w).inv() * bx * nm(z) * nm(w1) - bx * nm(z + w1 - x**2 * w)) == Z2, "(g) n-(w)^-1 b n-(z) n-(sigma w) = b n-(z + sigma w - x^2 w)")
G = sp.Matrix(2, 2, sp.symbols("g11 g12 g21 g22"))
C = simp(b0.inv() * G * b0)
check(C == sp.Matrix([[G[0, 0], G[0, 1] / p**2], [p**2 * G[1, 0], G[1, 1]]]), "(h) b0^-1 g b0 = [[g11, g12/pi^2], [pi^2 g21, g22]]")
check(simp(nm(c / a) * sp.diag(a, d) - sp.Matrix([[a, 0], [c, d]])) == Z2, "(i) [[a, 0], [c, d]] = n-(c/a) diag(a, d)")
check(simp(bx.inv()) == Lstd and simp(bx) == simp(w0 * Lstd * w0), "(j) b^-1 Lambda_0 = Lambda_std, b Lambda_0 = w0 Lambda_std")
g2 = sp.Matrix([[a, b], [x**2 * c2, d]]); g1 = sp.Matrix([[a, b], [c, d]])
C2, C1 = simp(Lstd.inv() * g2 * Lstd), simp(Lstd.inv() * g1 * Lstd)
check(nopole(C2) and C2 == sp.Matrix([[a, b * x**2], [c2, d]]), "(j) lower left entry in (x^2): Lambda_std is kept")
check(sp.cancel(C1[1, 0] - c / x**2) == 0 and not nopole(C1), "(j) lower left entry c: the conjugate has the entry c/x^2")
check(simp((nm(x**2 * y) - I2) / x**2) == sp.Matrix([[0, 0], [y, 0]]), "(j) n-(x^2 y) = 1 modulo x^2")
Lw = simp(w0 * Lstd * w0)
check(nopole(simp(Lw.inv() * nm(y) * Lw)) and not nopole(simp(Lstd.inv() * nm(y) * Lstd)), "(j) n-(y) keeps w0 Lambda_std and does not keep Lambda_std")
v1, v2, q1, q2 = sp.symbols("v1 v2 q1 q2", nonzero=True)
XX = sp.Matrix(2, 2, sp.symbols("X11 X12 X21 X22"))
Lg = sp.Matrix([[v1 / x, -x * q2], [v2 / x, x * q1]])
Cg = simp(Lg.inv() * (I2 + x**2 * XX) * Lg)
unit = sp.cancel(Lg.det())                                  # = q1 v1 + q2 v2, set to 1 by the choice of q
Cg1 = Cg.applyfunc(lambda e: sp.cancel(e * unit))           # entries times the unit q1 v1 + q2 v2
check(sp.expand(unit - (q1 * v1 + q2 * v2)) == 0 and nopole(Cg1), "(k) 1 + x^2 X keeps the lattice generated by v/x over x Lambda_0")
Xs = sp.symbols("X0:4"); Ys = sp.symbols("Y0:4"); vec = (Xs[0], Ys[0]); ok = True
for n in (1, 2, 3):
    vec = (p**2 * vec[0].subs({Xs[j]: Xs[j + 1] for j in range(3)}, simultaneous=True), vec[1].subs({Ys[j]: Ys[j + 1] for j in range(3)}, simultaneous=True))
    ok &= sp.expand(vec[0] - p**(2 * n) * Xs[n]) == 0 and vec[1] == Ys[n]
check(ok, "(l) F^n (X e1 + Y e2) = pi^(2n) sigma^n(X) e1 + sigma^n(Y) e2 for n = 1, 2, 3")
ep, em = sp.diag(1, 0), sp.diag(0, 1); Y0 = p * ep + em / p
check(x * ep + em / x == bx and h * ep + em / h == D and simp((x / p) * ep * Y0 + (p / x) * em * Y0 - bx) == Z2, "(m) the canonical lift in the basis g0 is b_xi, and its framing is D")
kk = sp.Matrix(2, 2, sp.symbols("k0:4")); tt = sp.Matrix(2, 2, sp.symbols("t0:4"))
check(simp(kk.inv() * (kk * tt)) == tt and simp(kk * (kk.inv() * tt)) == tt, "(n) (k, t) -> (k t, k) and (s, k) -> (k, k^-1 s) are inverse")
print(f"\nsympy {sp.__version__}; checks failed: {fails}")
sys.exit(1 if fails else 0)
