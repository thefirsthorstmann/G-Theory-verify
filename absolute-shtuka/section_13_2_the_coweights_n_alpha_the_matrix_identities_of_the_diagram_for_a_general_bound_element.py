"""The matrix identities used for the bound x = xi_1^(n_1) ... xi_m^(n_m), checked symbolically in the symbol x.

27 December 2026. Run: python3 -B <this file>. Exact (sympy, rational functions); no input.
The symbols: x the bound element, p = pi^N with N = n_1 + ... + n_m, h = h_x. The Frobenius sigma is a ring
homomorphism given on symbols: sigma(p) = p, sigma(h) = h x / p (the relation of the text), sigma(x) = sx a free
symbol. b_N = diag(p, 1/p), b_x = diag(x, 1/x), D = diag(h, 1/h), np(u) = [[1, u], [0, 1]], nm(u) = [[1, 0], [u, 1]].
Since x and p are symbols, each identity holds for every m, every (n_1, ..., n_m) and every N.

Pinned, all exact:
(a) D^-1 b_N sigma(D) = b_x.
(b) nm(c)^-1 b_N sigma(nm(c)) = b_N nm(sigma(c) - p^2 c): nm(c) commutes with b_N sigma exactly when sigma(c) = p^2 c.
(c) nm(y)^-1 b_x sigma(nm(y)) = b_x nm(sigma(y) - x^2 y), and nm(c) D nm(y) = nm(c + y / h^2) D; for
    y = h^2 (c' - c) with sigma(c) = p^2 c, sigma(c') = p^2 c' one has sigma(y) = x^2 y.
(d) [[al, be], [ga, de]] = np(be/de) diag(det/de, de) nm(ga/de), and for P = x M:
    M = np(be/de) b_x [[u, 0], [ga, de]] with u = det M / de.
(e) np(-x^2 t) b_x k np(s) = b_x np(-t) k np(s), whose upper right entry is (k11 s + k12) - t (k21 s + k22);
    and F(t) - F(t') = det(k)(t - t') / ((k21 t + k22)(k21 t' + k22)) for F(t) = (k11 t + k12)/(k21 t + k22).
(f) diag(t1, t2)^-1 b_x [[k11, 0], [k21, k22]] diag(s1, s2) = b_x nm(k21 s1 / t2) when k11 s1 = t1, k22 s2 = t2.
(g) nm(w)^-1 b_x nm(z) nm(sw) = b_x nm(z + sw - x^2 w).
(h) b_N sigma(g) = g b_N entrywise: sigma(g11) = g11, sigma(g22) = g22, sigma(g12) = g12 / p^2, sigma(g21) = p^2 g21.
(i) b_x g b_x^-1 = [[a, x^2 b], [c / x^2, d]]: g fixes b_x^-1 Lam0 = x^-1 e1 + x e2 exactly when x^2 divides c.
(j) (1 + x^2 Y) g = g (1 + (x g^-1) Y (x g)): the matrices congruent to 1 modulo x^2 fix g Lam0 when x g and
    x g^-1 are integral.
(k) for V with sigma(V) = V U and x' = U x, h' = h V: diag(V, 1/V)^-1 b_x sigma(diag(V, 1/V)) = b_x', and
    D diag(V, 1/V) = D'.
(l) b_x^-1 nm(y) b_x = nm(x^2 y), so nm(y) fixes b_x Lam0 = x e1 + x^-1 e2 for every integral y; and
    b_x nm(y) b_x^-1 = nm(y / x^2), so nm(y) fixes b_x^-1 Lam0 = x^-1 e1 + x e2 exactly when x^2 divides y.
    (Corrected 27 December 2026: the first version of this item checked only the second identity and drew the
    first conclusion from it.)
"""
import sympy as sp

x, p, h, sx, c, c2, y, u, t, t2, s = sp.symbols("x p h sx c c2 y u t t2 s")
b_N, b_x, D = sp.diag(p, 1 / p), sp.diag(x, 1 / x), sp.diag(h, 1 / h)
np_ = lambda v: sp.Matrix([[1, v], [0, 1]])
nm = lambda v: sp.Matrix([[1, 0], [v, 1]])
Z = sp.zeros(2, 2)
eq = lambda A, B: (A - B).applyfunc(sp.simplify) == Z
sig_h = h * x / p

assert eq(D.inv() * b_N * sp.diag(sig_h, 1 / sig_h), b_x); print("(a) holds")
sc = sp.Symbol("sc")
assert eq(nm(c).inv() * b_N * nm(sc), b_N * nm(sc - p**2 * c)); print("(b) holds")
sy = sp.Symbol("sy")
assert eq(nm(y).inv() * b_x * nm(sy), b_x * nm(sy - x**2 * y))
assert eq(nm(c) * D * nm(y), nm(c + y / h**2) * D)
yy = h**2 * (c2 - c)
sig_yy = sig_h**2 * (p**2 * c2 - p**2 * c)
assert sp.simplify(sig_yy - x**2 * yy) == 0
assert eq(nm(c) * D * nm(yy), nm(c2) * D); print("(c) holds")
al, be, ga, de = sp.symbols("al be ga de")
Pm = sp.Matrix([[al, be], [ga, de]])
assert eq(np_(be / de) * sp.diag(Pm.det() / de, de) * nm(ga / de), Pm)
M = Pm / x
assert eq(np_(be / de) * b_x * sp.Matrix([[M.det() / de, 0], [ga, de]]), M); print("(d) holds")
k11, k12, k21, k22 = sp.symbols("k11 k12 k21 k22")
k = sp.Matrix([[k11, k12], [k21, k22]])
lhs = np_(-x**2 * t) * b_x * k * np_(s)
assert eq(lhs, b_x * np_(-t) * k * np_(s))
assert sp.simplify((np_(-t) * k * np_(s))[0, 1] - ((k11 * s + k12) - t * (k21 * s + k22))) == 0
F = lambda v: (k11 * v + k12) / (k21 * v + k22)
assert sp.simplify(F(t) - F(t2) - k.det() * (t - t2) / ((k21 * t + k22) * (k21 * t2 + k22))) == 0; print("(e) holds")
t1, tt2 = sp.symbols("t1 tt2")
s1, s2 = t1 / k11, tt2 / k22
low = sp.Matrix([[k11, 0], [k21, k22]])
assert eq(sp.diag(t1, tt2).inv() * b_x * low * sp.diag(s1, s2), b_x * nm(k21 * s1 / tt2)); print("(f) holds")
w, sw, z = sp.symbols("w sw z")
assert eq(nm(w).inv() * b_x * nm(z) * nm(sw), b_x * nm(z + sw - x**2 * w)); print("(g) holds")
g11, g12, g21, g22, r11, r12, r21, r22 = sp.symbols("g11 g12 g21 g22 r11 r12 r21 r22")
g, sg = sp.Matrix([[g11, g12], [g21, g22]]), sp.Matrix([[r11, r12], [r21, r22]])
sol = sp.solve(list(b_N * sg - g * b_N), [r11, r12, r21, r22], dict=True)[0]
assert sol == {r11: g11, r12: g12 / p**2, r21: g21 * p**2, r22: g22}; print("(h) holds")
a_, b_, c_, d_ = sp.symbols("a_ b_ c_ d_")
gg = sp.Matrix([[a_, b_], [c_, d_]])
assert eq(b_x * gg * b_x.inv(), sp.Matrix([[a_, x**2 * b_], [c_ / x**2, d_]])); print("(i) holds")
y11, y12, y21, y22 = sp.symbols("y11 y12 y21 y22")
Y = sp.Matrix([[y11, y12], [y21, y22]])
assert eq((sp.eye(2) + x**2 * Y) * gg, gg * (sp.eye(2) + (x * gg.inv()) * Y * (x * gg))); print("(j) holds")
V, U = sp.symbols("V U")
sV = V * U
assert eq(sp.diag(V, 1 / V).inv() * b_x * sp.diag(sV, 1 / sV), sp.diag(U * x, 1 / (U * x)))
assert eq(D * sp.diag(V, 1 / V), sp.diag(h * V, 1 / (h * V))); print("(k) holds")
assert eq(b_x.inv() * nm(y) * b_x, nm(x**2 * y))
assert eq(b_x * nm(y) * b_x.inv(), nm(y / x**2)); print("(l) holds")
print("ALL CHECKS PASS")
