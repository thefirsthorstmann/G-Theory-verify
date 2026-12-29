"""Exact checks for the statements 13.2.111b, 13.2.111e and 13.2.111k (28 December 2026).

Pinned, all exact (sympy rational functions; Gaussian rationals for (f)):
(a) diag(d, 1/d) n-(x) = n-(x/d^2) diag(d, 1/d); hence n-(y^2 z) diag(1/y, y) = diag(1/y, y) n-(z).
(b) diag(1/d, d)^-1 n-(x) diag(1/d, d) = n-(x/d^2): n-(x) fixes diag(1/d, d) L0 exactly when x/d^2 is integral.
(c) near Z: with 1/H = xj' * y * w and b12 = diag(xj xj', 1/(xj xj')),
    lambda~ = n-(c) diag(H, 1/H) = n-(c) diag(1/y, y) diag(1/xj', xj') diag(1/w, w), and
    mu~ = lambda~ b12 = n-(c) diag(1/y, y) diag(xj/w, w/xj).
(d) Frobenius transport: b0^n n-(U) diag(1/y, y) = n-(U / pi^(4n)) diag(1/y, y) b0^n for b0 = diag(pi^2, pi^-2), n = 1..4.
(e) on the twisted diagonal, y = u xj': n-(s) diag(1/y, y) diag(1/xj', xj') = n-(s) diag(xj'^-2, xj'^2) diag(1/u, u).
(f) for pi = 1 + i: pi^2 = 2i, pi^4 = -4, norm(pi^4) = 16; the series log(X) = sum X^(2^k)/pi^k has
    [pi](X) = exp(pi log X) with coefficients integral at 2 and congruent to X^2 modulo pi, through degree 16;
    [pi](X)/X has constant term pi; and the exponents 2(2^k - 1) - k are at least 1 for 1 <= k <= 40.
"""
import sympy as sp
from sympy import Rational, I, symbols, Matrix, simplify, expand, together

def nm(x):
    return Matrix([[1, 0], [x, 1]])

def dg(a, b):
    return Matrix([[a, 0], [0, b]])

def zero(M):
    return all(simplify(together(e)) == 0 for e in M)

d, x, y, z, c, w, xj, xjp, pi_, U, u, s = symbols("d x y z c w xj xjp pi U u s", nonzero=True)
out = []

# (a)
ok_a1 = zero(dg(d, 1/d) * nm(x) - nm(x / d**2) * dg(d, 1/d))
ok_a2 = zero(nm(y**2 * z) * dg(1/y, y) - dg(1/y, y) * nm(z))
out.append(("(a) commutation of diag and n-", ok_a1 and ok_a2))

# (b)
ok_b = zero(dg(1/d, d).inv() * nm(x) * dg(1/d, d) - nm(x / d**2))
out.append(("(b) stabilizer of diag(1/d, d) L0", ok_b))

# (c)
H = 1 / (xjp * y * w)
lam = nm(c) * dg(H, 1/H)
b12 = dg(xj * xjp, 1 / (xj * xjp))
ok_c1 = zero(lam - nm(c) * dg(1/y, y) * dg(1/xjp, xjp) * dg(1/w, w))
ok_c2 = zero(lam * b12 - nm(c) * dg(1/y, y) * dg(xj / w, w / xj))
out.append(("(c) the lattices of lambda~ and mu~ near Z", ok_c1 and ok_c2))

# (d)
ok_d = True
for n in range(1, 5):
    b0n = dg(pi_**(2 * n), pi_**(-2 * n))
    ok_d = ok_d and zero(b0n * nm(U) * dg(1/y, y) - nm(U / pi_**(4 * n)) * dg(1/y, y) * b0n)
out.append(("(d) Frobenius transport of the lattice, n = 1..4", ok_d))

# (e)
ok_e = zero(nm(s) * dg(1/(u * xjp), u * xjp) * dg(1/xjp, xjp) - nm(s) * dg(xjp**-2, xjp**2) * dg(1/u, u))
out.append(("(e) position (2, -2) on the twisted diagonal", ok_e))

# (f) Lubin-Tate series for pi = 1 + i, exact in Q(i)[[X]] modulo X^(N+1)
N = 16
p = 1 + I
ok_f0 = (expand(p**2) == 2 * I) and (expand(p**4) == -4) and (sp.Abs(expand(p**4))**2 == 16)
X = symbols("X")
def trunc(f):
    f = sp.Poly(expand(f), X)
    return sum(sp.nsimplify(cf) * X**k for (k,), cf in f.terms() if k <= N)
logs = sum(X**(2**k) / p**k for k in range(0, 5))            # X^(2^k), 2^k <= 16
# exp = compositional inverse of log, by fixed-point iteration E = X - (log(E) - E)
E = X
for _ in range(N + 1):
    E = trunc(X - (logs.subs(X, E) - E))
ok_inv = trunc(logs.subs(X, E)) - X == 0
mulpi = trunc(E.subs(X, trunc(p * logs)))
coeffs = sp.Poly(mulpi, X).all_coeffs()[::-1]                # coeffs[k] of X^k
def val2_ok(cf, need_pi):
    cf = sp.nsimplify(expand(cf))
    re_, im_ = sp.re(cf), sp.im(cf)
    den = sp.ilcm(sp.fraction(re_)[1], sp.fraction(im_)[1])
    if den % 2 == 0:
        return False                                          # not integral at 2
    if not need_pi:
        return True
    a, b = sp.Integer(re_ * den), sp.Integer(im_ * den)       # a + b i divisible by 1 + i iff a + b even
    return (a + b) % 2 == 0
ok_int = all(val2_ok(cf, False) for cf in coeffs)
diff = [cf - (1 if k == 2 else 0) for k, cf in enumerate(coeffs)]
ok_cong = all(val2_ok(cf, True) for cf in diff)
ok_const = sp.simplify(coeffs[0]) == 0 and sp.simplify(coeffs[1] - p) == 0
ok_exp = all(2 * (2**k - 1) - k >= 1 for k in range(1, 41))
out.append(("(f) pi^2 = 2i, pi^4 = -4, norm 16", bool(ok_f0)))
out.append(("(f) exp is the inverse of log through degree 16", bool(ok_inv)))
out.append(("(f) [pi](X) integral at 2 through degree 16", bool(ok_int)))
out.append(("(f) [pi](X) congruent to X^2 modulo pi through degree 16", bool(ok_cong)))
out.append(("(f) [pi](X) = pi X + higher terms", bool(ok_const)))
out.append(("(f) exponents 2(2^k - 1) - k >= 1 for k = 1..40", bool(ok_exp)))

for name, ok in out:
    print(("PASS  " if ok else "FAIL  ") + name)
print("first coefficients of [pi](X):", [str(sp.nsimplify(cf)) for cf in coeffs[:6]])
print("ALL PASS" if all(ok for _, ok in out) else "SOME FAIL")
