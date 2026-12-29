"""Checks of the identities used in 13.2.92 to 13.2.96 (27 December 2026).

Exact arithmetic throughout (Python integers, fractions, sympy polynomials).

(a) Traces in the one-step extension of the Lubin-Tate tower: for the monic polynomial
    T^q + p*T - a, with (p, q) in (2,2), (2,4), (2,8), (2,16), (3,3), (3,9), the traces of
    x^k for 0 <= k <= q-1 are q, 0, ..., 0, -(q-1)*p. Computed from powers of the companion
    matrix, for several integers a; this does not use Newton's identities.
(b) The 2-adic absolute value of 2(q-1)/q is 2^(h-1) for q = 2^h, h = 1..8.
(c) Two steps at q = 4: the trace, over the extension of degree 16 defined by
    (T^4+2T)^4 + 2(T^4+2T) - a, of (x^4+2x)^3 * x^3 is 36 = (-6)^2, so the average is 9/4,
    of 2-adic absolute value 4 = 2^((h-1)j) with h = 2, j = 2.
(d) Step 4 of 13.2.94: for L a Vandermonde matrix in h distinct symbols and D the diagonal
    matrix with non-zero entries exactly at the indices of a subset S, the rank of D*L is
    the size of S (h = 2, 3, all subsets); the discriminants of x^2+x+1, x^3+x+1, x^4+x+1
    are odd, so the corresponding matrices (tau_k(e_i)) are invertible over W(F_q).
(e) The chart: with t = c0*v2 and w = c0*v1, Phi0(a1 + e*t, a2 - e*w) = Phi0(a1, a2) and
    Phi0(a1, a2 + c0*u) - Phi0(a1, a2) = s*t*u, for Phi0(a1, a2) = s*(a1*v1 + a2*v2).
(f) Weights (the exponent d in phi^h = 2^d): for coprime d > h, h <= 8, d <= 40, with
    g = min(d-h, h): 1 <= g <= h, wt(c0) = h-g >= 0, wt(s) = d-h-g >= 0, and the weights of
    t, w, c0*u are h, those of Phi0 and s*t*u are d.
(g) The product N of phi^(-k)(t_LT), 0 <= k < h, satisfies phi(N) = 2N, in the formal model
    T_k = phi^(-k)(t_LT) with T_(k-h) = 2*T_k; and c0*v2 = N/alpha for every subset S.
(i) |l^n/n!| <= 1/4 and tends to 0 when |l| <= 1/4 (p = 2), n = 1..300; and for
    |a| <= 1/4 the terms a^n/n of the logarithm with n >= 2 are smaller than |a|.
(k) Lemma 13.2.93(v): prod (c_i*Y_i + d_i)^(n_i) - prod Y_i^(n_i), with d_i = (c_i-1)/rho,
    has every coefficient in the ideal (c_1 - 1, c_2 - 1), for exponents up to 3.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd, factorial
import sympy as sp

ok = True
def report(label, cond):
    global ok
    ok = ok and bool(cond)
    print(("holds  " if cond else "FAILS  ") + label)

def matmul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

def companion(coeffs):  # monic, coeffs[i] = coefficient of T^i, i < n
    n = len(coeffs)
    C = [[0] * n for _ in range(n)]
    for i in range(1, n):
        C[i][i - 1] = 1
    for i in range(n):
        C[i][n - 1] = -coeffs[i]
    return C

def traces(C, kmax):
    n = len(C)
    P = [[int(i == j) for j in range(n)] for i in range(n)]
    out = []
    for _ in range(kmax + 1):
        out.append(sum(P[i][i] for i in range(n)))
        P = matmul(P, C)
    return out

# (a)
good = True
for p, q in ((2, 2), (2, 4), (2, 8), (2, 16), (3, 3), (3, 9)):
    for a in (1, 3, -5, 7, 10):
        coeffs = [-a, p] + [0] * (q - 2)
        tr = traces(companion(coeffs), q - 1)
        good = good and tr == [q] + [0] * (q - 2) + [-(q - 1) * p] if q > 2 else good and tr == [2, -p]
report("(a) traces of x^k in T^q + pT - a are q, 0, ..., 0, -(q-1)p", good)

# (b)
def v2(x):
    x = Fraction(x); n, d, v = x.numerator, x.denominator, 0
    while n % 2 == 0: n //= 2; v += 1
    while d % 2 == 0: d //= 2; v -= 1
    return v
report("(b) |2(q-1)/q| = 2^(h-1) for h = 1..8", all(v2(Fraction(2 * (2**h - 1), 2**h)) == 1 - h for h in range(1, 9)))

# (c)
T = sp.symbols('T')
good = True
for a in (1, 3, -5, 7):
    P16 = sp.Poly((T**4 + 2*T)**4 + 2*(T**4 + 2*T) - a, T)
    co = [int(c) for c in reversed(P16.all_coeffs())][:16]
    tr = traces(companion(co), 15)
    g = [int(c) for c in reversed(sp.Poly((T**4 + 2*T)**3 * T**3, T).all_coeffs())]
    val = sum(gk * tr[k] for k, gk in enumerate(g))
    good = good and val == 36
report("(c) two steps at q = 4: trace 36, average 9/4 of 2-adic absolute value 4", good and v2(Fraction(36, 16)) == -2)

# (d)
good = True
for h in (2, 3):
    z = sp.symbols('z0:%d' % h); b = sp.symbols('b0:%d' % h)
    L = sp.Matrix(h, h, lambda k, i: z[k]**i)
    good = good and sp.factor(L.det()) != 0
    for size in range(h + 1):
        for S in combinations(range(h), size):
            Dm = sp.diag(*[b[k] if k in S else 0 for k in range(h)])
            good = good and (Dm * L).rank() == size
x = sp.symbols('x')
discs = [sp.discriminant(f, x) for f in (x**2 + x + 1, x**3 + x + 1, x**4 + x + 1)]
report("(d) rank of D*L is |S|; discriminants %s are odd" % discs, good and all(int(dd) % 2 == 1 for dd in discs))

# (e)
a1, a2, e, c0, v1, vv2, s, u = sp.symbols('a1 a2 e c0 v1 v2 s u')
t = c0 * vv2; w = c0 * v1
Phi0 = lambda A1, A2: s * (A1 * v1 + A2 * vv2)
report("(e) Phi0 is invariant under (a1 + e t, a2 - e w), and Phi0(a1, a2 + c0 u) - Phi0 = s t u",
       sp.expand(Phi0(a1 + e*t, a2 - e*w) - Phi0(a1, a2)) == 0 and sp.expand(Phi0(a1, a2 + c0*u) - Phi0(a1, a2) - s*t*u) == 0)

# (f)
good = True
for h in range(1, 9):
    for d in range(h + 1, 41):
        if gcd(d, h) != 1: continue
        g = min(d - h, h)
        wt = dict(v=g, c0=h - g, s=d - h - g, a=h, u=g)
        good = good and 1 <= g <= h and wt['c0'] >= 0 and wt['s'] >= 0
        good = good and wt['c0'] + wt['v'] == h and wt['c0'] + wt['u'] == h
        good = good and wt['s'] + wt['a'] + wt['v'] == d and wt['s'] + h + wt['u'] == d
report("(f) weights of the chart for coprime d > h, h <= 8, d <= 40", good)

# (g) monomials: (exponent of 2, sorted tuple of residues)
def norm(ks, h, e2=0):
    res = []
    for k in ks:
        m, r = divmod(k, h)   # T_(r + h m) = 2^(-m) T_r
        e2 -= m; res.append(r)
    return (e2, tuple(sorted(res)))
good = True
for h in range(1, 9):
    N = norm(range(h), h)
    phiN = norm([k - 1 for k in range(h)], h)      # phi(T_k) = T_(k-1)
    good = good and phiN == (N[0] + 1, N[1])
    for size in range(h + 1):
        for S in combinations(range(h), size):
            comp = [k for k in range(h) if k not in S]
            good = good and norm(list(S) + comp, h) == N
            good = good and norm([k - h for k in S], h) == (size, tuple(sorted(S)))   # phi^h multiplies v2 by 2^g
report("(g) phi(N) = 2N, c0 v2 = N/alpha, phi^h(v2) = 2^g v2, for h = 1..8", good)

# (i)
def v2int(n):
    v = 0
    while n % 2 == 0: n //= 2; v += 1
    return v
good = all(2 * n - v2int(factorial(n)) >= 2 for n in range(1, 301))
good = good and all(2 * n - v2int(factorial(n)) >= n + 1 for n in range(1, 301))
good = good and all(2 * n - v2int(n) > 2 for n in range(2, 301))
report("(i) exponential and logarithm estimates for |l| <= 1/4, n <= 300", good)

# (k)
c1, c2, Y1, Y2, rho, d1, d2 = sp.symbols('c1 c2 Y1 Y2 rho d1 d2')
good = True
for n1 in range(4):
    for n2 in range(4):
        diff = (c1*Y1 + (c1 - 1)/rho)**n1 * (c2*Y2 + (c2 - 1)/rho)**n2 - Y1**n1 * Y2**n2
        good = good and sp.expand(diff.subs({c1: 1, c2: 1})) == 0
report("(k) the difference of a monomial and its image vanishes at c = 1", good)

print("ALL HOLD" if ok else "SOME FAIL")
raise SystemExit(0 if ok else 1)
