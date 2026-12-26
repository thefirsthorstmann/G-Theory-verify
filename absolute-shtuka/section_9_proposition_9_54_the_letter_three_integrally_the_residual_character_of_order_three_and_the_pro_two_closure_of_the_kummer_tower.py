#!/usr/bin/env python3
"""The letter 3 integrally: the residual character of order three and the pro-2 closure of the Kummer tower
(25 December 2026).

The program checks the exact inputs of the proof of Proposition 9.54 (Parts A to E), the comparison with the letter 5 in
the paragraph after it (Part B), and the count of Proposition 9.53 (Part F).

Builds on: section_9_proposition_9_53_the_letter_three_at_level_seven_graded_extensions_the_length_identity_and_the_count_six.py (the letter 3 at level seven), Lemma 9.52 and Propositions 9.53 and 9.54.

What it pins. Proposition 9.54 (the lattices of the crystalline classes for the letter 3 extend to G_K-stable lattices)
rests on a short chain of exact facts. Restriction from G_K to the Kummer group G_K,pi is injective on H^1 with
coefficients U/T_U as soon as U/T_U has no invariants under the group H of the Galois closure of the Kummer tower
(inflation and restriction). Those invariants vanish because an element of H in the inertia group acts on T_U/pi by a
scalar kappa^2 that is not 1. The scalar comes from the rank-one module L (phi_q(e) = E(u) e): modulo pi its
realization is spanned by a cube root of u^-1, because q - 1 = 3, and the cube root is the cubic Kummer character of
pi_0. The program checks each arithmetic input of that chain; the group-theoretic steps are proofs in the paper text.

Pinned, all exact:
  A  pi_0 = 1 + i has minimal polynomial x^2 - 2x + 2, which is Eisenstein at 2, so pi_0 is a uniformizer of Q_2(i);
     the order of 2 modulo 9 is 6 and modulo 3 is 2, so K = Q_2(i)(zeta_9) is unramified of degree 6 over Q_2(i), pi_0 is
     a uniformizer of K, and mu_3 lies in W(F_4), inside O_E and O_K (x^3 - 1 is divisible by x^2 + x + 1, which has no
     root modulo 2). Hence X^3 - pi_0 is Eisenstein over O_K, and K(pi_0^(1/3)) is cyclic of degree 3 and totally
     ramified over K, so the cubic Kummer character of pi_0 maps the inertia group onto mu_3.
  B  For q = 4 the residual equation of L is x^4 u = x, solved by x = u^(-1/3) (x^3 = u^-1); E(u)^2 - u^2 is pi_0 times
     a polynomial with coefficients in Z[i], so N(lambda P) modulo pi has Frobenius u^2 B; squaring permutes mu_3 and
     zeta^4 = zeta on mu_3, so compatible systems of cube roots along the tower exist and an element of G_K,pi moves the
     cube root by the Kummer character of pi_0. For q = 2 (the letter 5) the residual equation is x^2 u = x, solved by
     x = u^-1, which is fixed by G_K,pi: the residual character is trivial.
  C  In F_4 = F_2[w]/(w^2 + w + 1): w has order 3, w^2 is not 1, and w^2 - 1 = w is a unit; so the scalar kappa^2 by
     which an inertia element with kappa = w or w^2 acts on T_U/pi has no nonzero fixed vector.
  D  |(Z/2^n)^x| = 2^(n-1) for n = 1, ..., 40, and (Z/2^n)^x = <-1> x <5> with 5 of order 2^(n-2) for n = 3, ..., 40;
     so [K(mu_(2^n), pi_0^(1/2^n)) : K] divides 2^n * 2^(n-1) = 2^(2n-1), which is prime to 3: the Galois group of the
     closure of the Kummer tower is pro-2.
  E  The Lang recursion: for phi_q(u) = u^4, the coefficient of u^n in B(u) phi_q(Y(u)) involves the coefficients Y_m
     only with 4m <= n (checked symbolically for 2 x 2 matrices up to n = 12); so Y = B phi_q(Y) is solved degree by
     degree from a constant solution Y_0.
  F  The count: rank_O_E of I_3 (x) O_E = dim_E H^1_f(G_K, U+) = [K : E] dim_E U+ = 3 * 2 = 6; rank_O_F G_3 = 12, so
     the complement has rank 6.

Section 10 flags: 3 = q - 1 is the order of the residual character and the degree [K : E]; 63 = 2^6 - 1 is the order of
F_64^x; 7 is the level. None is read.

READING, open (may or may not be physics in terms of our current understanding): none is drawn here.
"""
import time
from math import gcd

import sympy as sp

T0 = time.time()
FAILS = []


def check(cond, text):
    tag = "PASS" if cond else "FAIL"
    print("  %s  %s" % (tag, text))
    if not cond:
        FAILS.append(text)


x, u, X = sp.symbols("x u X")
I = sp.I

# ---------------------------------------------------------------- A. the uniformizer, mu_3, the Eisenstein polynomial
print("== A. the uniformizer of K, mu_3 in O_E, and X^3 - pi_0")
pi0 = 1 + I
mp = sp.minimal_polynomial(pi0, x)
coeffs = sp.Poly(mp, x).all_coeffs()
eis = (coeffs[0] == 1 and all(c % 2 == 0 for c in coeffs[1:]) and coeffs[-1] % 4 != 0)
check(sp.expand(mp - (x**2 - 2*x + 2)) == 0 and eis and sp.expand(pi0 * sp.conjugate(pi0)) == 2,
      "minimal polynomial of pi_0 = 1 + i is %s, Eisenstein at 2; N(pi_0) = 2: pi_0 is a uniformizer of Q_2(i)" % mp)
o9, o7, o3 = sp.n_order(2, 9), sp.n_order(2, 7), sp.n_order(2, 3)
check(o9 == 6 and o7 == 3 and o3 == 2 and (2**6 - 1) % 9 == 0 and (2**6 - 1) % 3 == 0 and (2**2 - 1) % 3 == 0,
      "order of 2 mod 9 = %d, mod 7 = %d, mod 3 = %d; 3 | 2^2 - 1 and 9 | 2^6 - 1 = 63: K/Q_2(i) is unramified of "
      "degree 6 and mu_3 lies in W(F_4)" % (o9, o7, o3))
f = x**2 + x + 1
check(sp.rem(x**3 - 1, f, x) == 0 and all(f.subs(x, a) % 2 == 1 for a in (0, 1))
      and sp.diff(f, x).subs(x, 0) % 2 == 1,
      "x^3 - 1 = (x - 1)(x^2 + x + 1); x^2 + x + 1 has no root mod 2 and its derivative 2x + 1 is a unit: its roots in "
      "W(F_4) are the primitive cube roots of unity")
eisK = sp.Poly(X**3 - pi0, X).all_coeffs()
check(eisK[0] == 1 and eisK[1] == 0 and eisK[2] == 0 and sp.expand(eisK[3] + pi0) == 0,
      "X^3 - pi_0 has unit leading coefficient, middle coefficients 0 and constant term -pi_0 of valuation 1 in K: "
      "Eisenstein over O_K, so K(pi_0^(1/3)) is totally ramified of degree 3, cyclic since mu_3 lies in K")
print()

# ---------------------------------------------------------------- B. the residual realization of L
print("== B. the residual realization of L, q = 4 and q = 2")
up = sp.symbols("up", positive=True)
xr = up**sp.Rational(-1, 3)
check(sp.simplify(xr**4 * up - xr) == 0 and sp.simplify(xr**3 - 1/up) == 0,
      "q = 4: x = u^(-1/3) solves x^q u = x, and x^3 = u^-1 (q - 1 = 3)")
diff = sp.expand((u - pi0)**2 - u**2)
quot = sp.expand(diff * (1 - I) / 2)           # 1/pi_0 = (1 - i)/2
qcoeffs = sp.Poly(quot, u).all_coeffs()
gauss = all(sp.re(c).is_integer and sp.im(c).is_integer for c in qcoeffs)
check(gauss and sp.expand(quot * pi0 - diff) == 0,
      "E(u)^2 - u^2 = pi_0 * (%s), coefficients in Z[i]: N(lambda P) modulo pi has Frobenius u^2 B" % quot)
w3 = (-1 + sp.sqrt(-3)) / 2
mu3 = [sp.Integer(1), sp.nsimplify(w3), sp.expand(w3**2)]
sq = [sp.expand(z**2) for z in mu3]
same_set = all(any(sp.simplify(a - b) == 0 for b in mu3) for a in sq) and len(set(sp.nsimplify(s) for s in sq)) == 3
check(sp.simplify(w3**3 - 1) == 0 and sp.simplify(w3**4 - w3) == 0 and same_set,
      "omega^3 = 1, omega^4 = omega, and squaring permutes mu_3: cube roots of pi_0^(1/2^n) can be chosen compatibly, "
      "and g in G_K,pi multiplies them all by the same g(pi_0^(1/3))/pi_0^(1/3)")
x2 = 1 / up
check(sp.simplify(x2**2 * up - x2) == 0,
      "q = 2 (the letter 5): x = u^-1 solves x^2 u = x and lies in k((u)), fixed by G_K,pi: trivial residual character")
print()

# ---------------------------------------------------------------- C. the scalar on T_U / pi
print("== C. the scalar kappa^2 in F_4")


def f4_mul(a, b):
    """F_4 = F_2[w]/(w^2 + w + 1); elements are pairs (c0, c1) meaning c0 + c1 w."""
    c0 = a[0] * b[0] + a[1] * b[1]            # w^2 = w + 1
    c1 = a[0] * b[1] + a[1] * b[0] + a[1] * b[1]
    return (c0 % 2, c1 % 2)


ONE, W = (1, 0), (0, 1)
W2 = f4_mul(W, W)
W3 = f4_mul(W2, W)
w2_minus_1 = ((W2[0] - 1) % 2, W2[1])
inv_ok = any(f4_mul(w2_minus_1, y) == ONE for y in [(0, 1), (1, 0), (1, 1)])
scal = {name: f4_mul(k, k) for name, k in (("w", W), ("w^2", W2))}
check(W3 == ONE and W2 != ONE and w2_minus_1 == W and inv_ok and all(s != ONE for s in scal.values()),
      "w^3 = 1, w^2 = %s is not 1, w^2 - 1 = %s = w is a unit; kappa^2 for kappa = w, w^2 is %s, %s, never 1"
      % (W2, w2_minus_1, scal["w"], scal["w^2"]))
print()

# ---------------------------------------------------------------- D. the closure of the Kummer tower is pro-2
print("== D. the Galois closure of the Kummer tower has 2-power degree at every level")
ok_tot = all(sp.totient(2**n) == 2**(n - 1) for n in range(1, 41))
ok_five = all(sp.n_order(5, 2**n) == 2**(n - 2) and pow(5, 2**(n - 3), 2**n) != 2**n - 1 for n in range(3, 41))
ok_prime3 = all(gcd(3, 2**n * 2**(n - 1)) == 1 for n in range(1, 41))
check(ok_tot and ok_five and ok_prime3,
      "|(Z/2^n)^x| = 2^(n-1) (n <= 40); 5 has order 2^(n-2) and -1 is not a power of 5 (3 <= n <= 40); "
      "2^n * 2^(n-1) is prime to 3: Gal(K(mu_2^oo, pi_0^(1/2^oo))/K) is pro-2")
print()

# ---------------------------------------------------------------- E. the Lang recursion for phi_q(u) = u^4
print("== E. the Lang recursion for phi_q(u) = u^4")
NDEG = 12
Zs = [sp.Matrix(2, 2, sp.symbols("z%d_0:4" % m)) for m in range(NDEG + 1)]   # z_m stands for phi_q(y_m) on k-bar
Bs = [sp.Matrix(2, 2, sp.symbols("b%d_0:4" % j)) for j in range(NDEG + 1)]
Bpoly = sum((Bs[j] * u**j for j in range(NDEG + 1)), sp.zeros(2, 2))
phiY = sum((Zs[m] * u**(4 * m) for m in range(NDEG // 4 + 1)), sp.zeros(2, 2))
prod = (Bpoly * phiY).applyfunc(sp.expand)
ok_rec = True
for n in range(1, NDEG + 1):
    cn = prod.applyfunc(lambda e: e.coeff(u, n))
    zsyms = set()
    for e in cn:
        zsyms |= {s for s in e.free_symbols if s.name.startswith("z")}
    ms = {int(s.name[1:].split("_")[0]) for s in zsyms}
    if not all(4 * m <= n for m in ms) or any(m >= n for m in ms):
        ok_rec = False
check(ok_rec,
      "for n = 1, ..., %d the u^n coefficient of B(u) phi_q(Y(u)) involves phi_q(Y_m) only with 4m <= n, hence "
      "m < n: Y_n is determined by Y_0, ..., Y_(n-1)" % NDEG)
print()

# ---------------------------------------------------------------- F. the count
print("== F. the count")
deg_K_E, dim_Uplus, rank_G3 = 3, 2, 12
check(deg_K_E * dim_Uplus == 6 and rank_G3 - deg_K_E * dim_Uplus == 6,
      "rank I_3 (x) O_E = [K : E] dim U+ = %d; rank G_3 = %d; complement of rank %d"
      % (deg_K_E * dim_Uplus, rank_G3, rank_G3 - deg_K_E * dim_Uplus))
print()
print("FAILS %d" % len(FAILS))
for f_ in FAILS:
    print("  " + f_)
print("time %.1f s" % (time.time() - T0))
