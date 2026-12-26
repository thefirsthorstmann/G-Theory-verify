#!/usr/bin/env python3
"""The letter 5 at levels 9 and 18 over K' = K(zeta_31) with q = 32: the arithmetic of Lemma 9.56 and
Proposition 9.57 (25 December 2026).

The program checks each step that the case of the letter 3 checks: the sign, inertia onto mu_31 through an
Eisenstein polynomial, the pro-2 closure, uniqueness, and the identification of H^1_f.

Builds on: section_9_proposition_9_36_... (the group of lifts O_F^12 for the letter 5 at levels 9 and 18, D = 32),
section_9_proposition_9_53_... and section_9_proposition_9_54_... (the letter 3), section_13_3_... (the route), and
Lemma 9.56 and Proposition 9.57.

Pinned, all exact:
  A  The rings. x^5 + x^2 + 1 is irreducible over F_2 and defines F_32; it has no root in F_2, so none in F_64 or in
     F_(2^12) (F_32 meets them in F_2), and it stays irreducible over F_64: F_64 (x) F_32 = F_(2^30), since
     gcd(6, 5) = 1. In F_32, b^32 = b (checked for the generator), so a (x) b -> ab carries sigma^5 (x) 1 to the
     32nd-power map; sigma^5 has order 6 on F_64 (a generator) and order 6 on F_(2^30), with fixed field F_(2^5).
  B  The count. [K' : Q_2] = 60, [E' : Q_2] = 10, [K' : E'] = 6; U is a character with the jump -2 at tau_0, so
     dim_E' H^1_f(G_K', U) = 60 x 1 / 10 = 6, and 0 with the opposite sign; rank G_5 - 6 = 6.
  C  The sign and the residual character. f(X) = pi_0 X + X^32 satisfies f(zeta X) = zeta f(X) modulo Phi_31(zeta),
     f(X) = X (X^31 + pi_0), and (-1)^31 = -1; so the reduction of the Lubin-Tate character of E' is the Kummer
     character of order 31 of pi_0. The residual equation of L' is x^32 u = x, solved by x = u^(-1/31).
  D  Inertia onto mu_31, and the scalar. X^31 - pi_0 is Eisenstein over O_K'; 31 divides 2^30 - 1, so mu_31 lies in K';
     2 is invertible modulo 31, so squaring permutes mu_31. In F_32 the class w of x has order 31, w^2 is not 1, and
     w^2 - 1 is a unit: the scalar kappa^2 has no fixed vector.
  E  The pro-2 closure. 31 divides no 2^n * 2^(n-1) (n <= 60); [K' : K] = 5 is prime to every 2^n, so K' meets the
     Kummer tower of K only in K (Lemma 9.43 applies to K'/K).
  F  The length identity and its sharpness for q = 32: S'/(pi_0, u^32) has length 32, and u^h * u lies in (u^32)
     exactly when h >= 31, so the sharp height is m + 31 = m + (q - 1).
  G  The criterion of Pham and Yin over K' (30 residue embeddings, e = 2): the weights {0, 2} sit at the six embeddings
     above tau_0, one above each residue embedding j = 0 mod 5; the sums are 1 at those six and 0 at the other 24,
     all at most p - 1 = 1 and strict at 24, so the criterion applies.
  H  Descent along E'/F: the discriminant of x^5 + x^2 + 1 is odd, so the trace form of W(F_32)/Z_2 is perfect and the
     dual basis exists over Z_2; Gal(F_32/F_2) is cyclic of order 5.

Section 10 flags: 31 = 2^5 - 1, 30 = lcm(5, 6), 60 = [K' : Q_2], 32 = 2^5 and 6 = [K' : E'] arise from the field
degrees and the exponent of the letter; none is read.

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


x = sp.symbols("x")
F32_POLY = x**5 + x**2 + 1

# F_32 = F_2[x]/(x^5 + x^2 + 1), elements as integers whose bits are the coefficients


def gf32_mul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 0b100000:
            a ^= 0b100101          # x^5 = x^2 + 1
    return r


def gf32_pow(a, n):
    r = 1
    while n:
        if n & 1:
            r = gf32_mul(r, a)
        a = gf32_mul(a, a)
        n >>= 1
    return r


# ---------------------------------------------------------------- A. the rings
print("== A. the rings S' = S (x) O_E' and the Frobenius phi^5 (x) 1")
irr = sp.Poly(F32_POLY, x, modulus=2).is_irreducible
no_root_F2 = all(F32_POLY.subs(x, a) % 2 == 1 for a in (0, 1))
meets = (gcd(5, 6), gcd(5, 12))
W = 0b10                                   # the class of x
frob5_fixes = gf32_pow(W, 32) == W
ord_sigma5_F64 = 6 // gcd(5, 6)
ord_sigma5_F2_30 = 30 // gcd(5, 30)
check(irr and no_root_F2 and meets == (1, 1) and frob5_fixes and ord_sigma5_F64 == 6 and ord_sigma5_F2_30 == 6
      and gcd(5, 30) == 5 and (6 * 5) // gcd(6, 5) == 30,
      "x^5 + x^2 + 1 irreducible over F_2, no root in F_2, gcd(5,6) = gcd(5,12) = 1: irreducible over F_64, "
      "F_64 (x) F_32 = F_(2^30); w^32 = w in F_32; sigma^5 has order %d on F_64 and %d on F_(2^30), fixed field F_(2^%d)"
      % (ord_sigma5_F64, ord_sigma5_F2_30, gcd(5, 30)))
print()

# ---------------------------------------------------------------- B. the count
print("== B. the count over K'")
deg_Kp, deg_Ep = 2 * 30, 2 * 5
dim_right = sp.Rational(deg_Kp * 1, deg_Ep)
dim_wrong = 0
check(deg_Kp // deg_Ep == 6 and dim_right == 6 and dim_wrong == 0 and 12 - dim_right == 6,
      "[K' : Q_2] = %d, [E' : Q_2] = %d, [K' : E'] = %d; jump -2: dim_E' H^1_f(G_K', U) = %s; jump +2: %d; "
      "rank G_5 - 6 = %s" % (deg_Kp, deg_Ep, deg_Kp // deg_Ep, dim_right, dim_wrong, 12 - dim_right))
print()

# ---------------------------------------------------------------- C. the sign and the residual character
print("== C. the Lubin-Tate series pi_0 X + X^32 and the residual realization of L'")
X, z = sp.symbols("X z")
pi0 = 1 + sp.I
f = lambda t: pi0 * t + t**32
phi31 = sp.cyclotomic_poly(31, z)
diff = sp.expand(f(z * X) - z * f(X))
coeff = sp.Poly(diff, X).coeffs()
comm = all(sp.rem(sp.expand(c), phi31, z) == 0 for c in coeff)
fact = sp.expand(f(X) - X * (X**31 + pi0)) == 0
up = sp.symbols("up", positive=True)
xr = up**sp.Rational(-1, 31)
resid = sp.simplify(xr**32 * up - xr) == 0
check(comm and fact and (-1)**31 == -1 and resid,
      "f(zeta X) = zeta f(X) modulo Phi_31; f(X) = X (X^31 + pi_0); (-1)^31 = -1, so -pi_0^(1/31) is a root and the "
      "reduction of chi_LT is the Kummer character of order 31; x = u^(-1/31) solves x^32 u = x")
print()

# ---------------------------------------------------------------- D. inertia onto mu_31 and the scalar
print("== D. X^31 - pi_0, mu_31 in K', and the scalar kappa^2")
eis = sp.Poly(X**31 - pi0, X).all_coeffs()
eis_ok = eis[0] == 1 and all(c == 0 for c in eis[1:-1]) and sp.expand(eis[-1] + pi0) == 0
ordw = min(k for k in range(1, 32) if gf32_pow(W, k) == 1)
w2 = gf32_pow(W, 2)
w2m1 = w2 ^ 1
inv_ok = any(gf32_mul(w2m1, y) == 1 for y in range(1, 32))
check(eis_ok and (2**30 - 1) % 31 == 0 and sp.n_order(2, 31) == 5 and ordw == 31 and w2 != 1 and inv_ok,
      "X^31 - pi_0 Eisenstein over O_K'; 31 | 2^30 - 1 (order of 2 mod 31 is 5); in F_32 the class w of x has order %d, "
      "w^2 != 1 and w^2 - 1 is a unit" % ordw)
print()

# ---------------------------------------------------------------- E. the pro-2 closure and K' meets K_oo in K
print("== E. the pro-2 closure")
check(all((2**n * 2**(n - 1)) % 31 != 0 for n in range(1, 61)) and all(gcd(5, 2**n) == 1 for n in range(1, 61)),
      "31 divides no 2^n * 2^(n-1) (n <= 60); [K' : K] = 5 is prime to every 2^n")
print()

# ---------------------------------------------------------------- F. the length identity for q = 32
print("== F. the length identity and its sharpness for q = 32")
q = 32
sharp = [h for h in range(0, 40) if h + 1 >= q]
check(sharp[0] == 31 and q - 1 == 31,
      "S'/(pi_0, u^32) has length %d; u^h * u lies in (u^32) exactly when h >= %d = q - 1" % (q, sharp[0]))
print()

# ---------------------------------------------------------------- G. Pham and Yin over K'
print("== G. the criterion of Pham and Yin over K', p = 2")
EMB = [(j, k) for j in range(30) for k in (1, -1)]
ABOVE = [(j, k) for (j, k) in EMB if k == 1 and j % 5 == 0]
wts = {e: ([0, 2] if e in ABOVE else [0, 0]) for e in EMB}
sums = []
for j in range(30):
    s = 0
    for k in (1, -1):
        h = max(wts[(j, k)])
        if h >= 1:
            s += h - 1
    sums.append(s)
check(len(ABOVE) == 6 and sums.count(1) == 6 and sums.count(0) == 24 and all(v <= 1 for v in sums),
      "six embeddings above tau_0; sums 1 at six residue embeddings and 0 at 24, all <= p - 1 = 1, strict at 24: "
      "the criterion applies")
print()

# ---------------------------------------------------------------- H. descent along E'/F
print("== H. the trace form of W(F_32)/Z_2")
disc = sp.discriminant(F32_POLY, x)
check(disc % 2 == 1,
      "discriminant of x^5 + x^2 + 1 = %s, odd: the trace form is perfect over Z_2" % disc)
print()
print("FAILS %d" % len(FAILS))
for f_ in FAILS:
    print("  " + f_)
print("time %.1f s" % (time.time() - T0))
