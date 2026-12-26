#!/usr/bin/env python3
"""The route for the letter 5 at levels 9 and 18 (u -> u^32), stated as an open problem in subsection 13.3
(25 December 2026).

Exact checks for the route of the open problem of subsection 13.3 on the crystalline extensions at levels 9 and 18 with
the letter 5 (Parts A to D).

Builds on: Proposition 9.36 (the letter 5 at levels 9 and 18 lifts as phi^5, D = 32) and the open problem of
subsection 13.3.

Pinned, all exact:
  A  phi^5 acts on W(F_64) by sigma^5, and 5 is prime to 6, so sigma^5 generates Gal(F_64/F_2): the fixed ring of
     phi^5 on W(F_64)[i] is Z_2[i] = O_F, with residue field F_2. Modulo 2, sigma^5 is x -> x^32 on F_64 (2^5 = 32 and
     x^64 = x), so phi^5 lifts the 32nd-power map; F_32 is not inside F_64 (5 does not divide 6).
  B  The order of 2 modulo 31 is 5, so Q_2(zeta_31) is unramified of degree 5 with residue field F_32. K' = K(zeta_31)
     is unramified over K of degree 5 (gcd(5, 6) = 1), with residue field F_(2^30); on F_(2^30) the 32nd-power map
     has fixed field F_(2^gcd(5, 30)) = F_32. So over K', phi^5 is the q-Frobenius of Pham's prism for E' = F(zeta_31)
     and q = 32.
  C  Induction from phi^5 to phi: the linearization of N + phi*N + ... + (phi^4)*N is the identity on four summands
     and the linearization of N on the fifth, so the cokernels agree and the height is kept (checked on a model with
     a 2 x 2 diagonal block of E(u)^2 and a random unit block, over Q[u] truncated).
  D  The residual realization of the rank-one module with Frobenius E(u) for q = 32: x^32 u = x, so x^31 = 1/u, a
     character of order 31, an odd prime, prime to every 2^n * 2^(n-1); so the argument of Proposition 9.54 would apply.

Section 10 flags: 31 = 2^5 - 1 and 30 = lcm(5, 6) arise from the field degrees; 32 = 2^5 is the exponent of the letter.
None is read.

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


# ---------------------------------------------------------------- A. phi^5 on W(F_64)[i]
print("== A. phi^5 on W(F_64)[i]")
gen = gcd(5, 6) == 1
orbit = sorted({(5 * t) % 6 for t in range(6)})
check(gen and orbit == list(range(6)) and 2**5 == 32 and 6 % 5 != 0,
      "5 is prime to 6, sigma^5 generates Z/6 (orbit %s): fixed ring of phi^5 is O_F; sigma^5 = x -> x^32 on F_64; "
      "5 does not divide 6, so F_32 is not in F_64" % orbit)
print()

# ---------------------------------------------------------------- B. K' = K(zeta_31)
print("== B. the unramified extension K' = K(zeta_31)")
o31 = sp.n_order(2, 31)
deg_res = (6 * o31) // gcd(6, o31)
check(o31 == 5 and gcd(5, 6) == 1 and deg_res == 30 and gcd(5, 30) == 5 and (2**30 - 1) % 31 == 0,
      "order of 2 mod 31 = %d; residue field of K' is F_(2^%d); fixed field of x -> x^32 on it is F_(2^%d) = F_32"
      % (o31, deg_res, gcd(5, 30)))
print()

# ---------------------------------------------------------------- C. induction from phi^5 to phi keeps the height
print("== C. induction from phi^5 to phi keeps the cokernel of the linearization")
u = sp.symbols("u")
pi0 = sp.Rational(3)                     # a stand-in for pi_0 in a model over Q[u]; only the block structure matters
Eu = u - pi0
Lmat = sp.diag(Eu**2, 1) * sp.Matrix([[1, u], [0, 1]])   # a linearization with cokernel S/(E(u)^2)
n = 2
I2 = sp.eye(n)
# the linearization of Ind N: from phi*N + ... + (phi^5)*N to N + phi*N + ... + (phi^4)*N, block matrix with the
# identity from (phi^j)*N onto the summand (phi^j)*N for j = 1..4 and L from (phi^5)*N onto N
big = sp.zeros(5 * n, 5 * n)
for j in range(1, 5):
    big[j * n:(j + 1) * n, (j - 1) * n:j * n] = I2
big[0:n, 4 * n:5 * n] = Lmat
det_ok = sp.factor(big.det()) == sp.factor(Lmat.det()) or sp.factor(big.det()) == sp.factor(-Lmat.det())
check(det_ok and sp.factor(Lmat.det()) == sp.factor(Eu**2),
      "det of the induced linearization = %s, det of L = %s: same cokernel up to the four identity blocks"
      % (sp.factor(big.det()), sp.factor(Lmat.det())))
print()

# ---------------------------------------------------------------- D. the residual character of order 31
print("== D. the residual character for q = 32")
up = sp.symbols("up", positive=True)
x = up**sp.Rational(-1, 31)
check(sp.simplify(x**32 * up - x) == 0 and sp.isprime(31) and all((2**k * 2**(k - 1)) % 31 != 0 for k in range(1, 61)),
      "x = u^(-1/31) solves x^32 u = x; 31 is prime and divides no 2^n * 2^(n-1): the closure of the Kummer tower "
      "(pro-2) cannot kill a character of order 31")
print()
print("FAILS %d" % len(FAILS))
for f_ in FAILS:
    print("  " + f_)
print("time %.1f s" % (time.time() - T0))
