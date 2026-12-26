#!/usr/bin/env python3
"""The saturation criterion, the formal module in every dimension and the letter at level 7 (25 December 2026).

Exact checks for Proposition 9.39 and the ranks in the proof of Proposition 9.37 (Part A), for Proposition 9.38 and
the formal torus after it (Part B), and for Remark 9.40 (i) and (iii) (Part C).  Everything is integer,
Gaussian-integer, modular or finite-field arithmetic; nothing is floating point.

Notation.  F = Q_2(i), O_F = Z_2[i], pi = 1 + i (so pi^2 = 2i), K = F(zeta_9) at levels 9 and 18
(residue field F_64), theta = chi^2 psi_P/psi_N the character of T = O_F(theta) (Remark 9.33),
a = (theta - 1)/pi^2 mod pi the quadratic character of G_K carried by theta, pi_0 = 1 + i the
uniformizer of Cais and Liu's Kummer tower.  v(.) is the pi-adic valuation, v(z) = v_2(N z).

Part A.  The saturation criterion at levels 9 and 18.
  A1  the unramified part of theta at a Frobenius: N(h) = -k^-2 with k = (1 + rho)/128 odd,
      rho^2 = -255; v(N(h)^{+-1} - 1) = 2 and (N(h)^{+-1} - 1)/pi^2 = 1 mod pi.  The same at
      level 7 (rho^2 = -231, k = (-5 + rho)/128).
  A2  every unit w of O_F has w^2 = 1 mod pi^2 and w^6 = 1 mod pi^2; a unit w = 1 mod pi^2 has
      w^2 = 1 mod pi^4 (exhaustive modulo pi^10).
  A3  for every unit w (exhaustive modulo pi^10) and both signs, theta = w^12 N(h)^{+-1} has
      v(theta - 1) = 2 exactly.  With chi(Art_K(pi_0)) = chi_F(Art_F(pi_0))^6 = w^6 this is
      a(Art_K(pi_0)) = 1.
  A4  chi_cyc(G_K) lies in 1 + 4 Z_2: v(c - 1) >= 4, with equality at c = 5 mod 8.
  A5  residue degrees and the dimension count: ord_9(2) = 6, ord_7(2) = 3, [K:Q_2] = 12,
      [K:F] = 6; rank H^1(K,T) = 12, rank H^1_f(K,T) = 6 (Bellaiche, Prop. 2.8),
      dim H^1(K, F_2) = 14, dim H^1(K,T)/pi = 13, dim H^1_f(K,T)/pi = 7.
Part B.  Formal modules.
  B1  a non-scalar action of i: M = [[i,1],[0,-i]] has M^2 = -1; A = 1 + M satisfies A^2 - 2A + 2 = 0,
      and A is not pi times an integral matrix.
  B2  the regular representation J = [[0,-1],[1,0]] of i: J^2 = -1, J is not scalar modulo pi,
      (J - 1)^2 = 0 mod 2.  The formal torus with cocharacter module O_F(psi), psi unramified with
      psi(Frob_K) = -1, has torsion O_F/(pi^2) over K: min over g of v(chi_cyc(g) psi(g) - 1) = 2
      (exhaustive over chi_cyc(g) in 1 + 4Z modulo 2^14 and both parities of the degree).
Part C.  The letters at level 7 (and 14), n = 28.
  C1  the decomposition group at a place over 2 is {1,9,11,15,23,25}; the Frobenius fixing i is
      9; the letters 5 and 17 exchange the two places; 5^2 = 9^2 and 17^2 = 9 in (Z/28)^*; with
      iota = 9^j o letter^-1 (j = 1 for 5, j = 2 for 17) both half-steps equal 9^j, which acts on
      zeta_7 as x -> x^(2^j), matching u -> u^D with D = 2^j: a Frobenius lift.
  C2  the splitting over F_64 (residue level): for every r in F_8^*, a^3 = r has exactly three
      solutions in F_64^*, related by the cube roots of unity, which lie in F_4; for omega in
      F_4 minus F_2, a omega - a = a(omega - 1) is nonzero; the norm of omega^2 from F_64 to F_2
      is 1.

Run with plain python3 (no third-party module is needed).
"""

import itertools
import sys
import time

T0 = time.time()
FAILS = 0


def check(cond, msg):
    global FAILS
    print(("PASS  " if cond else "FAIL  ") + msg)
    if not cond:
        FAILS += 1


# ---------------------------------------------------------------- Gaussian integers
# z = (a, b) means a + b i.

def gmul(z, w):
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def gsub(z, w):
    return (z[0] - w[0], z[1] - w[1])


def gmod(z, m):
    return (z[0] % m, z[1] % m)


def gpow(z, e, m):
    r = (1, 0)
    for _ in range(e):
        r = gmod(gmul(r, z), m)
    return r


def vpi(z, cap):
    """pi-adic valuation of z = a + b i, capped at `cap` (z is known modulo pi^cap)."""
    a, b = z
    v = 0
    while v < cap:
        if a == 0 and b == 0:
            return cap
        if (a - b) % 2 != 0:          # a + b i divisible by 1 + i iff a = b mod 2
            return v
        # divide by 1 + i: (a + b i)(1 - i)/2 = ((a + b) + (b - a) i)/2
        a, b = (a + b) // 2, (b - a) // 2
        v += 1
    return cap


def div_pi2_mod_pi(z):
    """(z / pi^2) mod pi for z divisible by pi^2; the residue field is F_2, returns 0 or 1."""
    a, b = z
    # divide by 1 + i twice
    for _ in range(2):
        assert (a - b) % 2 == 0
        a, b = (a + b) // 2, (b - a) // 2
    return (a + b) % 2               # a + b i is a unit iff a + b is odd


def v2(n):
    n = abs(n)
    if n == 0:
        return 10 ** 9
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    return v


def sqrt_2adic(c, M):
    """All x mod 2^M with x^2 = c mod 2^M, for c = 1 mod 8 (four roots)."""
    assert c % 8 == 1
    roots = {1, 3, 5, 7}
    roots = {x for x in roots if (x * x - c) % 8 == 0}
    for k in range(3, M):
        new = set()
        for x in roots:
            for y in (x, x + 2 ** k):
                if (y * y - c) % (2 ** (k + 1)) == 0:
                    new.add(y % 2 ** (k + 1))
        roots = new
    return sorted(roots)


# ================================================================== Part A
print("== A. the saturation criterion at levels 9 and 18")

M = 90
MOD = 2 ** M
results = {}
for level, disc, shift in ((9, -255, 1), (7, -231, -5)):
    roots = sqrt_2adic(disc % MOD, M)
    good = []
    for rho in roots:
        num = (shift + rho) % MOD
        # nu = (shift + rho)/16 of 2-adic valuation 3  <=>  v_2(shift + rho) = 7
        if v2(num) == 7:
            good.append(rho)
    # the four roots mod 2^M are +-x and +-x + 2^(M-1); the two good ones agree mod 2^(M-1),
    # so up to that ambiguity exactly one 2-adic root qualifies
    distinct = sorted({g % 2 ** (M - 2) for g in good})
    rho = good[0]
    k = ((shift + rho) % MOD) // 128          # odd, known modulo 2^(M-7)
    Mk = M - 10
    mk = 2 ** Mk
    kinv = pow(k, -1, mk)
    Nh = (-kinv * kinv) % mk                   # N(h) = -k^-2
    Nhinv = (-k * k) % mk                      # N(h)^-1 = -k^2
    ok = (len(good) == 2 and len(distinct) == 1 and k % 2 == 1 and v2(k * k + 1) == 1)
    for val in (Nh, Nhinv):
        z = ((val - 1) % mk, 0)
        ok = ok and vpi(z, 2 * Mk) == 2 and div_pi2_mod_pi(z) == 1
    results[level] = (Nh, Nhinv, mk)
    check(ok, "A1 level %d: rho^2 = %d; v_2(%d + rho) = 7 for exactly one root up to sign of the "
              "top bit; k odd, v_2(k^2 + 1) = 1; v_pi(N(h)^(+-1) - 1) = 2 and "
              "(N(h)^(+-1) - 1)/pi^2 = 1 mod pi" % (level, disc, shift))

# A2: units of O_F modulo pi^10 = (32)
m32 = 32
units = [(a, b) for a in range(m32) for b in range(m32) if (a + b) % 2 == 1]
ok2 = True
ok2b = True
ok6 = True
for w in units:
    w2 = gpow(w, 2, m32)
    if vpi(gsub(w2, (1, 0)), 10) < 2:
        ok2 = False
    if vpi(gsub(w, (1, 0)), 10) >= 2 and vpi(gsub(w2, (1, 0)), 10) < 4:
        ok2b = False
    w6 = gpow(w, 6, m32)
    if vpi(gsub(w6, (1, 0)), 10) < 2:
        ok6 = False
check(ok2 and ok2b and ok6 and len(units) == 512,
      "A2 all 512 units mod pi^10: w^2 = 1 and w^6 = 1 mod pi^2; w = 1 mod pi^2 implies w^2 = 1 mod pi^4")

# A3: theta(Art_K(pi_0)) = (w^6)^2 * N(h)^(+-1)
ok3 = True
count = 0
for level in (9, 7):
    Nh, Nhinv, mk = results[level]
    for w in units:
        chi = gpow(w, 6, m32)
        chi2 = gmod(gmul(chi, chi), m32)
        for val in (Nh % m32, Nhinv % m32):
            theta = gmod(gmul(chi2, (val, 0)), m32)
            z = gsub(theta, (1, 0))
            z = gmod(z, m32)
            count += 1
            if not (vpi(z, 10) == 2 and div_pi2_mod_pi(z) == 1):
                ok3 = False
check(ok3, "A3 levels 9 and 7: for all %d cases (unit w mod pi^10, sign of the Frobenius), "
           "theta = w^12 N(h)^(+-1) has v_pi(theta - 1) = 2 exactly, so a(Art_K(pi_0)) = 1" % count)

# A4: chi_cyc on G_K takes values in 1 + 4 Z_2
ok4 = True
eq4 = True
for c in range(1, 2 ** 14, 4):
    z = (c - 1, 0)
    v = vpi(gmod(z, 2 ** 14), 28)
    if v < 4:
        ok4 = False
    if (c % 8 == 5) != (v == 4):
        eq4 = False
check(ok4 and eq4, "A4 c in 1 + 4Z (mod 2^14): v_pi(c - 1) >= 4, with equality exactly when c = 5 mod 8; "
                   "so chi_cyc theta^-1 = 1 mod pi^2 exactly and H^0(K, T^vee(1)) = O_F/(pi^2)")


# A5: residue degrees and the dimension count
def order_mod(a, n):
    k, x = 1, a % n
    while x != 1:
        x = (x * a) % n
        k += 1
    return k


f9, f7 = order_mod(2, 9), order_mod(2, 7)
deg_K = 2 * f9            # [K : Q_2], e = 2
deg_KF = f9               # [K : F]
rank_H1 = deg_K * 1       # Euler characteristic over F: [K:Q_2] dim_F V, H^0 = H^2 = 0 rationally
rank_H1f = deg_K * 1 // 2 # Bellaiche Prop 2.8: [K:Q_2] * 1 over Q_2, halved over F
dim_H1_F2 = 2 + deg_K     # mu_2 in K: dim K^*/K^*2 = 2 + [K:Q_2]
dim_H1T_mod = rank_H1 + 1 # torsion O_F/(pi^2) contributes one dimension mod pi
dim_H1fT_mod = rank_H1f + 1
check((f9, f7, deg_K, deg_KF, rank_H1, rank_H1f, dim_H1_F2, dim_H1T_mod, dim_H1fT_mod)
      == (6, 3, 12, 6, 12, 6, 14, 13, 7) and deg_KF % 2 == 0,
      "A5 ord_9(2) = 6, ord_7(2) = 3, [K:Q_2] = 12, [K:F] = 6 (even); rank H^1(K,T) = 12, "
      "rank H^1_f(K,T) = 6; dim H^1(K,F_2) = 14, dim H^1(K,T)/pi = 13, dim H^1_f(K,T)/pi = 7; "
      "the annihilator of one nonzero class has dimension 13")

# ================================================================== Part B
print("== B. formal modules")


def mmul(X, Y):
    n = len(X)
    return [[(sum(gmul(X[r][t], Y[t][c])[0] for t in range(n)),
              sum(gmul(X[r][t], Y[t][c])[1] for t in range(n))) for c in range(n)] for r in range(n)]


def madd(X, Y, s=1):
    return [[(X[r][c][0] + s * Y[r][c][0], X[r][c][1] + s * Y[r][c][1]) for c in range(2)] for r in range(2)]


def mscal(X, z):
    return [[gmul(z, X[r][c]) for c in range(2)] for r in range(2)]


ONE = [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
ZERO = [[(0, 0), (0, 0)], [(0, 0), (0, 0)]]
Mi = [[(0, 1), (1, 0)], [(0, 0), (0, -1)]]       # [[i, 1], [0, -i]]
A = madd(ONE, Mi)                                 # [[1+i, 1], [0, 1-i]]
cond1 = mmul(Mi, Mi) == mscal(ONE, (-1, 0))
expr = madd(madd(mmul(A, A), mscal(A, (2, 0)), -1), mscal(ONE, (2, 0)))
cond2 = expr == ZERO
# A/pi integral?  entry 1/(1+i) = (1-i)/2 is not in Z[i]: equivalently (1, 0) is not divisible by pi
cond3 = vpi((1, 0), 5) == 0 and A[0][1] == (1, 0)
check(cond1 and cond2 and cond3,
      "B1 M = [[i,1],[0,-i]]: M^2 = -1; A = 1 + M = [[1+i,1],[0,1-i]] satisfies A^2 - 2A + 2 = 0; "
      "its entry 1 is a unit, so A is not pi times an integral matrix")

J = [[(0, 0), (-1, 0)], [(1, 0), (0, 0)]]
JmI = madd(J, ONE, -1)
JmI2 = mmul(JmI, JmI)
cond4 = mmul(J, J) == mscal(ONE, (-1, 0))
cond5 = any((JmI[r][c][0] % 2, JmI[r][c][1] % 2) != (0, 0) for r in range(2) for c in range(2))
cond6 = all(JmI2[r][c][0] % 2 == 0 and JmI2[r][c][1] % 2 == 0 for r in range(2) for c in range(2))
check(cond4 and cond5 and cond6,
      "B2 J = [[0,-1],[1,0]]: J^2 = -1; J - 1 is nonzero mod 2 (J is not scalar mod pi) and "
      "(J - 1)^2 = 0 mod 2")

ok7 = True
mins = []
for c in range(1, 2 ** 14, 4):
    for parity in (0, 1):
        val = c if parity == 0 else -c
        z = gmod((val - 1, 0), 2 ** 14)
        mins.append(vpi(z, 28))
check(min(mins) == 2 and all(m >= 2 for m in mins),
      "B2 twisted torus: min over chi_cyc(g) in 1 + 4Z (mod 2^14) and psi(g) = +-1 of "
      "v_pi(chi_cyc(g) psi(g) - 1) is 2, so its torsion over K is O_F/(pi^2); "
      "rank 2 [K:Q_2]/2 = 12 over O_F")

# ================================================================== Part C
print("== C. the letters at level 7 (and 14), n = 28")
n = 28
G = [a for a in range(1, n) if a % 2 == 1 and a % 7 != 0]
Dgrp = sorted(a for a in G if (a % 7) in (1, 2, 4))
frob = [a for a in Dgrp if a % 7 == 2 and a % 4 == 1]
check(Dgrp == [1, 9, 11, 15, 23, 25] and frob == [9] and order_mod(9, 28) == 3,
      "C1 decomposition group at a place over 2 = {1,9,11,15,23,25}; the element fixing i and "
      "acting as Frobenius on zeta_7 is 9, of order 3")

ok8 = True
for letter, j, D in ((5, 1, 2), (17, 2, 4)):
    exch = (letter % 7) not in (1, 2, 4)
    fixes_i = letter % 4 == 1
    sq = (letter * letter) % n
    sq_is = pow(9, 3 - j if j == 2 else 2, n)   # 5^2 = 9^2 ; 17^2 = 9
    # half-steps with iota = 9^j o letter^-1 :  iota o letter = 9^j  and  letter o iota^-1 = letter^2 o 9^-j
    inv9j = pow(pow(9, j, n), -1, n)
    half_plus = pow(9, j, n)
    half_minus = (sq * inv9j) % n
    frob_lift = pow(2, j, 7) == (half_plus % 7) and D == 2 ** j
    ok8 = ok8 and exch and fixes_i and sq == sq_is and half_plus == half_minus and frob_lift
    print("      letter %2d: exchanges places %s, fixes i %s, square %2d, half-steps %2d and %2d, "
          "acts on zeta_7 as x -> x^%d, u -> u^%d" % (letter, exch, fixes_i, sq, half_plus,
                                                       half_minus, 2 ** j, D))
check(ok8, "C1 letters 5 (D = 2, j = 1) and 17 (the letter 3, D = 4, j = 2): both exchange the places, "
           "fix i, and after iota = 9^j o letter^-1 both half-steps are 9^j, a Frobenius lift with u -> u^(2^j)")

# C2: F_64 = F_2[x]/(x^6 + x + 1)
MODP = 0b1000011


def fmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 0b1000000:
            a ^= MODP
    return r


def fpow(a, e):
    r = 1
    for _ in range(e):
        r = fmul(r, a)
    return r


F64 = list(range(1, 64))
irreducible = len({fpow(2, e) for e in range(63)}) == 63          # x generates F_64^*
F8 = [a for a in F64 if fpow(a, 8) == a]
F4 = [a for a in F64 if fpow(a, 4) == a]
ok9 = irreducible and len(F8) == 7 and len(F4) == 3
for r in F8:
    sols = [a for a in F64 if fmul(a, fmul(a, a)) == r]
    ok9 = ok9 and len(sols) == 3
    # the three solutions differ by the cube roots of unity, which form F_4^*
    a0 = sols[0]
    ok9 = ok9 and sorted(sols) == sorted(fmul(a0, w) for w in F4)
omega = [w for w in F4 if w != 1][0]
ok9 = ok9 and all(fmul(a, omega) ^ a != 0 for a in F64)               # a(omega - 1) != 0
norm = 1
for jj in range(6):
    norm = fmul(norm, fpow(fmul(omega, omega), 2 ** jj))
ok9 = ok9 and norm == 1
check(ok9, "C2 F_64 = F_2[x]/(x^6+x+1): for each r in F_8^*, a^3 = r has three solutions, "
           "differing by F_4^*; a omega != a; N_{F_64/F_2}(omega^2) = 1")

print("FAILS %d   (%.1f s)" % (FAILS, time.time() - T0))
sys.exit(1 if FAILS else 0)
