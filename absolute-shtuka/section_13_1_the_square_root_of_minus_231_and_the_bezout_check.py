"""The square root of -231 and the Bezout check: check E1 of the program of the leg space over the integers done
again, and the square root of -231 of its part B identified (26 December 2026).

Why this program exists. The program of the leg space over the integers,
section_13_1_the_leg_space_over_the_integers_the_prime_diagonal_and_the_relative_curve_through_z_zeta_28.py, fails one
check, E1, "for distinct primes p, q < 100 there are integers a, b with a p + b q = 1". The failure is in the program,
not in the statement: sympy's gcdex(p, q) returns (s, t, g) with s p + t q = g, and that program unpacks it as
(g, s, t). That program and its output are kept unchanged; this program redoes E1 with the correct unpacking, and it
records which 2-adic square root of -231 the integer t of part B of that program approximates.

Pinned, all exact (integers, Fractions in Q(zeta_28, omega), as in the program of the leg space):
- sympy's gcdex(3, 5) is (s, t, g) with 3 s + 5 t = g = 1.
- For all distinct primes p, q < 100, s p + t q = 1 with (s, t, g) = gcdex(p, q).
- The integer t of the program of the leg space (t odd, t^2 = -231 modulo 2^96, built by the same loop) is congruent
  to 5 modulo 128: it approximates the square root of -231 that Proposition 9.18' fixes, "the 2-adic square root of
  -231 congruent to 5 modulo 128".
- For the other root, -t, the eight matrices of part B of that program become integral at 2 for all 96 walks once
  e+ and e- are exchanged: the second root exchanges the idempotents.

READING, open (may or may not be physics in terms of our current understanding): none is made here.
"""

from fractions import Fraction as Fr
from itertools import product as iproduct

import sympy as sp

FAILS = []


def check(cond, label):
    print(("PASS  " if cond else "FAIL  ") + label)
    if not cond:
        FAILS.append(label)


print("== 1. the Bezout check, with sympy's convention read off")
g35 = sp.gcdex(3, 5)
check(g35[2] == 1 and 3 * g35[0] + 5 * g35[1] == 1,
      "sympy gcdex(3, 5) = %s = (s, t, g) with 3 s + 5 t = g = 1; the program of the leg space read it as (g, s, t)" % (tuple(g35),))
primes = list(sp.primerange(2, 100))
ok = True
for p in primes:
    for q in primes:
        if p < q:
            s_, t_, g_ = sp.gcdex(p, q)
            if not (g_ == 1 and s_ * p + t_ * q == 1):
                ok = False
check(ok, "for all distinct primes p, q < 100: s p + t q = 1 with (s, t, g) = gcdex(p, q)")

print("== 2. the square root of -231 used in part B of the program of the leg space")
K = 96
t = 1
for k in range(3, K):
    if (t * t + 231) % (2 ** (k + 1)):
        t += 2 ** (k - 1)
check((t * t + 231) % (2 ** K) == 0 and t % 128 == 5,
      "t of the program of the leg space is congruent to 5 modulo 128 (t mod 128 = %d): the root fixed in Proposition 9.18'" % (t % 128))

# ------------------------------------------------------------------ the other root exchanges e+ and e-
TT = sp.symbols('T')
PHI = [int(c) for c in reversed(sp.Poly(sp.cyclotomic_poly(28, TT), TT).all_coeffs())]
DEG = len(PHI) - 1


def red(c):
    c = list(c)
    while len(c) > DEG:
        lead_ = c.pop()
        if lead_:
            base = len(c) - DEG
            for kk in range(DEG):
                c[base + kk] -= lead_ * PHI[kk]
    return c + [Fr(0)] * (DEG - len(c))


def el(d):
    c = [Fr(0)] * 28
    for e, v in d.items():
        c[e % 28] += Fr(v)
    return red(c)


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def neg(a):
    return [-x for x in a]


def scal(q, a):
    return [Fr(q) * x for x in a]


def mul(a, b):
    c = [Fr(0)] * (2 * DEG)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] += x * y
    return red(c)


def aut(a, e):
    c = [Fr(0)] * 28
    for j, x in enumerate(a):
        if x:
            c[(e * j) % 28] += x
    return red(c)


def odd_den(a):
    return all(x.denominator % 2 == 1 for x in a)


ONE, ZERO = el({0: 1}), el({})
I_ = el({7: 1})
PI = el({0: 1, 7: 1})
PIinv = el({0: Fr(1, 2), 7: Fr(-1, 2)})
PI2 = el({7: 2})
PI2inv = el({7: Fr(-1, 2)})
W2 = Fr(-231)


def P_(x, y=None):
    return (x, ZERO if y is None else y)


def qadd(p, q):
    return (add(p[0], q[0]), add(p[1], q[1]))


def qsub(p, q):
    return (sub(p[0], q[0]), sub(p[1], q[1]))


def qmul(p, q):
    return (add(mul(p[0], q[0]), scal(W2, mul(p[1], q[1]))), add(mul(p[0], q[1]), mul(p[1], q[0])))


def qscal(x, p):
    return (mul(x, p[0]), mul(x, p[1]))


def qaut(p, e):
    return (aut(p[0], e), aut(p[1], e))


def mm(X, Y):
    return [[qadd(qmul(X[r][0], Y[0][c]), qmul(X[r][1], Y[1][c])) for c in range(2)] for r in range(2)]


def msc(x, X):
    return [[qscal(x, X[r][c]) for c in range(2)] for r in range(2)]


def maut(X, e):
    return [[qaut(x, e) for x in row] for row in X]


def madj(X):
    return [[X[1][1], (neg(X[0][1][0]), neg(X[0][1][1]))], [(neg(X[1][0][0]), neg(X[1][0][1])), X[0][0]]]


def mint_at(X, tt):
    return all(odd_den(add(X[r][c][0], scal(tt, X[r][c][1]))) for r in range(2) for c in range(2))


IDM = [[P_(ONE), P_(ZERO)], [P_(ZERO), P_(ONE)]]
TURNS = [a for a in iproduct((1, -1), repeat=4)]
MOMENTA = [1, 3, 5, 9, 11, 13]


def third_turn(signs):
    a0, a1, a2, a3 = signs
    sxm = [[ZERO, ONE], [ONE, ZERO]]
    sym = [[ZERO, neg(I_)], [I_, ZERO]]
    szm = [[ONE, ZERO], [ZERO, neg(ONE)]]
    Idm = [[ONE, ZERO], [ZERO, ONE]]
    out = [[ZERO, ZERO], [ZERO, ZERO]]
    for sg, Mx, wi in ((a0, Idm, False), (a1, sxm, True), (a2, sym, True), (a3, szm, True)):
        for r in range(2):
            for c in range(2):
                v = mul(I_, Mx[r][c]) if wi else Mx[r][c]
                out[r][c] = add(out[r][c], scal(Fr(sg, 2), v))
    return [[P_(x) for x in row] for row in out]


def Ez(m):
    return [[P_(el({(-2 * m) % 28: 1})), P_(ZERO)], [P_(ZERO), P_(el({(2 * m) % 28: 1}))]]


OMEGA_INV = (ZERO, el({0: Fr(-1, 231)}))
half = el({0: Fr(1, 2)})
n_swapped = 0
n_walks = 0
for signs in TURNS:
    F = third_turn(signs)
    for m in MOMENTA:
        n_walks += 1
        Y = mm(F, Ez(m))
        Q = mm(Y, maut(Y, 17))
        V0, cur = IDM, Y
        for _ in range(6):
            V0 = mm(V0, cur)
            cur = maut(cur, 17)
        S = [[qmul(OMEGA_INV, qadd((scal(16, V0[r][c][0]), scal(16, V0[r][c][1])),
                                   P_(el({0: 5})) if r == c else P_(ZERO))) for c in range(2)] for r in range(2)]
        Pp = [[qadd((mul(half, S[r][c][0]), mul(half, S[r][c][1])), P_(half) if r == c else P_(ZERO))
               for c in range(2)] for r in range(2)]
        Pm = [[qsub(P_(half) if r == c else P_(ZERO), (mul(half, S[r][c][0]), mul(half, S[r][c][1])))
               for c in range(2)] for r in range(2)]
        Yi, Qi = madj(Y), madj(Q)
        # the eight matrices with e+ and e- exchanged, at the root -t
        mats = [msc(PIinv, mm(Pm, Y)), msc(PI, mm(Pp, Y)), msc(PI, mm(Yi, Pm)), msc(PIinv, mm(Yi, Pp)),
                msc(PI2inv, mm(Pm, Q)), msc(PI2, mm(Pp, Q)), msc(PI2, mm(Qi, Pm)), msc(PI2inv, mm(Qi, Pp))]
        if all(mint_at(X, -t) for X in mats):
            n_swapped += 1
check(n_walks == 96 and n_swapped == 96,
      "at the root -t, with e+ and e- exchanged, the eight matrices of part B of the program of the leg space are integral at 2 for all 96 walks")

print()
print("FAILS:", len(FAILS))
for f_ in FAILS:
    print("  ", f_)
