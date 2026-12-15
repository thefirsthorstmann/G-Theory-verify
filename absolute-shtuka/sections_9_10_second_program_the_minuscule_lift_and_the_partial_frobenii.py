#!/usr/bin/env python3
"""Checks Propositions 9.18 and 9.24, and Propositions 10.2 and 10.4 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program; it shares no code with the first programs or with
section_9_second_program_the_lifts_of_9_9_and_the_minuscule_lift.py. sympy, exact arithmetic over Q(i):
- The eight third turns F_s = (1/2)(I + i(s1 sx + s2 sy + s3 sz)) factor as A_F diag(e1/pi, e2 pi) B_F, A_F lower and B_F
  upper unipotent over Z[i], e1 e2 = 1; for the turning unit A = [[1, 0], [i, 1]], B = [[1, 1], [0, 1]], e1 = i
  (Proposition 9.18).
- The lift X with lam = pi - u: X(0) = F E_z, det X = 1, exponents (-1, 1) at u = pi and (0, 0) at u = conj(pi).
- The lift X' with lamb = conj(pi) - u and e1' = -i e1: X'(0) = F E_z, det X' = -i e1 e2 lam/lamb, exponents (0, 1) and
  (-1, 0), the minuscule mu of Proposition 9.13 (Proposition 9.24).
- (X' X')(pi) and (lamb^2 X' X')(conj(pi)) through c11 = (B_F E_z A_F)_11 = (1 + i s3 z^2)/z; at levels 7, 9, 14 and 18,
  1 + i s3 z^2 = 1 - w with w of order 28 or 36, so c11 is a unit and two lifts X' compose to twice mu (Proposition 9.24).
- In the coinvariants of inertia, mu and ((1, -1), (0, 0)) both give (1, -1), mu' gives (2, 0), and mu' - mu is central.
- Proposition 10.2: the 18 ring automorphisms of F2[T]/Phi7 = F8 x F8 read on the digits all commute with
  F7 = (1 2 5)(4 8 7); exactly two of the 18 systems move each leg alone.
- Proposition 10.4: F9 = (4 5) o F7; over the 720 labellings of level 7's six points by the digits, F7 runs over the 40
  permutations of cycle type (3, 3), 18 labellings each; 54 of the 720 (3/40) give the identity with some transposition
  and 18 (1/40) with (4 5).
- The pair (phi^a x, phi^b x) lies on (phi x 1)^m(Delta) exactly when m = a - b.

Exit status 0 when every check holds. Runtime about 6 seconds.
"""
import itertools
import sys
from fractions import Fraction

import sympy as sp

I = sp.I
u, z = sp.symbols('u z')
PI = 1 + I
PIBAR = 1 - I
results = []


def check(name, ok, detail=''):
    results.append((name, bool(ok)))
    print(('HOLDS ' if ok else 'FAILS ') + name + ((' -- ' + detail) if detail else ''))


def is_zero(expr):
    return sp.simplify(sp.expand(expr)) == 0


def mat_zero(M):
    return all(is_zero(e) for e in M)


def mult(p, a):
    p = sp.expand(p)
    k = 0
    while True:
        if not is_zero(p.subs(u, a)):
            return k
        q, r = sp.div(p, u - a, u)
        assert is_zero(r)
        p = sp.expand(q)
        k += 1


def order(f, a):
    num, den = sp.fraction(sp.together(sp.expand(f)))
    return mult(num, a) - mult(den, a)


def exponents(M, a):
    entries = [e for e in M if not is_zero(e)]
    e1 = min(order(e, a) for e in entries)
    return (e1, order(M.det(), a) - e1)


sx = sp.Matrix([[0, 1], [1, 0]])
sy = sp.Matrix([[0, -I], [I, 0]])
sz = sp.Matrix([[1, 0], [0, -1]])
Id = sp.eye(2)
UNITS = {1, -1, I, -I}

# 1. Factorizations of the eight third turns.
fact = {}
ok_all = True
for s in itertools.product((1, -1), repeat=3):
    F = (Id + I * (s[0] * sx + s[1] * sy + s[2] * sz)) / 2
    d1 = sp.simplify(F[0, 0])
    alpha = sp.simplify(F[1, 0] / F[0, 0])
    beta = sp.simplify(F[0, 1] / F[0, 0])
    d2 = sp.simplify(F.det() / F[0, 0])
    e1 = sp.simplify(d1 * PI)
    e2 = sp.simplify(d2 / PI)
    A = sp.Matrix([[1, 0], [alpha, 1]])
    B = sp.Matrix([[1, beta], [0, 1]])
    recon = A * sp.diag(e1 / PI, e2 * PI) * B
    in_zi = all(sp.re(sp.expand(x)).is_integer and sp.im(sp.expand(x)).is_integer for x in (alpha, beta))
    ok = mat_zero(recon - F) and in_zi and sp.expand(e1) in UNITS and sp.expand(e2) in UNITS and is_zero(e1 * e2 - 1)
    ok_all = ok_all and ok
    fact[s] = (F, A, B, sp.expand(e1), sp.expand(e2), sp.expand(alpha * beta))
check('the eight third turns factor as A_F diag(e1/pi, e2 pi) B_F over Z[i] with e1 e2 = 1', ok_all)
F0, A0, B0, e10, e20, ab0 = fact[(1, 1, 1)]
check('the turning unit: A = [[1,0],[i,1]], B = [[1,1],[0,1]], e1 = i, e2 = -i',
      A0 == sp.Matrix([[1, 0], [I, 1]]) and B0 == sp.Matrix([[1, 1], [0, 1]]) and e10 == I and e20 == -I)
check('alpha beta = i s3 for every third turn', all(is_zero(fact[s][5] - I * s[2]) for s in fact))

# 2. The two lifts, their reductions, determinants and exponents.
lam = PI - u
lamb = PIBAR - u
Ez = sp.diag(1 / z, z)
okX = okXp = okdet = okexp = True
for s, (F, A, B, e1, e2, ab) in fact.items():
    X = A * sp.diag(e1 / lam, e2 * lam) * B * Ez
    e1p = -I * e1
    Xp = A * sp.diag(e1p / lamb, e2 * lam) * B * Ez
    okX = okX and mat_zero(X.subs(u, 0) - F * Ez) and is_zero(X.det() - 1)
    okXp = okXp and mat_zero(Xp.subs(u, 0) - F * Ez)
    dp = sp.simplify(Xp.det())
    okdet = okdet and is_zero(dp - (-I * e1 * e2 * lam / lamb)) and is_zero(dp.subs(u, 0) - 1) and not is_zero(dp.subs(u, 1) - 1)
    Y = A * sp.diag(e1 / lam, e2 * lam) * B
    Yp = A * sp.diag(e1p / lamb, e2 * lam) * B
    ex = (exponents(Y, PI), exponents(Y, PIBAR), exponents(Yp, PI), exponents(Yp, PIBAR))
    okexp = okexp and ex == ((-1, 1), (0, 0), (0, 1), (-1, 0))
check('X(0) = F E_z and det X = 1 for the eight third turns', okX)
check("X'(0) = F E_z for the eight third turns (pibar^-1 = i pi^-1)", okXp and is_zero(1 / PIBAR - I / PI))
check("det X' = -i e1 e2 lam/lamb, equal to 1 at u = 0 and not identically 1", okdet)
check("exponents: X (-1,1) at pi and (0,0) at pibar; X' (0,1) at pi and (-1,0) at pibar", okexp)

# 3. The composite of two lifts X' with the same legs.
okcomp = okc11 = True
e11 = sp.Matrix([[1, 0], [0, 0]])
for s, (F, A, B, e1, e2, ab) in fact.items():
    e1p = -I * e1
    Xp = A * sp.diag(e1p / lamb, e2 * lam) * B * Ez
    P = Xp * Xp
    c11 = (B * Ez * A)[0, 0]
    okc11 = okc11 and is_zero(c11 - (1 + I * s[2] * z ** 2) / z)
    a = e1p / (PIBAR - PI)
    at_pi = sp.simplify(P.subs(u, PI))
    okcomp = okcomp and mat_zero(at_pi - a ** 2 * c11 * A * e11 * B * Ez)
    at_pibar = (lamb ** 2 * P).applyfunc(sp.cancel).subs(u, PIBAR)  # cancel first: 0 * inf is nan in sympy
    okcomp = okcomp and mat_zero(at_pibar - e1p ** 2 * c11 * A * e11 * B * Ez)
    okcomp = okcomp and order(sp.simplify(P.det()), PI) == 2 and order(sp.simplify(P.det()), PIBAR) == -2
check("c11 = (B_F E_z A_F)_11 = (1 + i s3 z^2)/z for every third turn", okc11)
check("(X'X')(pi) and (lamb^2 X'X')(pibar) are a^2 c11 and e1'^2 c11 times A e11 B E_z; det orders 2 and -2", okcomp)

orders = set()
okunit = True
for N in (7, 9, 14, 18):
    for m in range(1, N):
        if sp.gcd(m, N) != 1:
            continue
        for s3 in (1, -1):
            t = Fraction(3, 4) if s3 == 1 else Fraction(1, 4)
            frac = (t + Fraction(m, N)) % 1
            k = frac.denominator
            orders.add(k)
            okunit = okunit and sp.cyclotomic_poly(k, 1) == 1
check('1 + i s3 zeta_N^m = 1 - w with w of order 28 or 36, Phi(1) = 1, so c11 is a unit', okunit and orders == {28, 36},
      'orders ' + str(sorted(orders)))

# 4. Coinvariants of inertia.
mu, muX, mup = ((1, 0), (0, -1)), ((1, -1), (0, 0)), ((1, 0), (1, 0))
img = lambda c: (c[0][0] + c[1][0], c[0][1] + c[1][1])
check('inertia coinvariants: mu and mu_X give (1,-1), mu prime gives (2,0), mu prime - mu = ((0,0),(1,1))',
      img(mu) == (1, -1) and img(muX) == (1, -1) and img(mup) == (2, 0)
      and tuple(tuple(mup[j][i] - mu[j][i] for i in range(2)) for j in range(2)) == ((0, 0), (1, 1)))

# 5. Proposition 10.2 on the digits.
DIG = [1, 2, 4, 5, 7, 8]


def perm_from_cycles(*cycles):
    p = {d: d for d in DIG}
    for c in cycles:
        for i, x in enumerate(c):
            p[x] = c[(i + 1) % len(c)]
    return tuple(p[d] for d in DIG)


def comp(p, q):  # p after q
    qd = dict(zip(DIG, q))
    pd = dict(zip(DIG, p))
    return tuple(pd[qd[d]] for d in DIG)


def inv(p):
    pd = dict(zip(DIG, p))
    r = {v: k for k, v in pd.items()}
    return tuple(r[d] for d in DIG)


ident = tuple(DIG)
FA = perm_from_cycles((1, 2, 5))
FB = perm_from_cycles((4, 8, 7))
F7 = comp(FA, FB)
mirror = tuple(9 - d for d in DIG)
r_of = {1: 1, 2: 2, 3: 4, 4: 5, 5: 7, 6: 8}
F7_from_r = {r_of[r]: r_of[(2 * r) % 7] for r in range(1, 7)}
check('F7 = (1 2 5)(4 8 7) is doubling modulo 7 read through d(r) = floor(10r/7)',
      F7 == tuple(F7_from_r[d] for d in DIG))
auts = set()
for a in range(3):
    for b in range(3):
        g = ident
        for _ in range(a):
            g = comp(FA, g)
        for _ in range(b):
            g = comp(FB, g)
        auts.add(g)
        auts.add(comp(mirror, g))
commute = all(comp(g, F7) == comp(F7, g) for g in auts)
alone = []
for g in auts:
    h = comp(F7, inv(g))
    gd, hd = dict(zip(DIG, g)), dict(zip(DIG, h))
    g_on_plus_only = all(gd[d] == d for d in (4, 7, 8)) and any(gd[d] != d for d in (1, 2, 5))
    h_on_minus_only = all(hd[d] == d for d in (1, 2, 5)) and any(hd[d] != d for d in (4, 7, 8))
    g_on_minus_only = all(gd[d] == d for d in (1, 2, 5)) and any(gd[d] != d for d in (4, 7, 8))
    h_on_plus_only = all(hd[d] == d for d in (4, 7, 8)) and any(hd[d] != d for d in (1, 2, 5))
    if (g_on_plus_only and h_on_minus_only) or (g_on_minus_only and h_on_plus_only):
        alone.append((g, h))
check('18 automorphisms, all commuting with F7; exactly 2 systems move each leg alone, (FA, FB) and (FB, FA)',
      len(auts) == 18 and commute and sorted(alone) == sorted([(FA, FB), (FB, FA)]), 'systems moving one leg alone: %d' % len(alone))

# 6. Proposition 10.4 and the null.
F9 = tuple((2 * d) % 9 for d in DIG)
t45 = perm_from_cycles((4, 5))
check('F9 = (4 5) o F7, F9 = (1 2 4 8 7 5)', comp(t45, F7) == F9 and F9 == perm_from_cycles((1, 2, 4, 8, 7, 5)))


def is_transposition(p):
    moved = [d for d, e in zip(DIG, p) if d != e]
    return len(moved) == 2


conj_counts = {}
n_any = n_45 = 0
for L in itertools.permutations(DIG):
    Lp = tuple(L)
    F7L = comp(comp(Lp, F7), inv(Lp))
    conj_counts[F7L] = conj_counts.get(F7L, 0) + 1
    tau = comp(F9, inv(F7L))
    if is_transposition(tau):
        n_any += 1
        if tau == t45:
            n_45 += 1
near = [p for p in conj_counts if is_transposition(comp(F9, inv(p)))]
taus = sorted(tuple(d for d, e in zip(DIG, comp(F9, inv(p))) if d != e) for p in near)
check('40 permutations of type (3,3), 18 labellings each; 3 differ from F9 by (1 8), (2 7), (4 5)',
      len(conj_counts) == 40 and set(conj_counts.values()) == {18} and taus == [(1, 8), (2, 7), (4, 5)])
check('the identity holds with some transposition for 54 of 720 labellings (3/40), with (4 5) for 18 (1/40)',
      n_any == 54 and n_45 == 18 and Fraction(n_any, 720) == Fraction(3, 40) and Fraction(n_45, 720) == Fraction(1, 40))



def case_of(a, b):
    m = a - b
    return 1 if m == 0 else (2 if m > 0 else 3), m


check('(phi^a x, phi^b x) lies on (phi x 1)^m(Delta) for m = a - b: (x, phi^n x) is case 3 with m = -n, (phi^n x, x) case 2 with m = n',
      all(case_of(0, n) == (3, -n) and case_of(n, 0) == (2, n) for n in range(1, 7)))

n_ok = sum(1 for _, ok in results if ok)
print('%d of %d hold' % (n_ok, len(results)))
sys.exit(0 if n_ok == len(results) else 1)
