#!/usr/bin/env python3
"""
Commuting partial twists on O^2 bounded by alpha at each leg have separated legs: Theorem 13.1.20 and
Corollary 13.1.21 (25 December 2026).

The question: whether relative position 2 alpha at the generic point of the diagonal excludes the one-module form
for every family on O^2 with the identity at infinity that is bounded by alpha at each leg. It is settled: the
exclusion holds, with G = 0.

Builds on: section_13_1_clause_3_in_both_forms_and_the_uniqueness_step.py (Section 3, square-zero residues and commuting square-zero matrices; Section 6, the linear part of
the commutation and its solutions R1 = (psi1 - 1) G + P1(s1), R2 = (psi2 - 1) G + P2(s2) with s1 s2 dividing G);
Proposition 13.1.18 and Example 13.1.19; section_13_1_propositions_13_1_11_to_13_1_17_the_routes_of_the_closing_paragraph.py, Section 6 (M', K, L).

Setting. R = Z[s1, s2] or F_2[s1, s2]; psi1 sends s1 to s1^2 and fixes s2 and T, psi2 sends s2 to s2^2 and fixes
s1 and T; u = 1/(T - s1), v = 1/(T - s2). Partial twists bounded by alpha at their legs are A1 = I + X u and
A2 = I + Y v with X^2 = Y^2 = 0 (Proposition 13.1.18(c) and (d)); they commute when A1 psi1(A2) = A2 psi2(A1).
delta = s2 - s1, t = tr(XY), D = psi2(X) - X.

Pinned, all exact:
 - The commutation multiplied by (T - s1)(T - s2) has degree at most one in T. Its T-coefficient is
   X + psi1(Y) - Y - psi2(X), which vanishes exactly when psi2(X) - X = psi1(Y) - Y =: D (the equation L);
   then its constant term is (delta I + X - Y) D - [Y, X], with [Y, X] = YX - XY (the equation E).
 - For traceless 2 x 2 matrices, modulo det X and det Y, hence for square-zero X and Y over every commutative
   ring: XY + YX = t I, XYX = t X, YXY = t Y, (X - Y)^2 = -t I, det(delta I + X - Y) = delta^2 + t,
   (delta I - X + Y)(delta I + X - Y) = (delta^2 + t) I, (X - Y)[Y, X] = t (X + Y), and with E the constant
   term above, (delta I - X + Y) E = (delta^2 + t) D - delta [Y, X] + t (X + Y) and
   tr(X (delta I - X + Y) E) = (delta^2 + t) tr(X psi1(Y)) - delta^2 t.
 - Square-zero 2 x 2 matrices over a field are mu x (Jx)^T, J = [[0, -1], [1, 0]]; for two of them
   XY = mu nu w x (Jy)^T, YX = -mu nu w y (Jx)^T, t = -mu nu w^2 with w = det(x, y), and [X, Y] x = t x.
 - s2 - s1 is irreducible over Q, and monic of degree one in s2 over Z[s1] and over F_2[s1], so prime in R;
   eps (-s1)^m - s1^2 vanishes identically, for eps = 1 or -1 and m = 0 to 12, only at (m, eps) = (2, 1), and
   modulo 2 only at m = 2.
 - Controls. The pair (K, L) of M' satisfies L with D = 0 and fails E, and for it (delta^2 + t) tau - delta^2 t
   = 1 with t = tau = -1. Example 13.1.19 satisfies L and E with t = 0. G = s1 s2 N0 gives square-zero residues
   that satisfy L and fail E, whose constant term is delta D.
 - Boxes over F_2 with no parametrization. Box 1a: the 1,792 square-zero matrices with entries of degree at most 2
   in s1 and in s2, all pairs (X, Y): 976 pairs satisfy L, 192 of them with D not zero, and none of these satisfies
   E; the 202 pairs satisfying L and E are exactly the pairs with X free of s2, Y free of s1 and XY = YX = 0, and
   the 147 among them with both residues non-zero are proportional. Box 1b: X among the 856 square-zero matrices
   of degree at most (3, 1) in (s1, s2) and Y among the 856 of degree at most (1, 3), for s_j -> s_j^2 and for
   s_j -> s_j^3: 4,864 pairs satisfy L, 768 with D not zero and none of these satisfies E; the 802 commuting pairs
   are exactly those predicted, the 675 with both residues non-zero proportional.
 - Box 2, over F_2, the parametrization of L: G with entries in the span of s1 s2, s1^2 s2 and s1 s2^2
   (4,096 matrices), P_j square-zero of degree at most 2 in s_j, for s_j -> s_j^2 and s_j -> s_j^3: the trace
   condition leaves the 512 matrices with g1 = g4; 2,128 square-zero pairs tested, 1,344 of them with G not zero;
   every tested pair satisfies L, no commuting pair has G not zero, and the 202 commuting pairs at G = 0 are those
   with P1 P2 = P2 P1 = 0.
 - Box 3, over Z, the same parametrization: G with entries in the {-1, 0, 1}-combinations of s1 s2, s1^2 s2 and
   s1 s2^2 (531,441 matrices), P_j among the 33 square-zero matrices of degree at most 1 with coefficients in
   {-1, 0, 1}: the trace condition leaves the 19,683 matrices with g4 = -g1; 9,513 square-zero pairs tested, 8,424
   of them with G not zero; every tested pair satisfies L, no commuting pair has G not zero, and the 321 commuting
   pairs at G = 0 are those with P1 P2 = P2 P1 = 0, the 256 with both residues non-zero proportional.
 - M' = (I + L v)(I + K u): (T - s1)(T - s2)(M' - I) restricted to T = s1 = s2 is LK = [[-2, 1], [-2, 1]], of
   trace -1; for I + R1 u + R2 v the restriction is zero. Modulo 2, for M = (I + NA v)(I + AN u), it is
   N A^2 N = [[0, 3], [0, 3]], [[0, 1], [0, 1]] modulo 2, of trace 1.
 - Phi_28 = x^12 - x^10 + x^8 - x^6 + x^4 - x^2 + 1 has no real root and discriminant 2^12 7^10 = 1157018619904,
   the degree, signature and discriminant of the LMFDB label 12.0.1157018619904.1.

Four runs of earlier drafts preceded this program. The first stopped in Section 4, because sympy does not factor
polynomials in two variables over a finite field; that check became the monicity check above. The second ran 54
checks with one failure: the draft expected pairs satisfying L with D not zero in box 1a for s_j -> s_j^3, and there
are none, since (psi1 - 1)(s1 s2) = s1^3 s2 - s1 s2 leaves that box; the cube substitution was moved to boxes 1b and
2. The third ran 55 checks and the fourth, with box 1b and the third monomial of box 3, 62 checks, none failed
(37 s). The program differs from the fourth draft only in this docstring.

READING, open (may or may not be physics in terms of our current understanding): none is made here; the program
pins the algebra of Theorem 13.1.20 and its boundary.
"""
import sys
import time
from collections import defaultdict
import sympy as sp

START = time.time()
FAILURES = 0
CHECKS = 0


def check(label, ok):
    global FAILURES, CHECKS
    CHECKS += 1
    if not ok:
        FAILURES += 1
    print(('  ok    ' if ok else '  FAIL  ') + label, flush=True)


def say(text=''):
    print(text, flush=True)


def stamp():
    say('  (%.1f s)' % (time.time() - START))


def mzero(M):
    return all(sp.expand(e) == 0 for e in M)


def clear(M, T_, s1_, s2_):
    return (M * (T_ - s1_) * (T_ - s2_)).applyfunc(lambda e: sp.expand(sp.cancel(sp.together(e))))


T, s1, s2, s, dl, x = sp.symbols('T s1 s2 s delta x')
I2 = sp.eye(2)


def generic(name):
    e = sp.symbols(name + '_1:5')
    return sp.Matrix([[e[0], e[1]], [e[2], e[3]]])


u = 1 / (T - s1)
v = 1 / (T - s2)

# ------------------------------------------------------------------------------------------------ Section 1
say('Section 1. The commutation of two partial twists splits into the equations L and E.')
X, Y, Xt, Yt, D = generic('x'), generic('y'), generic('xt'), generic('yt'), generic('d')
lhs = (I2 + X * u) * (I2 + Yt * v)      # A1 psi1(A2); Yt stands for psi1(Y)
rhs = (I2 + Y * v) * (I2 + Xt * u)      # A2 psi2(A1); Xt stands for psi2(X)
C = clear(lhs - rhs, T, s1, s2)
check('(T - s1)(T - s2)(A1 psi1(A2) - A2 psi2(A1)) is a polynomial of degree at most 1 in T',
      all(e == 0 or sp.Poly(e, T).degree() <= 1 for e in C))
CT = C.applyfunc(lambda e: sp.expand(e).coeff(T, 1))
C0 = C.applyfunc(lambda e: sp.expand(e).coeff(T, 0))
check('its T-coefficient is X + psi1(Y) - Y - psi2(X)', mzero(CT - (X + Yt - Y - Xt)))
check('its constant term is -s2 X - s1 psi1(Y) + X psi1(Y) + s1 Y + s2 psi2(X) - Y psi2(X)',
      mzero(C0 - (-s2 * X - s1 * Yt + X * Yt + s1 * Y + s2 * Xt - Y * Xt)))
sub = {}
for k in range(4):
    sub[Xt[k]] = X[k] + D[k]
    sub[Yt[k]] = Y[k] + D[k]
C0s = C0.subs(sub, simultaneous=True).applyfunc(sp.expand)
check('with psi2(X) = X + D and psi1(Y) = Y + D it is (delta I + X - Y) D - [Y, X], delta = s2 - s1',
      mzero(C0s - (((s2 - s1) * I2 + X - Y) * D - (Y * X - X * Y))))
stamp()

# ------------------------------------------------------------------------------------------------ Section 2
say('Section 2. Identities of traceless 2 x 2 matrices modulo det X and det Y.')
a1, b1, c1, a2, b2, c2 = sp.symbols('a1 b1 c1 a2 b2 c2')
d1, d2, d3, d4 = sp.symbols('d1 d2 d3 d4')
Xs = sp.Matrix([[a1, b1], [c1, -a1]])
Ys = sp.Matrix([[a2, b2], [c2, -a2]])
Ds = sp.Matrix([[d1, d2], [d3, d4]])
detX = sp.expand(Xs.det())
detY = sp.expand(Ys.det())
GENS = (a1, a2, b1, c1, b2, c2, d1, d2, d3, d4, dl)


def red0(expr):
    _, r = sp.reduced(sp.expand(expr), [detX, detY], *GENS, order='lex')
    return sp.expand(r) == 0


def mred0(M):
    return all(red0(e) for e in M)


t = sp.expand((Xs * Ys).trace())
comm = Ys * Xs - Xs * Ys
check('X^2 and Y^2 vanish modulo det X and det Y', mred0(Xs * Xs) and mred0(Ys * Ys))
check('XY + YX = t I with t = tr(XY), identically for traceless matrices', mzero(Xs * Ys + Ys * Xs - t * I2))
check('XYX = t X and YXY = t Y', mred0(Xs * Ys * Xs - t * Xs) and mred0(Ys * Xs * Ys - t * Ys))
check('(X - Y)^2 = -t I', mred0((Xs - Ys) ** 2 + t * I2))
check('det(delta I + X - Y) = delta^2 + t', red0((dl * I2 + Xs - Ys).det() - (dl ** 2 + t)))
check('(delta I - X + Y)(delta I + X - Y) = (delta^2 + t) I',
      mred0((dl * I2 - Xs + Ys) * (dl * I2 + Xs - Ys) - (dl ** 2 + t) * I2))
check('(X - Y)[Y, X] = t (X + Y)', mred0((Xs - Ys) * comm - t * (Xs + Ys)))
Es = (dl * I2 + Xs - Ys) * Ds - comm
check('(delta I - X + Y) E = (delta^2 + t) D - delta [Y, X] + t (X + Y), with E = (delta I + X - Y) D - [Y, X]',
      mred0((dl * I2 - Xs + Ys) * Es - ((dl ** 2 + t) * Ds - dl * comm + t * (Xs + Ys))))
tau = sp.expand((Xs * (Ys + Ds)).trace())
check('tr(X (delta I - X + Y) E) = (delta^2 + t) tr(X psi1(Y)) - delta^2 t, with psi1(Y) = Y + D',
      red0((Xs * (dl * I2 - Xs + Ys) * Es).trace() - ((dl ** 2 + t) * tau - dl ** 2 * t)))
say('  So E = 0 gives (delta^2 + t) tau = delta^2 t, tau = tr(X psi1(Y)).')
stamp()

# ------------------------------------------------------------------------------------------------ Section 3
say('Section 3. Square-zero 2 x 2 matrices over a field, and the product of two of them.')
mu, nu, p1, p2, q1, q2 = sp.symbols('mu nu p1 p2 q1 q2')
J = sp.Matrix([[0, -1], [1, 0]])
xv = sp.Matrix([p1, p2])
yv = sp.Matrix([q1, q2])
Xp = mu * xv * (J * xv).T
Yp = nu * yv * (J * yv).T
w = sp.expand(p1 * q2 - p2 * q1)
check('mu x (Jx)^T is square-zero with trace zero', mzero(Xp * Xp) and sp.expand(Xp.trace()) == 0)
aa, bb, cz = sp.symbols('aa bb cz')
xb = sp.Matrix([1, -aa / bb])
check('a square-zero [[a, b], [c, -a]] with b not zero (so c = -a^2/b) is b x (Jx)^T, x = (1, -a/b)',
      mzero(bb * xb * (J * xb).T - sp.Matrix([[aa, bb], [-aa ** 2 / bb, -aa]])))
e2 = sp.Matrix([0, 1])
check('and with b = 0 (so a = 0) it is [[0, 0], [c, 0]] = -c e2 (J e2)^T',
      mzero(-cz * e2 * (J * e2).T - sp.Matrix([[0, 0], [cz, 0]])))
check('XY = mu nu w x (Jy)^T, w = det(x, y)', mzero(Xp * Yp - mu * nu * w * xv * (J * yv).T))
check('YX = -mu nu w y (Jx)^T', mzero(Yp * Xp + mu * nu * w * yv * (J * xv).T))
check('t = tr(XY) = -mu nu w^2', sp.expand((Xp * Yp).trace() + mu * nu * w ** 2) == 0)
check('[X, Y] x = t x', mzero((Xp * Yp - Yp * Xp) * xv - sp.expand((Xp * Yp).trace()) * xv))
say('  So t = 0 gives mu nu w = 0 and XY = YX = 0; and XY = YX with X not zero gives t = 0.')
stamp()

# ------------------------------------------------------------------------------------------------ Section 4
say('Section 4. The factorization step and the line s2 = 0.')
flQ = sp.factor_list(s2 - s1)
check('s2 - s1 is irreducible over Q (and, being primitive, over Z)', len(flQ[1]) == 1 and flQ[1][0][1] == 1)
PZ = sp.Poly(s2 - s1, s2, s1)
P2 = sp.Poly(s2 - s1, s2, s1, modulus=2)
check('s2 - s1 is monic of degree 1 in s2 over Z[s1] and over F_2[s1], so R/(s2 - s1) is Z[s1] or F_2[s1], '
      'a domain, and s2 - s1 is prime in R',
      PZ.degree(s2) == 1 and P2.degree(s2) == 1 and PZ.coeff_monomial(s2) == 1 and P2.coeff_monomial(s2) == 1)
solsZ = [(m, e) for m in range(13) for e in (1, -1) if sp.expand(e * (-s1) ** m - s1 ** 2) == 0]
check('eps (-s1)^m - s1^2 = 0 identically (eps = 1 or -1, m = 0 to 12) only for (m, eps) in ' + str(solsZ),
      solsZ == [(2, 1)])
sols2 = [m for m in range(13) if sp.Poly((-s1) ** m - s1 ** 2, s1, modulus=2).is_zero]
check('modulo 2 (eps = 1) only for m in ' + str(sols2), sols2 == [2])
stamp()

# ------------------------------------------------------------------------------------------------ Section 5
say('Section 5. Controls: the pair of M\', Example 13.1.19, and a solution of L that fails E.')
A = sp.Matrix([[1, 0], [1, 1]])
N = sp.Matrix([[0, 1], [0, 1]])
K = A * N * A ** -2
L = N * A ** -1
check('K = A N A^-2 = [[-2, 1], [-4, 2]] and L = N A^-1 = [[-1, 1], [-1, 1]], both square-zero',
      K == sp.Matrix([[-2, 1], [-4, 2]]) and L == sp.Matrix([[-1, 1], [-1, 1]]) and mzero(K * K) and mzero(L * L))
Z0 = sp.zeros(2)
dd = s2 - s1
check('(X, Y) = (K, L) satisfies L with D = 0 and fails E, since [L, K] is not zero',
      not mzero((dd * I2 + K - L) * Z0 - (L * K - K * L)))
tKL = (K * L).trace()
tauKL = (K * (L + Z0)).trace()
gap = sp.expand((dd ** 2 + tKL) * tauKL - dd ** 2 * tKL)
check('for it t = tau = -1 and (delta^2 + t) tau - delta^2 t = ' + str(gap), tKL == -1 and tauKL == -1 and gap == 1)
N0 = sp.Matrix([[0, 1], [0, 0]])
check('Example 13.1.19, X = Y = N0: D = 0, E holds, t = 0',
      mzero((dd * I2 + N0 - N0) * Z0 - (N0 * N0 - N0 * N0)) and (N0 * N0).trace() == 0)
G0 = s1 * s2 * N0


def psi1m(M):
    return M.subs(s1, s1 ** 2)


def psi2m(M):
    return M.subs(s2, s2 ** 2)


XG = (psi1m(G0) - G0).applyfunc(sp.expand)
YG = (psi2m(G0) - G0).applyfunc(sp.expand)
DG = (psi2m(XG) - XG).applyfunc(sp.expand)
check('G = s1 s2 N0: (psi1 - 1) G and (psi2 - 1) G are square-zero and satisfy L',
      mzero(XG * XG) and mzero(YG * YG) and mzero(DG - (psi1m(YG) - YG)))
EG = (dd * I2 + XG - YG) * DG - (YG * XG - XG * YG)
check('and fail E: the constant term is delta D, not zero', mzero(EG - dd * DG) and not mzero(EG))
stamp()

# ------------------------------------------------------------------------------------------------ Section 6
say('Section 6. Exhaustive boxes over F_2 (polynomials as bit masks) and over Z (polynomials as dictionaries).')
W = 16                      # exponent (i, j) of s1^i s2^j sits at bit i*W + j; all products here have j < W
ODD = 0
for i in range(W):
    for j in range(W):
        if i % 2 or j % 2:
            ODD |= 1 << (i * W + j)


def bit(i, j):
    return 1 << (i * W + j)


def cmul(a, b):
    r = 0
    while b:
        low = b & -b
        r ^= a * low
        b ^= low
    return r


def exps(a):
    while a:
        low = a & -a
        yield divmod(low.bit_length() - 1, W)
        a ^= low


def f_sub(a, q1_, q2_):
    r = 0
    for i, j in exps(a):
        r ^= bit(q1_ * i, q2_ * j)
    return r


def f_sqrt(a):
    r = 0
    for i, j in exps(a):
        r |= bit(i // 2, j // 2)
    return r


def fmm(P, Q):
    a, b, c, d = P
    e, f, g, h = Q
    return (cmul(a, e) ^ cmul(b, g), cmul(a, f) ^ cmul(b, h), cmul(c, e) ^ cmul(d, g), cmul(c, f) ^ cmul(d, h))


def fadd(P, Q):
    return tuple(p ^ q for p, q in zip(P, Q))


def fmap(f, P):
    return tuple(f(p) for p in P)


def fzero(P):
    return not any(P)


DELTA2 = bit(0, 1) ^ bit(1, 0)          # s2 - s1 = s2 + s1 over F_2


def f_E(Xm, Ym, Dm):
    Mm = fadd((DELTA2, 0, 0, DELTA2), fadd(Xm, Ym))
    return fadd(fmm(Mm, Dm), fadd(fmm(Ym, Xm), fmm(Xm, Ym)))


def f_free_s2(P):
    return all(j == 0 for p in P for i, j in exps(p))


def f_free_s1(P):
    return all(i == 0 for p in P for i, j in exps(p))


def f_proportional(P, Q):
    return all(cmul(P[i], Q[j]) == cmul(P[j], Q[i]) for i in range(4) for j in range(4))


# Box 1: all square-zero matrices with entries of degree at most 2 in s1 and in s2, no parametrization.
mons = [bit(i, j) for i in range(3) for j in range(3)]
polys = []
for mask in range(1 << 9):
    pp = 0
    for k in range(9):
        if mask >> k & 1:
            pp |= mons[k]
    polys.append(pp)
SQ = []
for b_ in polys:
    for c_ in polys:
        pr = cmul(b_, c_)
        if pr & ODD == 0:
            a_ = f_sqrt(pr)
            SQ.append((a_, b_, c_, a_))
check('box 1a: %d square-zero matrices [[a, b], [c, a]] with a^2 = bc, entries of degree at most 2 in s1 and s2'
      % len(SQ), all(fzero(fmm(P, P)) for P in SQ) and len(set(SQ)) == len(SQ))
def box_direct(SQX, SQY, qq, label):
    gx = defaultdict(list)
    gy = defaultdict(list)
    for P in SQX:
        gx[fadd(fmap(lambda p: f_sub(p, 1, qq), P), P)].append(P)      # psi2(X) - X
    for P in SQY:
        gy[fadd(fmap(lambda p: f_sub(p, qq, 1), P), P)].append(P)      # psi1(Y) - Y
    nL = nLD = 0
    good = []
    for key in gx:
        if key not in gy:
            continue
        for Xm in gx[key]:
            for Ym in gy[key]:
                nL += 1
                if not fzero(key):
                    nLD += 1
                if fzero(f_E(Xm, Ym, key)):
                    good.append((Xm, Ym, key))
    pred = [(Xm, Ym) for Xm in SQX if f_free_s2(Xm) for Ym in SQY if f_free_s1(Ym)
            if fzero(fmm(Xm, Ym)) and fzero(fmm(Ym, Xm))]
    say('  %s, s_j -> s_j^%d: %d pairs satisfy L, %d of them with D not zero; %d satisfy L and E'
        % (label, qq, nL, nLD, len(good)))
    check('%s, s_j -> s_j^%d: pairs satisfying L with D not zero exist (%d), and none satisfies E'
          % (label, qq, nLD), nLD > 0 and all(fzero(key) for _, _, key in good))
    check('%s, s_j -> s_j^%d: the commuting pairs are exactly those with X free of s2, Y free of s1 and '
          'XY = YX = 0 (%d pairs)' % (label, qq, len(pred)), sorted((Xm, Ym) for Xm, Ym, _ in good) == sorted(pred))
    both = [(Xm, Ym) for Xm, Ym in pred if not fzero(Xm) and not fzero(Ym)]
    check('%s, s_j -> s_j^%d: the %d commuting pairs with both residues non-zero are proportional'
          % (label, qq, len(both)), all(f_proportional(Xm, Ym) for Xm, Ym in both))


def square_zero_box(dmax1, dmax2):
    ms = [bit(i, j) for i in range(dmax1 + 1) for j in range(dmax2 + 1)]
    out = []
    pl = []
    for mask in range(1 << len(ms)):
        pp = 0
        for k in range(len(ms)):
            if mask >> k & 1:
                pp |= ms[k]
        pl.append(pp)
    for b_ in pl:
        for c_ in pl:
            pr = cmul(b_, c_)
            if pr & ODD == 0:
                a_ = f_sqrt(pr)
                out.append((a_, b_, c_, a_))
    return out


box_direct(SQ, SQ, 2, 'box 1a')
SQ31 = square_zero_box(3, 1)
SQ13 = square_zero_box(1, 3)
check('box 1b: %d and %d square-zero matrices with entries of degree at most (3, 1) and (1, 3) in (s1, s2)'
      % (len(SQ31), len(SQ13)), all(fzero(fmm(P, P)) for P in SQ31 + SQ13) and len(SQ31) == len(SQ13))
for qq in (2, 3):
    box_direct(SQ31, SQ13, qq, 'box 1b')
stamp()

# Box 2: F_2, the parametrization R1 = (psi1 - 1) G + P1(s1), R2 = (psi2 - 1) G + P2(s2).
P1s = [P for P in SQ if f_free_s2(P)]
P2s = [P for P in SQ if f_free_s1(P)]
gpolys = []
gm = [bit(1, 1), bit(2, 1), bit(1, 2)]
for mask in range(8):
    pp = 0
    for k in range(3):
        if mask >> k & 1:
            pp |= gm[k]
    gpolys.append(pp)
for qq in (2, 3):
    nG = nTr = nTested = 0
    bad = []
    goodG0 = []
    for g1 in gpolys:
        for g4 in gpolys:
            trX0 = f_sub(g1 ^ g4, qq, 1) ^ g1 ^ g4
            trY0 = f_sub(g1 ^ g4, 1, qq) ^ g1 ^ g4
            for g2 in gpolys:
                for g3 in gpolys:
                    nG += 1
                    if trX0 or trY0:
                        continue      # tr P_j = 0, so tr R1 = tr X0 and tr R2 = tr Y0 must vanish
                    nTr += 1
                    Gm = (g1, g2, g3, g4)
                    X0 = fadd(fmap(lambda p: f_sub(p, qq, 1), Gm), Gm)
                    Y0 = fadd(fmap(lambda p: f_sub(p, 1, qq), Gm), Gm)
                    Dm = fadd(fmap(lambda p: f_sub(p, 1, qq), X0), X0)
                    S1 = [fadd(X0, P) for P in P1s]
                    S1 = [Xm for Xm in S1 if cmul(Xm[0], Xm[3]) == cmul(Xm[1], Xm[2])]
                    S2 = [fadd(Y0, P) for P in P2s]
                    S2 = [Ym for Ym in S2 if cmul(Ym[0], Ym[3]) == cmul(Ym[1], Ym[2])]
                    for Xm in S1:
                        for Ym in S2:
                            nTested += 1
                            if fadd(fmap(lambda p: f_sub(p, qq, 1), Ym), Ym) != Dm:
                                bad.append(('L fails', Gm))
                            if fzero(f_E(Xm, Ym, Dm)):
                                if any(Gm):
                                    bad.append(Gm)
                                else:
                                    goodG0.append((Xm, Ym))
    predG0 = [(P, Q) for P in P1s for Q in P2s if fzero(fmm(P, Q)) and fzero(fmm(Q, P))]
    say('  box 2, s_j -> s_j^%d: %d matrices G, %d with tr R1 = tr R2 = 0, %d square-zero pairs (R1, R2) tested'
        % (qq, nG, nTr, nTested))
    check('box 2, s_j -> s_j^%d: the traceless condition leaves exactly the 512 matrices G with g1 = g4' % qq,
          nTr == 512)
    check('box 2, s_j -> s_j^%d: every tested pair satisfies L, and no commuting pair has G not zero' % qq, not bad)
    check('box 2, s_j -> s_j^%d: at G = 0 the commuting pairs are exactly those with P1 P2 = P2 P1 = 0 (%d)'
          % (qq, len(predG0)), sorted(goodG0) == sorted(predG0))
    check('box 2, s_j -> s_j^%d: square-zero pairs with G not zero were tested (%d)'
          % (qq, nTested - len(P1s) * len(P2s)), nTested > len(P1s) * len(P2s))
stamp()


# Box 3: Z, the same parametrization, coefficients in {-1, 0, 1}.
def zadd(p, q):
    r = dict(p)
    for k_, c_ in q.items():
        r[k_] = r.get(k_, 0) + c_
        if r[k_] == 0:
            del r[k_]
    return r


def zneg(p):
    return {k_: -c_ for k_, c_ in p.items()}


def zmul(p, q):
    r = {}
    for (i1, j1), e1 in p.items():
        for (i2, j2), e2 in q.items():
            k_ = (i1 + i2, j1 + j2)
            r[k_] = r.get(k_, 0) + e1 * e2
    return {k_: c_ for k_, c_ in r.items() if c_}


def zsubst(p, q1_, q2_):
    return {(q1_ * i, q2_ * j): c_ for (i, j), c_ in p.items()}


def zmm(P, Q):
    a, b, c, d = P
    e, f, g, h = Q
    return (zadd(zmul(a, e), zmul(b, g)), zadd(zmul(a, f), zmul(b, h)),
            zadd(zmul(c, e), zmul(d, g)), zadd(zmul(c, f), zmul(d, h)))


def zmadd(P, Q):
    return tuple(zadd(p, q) for p, q in zip(P, Q))


def zmneg(P):
    return tuple(zneg(p) for p in P)


def zzero(P):
    return not any(P)


def zkey(P):
    return tuple(tuple(sorted(p.items())) for p in P)


ZDELTA = {(0, 1): 1, (1, 0): -1}


def z_E(Xm, Ym, Dm):
    Mm = zmadd(zmadd((ZDELTA, {}, {}, ZDELTA), Xm), zmneg(Ym))
    return zmadd(zmm(Mm, Dm), zmneg(zmadd(zmm(Ym, Xm), zmneg(zmm(Xm, Ym)))))


def z_det_zero(P):
    return zadd(zmul(P[0], P[3]), zneg(zmul(P[1], P[2]))) == {}


def z_proportional(P, Q):
    return all(zmul(P[i], Q[j]) == zmul(P[j], Q[i]) for i in range(4) for j in range(4))


lin = []
for al in (-1, 0, 1):
    for be in (-1, 0, 1):
        lin.append((al, be))


def zpoly1(al, be, var):
    p = {}
    if al:
        p[(0, 0)] = al
    if be:
        p[(1, 0) if var == 1 else (0, 1)] = be
    return p


def zsqz(var):
    out = []
    for al, be in lin:
        a_ = zpoly1(al, be, var)
        for al2, be2 in lin:
            b_ = zpoly1(al2, be2, var)
            for al3, be3 in lin:
                c_ = zpoly1(al3, be3, var)
                Pm = (a_, b_, c_, zneg(a_))
                if z_det_zero(Pm):
                    out.append(Pm)
    return out


ZP1 = zsqz(1)
ZP2 = zsqz(2)
check('box 3: %d square-zero P with entries of degree at most 1 and coefficients in {-1, 0, 1}, in each variable'
      % len(ZP1), len(ZP1) == len(ZP2) and all(zzero(zmm(P, P)) for P in ZP1 + ZP2))
zg = []
for al in (-1, 0, 1):
    for be in (-1, 0, 1):
        for ga in (-1, 0, 1):
            p = {}
            if al:
                p[(1, 1)] = al
            if be:
                p[(2, 1)] = be
            if ga:
                p[(1, 2)] = ga
            zg.append(p)
nG = nTr = nTested = 0
bad = []
goodG0 = []
for g1 in zg:
    for g4 in zg:
        trG = zadd(g1, g4)
        trX0 = zadd(zsubst(trG, 2, 1), zneg(trG))
        trY0 = zadd(zsubst(trG, 1, 2), zneg(trG))
        for g2 in zg:
            for g3 in zg:
                nG += 1
                if trX0 or trY0:
                    continue
                nTr += 1
                Gm = (g1, g2, g3, g4)
                X0 = zmadd(tuple(zsubst(p, 2, 1) for p in Gm), zmneg(Gm))
                Y0 = zmadd(tuple(zsubst(p, 1, 2) for p in Gm), zmneg(Gm))
                Dm = zmadd(tuple(zsubst(p, 1, 2) for p in X0), zmneg(X0))
                S1 = [Xm for Xm in (zmadd(X0, P) for P in ZP1) if z_det_zero(Xm)]
                S2 = [Ym for Ym in (zmadd(Y0, P) for P in ZP2) if z_det_zero(Ym)]
                for Xm in S1:
                    for Ym in S2:
                        nTested += 1
                        Lx = zmadd(tuple(zsubst(p, 1, 2) for p in Xm), zmneg(Xm))
                        Ly = zmadd(tuple(zsubst(p, 2, 1) for p in Ym), zmneg(Ym))
                        if zkey(Lx) != zkey(Dm) or zkey(Ly) != zkey(Dm):
                            bad.append(('L fails', zkey(Gm)))
                        if zzero(z_E(Xm, Ym, Dm)):
                            if any(Gm):
                                bad.append(zkey(Gm))
                            else:
                                goodG0.append((zkey(Xm), zkey(Ym)))
predG0 = [(zkey(P), zkey(Q)) for P in ZP1 for Q in ZP2 if zzero(zmm(P, Q)) and zzero(zmm(Q, P))]
say('  box 3: %d matrices G, %d with tr R1 = tr R2 = 0, %d square-zero pairs (R1, R2) tested'
    % (nG, nTr, nTested))
check('box 3: the traceless condition leaves exactly the 19683 matrices G with g4 = -g1', nTr == 19683)
check('box 3: every tested pair satisfies L, and no commuting pair has G not zero', not bad)
check('box 3: at G = 0 the commuting pairs are exactly those with P1 P2 = P2 P1 = 0 (%d)' % len(predG0),
      sorted(goodG0) == sorted(predG0))
check('box 3: square-zero pairs with G not zero were tested (%d)' % (nTested - len(ZP1) * len(ZP2)),
      nTested > len(ZP1) * len(ZP2))
zboth = [(P, Q) for P in ZP1 for Q in ZP2 if zzero(zmm(P, Q)) and zzero(zmm(Q, P)) and not zzero(P)
         and not zzero(Q)]
check('box 3: the %d commuting pairs at G = 0 with both residues non-zero are proportional' % len(zboth),
      all(z_proportional(P, Q) for P, Q in zboth))
stamp()

# ------------------------------------------------------------------------------------------------ Section 7
say('Section 7. M\' and M are not of the form I + R1 u + R2 v.')
Mp = (I2 + L * v) * (I2 + K * u)
Z7 = clear(Mp - I2, T, s1, s2)
check('(T - s1)(T - s2)(M\' - I) = K (T - s2) + L (T - s1) + LK', mzero(Z7 - (K * (T - s2) + L * (T - s1) + L * K)))
Zd = Z7.subs({T: s, s1: s, s2: s}).applyfunc(sp.expand)
check('restricted to T = s1 = s2 it is LK = N A^-2 = [[-2, 1], [-2, 1]], of trace -1',
      Zd == L * K and L * K == sp.Matrix([[-2, 1], [-2, 1]]) and (L * K).trace() == -1 and L * K == N * A ** -2)
R1g, R2g = generic('r'), generic('q')
Zg = clear(R1g * u + R2g * v, T, s1, s2)
check('for I + R1 u + R2 v the same restriction is zero', mzero(Zg.subs({T: s, s1: s, s2: s})))
Mm2 = (I2 + N * A * v) * (I2 + A * N * u)
Zm = clear(Mm2 - I2, T, s1, s2).subs({T: s, s1: s, s2: s}).applyfunc(sp.expand)
check('modulo 2, for M = (I + NA v)(I + AN u), it is N A^2 N = [[0, 3], [0, 3]], [[0, 1], [0, 1]] modulo 2, trace 1',
      Zm == N * A ** 2 * N and Zm == sp.Matrix([[0, 3], [0, 3]]) and Zm.trace() % 2 == 1)
stamp()

# ------------------------------------------------------------------------------------------------ Section 8
say('Section 8. The LMFDB record 12.0.1157018619904.1 is the field of Proposition 13.1.12(a).')
phi28 = sp.cyclotomic_poly(28, x)
check('Phi_28 = x^12 - x^10 + x^8 - x^6 + x^4 - x^2 + 1, the defining polynomial the record gives',
      sp.expand(phi28 - (x ** 12 - x ** 10 + x ** 8 - x ** 6 + x ** 4 - x ** 2 + 1)) == 0)
check('Phi_28 has no real root, so the signature is (0, 6)', sp.Poly(phi28, x).count_roots() == 0)
disc28 = sp.discriminant(phi28, x)
check('disc(Phi_28) = 2^12 7^10 = 1157018619904, the discriminant in the label', disc28 == 2 ** 12 * 7 ** 10 == 1157018619904)
stamp()

say()
say('FAILURES: %d' % FAILURES)
say('CHECKS: %d' % CHECKS)
sys.exit(1 if FAILURES else 0)
