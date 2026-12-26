#!/usr/bin/env python3
"""
Commuting partial twists on O^2 bounded by 2 alpha at their legs: Lemma 13.1.22, Theorem 13.1.23,
Proposition 13.1.24 and Corollary 13.1.25 (25 December 2026).

The question: whether Theorem 13.1.20 extends to families bounded by 2 alpha at a leg, where the datum's two-step
at P+ and P- sits, so that the exclusion of the one-module form covers the datum itself. Proposition 13.1.24 and
Corollary 13.1.25 settle the cases they state; the general case is the second of the open items after Remark
13.1.26 in subsection 13.1, with its route.

Two drafts were run before this program. The first (Sections 1 to 11) passed: 82 checks, none failed, 35 s; with
--search 88 checks, none failed, 152 s. The second added a check of the leading coefficient and the reduction
modulo 2 of the commutator in Section 9, and Section 12; the program is the second draft, with its docstring and
some printed labels reworded. Run it with plain python3 (python3 -I hides the user site-packages that hold sympy),
under nice -n 10. Each section runs inside a guard: an error stops that section only, is printed with its
traceback, and makes the exit status 1. The option --search adds the searches over F_2 of Sections 11 and 12
(about three minutes more; run it in the background).

Builds on: section_13_1_commuting_partial_twists_bounded_by_alpha_have_separated_legs.py (Theorem 13.1.20: the system L and E of its Step 2, the trace identity of its Step 3);
Propositions 13.1.16 and 13.1.18, Theorem 13.1.20 and Corollary 13.1.21; four earlier programs of 25 December,
whose F_2 helpers are copied here unchanged apart from their names.

Setting. R = Z[s1, s2] or F_2[s1, s2]; psi1 sends s1 to s1^2 and psi2 sends s2 to s2^2, both fixing T;
u = 1/(T - s1), v = 1/(T - s2), delta = s2 - s1. Partial twists bounded by 2 alpha: A1 = I + X u + X' u^2 and
A2 = I + Y v + Y' v^2, of determinant 1, commuting when A1 psi1(A2) = A2 psi2(A1). X~ = psi2(X), X~' = psi2(X'),
Y~ = psi1(Y), Y~' = psi1(Y'); D = X~ - X, D1' = X~' - X', D2' = Y~' - Y'; P = X Y~ - Y X~, Q = X Y~' - Y' X~,
R = X' Y~ - Y X~', S = X' Y~' - Y' X~'. The system: L: X~ - X = Y~ - Y; E1: P + delta D = D1' - D2';
E2: Q + R = -delta (D1' + D2'); E3: S = delta^2 D1' + delta R.

Checks, all exact; the expected outcome is in brackets.
 Section 1. The commutation is the system L, E1, E2, E3: its partial-fraction coefficients, cleared of
   denominators, and their four relations to L, E1, E2, E3; the expansion of det(I + X w + X' w^2).
 Section 2. The identities in the proof of Lemma 13.1.22: AB = BA is three equations; in characteristic 0, the
   trace of a product of square-zero matrices, kappa^2 and gamma^2 in the ideal of the case [C, Y0] = 0, and the
   identities of the case [C, Y0] != 0; in characteristic 2, the commutator formula, the off-diagonal equations and
   the identities of the case kappa != 0, modulo 2.
 Section 3. Lemma 13.1.22 on finite boxes [every solution is A = I, B = I or common N, and all three occur]: over
   F_2, every twist with entries of degree at most 3 in s against every constant B, for w = 0 and 1; over Q, every
   twist with entries c0 + c1 s, |c0|, |c1| <= 1, against every constant B with Y0 and C11, C12, C21 in [-2, 2],
   for w = -1, 0, 1, 2.
 Section 4. Theorem 13.1.23 over F_2, every pair of separated twists with entries of degree at most 2 [436 twists
   per leg; a pair commutes exactly when one twist is I or all four matrices are multiples of one of the three
   non-zero square-zero matrices; 12,778 commuting pairs, 871 with one twist I, as in an earlier run;
   relative position at most 2 alpha on the diagonal for every commuting pair].
 Section 5. The line lemma, Proposition 13.1.24(b): the identities of the characteristic-0 proof, x^5 in the ideal
   of x(p - s), ps, p + s - x^2 and x^4 not in it; over F_2, every c of degree at most 2 and every twist of degree at
   most 2, on s2 = 0 and on s2 = 1 [no solution has G != 0].
 Section 6. The order-k equations along s2 = 0: in case (T1) for k = 1, 2, 3 (Proposition 13.1.24(e)), and in case
   (T2) at k = 1, the elimination of X'^1 to the equations (*) and (**).
 Section 7. The case X = Y = 0, Proposition 13.1.24(f): E3 is the equation of Step 2 of Theorem 13.1.20 with
   -delta^2 in place of delta, and the trace identity of its Step 3 holds for every value of that parameter.
 Section 8. A first-order solution with D != 0 (the second open item after Remark 13.1.26): L, E1, E2, E3 and
   the determinant conditions modulo s2^2, over Z for every constant traceless eta and every beta; D not zero modulo
   s2^2, over Q and modulo 2; the Frobenius-twisted conjugation behind it.
 Section 9. The family with the residue two-step at each leg, Corollary 13.1.25: N^2 = N, t^2 M1(t)^2 and
   t^4 M1(t)^4 at t = 0, N A^-4 = [[-4, 1], [-4, 1]]; Phi_2' = X2 X1 with each factor equal to I at infinity and of
   relative position exactly 2 alpha at its leg; exactly 4 alpha at every point of the diagonal, over Z and modulo 2;
   the commutator X1 X2 - X2 X1: cleared of denominators, of degree 2 in T with leading coefficient
   [[40, -16], [80, -40]], and congruent to (s1 + s2) A modulo 2.
 Section 10. The arithmetic of the top-order lemma, for the route of the second open item after Remark 13.1.26.
 Section 11. Searches over F_2 with no parametrization. By default box (1, 0) [82 twists, 232 commuting pairs, all
   separated, relative position at most 2 alpha at (0, 0) and at (1, 1)]. With --search, box (1, 1) [1,190 twists,
   838 commuting pairs, all separated, diagonal pole orders 0, 1, 2 for 46, 144, 648 pairs] and the search with
   D != 0 allowed, X' in bidegree (2, 1) [2,097,152 pairs, 12,576 commuting, all separated, one pair skipped for a
   null space of dimension 21].
 Section 12. The first-order solution of Section 8 within pairs of degree at most 2 in s2: L forces X = f N0 +
   s2 (y - psi1(y)) and Y = (s2 - s2^2) y + s2^2 c; then X has (2, 1) entry 0 and tr(X X') = x2 r + x1 (2p - x1^2)
   whenever tr X' = -det X; modulo 2 with e3 = 1, x1 = s2 (s1 + s1^2) and x2 = s1^2 (1 + s1)(1 + s2 + s1 s2), and
   x2 does not divide x1^3 [so no X' makes the first twist a twist bounded by 2 alpha, over F_2, or over Z for e3
   odd]. With --search, two families over F_2 of pairs of degree at most 2 in s2 satisfying L, with X' in bidegree
   (8, 2) and Y' in (4, 4): family (i), X0 = (s1^2 + s1^3) N0 with every y of degree at most 2 and every c [4,096
   pairs; 2,816 fail the four lines, 1,264 inconsistent linear systems, 16 null spaces above 18, each with X a
   non-zero multiple of N0 and Y a multiple of N0; no commuting pair]; family (ii), y of Section 8 with e3 = 1 and
   every X0 of degree at most 3, every c [131,072 pairs; 122,368 fail the four lines, 8,684 inconsistent, 20
   consistent, none with a commuting solution].

The counts in brackets are sizes of search spaces and of solution sets, compared with earlier runs; they are
noted, not read.

READING, open (may or may not be physics in terms of our current understanding): none is made here; the program
pins the algebra of Lemma 13.1.22 to Corollary 13.1.25 and the boundary of the open case.
"""
import sys
import time
import itertools
import traceback
import sympy as sp

START = time.time()
FAILURES = 0
CHECKS = 0
ERRORS = 0
SEARCH = '--search' in sys.argv[1:]


def check(label, ok):
    global FAILURES, CHECKS
    CHECKS += 1
    ok = bool(ok)
    if not ok:
        FAILURES += 1
    print(('  ok    ' if ok else '  FAIL  ') + label, flush=True)


def say(text=''):
    print(text, flush=True)


def stamp():
    say('  (%.1f s)' % (time.time() - START))


def guarded(section):
    global ERRORS
    try:
        section()
    except Exception:
        ERRORS += 1
        say('  ERROR  the section stopped here; traceback:')
        say(traceback.format_exc())
    stamp()


# ------------------------------------------------------------------------------------------ exact symbolic tools
T, s1, s2 = sp.symbols('T s1 s2')
I2 = sp.eye(2)
Z2 = sp.zeros(2, 2)
N0 = sp.Matrix([[0, 1], [0, 0]])
J = sp.Matrix([[0, -1], [1, 0]])


def gen(name):
    e = sp.symbols(name + '_1:5')
    return sp.Matrix([[e[0], e[1]], [e[2], e[3]]])


def comm(A, B):
    return A * B - B * A


def off(K):
    return sp.Matrix([[0, K[0, 1]], [K[1, 0], 0]])


def mzero(M):
    return all(sp.expand(e) == 0 for e in M)


def canc(M):
    return M.applyfunc(sp.cancel)


def polynomial_entries(M):
    return all(sp.fraction(sp.cancel(e))[1] == 1 for e in M)


def zero_mod2(e):
    e = sp.expand(e)
    if e == 0:
        return True
    syms = sorted(e.free_symbols, key=str)
    if not syms:
        return int(e) % 2 == 0
    return all(int(c) % 2 == 0 for c in sp.Poly(e, *syms).coeffs())


def mzero_mod2(M):
    return all(zero_mod2(e) for e in M)


def coeff_s2(M, j):
    return M.applyfunc(lambda e: sp.expand(e).coeff(s2, j))


def system(X, Xp, Y, Yp, Xt, Xpt, Yt, Ypt):
    """The differences of the two sides of L, E1, E2, E3, with delta = s2 - s1 and D = X~ - X."""
    dl = s2 - s1
    P = X * Yt - Y * Xt
    Q = X * Ypt - Yp * Xt
    R = Xp * Yt - Y * Xpt
    S = Xp * Ypt - Yp * Xpt
    D = Xt - X
    D1 = Xpt - Xp
    D2 = Ypt - Yp
    EL = (Xt - X) - (Yt - Y)
    E1 = P + dl * D - D1 + D2
    E2 = Q + R + dl * (D1 + D2)
    E3 = S - dl ** 2 * D1 - dl * R
    return EL, E1, E2, E3


# ---------------------------------------------- F_2 tools (copied from an earlier program, renamed)
# A polynomial over F_2 in s1, s2 is an integer whose bit i * W + j is the coefficient of s1^i s2^j.
W = 32


def bit(i, j):
    return 1 << (i * W + j)


def clmul(a, b):
    r = 0
    while b:
        lb = b & -b
        r ^= a * lb
        b ^= lb
    return r


def bits(a):
    out = []
    while a:
        lb = a & -a
        k = lb.bit_length() - 1
        out.append(divmod(k, W))
        a ^= lb
    return out


def psi1(a):
    r = 0
    for i, j in bits(a):
        r ^= bit(2 * i, j)
    return r


def psi2(a):
    r = 0
    for i, j in bits(a):
        r ^= bit(i, 2 * j)
    return r


def fmm(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return (clmul(a, e) ^ clmul(b, g), clmul(a, f) ^ clmul(b, h),
            clmul(c, e) ^ clmul(d, g), clmul(c, f) ^ clmul(d, h))


def fadd(A, B):
    return tuple(x ^ y for x, y in zip(A, B))


def fsc(s, A):
    return tuple(clmul(s, x) for x in A)


def fpsi(f, A):
    return tuple(f(x) for x in A)


FZERO = (0, 0, 0, 0)
FDL = bit(0, 1) ^ bit(1, 0)          # delta = s2 + s1 over F_2
FS1 = bit(1, 0)
SQZ = [(0, 1, 0, 0), (0, 0, 1, 0), (1, 1, 1, 1)]   # the non-zero square-zero 2 x 2 matrices over F_2


def fcm(A, B):
    return fadd(fmm(A, B), fmm(B, A))


def fdet(M):
    return clmul(M[0], M[3]) ^ clmul(M[1], M[2])


def ftr(M):
    return M[0] ^ M[3]


def box(d1, d2):
    mons = [bit(i, j) for i in range(d1 + 1) for j in range(d2 + 1)]
    out = []
    for k in range(1 << len(mons)):
        v = 0
        for t in range(len(mons)):
            if k >> t & 1:
                v ^= mons[t]
        out.append(v)
    return out


def twists(B):
    """All (X, X') with entries in B and det(I + X w + X' w^2) = 1 over F_2."""
    res = []
    for a in B:
        for b in B:
            for c in B:
                det = clmul(a, a) ^ clmul(b, c)
                adet = clmul(a, det)
                for q in B:
                    cq = clmul(c, q)
                    for r in B:
                        if clmul(b, r) ^ cq ^ adet:
                            continue
                        qr = clmul(q, r)
                        for p in B:
                            if clmul(p, p) ^ clmul(p, det) ^ qr:
                                continue
                            res.append(((a, b, c, a), (p, q, r, p ^ det)))
    return res


def commute(A1, A2):
    """L, E1, E2, E3 over F_2."""
    X, Xp = A1
    Y, Yp = A2
    Xt, Xpt = fpsi(psi2, X), fpsi(psi2, Xp)
    Yt, Ypt = fpsi(psi1, Y), fpsi(psi1, Yp)
    D = fadd(Xt, X)
    if D != fadd(Yt, Y):
        return False
    D1 = fadd(Xpt, Xp)
    D2 = fadd(Ypt, Yp)
    P = fadd(fmm(X, Yt), fmm(Y, Xt))
    if fadd(fadd(P, fsc(FDL, D)), fadd(D1, D2)) != FZERO:
        return False
    Q = fadd(fmm(X, Ypt), fmm(Yp, Xt))
    R = fadd(fmm(Xp, Yt), fmm(Y, Xpt))
    if fadd(fadd(Q, R), fsc(FDL, fadd(D1, D2))) != FZERO:
        return False
    S = fadd(fmm(Xp, Ypt), fmm(Yp, Xpt))
    if fadd(S, fadd(fsc(clmul(FDL, FDL), D1), fsc(FDL, R))) != FZERO:
        return False
    return True


def swap(f):
    r = 0
    for i, j in bits(f):
        r ^= bit(j, i)
    return r


def fdiag(f):
    """Restriction to s1 = s2 = s, written in the slot of s1."""
    r = 0
    for i, j in bits(f):
        r ^= bit(i + j, 0)
    return r


def ev(f, z):
    """The value at s1 = s2 = z, z in {0, 1}."""
    if z == 0:
        return f & 1
    return bin(f).count('1') & 1


def mult_of(M, N):
    """M = f N for a polynomial f, N one of SQZ."""
    f = None
    for x, n in zip(M, N):
        if n:
            if f is None:
                f = x
            elif f != x:
                return False
        elif x:
            return False
    return True


def involves_s1(A):
    return any(i > 0 for M in A for x in M for (i, j) in bits(x))


def involves_s2(A):
    return any(j > 0 for M in A for x in M for (i, j) in bits(x))


# ----------------------------------------------------- Z[s] tools: a polynomial is the tuple of its coefficients
def pn(f):
    f = list(f)
    while f and f[-1] == 0:
        f.pop()
    return tuple(f)


def pa(f, g):
    n = max(len(f), len(g))
    return pn([(f[i] if i < len(f) else 0) + (g[i] if i < len(g) else 0) for i in range(n)])


def pneg(f):
    return tuple(-x for x in f)


def ps(f, g):
    return pa(f, pneg(g))


def pm(f, g):
    if not f or not g:
        return ()
    r = [0] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        if x:
            for j, y in enumerate(g):
                r[i + j] += x * y
    return pn(r)


def zmm(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return (pa(pm(a, e), pm(b, g)), pa(pm(a, f), pm(b, h)), pa(pm(c, e), pm(d, g)), pa(pm(c, f), pm(d, h)))


def zadd(A, B):
    return tuple(pa(x, y) for x, y in zip(A, B))


def zsc(f, A):
    return tuple(pm(f, x) for x in A)


def zcm(A, B):
    return tuple(ps(x, y) for x, y in zip(zmm(A, B), zmm(B, A)))


ZZERO = ((), (), (), ())


def zconst(M):
    return tuple(pn((x,)) for x in M)


def icm(A, B):
    """Commutator of two integer 2 x 2 matrices."""
    a, b, c, d = A
    e, f, g, h = B
    P = (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)
    Q = (e * a + f * c, e * b + f * d, g * a + h * c, g * b + h * d)
    return tuple(x - y for x, y in zip(P, Q))


def zparallel(M, N):
    """M = f N for a polynomial f over Q, N a constant non-zero integer matrix."""
    for i in range(4):
        if N[i] == 0 and M[i] != ():
            return False
    for i in range(4):
        for j in range(4):
            if ps(pm(M[i], (N[j],)), pm(M[j], (N[i],))) != ():
                return False
    return True


# ------------------------------------------------------------------------------------------------------ Section 1
def section1():
    say('Section 1. The commutation of two partial twists bounded by 2 alpha is the system L, E1, E2, E3.')
    X, Xp, Y, Yp = gen('x'), gen('xp'), gen('y'), gen('yp')
    Xt, Xpt, Yt, Ypt = gen('xt'), gen('xpt'), gen('yt'), gen('ypt')
    dl = s2 - s1
    a = (T - s1) ** 2 * I2 + X * (T - s1) + Xp          # (T - s1)^2 A1
    bt = (T - s2) ** 2 * I2 + Yt * (T - s2) + Ypt       # (T - s2)^2 psi1(A2)
    b = (T - s2) ** 2 * I2 + Y * (T - s2) + Yp          # (T - s2)^2 A2
    at = (T - s1) ** 2 * I2 + Xt * (T - s1) + Xpt       # (T - s1)^2 psi2(A1)
    P = X * Yt - Y * Xt
    Q = X * Ypt - Yp * Xt
    R = Xp * Yt - Y * Xpt
    S = Xp * Ypt - Yp * Xpt
    D1 = Xpt - Xp
    D2 = Ypt - Yp
    ku = dl ** 3 * (X - Xt) - dl ** 2 * P + dl * (Q - R) + 2 * S       # delta^3 c_u
    ku2 = -dl ** 3 * D1 - dl ** 2 * R + dl * S                         # delta^3 c_u2
    kv = dl ** 3 * (Yt - Y) + dl ** 2 * P - dl * (Q - R) - 2 * S       # delta^3 c_v
    kv2 = dl ** 3 * D2 + dl ** 2 * Q + dl * S                          # delta^3 c_v2
    lhs = dl ** 3 * (a * bt - b * at)
    rhs = (ku * (T - s1) * (T - s2) ** 2 + ku2 * (T - s2) ** 2
           + kv * (T - s1) ** 2 * (T - s2) + kv2 * (T - s1) ** 2)
    check("A1 psi1(A2) - A2 psi2(A1) = c_u u + c_u2 u^2 + c_v v + c_v2 v^2 with c_u2 = -D1' - R/delta + S/delta^2, "
          "c_v2 = D2' + Q/delta + S/delta^2, c_v = (Y~ - Y) + P/delta - (Q - R)/delta^2 - 2S/delta^3 and "
          "c_u = (X - X~) - P/delta + (Q - R)/delta^2 + 2S/delta^3 (multiplied by delta^3 (T - s1)^2 (T - s2)^2)",
          mzero(lhs - rhs))
    EL, E1, E2, E3 = system(X, Xp, Y, Yp, Xt, Xpt, Yt, Ypt)
    check('c_u + c_v = -L, with L = (X~ - X) - (Y~ - Y)', mzero(ku + kv + dl ** 3 * EL))
    check('delta^2 c_u2 = E3', mzero(ku2 - dl * E3))
    check('delta^2 c_v2 = delta E2 + E3', mzero(kv2 - dl * (dl * E2 + E3)))
    check('delta^3 c_v = delta^2 E1 - delta^3 L - delta E2 - 2 E3; so the four coefficients vanish exactly when '
          'L, E1, E2, E3 hold, in every characteristic', mzero(kv - (dl ** 2 * E1 - dl ** 3 * EL - dl * E2 - 2 * E3)))
    wv = sp.symbols('wv')
    detA = (I2 + X * wv + Xp * wv ** 2).det()
    form = (1 + X.trace() * wv + (X.det() + Xp.trace()) * wv ** 2
            + (X.trace() * Xp.trace() - (X * Xp).trace()) * wv ** 3 + Xp.det() * wv ** 4)
    check("det(I + X w + X' w^2) = 1 + tr X w + (det X + tr X') w^2 + (tr X tr X' - tr(X X')) w^3 + det X' w^4, so "
          "the twist has determinant 1 exactly when tr X = 0, tr X' = -det X, tr(X X') = 0 and det X' = 0",
          sp.expand(detA - form) == 0)


# ------------------------------------------------------------------------------------------------------ Section 2
def section2():
    say('Section 2. Lemma 13.1.22: the identities of its proof.')
    s, w = sp.symbols('s w')
    X, Xp, Y0, C = gen('lx'), gen('lxp'), gen('ly'), gen('lc')
    a = (T - s) ** 2 * I2 + X * (T - s) + Xp
    b = (T - w) ** 2 * I2 + Y0 * (T - w) + C
    dd = w - s
    sg = s - w
    Eq1 = comm(Y0, X)
    Eq2 = comm(X, C) + comm(Xp, Y0)
    Eq3 = comm(Xp, C + sg * Y0)
    ku2 = dd * Eq3
    kv2 = dd * (dd * Eq2 + Eq3)
    kv = -(dd ** 2 * Eq1 + dd * Eq2 + 2 * Eq3)
    ku = -kv
    lhs = dd ** 3 * (a * b - b * a)
    rhs = ku * (T - s) * (T - w) ** 2 + ku2 * (T - w) ** 2 + kv * (T - s) ** 2 * (T - w) + kv2 * (T - s) ** 2
    check("for A = I + X/(T - s) + X'/(T - s)^2 and B = I + Y0/(T - w) + C/(T - w)^2, AB - BA has the "
          "partial-fraction coefficients c_u2 = Eq3/delta^2, c_v2 = (delta Eq2 + Eq3)/delta^2 and "
          "c_v = -c_u = -(delta^2 Eq1 + delta Eq2 + 2 Eq3)/delta^3, delta = w - s, with Eq1 = [Y0, X], "
          "Eq2 = [X, C] + [X', Y0], Eq3 = [X', C + (s - w) Y0]; so AB = BA exactly when the three vanish",
          mzero(lhs - rhs))

    # characteristic 0
    a0, b0, e0 = sp.symbols('a0 b0 e0')
    Y0g = sp.Matrix([[a0, b0], [e0, -a0]])
    kap = a0 ** 2 + b0 * e0
    check('a traceless 2 x 2 matrix Y0 has Y0^2 = kappa I with kappa = -det Y0',
          mzero(Y0g * Y0g - kap * I2) and sp.expand(Y0g.det() + kap) == 0)
    gam, eta, kk = sp.symbols('gam eta kk')
    Cc = gam * I2 + eta * Y0g
    check('for C = gamma + eta Y0: tr C = 2 gamma, tr(Y0 C) = 2 eta kappa, det C = gamma^2 - eta^2 kappa',
          sp.expand(Cc.trace() - 2 * gam) == 0 and sp.expand((Y0g * Cc).trace() - 2 * eta * kap) == 0
          and sp.expand(Cc.det() - (gam ** 2 - eta ** 2 * kap)) == 0)
    Gb = sp.groebner([2 * gam - kk, eta * kk, gam ** 2 - eta ** 2 * kk], gam, eta, kk, order='lex')
    check('the equations 2 gamma = kappa, eta kappa = 0, gamma^2 = eta^2 kappa put kappa^2 and gamma^2 in their '
          'ideal, so kappa = gamma = 0 over a field of characteristic 0', Gb.contains(kk ** 2) and Gb.contains(gam ** 2))
    xx, al, be_, sgs = sp.symbols('xx al be_ sgs')
    c1, c2, c3 = sp.symbols('c1 c2 c3')
    Cg = sp.Matrix([[c1, c2], [c3, kap - c1]])          # tr C = kappa
    Xg = xx * Y0g
    Xpg = xx * Cg + al * I2 + be_ * Y0g
    check("for X = x Y0 and X' = x C + alpha + beta Y0, the second equation [X, C] + [X', Y0] = 0 holds",
          mzero(comm(Xg, Cg) + comm(Xpg, Y0g)))
    check("and [X', C + sigma Y0] = (x sigma - beta)[C, Y0]",
          mzero(comm(Xpg, Cg + sgs * Y0g) - (xx * sgs - be_) * comm(Cg, Y0g)))
    Xpb = xx * (Cg + sgs * Y0g) + al * I2
    check("for X' = x (C + sigma Y0) + alpha: tr X' = x kappa + 2 alpha, -det X = x^2 kappa and "
          "tr(X X') = x^2 tr(Y0 C) + 2 x^2 sigma kappa",
          sp.expand(Xpb.trace() - (xx * kap + 2 * al)) == 0 and sp.expand(-Xg.det() - xx ** 2 * kap) == 0
          and sp.expand((Xg * Xpb).trace() - (xx ** 2 * (Y0g * Cg).trace() + 2 * xx ** 2 * sgs * kap)) == 0)
    pp1, pp2, qq1, qq2, mu, nu = sp.symbols('pp1 pp2 qq1 qq2 mu nu')
    pv = sp.Matrix([pp1, pp2])
    qv = sp.Matrix([qq1, qq2])
    Sp_ = mu * pv * (J * pv).T
    Sq_ = nu * qv * (J * qv).T
    check('mu p (Jp)^T is square-zero, and tr(mu p (Jp)^T nu q (Jq)^T) = -mu nu det(p, q)^2: square-zero matrices '
          'whose product has trace zero are proportional',
          mzero(Sp_ * Sp_) and sp.expand((Sp_ * Sq_).trace() + mu * nu * (pp1 * qq2 - pp2 * qq1) ** 2) == 0)

    # characteristic 2
    M, Zm = gen('cm'), gen('cz')
    om = M[0, 1] * Zm[1, 0] + M[1, 0] * Zm[0, 1]
    check('modulo 2, [M, Z] = omega(M, Z) I + tr(M) Z_off + tr(Z) M_off, omega(M, Z) = m12 z21 + m21 z12',
          mzero_mod2(comm(M, Zm) - (om * I2 + M.trace() * off(Zm) + Zm.trace() * off(M))))
    ya, yb, ye = sp.symbols('ya yb ye')
    kap2 = ya ** 2 + yb * ye                            # det Y0 modulo 2
    Y0m = sp.Matrix([[ya, yb], [ye, ya]])               # traceless modulo 2
    E = off(Y0m)
    cc1, cc2, cc3 = sp.symbols('cc1 cc2 cc3')
    Cm = sp.Matrix([[cc1, cc2], [cc3, cc1 + kap2]])     # trace kappa modulo 2
    xi, x2, x3, p1, q, r, sgm = sp.symbols('xi x2 x3 p1 q r sgm')
    Xm = sp.Matrix([[xi, x2], [x3, xi]])
    Dl = xi ** 2 + x2 * x3                              # det X modulo 2
    Xpm = sp.Matrix([[p1, q], [r, p1 + Dl]])            # trace det X modulo 2
    check("modulo 2, the off-diagonal part of [X, C] + [X', Y0] is kappa X_off + Delta E, Delta = det X",
          mzero_mod2(off(comm(Xm, Cm) + comm(Xpm, Y0m)) - (kap2 * off(Xm) + Dl * E)))
    check("modulo 2, the off-diagonal part of [X', C + sigma Y0] is Delta (C_off + sigma E) + kappa X'_off",
          mzero_mod2(off(comm(Xpm, Cm + sgm * Y0m)) - (Dl * (off(Cm) + sgm * E) + kap2 * off(Xpm))))
    omEC = yb * cc3 + ye * cc2
    check('modulo 2, tr(Y0 C) = a kappa + omega(E, C)', zero_mod2((Y0m * Cm).trace() - (ya * kap2 + omEC)))
    rho, xp1 = sp.symbols('rho xp1')
    Xk = xi * I2 + rho * E
    Dk = xi ** 2 + rho ** 2 * yb * ye
    check('modulo 2, det(xi + rho E) = xi^2 + rho^2 b e', zero_mod2(Xk.det() - Dk))
    Xpk = sp.Matrix([[xp1, 0], [0, xp1 + Dk]]) + rho * (off(Cm) + sgm * E)
    check("modulo 2, for X = xi + rho E and X'_off = rho (C_off + sigma E), tr(X X') = xi Delta + rho^2 omega(E, C)",
          zero_mod2((Xk * Xpk).trace() - (xi * Dk + rho ** 2 * omEC)))
    check('modulo 2, (c12 + sigma b)(c21 + sigma e) = c12 c21 + sigma omega(E, C) + sigma^2 b e',
          zero_mod2((cc2 + sgm * yb) * (cc3 + sgm * ye) - (cc2 * cc3 + sgm * omEC + sgm ** 2 * yb * ye)))


# ------------------------------------------------------------------------------------------------------ Section 3
def classify_f2(X, Xp, Y0, c):
    if X == FZERO and Xp == FZERO:
        return 'A = I'
    if Y0 == FZERO and c == FZERO:
        return 'B = I'
    for N in SQZ:
        if all(mult_of(M, N) for M in (X, Xp, Y0, c)):
            return 'common N'
    return 'other'


def classify_z(X, Xp, Y0, C):
    if X == ZZERO and Xp == ZZERO:
        return 'A = I'
    if all(v == 0 for v in Y0) and all(v == 0 for v in C):
        return 'B = I'
    N = Y0 if any(v != 0 for v in Y0) else C
    a, b, c, d = N
    if (a * a + b * c, a * b + b * d, c * a + d * c, c * b + d * d) != (0, 0, 0, 0):
        return 'other'
    if all(zparallel(M, N) for M in (X, Xp, zconst(Y0), zconst(C))):
        return 'common N'
    return 'other'


def section3():
    say('Section 3. Lemma 13.1.22 on finite boxes, over F_2 and over Q.')
    TW = twists(box(3, 0))
    say('  twists over F_2[s] with entries of degree at most 3: %d' % len(TW))
    TR = [(a, b, e, a) for a in (0, 1) for b in (0, 1) for e in (0, 1)]
    Bd = []
    for Y0 in TR:
        k = fdet(Y0)
        for c in itertools.product((0, 1), repeat=4):
            if ftr(c) != k or ftr(fmm(Y0, c)) != 0 or fdet(c) != 0:
                continue
            Bd.append((Y0, c))
    say('  constant B over F_2 of determinant 1: %d' % len(Bd))
    hist = {}
    for z in (0, 1):
        sig = FS1 ^ z
        for (Y0, c) in Bd:
            Cs = fadd(c, fsc(sig, Y0))
            for (X, Xp) in TW:
                if fcm(Y0, X) != FZERO:
                    continue
                if fadd(fcm(X, c), fcm(Xp, Y0)) != FZERO:
                    continue
                if fcm(Xp, Cs) != FZERO:
                    continue
                cl = classify_f2(X, Xp, Y0, c)
                hist[cl] = hist.get(cl, 0) + 1
    say('  commuting pairs by case: %s' % sorted(hist.items()))
    check('over F_2, every commuting pair (A, B) is in one of the three cases A = I, B = I, common N',
          hist.get('other', 0) == 0)
    check('over F_2, all three cases occur', all(hist.get(k, 0) > 0 for k in ('A = I', 'B = I', 'common N')))
    stamp()

    opts = [pn((c0, c1)) for c0 in (-1, 0, 1) for c1 in (-1, 0, 1)]
    groups = {}
    ntw = 0
    for a in opts:
        for b in opts:
            for c in opts:
                m = pa(pm(a, a), pm(b, c))           # -det X = tr X'
                am = pm(a, m)
                a2 = pa(a, a)
                X = (a, b, c, pneg(a))
                for p in opts:
                    t1 = ps(pm(a2, p), am)
                    mp = ps(m, p)
                    pmp = pm(p, mp)
                    for q in opts:
                        t2 = pa(t1, pm(c, q))
                        for r in opts:
                            if pa(t2, pm(b, r)) != ():           # tr(X X') = 2ap + br + cq - a m
                                continue
                            if ps(pmp, pm(q, r)) != ():          # det X' = p(m - p) - qr
                                continue
                            groups.setdefault(X, []).append((p, q, r, mp))
                            ntw += 1
    say("  twists over Z[s] with entries of X, X'_11, X'_12, X'_21 of the form c0 + c1 s, |c_i| <= 1: %d" % ntw)
    rng = (-2, -1, 0, 1, 2)
    Bz = []
    for y1 in rng:
        for y2 in rng:
            for y3 in rng:
                kp = y1 * y1 + y2 * y3
                for cz1 in rng:
                    cz4 = kp - cz1
                    for cz2 in rng:
                        for cz3 in rng:
                            if y1 * cz1 + y2 * cz3 + y3 * cz2 - y1 * cz4 != 0:
                                continue
                            if cz1 * cz4 - cz2 * cz3 != 0:
                                continue
                            Bz.append(((y1, y2, y3, -y1), (cz1, cz2, cz3, cz4)))
    say('  constant B over Z of determinant 1 with Y0, C11, C12, C21 in [-2, 2]: %d' % len(Bz))

    def coef(M, k):
        return tuple(e[k] if len(e) > k else 0 for e in M)

    Xinfo = [(X, coef(X, 0), coef(X, 1), lst) for X, lst in groups.items()]
    histz = {}
    for wv in (-1, 0, 1, 2):
        sig = pn((-wv, 1))                       # s - w
        for (Y0, C) in Bz:
            Y0z, Cz = zconst(Y0), zconst(C)
            Cs = zadd(Cz, zsc(sig, Y0z))
            y0zero = all(v == 0 for v in Y0)
            for (X, X0c, X1c, lst) in Xinfo:
                if not y0zero and (any(icm(Y0, X0c)) or any(icm(Y0, X1c))):
                    continue
                XC = zcm(X, Cz)
                for Xp in lst:
                    if zadd(XC, zcm(Xp, Y0z)) != ZZERO:
                        continue
                    if zcm(Xp, Cs) != ZZERO:
                        continue
                    cl = classify_z(X, Xp, Y0, C)
                    histz[cl] = histz.get(cl, 0) + 1
    say('  commuting pairs by case: %s' % sorted(histz.items()))
    check('over Q, every commuting pair (A, B) in the box is in one of the three cases', histz.get('other', 0) == 0)
    check('over Q, all three cases occur', all(histz.get(k, 0) > 0 for k in ('A = I', 'B = I', 'common N')))


# ------------------------------------------------------------------------------------------------------ Section 4
def section4():
    say('Section 4. Theorem 13.1.23 over F_2: separated twists bounded by 2 alpha, entries of degree at most 2.')
    TW1 = twists(box(2, 0))
    TW2 = [tuple(tuple(swap(x) for x in M) for M in A) for A in TW1]
    say('  twists per leg: %d' % len(TW1))
    check('436 twists per leg, as in an earlier run', len(TW1) == 436)
    ncomm = ntriv = mism = dbad = 0
    for A1 in TW1:
        X, Xp = A1
        t1 = X == FZERO and Xp == FZERO
        Xd = tuple(fdiag(e) for e in X)
        Xpd = tuple(fdiag(e) for e in Xp)
        for A2 in TW2:
            Y, Yp = A2
            t2 = Y == FZERO and Yp == FZERO
            c = commute(A1, A2)
            pred = t1 or t2 or any(all(mult_of(M, N) for M in (X, Xp, Y, Yp)) for N in SQZ)
            if c != pred:
                mism += 1
            if c:
                ncomm += 1
                if t1 or t2:
                    ntriv += 1
                Yd = tuple(fdiag(e) for e in Y)
                Ypd = tuple(fdiag(e) for e in Yp)
                if fadd(fmm(Xd, Ypd), fmm(Xpd, Yd)) != FZERO or fmm(Xpd, Ypd) != FZERO:
                    dbad += 1
    say('  commuting pairs: %d, with one twist I: %d' % (ncomm, ntriv))
    check('a pair commutes exactly when one twist is I or all four matrices are multiples of one non-zero '
          'square-zero matrix (Theorem 13.1.23(b) and (d))', mism == 0)
    check('12,778 commuting pairs, 871 of them with one twist I, as in an earlier run', ncomm == 12778 and ntriv == 871)
    check('every commuting pair has relative position at most 2 alpha on the diagonal: the coefficients of u^3 and '
          'u^4 of the product vanish there (Theorem 13.1.23(c))', dbad == 0)


# ------------------------------------------------------------------------------------------------------ Section 5
def section5():
    say('Section 5. The line lemma, Proposition 13.1.24(b).')
    rr = sp.symbols('rr', nonzero=True)
    d1, d2, d3, d4 = sp.symbols('d1 d2 d3 d4')
    Y0d = sp.Matrix([[rr, 0], [0, -rr]])
    cg = sp.Matrix([[d1, d2], [d3, d4]])
    check('in an eigenbasis Y0 = diag(r, -r): kappa = -det Y0 = r^2 and tr(Y0 c) = r (c11 - c22)',
          sp.expand(-Y0d.det() - rr ** 2) == 0 and sp.expand((Y0d * cg).trace() - rr * (d1 - d4)) == 0)
    cs = cg.subs({d1: rr ** 2 / 2, d4: rr ** 2 / 2})
    check('with c11 = c22 = kappa/2, forced by tr c = kappa and tr(Y0 c) = 0, det c = kappa^2/4 - c12 c21: so '
          'c12 c21 is the non-zero constant kappa^2/4, and c is constant',
          sp.expand(cs.trace() - rr ** 2) == 0 and sp.expand(cs.det() - (rr ** 4 / 4 - d2 * d3)) == 0)
    xl, yl, r0, pl, ql, rl, s4, gm, gg, sg, zz = sp.symbols('xl yl r0 pl ql rl s4 gm gg sg zz')
    cz = sp.Matrix([[d1, d2], [0, -d1]])
    check('for Y0 = N0, the conditions tr c = 0 and tr(N0 c) = c21 = 0 leave det c = -c11^2, so c = gamma N0',
          sp.expand(cz.det() + d1 ** 2) == 0 and sp.expand((N0 * cg).trace() - d3) == 0)
    Xl = sp.Matrix([[xl, yl], [r0, -xl]])
    check('[N0, X_l] = [[r0, -2x], [0, -r0]], so G = g N0 = [N0, X_l] gives r0 = 0 and g = -2x',
          mzero(comm(N0, Xl) - sp.Matrix([[r0, -2 * xl], [0, -r0]])))
    Xpl = sp.Matrix([[pl, ql], [rl, s4]])
    third = comm(Xpl, gm * N0) + Xpl * (gg * N0) - sg * comm(N0, Xpl)
    check("the third line equation has diagonal entries -r(gamma + sigma) and r(gamma + g + sigma) and (2,1) entry 0",
          sp.expand(third[0, 0] + rl * (gm + sg)) == 0 and sp.expand(third[1, 1] - rl * (gm + gg + sg)) == 0
          and sp.expand(third[1, 0]) == 0)
    gl = zz - s1
    check('r != 0 would give gamma = -sigma = z - s1 and g = 0, but then g = gamma(s1^2) - gamma(s1) = s1 - s1^2 != 0',
          sp.expand(gl.subs(s1, s1 ** 2) - gl - (s1 - s1 ** 2)) == 0)
    Xu = sp.Matrix([[xl, yl], [0, -xl]])
    Xpu = sp.Matrix([[pl, ql], [0, s4]])
    check("for upper triangular X_l and X'_l the determinant conditions read p + s = x^2, ps = 0, x(p - s) = 0",
          sp.expand(Xpu.trace() + Xu.det() - (pl + s4 - xl ** 2)) == 0 and sp.expand(Xpu.det() - pl * s4) == 0
          and sp.expand((Xu * Xpu).trace() - xl * (pl - s4)) == 0)
    Gb = sp.groebner([xl * (pl - s4), pl * s4, pl + s4 - xl ** 2], xl, pl, s4, order='lex')
    check('x^5 lies in the ideal of x(p - s), ps and p + s - x^2, so x = 0 and G = 0; x^4 does not',
          Gb.contains(xl ** 5) and not Gb.contains(xl ** 4))
    stamp()

    TW = twists(box(2, 0))
    TR = [(a, b, e, a) for a in (0, 1) for b in (0, 1) for e in (0, 1)]
    B2 = box(2, 0)
    lines = []
    for Y0 in TR:
        k = fdet(Y0)
        for c in itertools.product(B2, repeat=4):
            if ftr(c) != k or ftr(fmm(Y0, c)) != 0 or fdet(c) != 0:
                continue
            lines.append((Y0, c))
    nonconst = sum(1 for (Y0, c) in lines if any(x > 1 for x in c))
    say('  line data over F_2 (Y0 constant, c of degree at most 2, determinant 1): %d, %d with c not constant'
        % (len(lines), nonconst))
    nsol = nbad = 0
    for z in (0, 1):
        sig = FS1 ^ z
        for (Y0, c) in lines:
            G = fadd(fpsi(psi1, c), c)
            for (Xl2, Xpl2) in TW:
                if fcm(Y0, Xl2) != G:
                    continue
                if fadd(fadd(fcm(Xl2, c), fmm(Xl2, G)), fadd(fcm(Xpl2, Y0), fsc(sig, G))) != FZERO:
                    continue
                if fadd(fadd(fcm(Xpl2, c), fmm(Xpl2, G)), fsc(sig, fcm(Y0, Xpl2))) != FZERO:
                    continue
                nsol += 1
                if G != FZERO:
                    nbad += 1
    say('  solutions of the line system: %d' % nsol)
    check('over F_2 the line system has solutions, and none of them has G != 0, on s2 = 0 and on s2 = 1',
          nsol > 0 and nbad == 0)


# ------------------------------------------------------------------------------------------------------ Section 6
def section6():
    say('Section 6. The order-k equations along s2 = 0.')
    for k in (1, 2, 3):
        Xk, Zk, yk, ykh, ypk, ypkh = gen('xk'), gen('zk'), gen('yk'), gen('ykh'), gen('ypk'), gen('ypkh')
        Y0, Y0p = gen('ya0'), gen('yb0')
        low = [gen('yl%d' % j) for j in range(1, k)]
        lowp = [gen('ypl%d' % j) for j in range(1, k)]
        Ylow = sum((s2 ** j * low[j - 1] for j in range(1, k)), Z2)
        Yplow = sum((s2 ** j * lowp[j - 1] for j in range(1, k)), Z2)
        X = s2 ** k * Xk
        Xp = s2 ** k * Zk
        Y = Y0 + Ylow + s2 ** k * yk
        Yp = Y0p + Yplow + s2 ** k * ypk
        Xt = s2 ** (2 * k) * Xk
        Xpt = s2 ** (2 * k) * Zk
        Yt = Y0 + Ylow + s2 ** k * ykh
        Ypt = Y0p + Yplow + s2 ** k * ypkh
        EL, E1, E2, E3 = system(X, Xp, Y, Yp, Xt, Xpt, Yt, Ypt)
        lower = all(mzero(coeff_s2(E, j)) for E in (EL, E1, E2, E3) for j in range(k))
        b0 = s1 ** 2 * I2 + s1 * Y0 + Y0p
        c_L = mzero(coeff_s2(EL, k) + Xk + ykh - yk)
        c_E3 = mzero(coeff_s2(E3, k) - Zk * b0)
        c_E1 = mzero(coeff_s2(E1, k) - (Xk * Y0 + s1 * Xk + Zk + ypkh - ypk))
        c_E2 = mzero(coeff_s2(E2, k) - (Xk * Y0p + Zk * Y0 + s1 * Zk - s1 * (ypkh - ypk)))
        c_comb = mzero(s1 * coeff_s2(E1, k) + coeff_s2(E2, k) - (Xk * b0 + Zk * (Y0 + 2 * s1 * I2)))
        check("case (T1), k = %d: the orders below k vanish; at order k, L gives X^k = y - psi1(y), E3 gives "
              "X'^k b0 = 0 and s1 E1 + E2 gives X^k b0 + X'^k (Y0 + 2 s1) = 0, with b0 = s1^2 + s1 Y0 + Y0' of "
              "determinant s1^4 det A2(s1, 0) at T = s1" % k, lower and c_L and c_E3 and c_E1 and c_E2 and c_comb)
    Y0g, Y0pg = gen('yc0'), gen('ycp0')
    b0 = s1 ** 2 * I2 + s1 * Y0g + Y0pg
    A2l = I2 + Y0g / s1 + Y0pg / s1 ** 2
    check('b0 = s1^2 A2(s1, 0)(T = s1), so det b0 = s1^4 when A2 has determinant 1',
          mzero((s1 ** 2 * A2l).applyfunc(sp.expand) - b0))

    X0, X0p, X1, Zm = gen('ux0'), gen('ux0p'), gen('ux1'), gen('uz')
    yv, yh, ypv, yph = gen('uy'), gen('uyh'), gen('uyp'), gen('uyph')
    X = X0 + s2 * X1
    Xp = X0p + s2 * Zm
    Y = s2 * yv
    Yp = s2 * ypv
    Xt = X0 + s2 ** 2 * X1
    Xpt = X0p + s2 ** 2 * Zm
    Yt = s2 * yh
    Ypt = s2 * yph
    EL, E1, E2, E3 = system(X, Xp, Y, Yp, Xt, Xpt, Yt, Ypt)
    check('case (T2), k = 1: the order-0 parts of L, E1, E2, E3 vanish',
          all(mzero(coeff_s2(E, 0)) for E in (EL, E1, E2, E3)))
    check('L at order 1 is X^1 = y - psi1(y)', mzero(coeff_s2(EL, 1) + X1 + yh - yv))
    subX1 = {X1[i]: (yv - yh)[i] for i in range(4)}
    E1s = coeff_s2(E1, 1).subs(subX1, simultaneous=True)
    Zsol = -(E1s - Zm)
    check("E1 at order 1 gives X'^1 = y (X0 - s1) - (X0 - s1) psi1(y) + y' - psi1(y')",
          mzero(Zsol - (yv * (X0 - s1 * I2) - (X0 - s1 * I2) * yh + ypv - yph)))
    subZ = {Zm[i]: Zsol[i] for i in range(4)}
    E2s = coeff_s2(E2, 1).subs(subZ, simultaneous=True)
    E3s = coeff_s2(E3, 1).subs(subZ, simultaneous=True)
    U = X0 - 2 * s1 * I2
    Up = s1 ** 2 * I2 - s1 * X0 + X0p
    SS = U * yph - ypv * U + Up * yh - yv * Up
    check("after the elimination E2 is (**): U psi1(y') - y' U + U' psi1(y) - y U' = 0, with U = X0 - 2 s1 and "
          "U' = s1^2 - s1 X0 + X0'", mzero(E2s - SS))
    check("and E3 is U' psi1(y') - y' U' + s1 (**), so E2 and E3 together are (*) U' psi1(y') = y' U' and (**)",
          mzero(E3s - (Up * yph - ypv * Up) - s1 * SS))
    check("U' = s1^2 W, with W = A1(s1, 0) at T = 0",
          mzero((s1 ** 2 * (I2 - X0 / s1 + X0p / s1 ** 2)).applyfunc(sp.expand) - Up))


# ------------------------------------------------------------------------------------------------------ Section 7
def section7():
    say('Section 7. The case X = Y = 0, Proposition 13.1.24(f).')
    Xp, Yp, Dp, D2p = gen('fx'), gen('fy'), gen('fd'), gen('fe')
    EL, E1, E2, E3 = system(Z2, Xp, Z2, Yp, Z2, Xp + Dp, Z2, Yp + D2p)
    check("with X = Y = 0: L holds, E1 is D2' - D1' and E2 is delta (D1' + D2'); in characteristic 0, D1' = D2' = 0",
          mzero(EL) and mzero(E1 - (D2p - Dp)) and mzero(E2 - (s2 - s1) * (Dp + D2p)))
    EL, E1, E2, E3 = system(Z2, Xp, Z2, Yp, Z2, Xp + Dp, Z2, Yp + Dp)
    dl = s2 - s1
    check("with D1' = D2' = D', E3 is [X', Y'] + (X' - Y' - delta^2) D', the equation of Step 2 of the proof of "
          "Theorem 13.1.20 with -delta^2 in place of delta", mzero(E3 - (comm(Xp, Yp) + (Xp - Yp - dl ** 2 * I2) * Dp)))
    dpar, mu, nu, p1, p2, q1, q2 = sp.symbols('dpar mu nu p1 p2 q1 q2')
    pv = sp.Matrix([p1, p2])
    qv = sp.Matrix([q1, q2])
    Sx = mu * pv * (J * pv).T
    Sy = nu * qv * (J * qv).T
    Dg = gen('fg')
    Em = (dpar * I2 + Sx - Sy) * Dg - (Sy * Sx - Sx * Sy)
    t = (Sx * Sy).trace()
    lhs = (Sx * (dpar * I2 - Sx + Sy) * Em).trace()
    rhs = (dpar ** 2 + t) * (Sx * (Sy + Dg)).trace() - dpar ** 2 * t
    check("for square-zero X', Y', every D' and every d, tr(X'(d - X' + Y') E) = (d^2 + t) tr(X'(Y' + D')) - d^2 t, "
          "with E = (d + X' - Y') D' - [Y', X'] and t = tr(X' Y'); at d = -delta^2 this is the trace identity "
          "(delta^4 + t) tau = delta^4 t", sp.expand(lhs - rhs) == 0)


# ------------------------------------------------------------------------------------------------------ Section 8
def section8():
    say('Section 8. A first-order solution with D != 0 (the second open item after Remark 13.1.26).')
    e1, e2, e3, beta = sp.symbols('e1 e2 e3 beta')
    eta = sp.Matrix([[e1, e2], [e3, -e1]])
    g = I2 + s1 * N0
    gi = I2 - s1 * N0
    check('g = I + s1 N0 has the polynomial inverse I - s1 N0', mzero(g * gi - I2))
    y = (g * eta * gi).applyfunc(sp.expand)
    check('y = g eta g^-1 = eta + s1 [N0, eta] - s1^2 e3 N0', mzero(y - (eta + s1 * comm(N0, eta) - s1 ** 2 * e3 * N0)))
    f = s1 ** 3 - s1 ** 2

    def h1(M):
        return M.subs(s1, s1 ** 2)

    def h2(M):
        return M.subs(s2, s2 ** 2)

    X = f * N0 + s2 * (y - h1(y))
    Y = s2 * y
    Xp = sp.zeros(2, 2)
    Yp = s2 * beta * N0
    EL, E1, E2, E3 = system(X, Xp, Y, Yp, h2(X), h2(Xp), h1(Y), h1(Yp))
    check('X = f N0 + s2 (y - psi1(y)), Y = s2 y, X\' = 0, Y\' = s2 beta N0, f = s1^3 - s1^2: L, E1, E2, E3 hold '
          'modulo s2^2 for every constant traceless eta and every beta',
          all(mzero(coeff_s2(E, j)) for E in (EL, E1, E2, E3) for j in (0, 1)))

    def mod_s2sq(e):
        e = sp.expand(e)
        return e.coeff(s2, 0) + s2 * e.coeff(s2, 1)

    conds = [X.trace(), Xp.trace() + X.det(), (X * Xp).trace(), Xp.det(),
             Y.trace(), Yp.trace() + Y.det(), (Y * Yp).trace(), Yp.det()]
    check('the determinant conditions of both twists hold modulo s2^2', all(sp.expand(mod_s2sq(d)) == 0 for d in conds))
    D = h2(X) - X
    Dc = coeff_s2(D, 1)
    check('D = psi2(X) - X is -s2 (y - psi1(y)) modulo s2^2', mzero(coeff_s2(D, 0)) and mzero(Dc + (y - h1(y))))
    check('its s2-coefficient has (1, 1) entry -e3 (s1 - s1^2), and (1, 2) entry 2 e1 (s1 - s1^2) when e3 = 0: '
          'D != 0 modulo s2^2 whenever (e1, e3) != (0, 0) over Q',
          sp.expand(Dc[0, 0] + e3 * (s1 - s1 ** 2)) == 0
          and sp.expand(Dc[0, 1].subs(e3, 0) - 2 * e1 * (s1 - s1 ** 2)) == 0)
    check('modulo 2 with e3 = 1 that (1, 1) entry is s1 + s1^2, not zero; the system holds modulo 2 because it holds '
          'over Z for every eta and beta', not zero_mod2(Dc[0, 0].subs(e3, 1)))
    check('on s2 = 0 the pair restricts to A1 = I + f N0 u and A2 = I, case (T2)',
          mzero(X.subs(s2, 0) - f * N0) and mzero(Y.subs(s2, 0)) and mzero(Yp.subs(s2, 0)))
    Wm = I2 - (f * N0) / s1
    check('W = I - X0/s1 + X0\'/s1^2 = I + (s1 - s1^2) N0 equals g psi1(g)^-1', mzero(canc(Wm - g * h1(gi))))
    U = f * N0 - 2 * s1 * I2
    Up = s1 ** 2 * Wm
    check('g^-1 U psi1(g) = -2 s1 - f N0', mzero(gi * U * h1(g) - (-2 * s1 * I2 - f * N0)))
    w1, w2, w3 = sp.symbols('w1 w2 w3')
    wm = sp.Matrix([[w1, w2], [w3, -w1]])
    ypl = g * wm * gi
    check("y' = g w g^-1 solves the twisted conjugation (*) U' psi1(y') = y' U' for every constant w",
          mzero(canc(Up * h1(ypl) - ypl * Up)))
    check("U psi1(y') - y' U = -f g [N0, w] psi1(g)^-1 for y' = g w g^-1",
          mzero(U * h1(ypl) - ypl * U + f * g * comm(N0, wm) * h1(gi)))
    H = [gen('hh%d' % i) for i in range(3)]
    etap = H[0] + s1 * H[1] + s1 ** 2 * H[2]
    yg = g * etap * gi
    check("for a polynomial eta and y = g eta g^-1, U' psi1(y) - y U' = s1^2 g (psi1(eta) - eta) psi1(g)^-1; so (**) "
          "reads s1^2 (psi1(eta) - eta) = f [N0, w], i.e. psi1(eta) - eta = (s1 - 1)[N0, w], and at s1 = 0 it gives "
          "[N0, w] = 0",
          mzero(canc(Up * h1(yg) - yg * Up - s1 ** 2 * g * (h1(etap) - etap) * h1(gi))))
    check("for constant eta the y-part of (**) vanishes: U' psi1(y) = y U'", mzero(canc(Up * h1(y) - y * Up)))


# ------------------------------------------------------------------------------------------------------ Section 9
def section9():
    say('Section 9. The family with the residue two-step at each leg (Corollary 13.1.25).')
    t, s, eps = sp.symbols('t s eps')
    A = sp.Matrix([[1, 0], [1, 1]])
    N = sp.Matrix([[0, 1], [0, 1]])
    Ai = A.inv()
    A4i = Ai ** 4
    NA4 = sp.Matrix([[-4, 1], [-4, 1]])

    def M1(x):
        return A + N / x

    check('N^2 = N, det M1(t) = 1, and A^2 and A^-4 are congruent to I modulo 2',
          N * N == N and sp.cancel(M1(t).det()) == 1 and mzero_mod2(A ** 2 - I2) and mzero_mod2(A4i - I2))
    sq = (t ** 2 * M1(t) ** 2).applyfunc(lambda e: sp.expand(sp.cancel(e)))
    check('t^2 M1(t)^2 = t^2 A^2 + t (AN + NA) + N, whose value N at t = 0 is not zero: M1(t)^2 has relative '
          'position exactly 2 alpha at t = 0', mzero(sq - (t ** 2 * A ** 2 + t * (A * N + N * A) + N)) and sq.subs(t, 0) == N)
    q4 = (t ** 4 * M1(t) ** 4).applyfunc(lambda e: sp.expand(sp.cancel(e)))
    check('t^4 M1(t)^4 is a polynomial with value N at t = 0: the square of M1(t)^2, which commutes with itself and '
          'is bounded by 2 alpha, has relative position exactly 4 alpha', polynomial_entries(q4) and q4.subs(t, 0) == N)
    check('A^-4 = [[1, 0], [-4, 1]] and N A^-4 = [[-4, 1], [-4, 1]]',
          A4i == sp.Matrix([[1, 0], [-4, 1]]) and N * A4i == NA4)
    X2 = M1(T - s2) ** 2 * Ai ** 2
    X1 = A ** 2 * M1(T - s1) ** 2 * A4i
    Phi = X2 * X1
    check("Phi_2' = X2 X1 = M1(T - s2)^2 M1(T - s1)^2 A^-4", mzero(canc(Phi - M1(T - s2) ** 2 * M1(T - s1) ** 2 * A4i)))

    def at_infinity(M):
        return M.applyfunc(lambda e: sp.cancel(e.subs(T, 1 / eps)).subs(eps, 0))

    check('X1 and X2 have determinant 1 and value I at infinity',
          sp.cancel(X1.det()) == 1 and sp.cancel(X2.det()) == 1 and at_infinity(X1) == I2 and at_infinity(X2) == I2)
    l1 = canc((T - s1) ** 2 * X1)
    l2 = canc((T - s2) ** 2 * X2)
    check('(T - s1)^2 X1 and (T - s2)^2 X2 are polynomial in T, with the non-zero values A^2 N A^-4 at T = s1 and '
          'N A^-2 at T = s2: each factor has relative position exactly 2 alpha at its leg',
          polynomial_entries(l1) and polynomial_entries(l2) and mzero(l1.subs(T, s1) - A ** 2 * N * A4i)
          and mzero(l2.subs(T, s2) - N * Ai ** 2) and not mzero(A ** 2 * N * A4i) and not mzero(N * Ai ** 2))
    lg = canc((T - s1) ** 2 * Phi).subs(T, s1)
    check("at the generic point of the leg T = s1, (T - s1)^2 Phi_2' has the non-zero value M1(s1 - s2)^2 N A^-4",
          mzero(canc(lg - M1(s1 - s2) ** 2 * N * A4i)) and not mzero(canc(lg)))
    Pd = canc((T - s) ** 4 * Phi.subs({s1: s, s2: s}))
    check("on the diagonal, (T - s)^4 Phi_2' is polynomial in T with value N A^-4 = [[-4, 1], [-4, 1]] at T = s; "
          "its entry 1 makes the relative position exactly 4 alpha at every point of the diagonal, over Z and "
          "modulo 2", polynomial_entries(Pd) and mzero(Pd.subs(T, s) - NA4))
    P00 = canc(T ** 4 * Phi.subs({s1: 0, s2: 0}))
    check("at (0, 0), Phi_2' = M1(T)^4 A^-4, and T^4 Phi_2' has the value [[-4, 1], [-4, 1]] at T = 0",
          mzero(canc(Phi.subs({s1: 0, s2: 0}) - M1(T) ** 4 * A4i)) and mzero(P00.subs(T, 0) - NA4))
    Cm = canc((T - s1) ** 2 * (T - s2) ** 2 * (X1 * X2 - X2 * X1))
    check("(T - s1)^2 (T - s2)^2 (X1 X2 - X2 X1) is a polynomial, not zero over Z and not zero modulo 2: by "
          "Proposition 13.1.18(b), Phi_2' and Phi_2 are not products of commuting partial twists",
          polynomial_entries(Cm) and not mzero(Cm) and not mzero_mod2(Cm))
    Cme = Cm.applyfunc(sp.expand)
    check("that polynomial has degree 2 in T with leading coefficient [[40, -16], [80, -40]], and it is congruent to "
          "(s1 + s2) A modulo 2", all(sp.degree(e, T) == 2 for e in Cme)
          and Cme.applyfunc(lambda e: e.coeff(T, 2)) == sp.Matrix([[40, -16], [80, -40]])
          and mzero_mod2(Cme - (s1 + s2) * A))


# ----------------------------------------------------------------------------------------------------- Section 10
def section10():
    say('Section 10. The arithmetic of the top-order lemma, for the route of the second open item after Remark 13.1.26.')
    Y, Yp = gen('ty'), gen('typ')
    dl = s2 - s1
    b = dl ** 2 * I2 - dl * Y + Yp
    w = -1 / dl
    dA = (1 + Y.trace() * w + (Y.det() + Yp.trace()) * w ** 2
          + (Y.trace() * Yp.trace() - (Y * Yp).trace()) * w ** 3 + Yp.det() * w ** 4)
    bT = canc((T - s2) ** 2 * (I2 + Y / (T - s2) + Yp / (T - s2) ** 2)).subs(T, s1)
    check("b(s1) = (T - s2)^2 A2 at T = s1 is delta^2 - delta Y + Y', and det b(s1) = delta^4 det A2(T = s1)",
          mzero(bT - b) and sp.cancel(b.det() - dl ** 4 * dA) == 0)
    s = sp.symbols('s')
    found, found2 = [], []
    for m in range(5):
        for epsv in (1, -1):
            expr = sp.expand(epsv * (-1) ** m * (s ** m + s ** (4 - m)) - 2 * s ** 2)
            if sp.Poly(expr, s).degree() <= 0:
                found.append((m, epsv, -expr))
        P2 = sp.Poly(s ** m + s ** (4 - m), s, modulus=2)
        if P2.degree() <= 0:
            found2.append((m, P2.as_expr()))
    say('  solutions (m, epsilon, kappa): %s; modulo 2 (m, kappa): %s' % (found, found2))
    check('epsilon (-1)^m (s^m + s^(4-m)) = 2 s^2 + kappa with kappa constant, 0 <= m <= 4, only at m = 2, '
          'epsilon = 1, kappa = 0', found == [(2, 1, 0)])
    check('modulo 2, s^m + s^(4-m) is constant only at m = 2, where kappa = 0', found2 == [(2, 0)])


# ----------------------------------------------------------------------------------------------------- Section 11
def pole_order_diag(A1, A2):
    X, Xp = A1
    Y, Yp = A2
    Yt, Ypt = fpsi(psi1, Y), fpsi(psi1, Yp)
    Xd, Xpd, Ytd, Yptd = [tuple(fdiag(e) for e in M) for M in (X, Xp, Yt, Ypt)]
    c4 = fmm(Xpd, Yptd)
    c3 = fadd(fmm(Xd, Yptd), fmm(Xpd, Ytd))
    c2 = fadd(fadd(Xpd, Yptd), fmm(Xd, Ytd))
    c1 = fadd(Xd, Ytd)
    for k, c in ((4, c4), (3, c3), (2, c2), (1, c1)):
        if c != FZERO:
            return k
    return 0


def search_box(d1, d2, with_diag):
    TW = twists(box(d1, d2))
    keyA, keyB = {}, {}
    for A in TW:
        X = A[0]
        keyA.setdefault(fadd(fpsi(psi2, X), X), []).append(A)
        keyB.setdefault(fadd(fpsi(psi1, X), X), []).append(A)
    pairs = ncomm = nonsep = ptbad = 0
    hist = {}
    for k, LA in keyA.items():
        LB = keyB.get(k, [])
        for A1 in LA:
            for A2 in LB:
                pairs += 1
                if not commute(A1, A2):
                    continue
                ncomm += 1
                if involves_s2(A1) or involves_s1(A2):
                    nonsep += 1
                for z in (0, 1):
                    X, Xp = [tuple(ev(e, z) for e in M) for M in A1]
                    Y, Yp = [tuple(ev(e, z) for e in M) for M in A2]
                    if fadd(fmm(X, Yp), fmm(Xp, Y)) != FZERO or fmm(Xp, Yp) != FZERO:
                        ptbad += 1
                if with_diag:
                    po = pole_order_diag(A1, A2)
                    hist[po] = hist.get(po, 0) + 1
    return len(TW), pairs, ncomm, nonsep, ptbad, hist


def mono(i, j):
    return i * W + j


def lx_add(a, b):
    r = dict(a)
    for m, v in b.items():
        r[m] = r.get(m, 0) ^ v
        if r[m] == 0:
            del r[m]
    return r


def lx_mulpoly(f, a):
    r = {}
    for (i, j) in bits(f):
        sh = mono(i, j)
        for m, v in a.items():
            k = m + sh
            r[k] = r.get(k, 0) ^ v
            if r[k] == 0:
                del r[k]
    return r


def lx_const(f):
    return {mono(i, j): 1 for (i, j) in bits(f)}


def lx_psi(a, which):
    r = {}
    for m, v in a.items():
        i, j = divmod(m, W)
        k = mono(2 * i, j) if which == 1 else mono(i, 2 * j)
        r[k] = r.get(k, 0) ^ v
        if r[k] == 0:
            del r[k]
    return r


def lm_mul_known_left(K, L):
    a, b, c, d = K
    e, f, g, h = L
    return (lx_add(lx_mulpoly(a, e), lx_mulpoly(b, g)), lx_add(lx_mulpoly(a, f), lx_mulpoly(b, h)),
            lx_add(lx_mulpoly(c, e), lx_mulpoly(d, g)), lx_add(lx_mulpoly(c, f), lx_mulpoly(d, h)))


def lm_mul_known_right(L, K):
    e, f, g, h = L
    a, b, c, d = K
    return (lx_add(lx_mulpoly(a, e), lx_mulpoly(c, f)), lx_add(lx_mulpoly(b, e), lx_mulpoly(d, f)),
            lx_add(lx_mulpoly(a, g), lx_mulpoly(c, h)), lx_add(lx_mulpoly(b, g), lx_mulpoly(d, h)))


def lm_add(A, B):
    return tuple(lx_add(x, y) for x, y in zip(A, B))


def lm_psi(A, w):
    return tuple(lx_psi(x, w) for x in A)


def lm_scal(f, A):
    return tuple(lx_mulpoly(f, x) for x in A)


def lm_const(K):
    return tuple(lx_const(x) for x in K)


def gf2_solve(rows, nvar):
    """Gaussian elimination over F_2; a row is an integer with bit 0 the constant and bit k the unknown k."""
    piv = {}
    for r in rows:
        x = r
        while x >> 1:
            hb = x.bit_length() - 1
            if hb in piv:
                x ^= piv[hb]
            else:
                piv[hb] = x
                break
        else:
            if x & 1:
                return False, None, None
    keys = sorted(piv)
    for k in keys:
        for k2 in keys:
            if k2 != k and (piv[k2] >> k) & 1:
                piv[k2] ^= piv[k]
    part = 0
    for k, r in piv.items():
        if r & 1:
            part |= 1 << k
    free = [k for k in range(1, nvar + 1) if k not in piv]
    null = []
    for f in free:
        v = 1 << f
        for k, r in piv.items():
            if (r >> f) & 1:
                v |= 1 << k
        null.append(v)
    return True, part, null


def poly_from(assign, idxs):
    v = 0
    for ub, mb in idxs:
        if (assign >> ub) & 1:
            v ^= mb
    return v


def search_lin(dx1, dx2):
    """The search with D != 0 allowed: X = X0(s1) + s2 d (s1^2 - s1), Y = Y0(s2) + s1 d (s2^2 - s2), X0 and Y0
    of degree at most 2, d constant; X' with entries of bidegree at most (dx1, dx2), Y' with the exchanged box, found
    by linear elimination over F_2 from E1, E2, tr(X X') = 0 and tr(Y Y') = 0."""
    s1b = bit(1, 0)
    s2b = bit(0, 1)
    E1p = clmul(s1b, s1b) ^ s1b
    E2p = clmul(s2b, s2b) ^ s2b
    polys_s1 = [0, 1, s1b, 1 ^ s1b, clmul(s1b, s1b), clmul(s1b, s1b) ^ 1, clmul(s1b, s1b) ^ s1b,
                clmul(s1b, s1b) ^ s1b ^ 1]
    polys_s2 = [swap(f) for f in polys_s1]
    trls = [(a, b, c, a) for a in polys_s1 for b in polys_s1 for c in polys_s1]
    trls2 = [(a, b, c, a) for a in polys_s2 for b in polys_s2 for c in polys_s2]
    dmats = [(a, b, c, a) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
    boxX = [(i, j) for i in range(dx1 + 1) for j in range(dx2 + 1)]
    boxY = [(j, i) for (i, j) in boxX]
    nuX = 3 * len(boxX)
    nvar = 3 * len(boxX) + 3 * len(boxY)

    def unknown_mat(offset, bx, det):
        ent = []
        for e in range(3):
            d = {}
            for t, (i, j) in enumerate(bx):
                d[mono(i, j)] = 1 << (offset + e * len(bx) + t + 1)
            ent.append(d)
        p, q, r = ent
        return (p, q, r, lx_add(p, lx_const(det))), ent

    def restr(f, which, val):
        r = 0
        for i, j in bits(f):
            if which == 2:
                if val == 0 and j > 0:
                    continue
                r ^= bit(i, 0)
            else:
                if val == 0 and i > 0:
                    continue
                r ^= bit(0, j)
        return r

    def mrestr(M, which, val):
        return tuple(restr(x, which, val) for x in M)

    stats = dict(pairs=0, line_ok=0, lin_ok=0, skipped=0, sols=0, comm=0, nonsep=0, sep=0)
    idxX = [[(1 + e * len(boxX) + t, bit(i, j)) for t, (i, j) in enumerate(boxX)] for e in range(3)]
    idxY = [[(1 + nuX + e * len(boxY) + t, bit(i, j)) for t, (i, j) in enumerate(boxY)] for e in range(3)]
    for d in dmats:
        X1 = fsc(E1p, d)
        Y1 = fsc(E2p, d)
        Xs = [fadd(X0, fsc(s2b, X1)) for X0 in trls]
        Ys = [fadd(Y0, fsc(s1b, Y1)) for Y0 in trls2]
        Xl = {X: [mrestr(X, 2, 0), mrestr(X, 2, 1), mrestr(X, 1, 0), mrestr(X, 1, 1)] for X in Xs}
        Yl = {Y: [mrestr(Y, 2, 0), mrestr(Y, 2, 1), mrestr(Y, 1, 0), mrestr(Y, 1, 1)] for Y in Ys}
        for X in Xs:
            for Y in Ys:
                stats['pairs'] += 1
                if not all(ftr(fmm(Xl[X][k], Yl[Y][k])) == 0 for k in range(4)):
                    continue
                stats['line_ok'] += 1
                detX = fdet(X)
                detY = fdet(Y)
                Xp, entX = unknown_mat(0, boxX, detX)
                Yp, entY = unknown_mat(nuX, boxY, detY)
                Xt = fpsi(psi2, X)
                Yt = fpsi(psi1, Y)
                D = fadd(Xt, X)
                Xpt = lm_psi(Xp, 2)
                Ypt = lm_psi(Yp, 1)
                D1 = lm_add(Xpt, Xp)
                D2 = lm_add(Ypt, Yp)
                P = fadd(fmm(X, Yt), fmm(Y, Xt))
                e1 = lm_add(lm_add(D1, D2), lm_const(fadd(P, fsc(FDL, D))))
                e2 = lm_add(lm_add(lm_mul_known_left(X, Ypt), lm_mul_known_right(Yp, Xt)),
                            lm_add(lm_mul_known_right(Xp, Yt), lm_mul_known_left(Y, Xpt)))
                e2 = lm_add(e2, lm_scal(FDL, lm_add(D1, D2)))
                tXX = lm_mul_known_left(X, Xp)
                tYY = lm_mul_known_left(Y, Yp)
                trXX = lx_add(tXX[0], tXX[3])
                trYY = lx_add(tYY[0], tYY[3])
                rows = []
                for M in (e1, e2):
                    for ent in M:
                        rows.extend(v for v in ent.values() if v)
                rows.extend(v for v in trXX.values() if v)
                rows.extend(v for v in trYY.values() if v)
                cons, part, null = gf2_solve(rows, nvar)
                if not cons:
                    continue
                stats['lin_ok'] += 1
                if len(null) > 18:
                    stats['skipped'] += 1
                    say('  skipped: a null space of dimension %d' % len(null))
                    continue
                for kk in range(1 << len(null)):
                    a = part
                    for t in range(len(null)):
                        if kk >> t & 1:
                            a ^= null[t]
                    p, q, r = (poly_from(a, idxX[e]) for e in range(3))
                    Xpv = (p, q, r, p ^ detX)
                    p2, q2, r2 = (poly_from(a, idxY[e]) for e in range(3))
                    Ypv = (p2, q2, r2, p2 ^ detY)
                    if fdet(Xpv) or fdet(Ypv):
                        continue
                    stats['sols'] += 1
                    Xptv = fpsi(psi2, Xpv)
                    Yptv = fpsi(psi1, Ypv)
                    Rv = fadd(fmm(Xpv, Yt), fmm(Y, Xptv))
                    Sv = fadd(fmm(Xpv, Yptv), fmm(Ypv, Xptv))
                    D1v = fadd(Xptv, Xpv)
                    if fadd(Sv, fadd(fsc(clmul(FDL, FDL), D1v), fsc(FDL, Rv))) != FZERO:
                        continue
                    stats['comm'] += 1
                    sep = (D == FZERO and all(j == 0 for x in Xpv for (i, j) in bits(x))
                           and all(i == 0 for x in Ypv for (i, j) in bits(x)))
                    stats['sep' if sep else 'nonsep'] += 1
    return stats


def section11():
    say('Section 11. Searches over F_2 with no parametrization.')
    n, pairs, ncomm, nonsep, ptbad, _ = search_box(1, 0, False)
    say('  box (1, 0): %d twists, %d pairs with matching D tested, %d commuting' % (n, pairs, ncomm))
    check('box (1, 0): 82 twists and 232 commuting pairs, as in an earlier run', n == 82 and ncomm == 232)
    check('box (1, 0): every commuting pair is separated', nonsep == 0)
    check('box (1, 0): every commuting pair has relative position at most 2 alpha at (0, 0) and at (1, 1) '
          '(Proposition 13.1.24(d))', ptbad == 0)
    if not SEARCH:
        say('  box (1, 1) and the search with D != 0 allowed run with the option --search')
        return
    stamp()
    n, pairs, ncomm, nonsep, ptbad, hist = search_box(1, 1, True)
    say('  box (1, 1): %d twists, %d pairs with matching D tested, %d commuting; diagonal pole orders %s'
        % (n, pairs, ncomm, sorted(hist.items())))
    check('box (1, 1): 1,190 twists and 838 commuting pairs, as in an earlier run', n == 1190 and ncomm == 838)
    check('box (1, 1): every commuting pair is separated', nonsep == 0)
    check('box (1, 1): every commuting pair has relative position at most 2 alpha at (0, 0) and at (1, 1)', ptbad == 0)
    check('box (1, 1): diagonal pole orders 0, 1, 2 for 46, 144, 648 pairs, as in an earlier run',
          hist == {0: 46, 1: 144, 2: 648})
    stamp()
    st = search_lin(2, 1)
    say('  search with D != 0 allowed: %s' % st)
    check('the search with D != 0 allowed reproduces an earlier run: 2,097,152 pairs, 134,144 pass the four lines, '
          '512 consistent linear systems, one skipped, 25,672 solutions, 12,576 commuting',
          st['pairs'] == 2097152 and st['line_ok'] == 134144 and st['lin_ok'] == 512 and st['skipped'] == 1
          and st['sols'] == 25672 and st['comm'] == 12576)
    check('every commuting pair of that search is separated', st['nonsep'] == 0 and st['sep'] == 12576)


# ----------------------------------------------------------------------------------------------------- Section 12
def section12():
    say('Section 12. The first-order solution of Section 8 within pairs of degree at most 2 in s2.')
    F = [sp.Function('x0_%d' % k)(s1) for k in range(4)] + [sp.Function('x1_%d' % k)(s1) for k in range(4)] \
        + [sp.Function('x2_%d' % k)(s1) for k in range(4)] + [sp.Function('y1_%d' % k)(s1) for k in range(4)] \
        + [sp.Function('y2_%d' % k)(s1) for k in range(4)]
    M0, M1, M2, Y1, Y2 = [sp.Matrix(2, 2, F[4 * k:4 * k + 4]) for k in range(5)]

    def h1(M):
        return M.subs(s1, s1 ** 2)

    Xg = M0 + s2 * M1 + s2 ** 2 * M2
    Yg = s2 * Y1 + s2 ** 2 * Y2
    lhs = (Xg.subs(s2, s2 ** 2) - Xg) - (h1(Yg) - Yg)
    rhs = s2 ** 4 * M2 + s2 ** 2 * (M1 - M2 - h1(Y2) + Y2) + s2 * (Y1 - h1(Y1) - M1)
    check('for X = X0 + s2 X1 + s2^2 X2 and Y = s2 Y1 + s2^2 Y2 with entries in s1 alone, (X~ - X) - (Y~ - Y) = '
          's2^4 X2 + s2^2 (X1 - X2 - psi1(Y2) + Y2) + s2 (Y1 - psi1(Y1) - X1); so L gives X2 = 0, X1 = Y1 - psi1(Y1) '
          'and psi1(Y1 + Y2) = Y1 + Y2, i.e. Y1 + Y2 = c constant', mzero(lhs - rhs))
    e1, e2, e3 = sp.symbols('e1 e2 e3')
    eta = sp.Matrix([[e1, e2], [e3, -e1]])
    g = I2 + s1 * N0
    gi = I2 - s1 * N0
    y = (g * eta * gi).applyfunc(sp.expand)
    f = s1 ** 3 - s1 ** 2
    X = (f * N0 + s2 * (y - h1(y))).applyfunc(sp.expand)
    c = gen('cc')
    Y = ((s2 - s2 ** 2) * y + s2 ** 2 * c).applyfunc(sp.expand)
    check('so the pairs with X and Y of degree at most 2 in s2 that satisfy L and reduce modulo s2^2 to the solution '
          'of Section 8 are X = f N0 + s2 (y - psi1(y)) and Y = (s2 - s2^2) y + s2^2 c, c constant; these satisfy L',
          mzero((X.subs(s2, s2 ** 2) - X) - (h1(Y) - Y)) and mzero(coeff_s2(Y, 1) - y) and mzero(coeff_s2(Y, 0)))
    x1, x2, x3 = X[0, 0], X[0, 1], X[1, 0]
    p, q, r = sp.symbols('p q r')
    Xp = sp.Matrix([[p, q], [r, -X.det() - p]])
    check('X has trace 0 and (2, 1) entry 0, and for every X\' with tr X\' = -det X, tr(X X\') = x2 r + x1 (2p - x1^2)',
          sp.expand(X.trace()) == 0 and sp.expand(x3) == 0
          and sp.expand((X * Xp).trace() - (x2 * r + x1 * (2 * p - x1 ** 2))) == 0)
    x1b = sp.expand(x1.subs(e3, 1))
    x2b = sp.expand(x2.subs(e3, 1))
    check('modulo 2 with e3 = 1 (for every e1, e2): x1 = s2 (s1 + s1^2) and x2 = s1^2 (1 + s1)(1 + s2 + s1 s2)',
          zero_mod2(x1b - s2 * (s1 + s1 ** 2)) and zero_mod2(x2b - s1 ** 2 * (1 + s1) * (1 + s2 + s1 * s2)))
    rem = sp.reduced(sp.expand((s2 * (s1 + s1 ** 2)) ** 3), [sp.expand(s1 ** 2 * (1 + s1) * (1 + s2 + s1 * s2))],
                     s1, s2, modulus=2)[1]
    check('modulo 2, x2 does not divide x1^3 (the remainder on division by the single polynomial x2 is not zero), '
          'so tr(X X\') = 0 has no solution X\' over F_2, and for e3 odd none over Z: the first twist is not a twist '
          'bounded by 2 alpha for any X\'', sp.expand(rem) != 0)
    if not SEARCH:
        say('  the two families of the open case run with the option --search')
        return
    stamp()
    st_i, skipped_ok = family_search('i')
    say('  family (i), X0 = (s1^2 + s1^3) N0, y of degree at most 2, c constant, over F_2: %s' % st_i)
    check('family (i): 4,096 pairs; 2,816 fail the four lines, 1,264 have no X\', Y\' in the boxes, 16 have a null '
          'space above 18, and no commuting pair is found',
          st_i == {'pairs': 4096, 'lines_fail': 2816, 'inconsistent': 1264, 'skipped': 16})
    check('family (i): in each of the 16 skipped pairs, X is a non-zero multiple of N0 and Y a multiple of N0',
          skipped_ok)
    stamp()
    st_ii, _ = family_search('ii')
    say('  family (ii), y of Section 8 with e3 = 1, X0 of degree at most 3, c constant, over F_2: %s' % st_ii)
    check('family (ii): 131,072 pairs; 122,368 fail the four lines, 8,684 have no X\', Y\' in the boxes, 20 have a '
          'consistent system, and none of these has a commuting solution',
          st_ii == {'pairs': 131072, 'lines_fail': 122368, 'inconsistent': 8684, 'solved': 20})


def f2_omega(M, Z):
    return clmul(M[1], Z[2]) ^ clmul(M[2], Z[1])


def f2_restr(f, which, val):
    r = 0
    for i, j in bits(f):
        if which == 2:
            if val == 0 and j > 0:
                continue
            r ^= bit(i, 0)
        else:
            if val == 0 and i > 0:
                continue
            r ^= bit(0, j)
    return r


def f2_lines_ok(X, Y):
    for which in (1, 2):
        for val in (0, 1):
            Xl = tuple(f2_restr(e, which, val) for e in X)
            Yl = tuple(f2_restr(e, which, val) for e in Y)
            if f2_omega(Xl, Yl) != 0:
                return False
    return True


def f2_solve_pair(X, Y, bx, by, maxnull=18):
    """X', Y' with entries in the boxes bx, by (bidegrees in s1, s2) from E1, E2, tr(X X') = tr(Y Y') = 0, then
    det X' = det Y' = 0 and E3; X' = [[p, q], [r, p + det X]] and Y' likewise."""
    boxX = [(i, j) for i in range(bx[0] + 1) for j in range(bx[1] + 1)]
    boxY = [(i, j) for i in range(by[0] + 1) for j in range(by[1] + 1)]
    nuX = 3 * len(boxX)
    nvar = nuX + 3 * len(boxY)

    def unknown_mat(offset, bxx, det):
        ent = []
        for e in range(3):
            d = {}
            for t, (i, j) in enumerate(bxx):
                d[mono(i, j)] = 1 << (offset + e * len(bxx) + t + 1)
            ent.append(d)
        pp, qq, rr = ent
        return (pp, qq, rr, lx_add(pp, lx_const(det)))

    idxX = [[(1 + e * len(boxX) + t, bit(i, j)) for t, (i, j) in enumerate(boxX)] for e in range(3)]
    idxY = [[(1 + nuX + e * len(boxY) + t, bit(i, j)) for t, (i, j) in enumerate(boxY)] for e in range(3)]
    detX, detY = fdet(X), fdet(Y)
    Xp = unknown_mat(0, boxX, detX)
    Yp = unknown_mat(nuX, boxY, detY)
    Xt, Yt = fpsi(psi2, X), fpsi(psi1, Y)
    D = fadd(Xt, X)
    if D != fadd(Yt, Y):
        raise ValueError('L fails')
    Xpt, Ypt = lm_psi(Xp, 2), lm_psi(Yp, 1)
    D1, D2 = lm_add(Xpt, Xp), lm_add(Ypt, Yp)
    P = fadd(fmm(X, Yt), fmm(Y, Xt))
    e1 = lm_add(lm_add(D1, D2), lm_const(fadd(P, fsc(FDL, D))))
    e2 = lm_add(lm_add(lm_mul_known_left(X, Ypt), lm_mul_known_right(Yp, Xt)),
                lm_add(lm_mul_known_right(Xp, Yt), lm_mul_known_left(Y, Xpt)))
    e2 = lm_add(e2, lm_scal(FDL, lm_add(D1, D2)))
    tXX = lm_mul_known_left(X, Xp)
    tYY = lm_mul_known_left(Y, Yp)
    rows = []
    for M in (e1, e2):
        for ent in M:
            rows.extend(v for v in ent.values() if v)
    rows.extend(v for v in lx_add(tXX[0], tXX[3]).values() if v)
    rows.extend(v for v in lx_add(tYY[0], tYY[3]).values() if v)
    cons, part, null = gf2_solve(rows, nvar)
    if not cons:
        return 'inconsistent', None
    if len(null) > maxnull:
        return 'skipped', len(null)
    sols = []
    for kk in range(1 << len(null)):
        a = part
        for t in range(len(null)):
            if kk >> t & 1:
                a ^= null[t]
        pp, qq, rr = (poly_from(a, idxX[e]) for e in range(3))
        Xpv = (pp, qq, rr, pp ^ detX)
        p2, q2, r2 = (poly_from(a, idxY[e]) for e in range(3))
        Ypv = (p2, q2, r2, p2 ^ detY)
        if fdet(Xpv) or fdet(Ypv):
            continue
        Xptv, Yptv = fpsi(psi2, Xpv), fpsi(psi1, Ypv)
        Rv = fadd(fmm(Xpv, Yt), fmm(Y, Xptv))
        Sv = fadd(fmm(Xpv, Yptv), fmm(Ypv, Xptv))
        D1v = fadd(Xptv, Xpv)
        if fadd(Sv, fadd(fsc(clmul(FDL, FDL), D1v), fsc(FDL, Rv))) != FZERO:
            continue
        sols.append((Xpv, Ypv))
    return 'solved', sols


def f2_poly_s1(k, n):
    v = 0
    for i in range(n):
        if k >> i & 1:
            v ^= bit(i, 0)
    return v


def family_search(which):
    """Over F_2: X = X0 + s2 (y + psi1(y)), Y = (s2 + s2^2) y + s2^2 c, the pairs of Section 12 with degree at most 2
    in s2. Family (i): X0 = (s1^2 + s1^3) N0, every traceless y of degree at most 2 in s1, every constant traceless c.
    Family (ii): y = eta + s1 I + s1^2 N0 (Section 8 with e3 = 1, modulo 2), every X0 of degree at most 3, every c.
    Boxes: X' in bidegree (8, 2), Y' in (4, 4)."""
    s1b, s2b = bit(1, 0), bit(0, 1)
    s2sq = clmul(s2b, s2b)
    consts = [(a, b, e, a) for a in (0, 1) for b in (0, 1) for e in (0, 1)]
    N0f = (0, 1, 0, 0)
    st = {'pairs': 0}
    skipped_ok = True

    def one(X0, y, c):
        nonlocal skipped_ok
        st['pairs'] += 1
        X = fadd(X0, fsc(s2b, fadd(y, fpsi(psi1, y))))
        Y = fadd(fsc(s2b ^ s2sq, y), fsc(s2sq, c))
        if not f2_lines_ok(X, Y):
            st['lines_fail'] = st.get('lines_fail', 0) + 1
            return
        res, sols = f2_solve_pair(X, Y, (8, 2), (4, 4))
        st[res] = st.get(res, 0) + 1
        if res == 'skipped':
            if not (X != FZERO and X[0] == X[2] == X[3] == 0 and Y[0] == Y[2] == Y[3] == 0):
                skipped_ok = False
        if res == 'solved':
            for Xpv, Ypv in sols:
                st['commuting'] = st.get('commuting', 0) + 1
                if involves_s2((X, Xpv)) or involves_s1((Y, Ypv)):
                    st['NONSEPARATED'] = st.get('NONSEPARATED', 0) + 1
                    say('  a non-separated commuting pair: %s %s' % (((X, Xpv), (Y, Ypv)),))

    if which == 'i':
        X0 = fsc(bit(2, 0) ^ bit(3, 0), N0f)
        for a in range(8):
            for b in range(8):
                for e in range(8):
                    y = (f2_poly_s1(a, 3), f2_poly_s1(b, 3), f2_poly_s1(e, 3), f2_poly_s1(a, 3))
                    for c in consts:
                        one(X0, y, c)
    else:
        for e1 in (0, 1):
            for e2 in (0, 1):
                y = (e1 ^ s1b, e2 ^ clmul(s1b, s1b), 1, e1 ^ s1b)
                for c in consts:
                    for a in range(16):
                        for b in range(16):
                            for e in range(16):
                                X0 = (f2_poly_s1(a, 4), f2_poly_s1(b, 4), f2_poly_s1(e, 4), f2_poly_s1(a, 4))
                                one(X0, y, c)
    return st, skipped_ok


def main():
    say('Lemma 13.1.22 to Corollary 13.1.25: commuting partial twists on O^2 bounded by 2 alpha at their legs.')
    say('python %s, sympy %s%s' % (sys.version.split()[0], sp.__version__, ', option --search' if SEARCH else ''))
    for section in (section1, section2, section3, section4, section5, section6, section7, section8, section9,
                    section10, section11, section12):
        guarded(section)
    say()
    say('%d checks, %d failed, %d sections stopped by an error; %.1f s'
        % (CHECKS, FAILURES, ERRORS, time.time() - START))
    sys.exit(0 if FAILURES == 0 and ERRORS == 0 else 1)


if __name__ == '__main__':
    main()
