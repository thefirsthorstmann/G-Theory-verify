#!/usr/bin/env python3
"""
The determinant of the linear system of Section 13.1 is delta^8, separation is the untwisted commutation, and
the passage from the line s2 = 0 at the bases f N0: Theorem 13.1.28, Proposition 13.1.30 and Remark 13.1.31
(25 December 2026).

The question: whether separation passes from the four lines to the generic point of the diagonal, for e3 even over
Z, by the delta-adic method of Theorem 13.1.20, starting from the determinant of the linear system (L), (E1), (E2)
factored against delta. Theorem 13.1.28 and Proposition 13.1.30 settle the cases they state; Remark 13.1.31 gives
the step that remains open and its route.

Sixteen exploratory programs of 25 December preceded this program. An earlier draft of it, without the checks
modulo 2 of Section 3, the commutator of Section 5, the bases of Section 7 that are not coboundaries and the
first-order solutions of Section 10, ran in 457 s: 76 checks, 0 failed. The added checks were then run on their own
(Sections 3, 5 and 7, and the first-order solutions of Section 10): 41 checks, 0 failed. Run it with plain python3
(python3 -I hides the user site-packages that hold sympy), under nice -n 10, in the background. Each section runs
inside a guard: an error stops that section only, is printed with its traceback, and makes the exit status 1.

Builds on: section_13_1_commuting_partial_twists_bounded_by_two_alpha.py (the system L, E1, E2, E3 of Proposition 13.1.24(a); the line classification of 13.1.24(b), (c);
the first-order family of its Section 8, for the second open item after Remark 13.1.26); section_13_1_commuting_partial_twists_bounded_by_alpha_have_separated_legs.py (Theorem 13.1.20).

Setting. R = Z[s1, s2] or F_2[s1, s2]; psi1 sends s1 to s1^2 and psi2 sends s2 to s2^2, both fixing T. Partial
twists bounded by 2 alpha: A1 = I + X u + X' u^2, A2 = I + Y v + Y' v^2, u = 1/(T - s1), v = 1/(T - s2),
delta = s2 - s1; a = (T - s1)^2 A1 and b = (T - s2)^2 A2 are monic quadratic in T with det a = (T - s1)^4 and
det b = (T - s2)^4; a~ = psi2(a), b~ = psi1(b); the commutation is a b~ = b a~. D = X~ - X = Y~ - Y (this is L),
D1' = X~' - X', D2' = Y~' - Y'. With Y~ = Y + D, X~ = X + D, X~' = X' + D1', Y~' = Y' + D2', the equations E1, E2,
E3 are linear in (D, D1', D2'):

    M = [[delta + X - Y, -I, I], [X' - Y', delta - Y, delta + X], [delta X', delta^2 - delta Y + Y', -X']],
    C = ([Y, X], -[X, Y'] - [X', Y], [X', Y'] - delta [X', Y]),     M (D; D1'; D2') = C.

Phi(d, d1, d2) = b ((T - s1) d + d1) - a ((T - s2) d + d2), written in the coefficients of T^0, T^1, T^2 (the T^3
coefficient is d - d = 0), is the same map in another basis: Phi(D, D1', D2') = [a, b].

Checks, all exact; the expected outcome is in brackets.
 Section 1. The rows of M and C are E1, E2, E3 after L; det M = det Phi for generic matrices [ratio 1].
 Section 2. det M as a polynomial in an independent d in place of delta: monic of degree 8, no d^7 term, the d^6
   coefficient tr(X Y) for traceless X and Y.
 Section 3. On the three line types of Proposition 13.1.24(c), det M = d^8 identically in d modulo the determinant
   conditions: (T2) Y = Y' = 0; (T1) X = X' = 0; (U) all four matrices multiples of one square-zero matrix; and the
   same for the transposed matrices; (T2) and (T1) also modulo 2 (ideal membership over F_2), with a control.
 Section 4. The identity is a condition: a non-commuting configuration with det M != delta^8.
 Section 5. Along the first-order family of the closing list (X = f N0 + s2 (y - psi1(y)), Y = s2 y, X' = 0,
   Y' = s2 be N0, y = g eta g^-1, g = I + s1 N0, f = s1^3 - s1^2): det M - delta^8 = e3 s1^8 (s1 - 1) s2 modulo s2^2,
   and the same for M built from X~^T, X~'^T, Y~^T, Y~'^T [both]; modulo 2 with e3 = 1 it is s1^8 (s1 + 1) s2. The
   untwisted commutator C vanishes modulo s2^2 exactly when e1 = e3 = 0; for e3 = 0, e1 = 1 both identities hold
   modulo s2^2 while C does not vanish there.
 Section 6. The first-order solutions at the base f N0 are exactly that family [4 constants e1, e2, e3, be]; D is
   non-zero modulo s2^2 exactly when (e1, e3) != (0, 0); for e3 != 0, X is not a multiple of N0.
 Section 7. Bases X0 = f N0, X0' = 0: the three scalar equations of the twisted conjugation (s1 - f N0) psi1(q) =
   q (s1 - f N0); for f = s1 (psi1(gamma) - gamma), V = f N0 - s1 = -s1 g psi1(g)^-1 with g = I + gamma N0, and
   s1^2 - s1 f N0 = h^-1 s1^2 psi1(h) with h = I - gamma N0; the criterion for f to be of that form (f(0) = 0, the
   coefficient of s1 zero, and the sums of the coefficients of s1^(2^j m0 + 1) zero for each odd m0), on six f; the
   first-order solutions with entries of degree at most 6, for f = s1, s1^2, 1 + s1 [two constants, all separated]
   and for f = s1^3 - s1^2 [four constants].
 Section 8. Deviations at the base f = s1^3 - s1^2: first deviation at order k with separated lower orders; the
   order-k solution set (k = 2, computed anew) is the order-one family; the conditions at orders k + 1 and k + 2,
   with the constants eliminated: k = 1 [ideal (e3, e1 (e1^2 + 2 e1 + 2)); e1^2 + 2 e1 + 2 has discriminant -4];
   k = 2, 3, 4, 5 [ideal (e1, e3)]; for k = 3, 4, 5 the conditions are the same after renaming the constants.
 Section 9. det M - delta^8 at the first deviation order k = 1, 2, 3 is e3 s1^8 (s1 - 1) s2^k [and the row form].
 Section 10. The bases f = s1 (psi1(gamma) - gamma) for gamma = s1 + bb s1^2 with bb a symbol, gamma = s1^2 and
   gamma = s1^3: the order-1 solutions from the triangular solver [the four-parameter family], and the eliminations at
   k = 1, 2, 3 [the same ideals; bb is a variable of the Groebner basis, so the ideals hold for every value of bb].
 Section 11. A cross-check without the triangular solver: the order-2 and order-3 equations as one linear system
   with entries of degree at most 8 in s1, for (e1, e2, e3, be) = (1, 0, 0, 0) [inconsistent] and (0, 1, 0, 1)
   [consistent].

The ideals and counts in brackets were obtained in earlier runs; they are compared, not read.

READING, open (may or may not be physics in terms of our current understanding): none is made here; the program
pins the algebra of Theorem 13.1.28 to Remark 13.1.31 and the boundary of the open case.
"""
import sys
import time
import traceback
import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from sympy import QQ

START = time.time()
FAILURES = 0
CHECKS = 0
ERRORS = 0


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


# ------------------------------------------------------------------------------------------ symbols and helpers
T, s1, s2, d = sp.symbols('T s1 s2 d')
I2 = sp.eye(2)
Z2 = sp.zeros(2, 2)
N0 = sp.Matrix([[0, 1], [0, 0]])
e1, e2, e3, be = sp.symbols('e1 e2 e3 be')


def comm(A, B):
    return A * B - B * A


def mexp(M):
    return M.applyfunc(sp.expand)


def mzero(M):
    return all(sp.expand(e) == 0 for e in M)


def blk(rows):
    return sp.Matrix(sp.BlockMatrix(rows))


def Mmat(X, Xp, Y, Yp, dd):
    return blk([[dd * I2 + X - Y, -I2, I2], [Xp - Yp, dd * I2 - Y, dd * I2 + X],
                [dd * Xp, dd**2 * I2 - dd * Y + Yp, -Xp]])


def Cvec(X, Xp, Y, Yp, dd):
    return blk([[comm(Y, X)], [-comm(X, Yp) - comm(Xp, Y)], [comm(Xp, Yp) - dd * comm(Xp, Y)]])


def generic():
    x1, x2, x3, p1, p2, p3 = sp.symbols('x1 x2 x3 p1 p2 p3')
    y1, y2, y3, q1, q2, q3 = sp.symbols('y1 y2 y3 q1 q2 q3')
    X = sp.Matrix([[x1, x2], [x3, -x1]])
    Xp = sp.Matrix([[p1, p2], [p3, -X.det() - p1]])
    Y = sp.Matrix([[y1, y2], [y3, -y1]])
    Yp = sp.Matrix([[q1, q2], [q3, -Y.det() - q1]])
    return X, Xp, Y, Yp, (x1, x2, x3, p1, p2, p3), (y1, y2, y3, q1, q2, q3)


def psi1(M):
    return M.subs(s1, s1**2)


def trunc(e, K):
    e = sp.expand(e)
    if e == 0:
        return e
    P = sp.Poly(e, s2)
    return sum((c * s2**m[0] for m, c in zip(P.monoms(), P.coeffs()) if m[0] < K), sp.Integer(0))


def psi2(M, K):
    return M.applyfunc(lambda e: trunc(sp.expand(e).subs(s2, s2**2), K))


def coeff_s2(e, j):
    return sp.expand(sp.expand(e).coeff(s2, j))


def equations(X, Xp, Y, Yp, K):
    Xt, Xpt = psi2(X, K), psi2(Xp, K)
    Yt, Ypt = psi1(Y), psi1(Yp)
    de = s2 - s1
    D, D1, D2 = Xt - X, Xpt - Xp, Ypt - Yp
    L = D - (Yt - Y)
    E1 = X * Yt - Y * Xt + de * D - D1 + D2
    E2 = X * Ypt - Yp * Xt + Xp * Yt - Y * Xpt + de * (D1 + D2)
    E3 = Xp * Ypt - Yp * Xpt - de**2 * D1 - de * (Xp * Yt - Y * Xpt)
    dets = [X.trace(), Xp.trace() + X.det(), (X * Xp).trace(), Xp.det(),
            Y.trace(), Yp.trace() + Y.det(), (Y * Yp).trace(), Yp.det()]
    return L, E1, E2, E3, dets, (Xt, Xpt, Yt, Ypt)


def star_values(X, Xp, Y, Yp, tilded, K, orders):
    """det M - delta^8 and the row form (M built from X~^T, X~'^T, Y~^T, Y~'^T), truncated modulo s2^K, by the
    division-free Berkowitz algorithm in a polynomial ring; returns the s2^j coefficients for j in orders."""
    syms = set()
    for M in (X, Xp, Y, Yp) + tuple(tilded):
        for e in M:
            syms |= sp.sympify(e).free_symbols
    syms = [s1, s2] + sorted(syms - {s1, s2}, key=lambda s: s.name)
    Rg = ring([s.name for s in syms], QQ)[0]

    def tr(p):
        return Rg({m: c for m, c in p.items() if m[1] < K})

    def conv(M):
        return [[tr(Rg.from_expr(sp.expand(M[i, j]))) for j in range(M.cols)] for i in range(M.rows)]

    def berk(M):
        n = len(M)
        vect = [Rg(1), -M[0][0]]
        for r in range(1, n):
            A = [row[:r] for row in M[:r]]
            Rr = M[r][:r]
            Cc = [M[i][r] for i in range(r)]
            col = [Rg(1), -M[r][r]]
            AkC = Cc
            for _ in range(r):
                col.append(-tr(sum((Rr[l] * AkC[l] for l in range(r)), Rg(0))))
                AkC = [tr(sum((A[i][l] * AkC[l] for l in range(r)), Rg(0))) for i in range(r)]
            vect = [tr(sum((col[i - j] * vect[j] for j in range(len(vect)) if 0 <= i - j < len(col)), Rg(0)))
                    for i in range(r + 2)]
        return vect[-1] * (1 if n % 2 == 0 else -1)

    de = s2 - s1
    d8 = tr(Rg.from_expr(sp.expand(de**8)))
    Xt, Xpt, Yt, Ypt = tilded
    out = []
    for M in (Mmat(X, Xp, Y, Yp, de), Mmat(Xt.T, Xpt.T, Yt.T, Ypt.T, de)):
        ex = sp.expand((berk(conv(M)) - d8).as_expr())
        out.append([coeff_s2(ex, j) for j in orders])
    return out


# ------------------------------------------------------------------------- the triangular solver along s2 = 0
class Base:
    """A base f N0 on the line s2 = 0 with f = s1 (psi1(gamma) - gamma); g = I + gamma N0."""

    def __init__(self, gamma):
        self.gamma = sp.expand(gamma)
        self.g = I2 + self.gamma * N0
        self.gi = I2 - self.gamma * N0
        self.gh = I2 + self.gamma.subs(s1, s1**2) * N0
        self.f = sp.expand(s1 * (self.gamma.subs(s1, s1**2) - self.gamma))
        self.X0 = self.f * N0


def psi_inverse(h, conds):
    """psi1(c) - c = h for a polynomial c in s1 with c(0) = 0: h(0) = 0 and, for each odd m0, the sum of the
    coefficients of s1^(2^j m0) vanishes; these conditions are appended to conds."""
    h = sp.expand(h)
    if h == 0:
        return sp.Integer(0)
    P = sp.Poly(h, s1)
    dg = P.degree()
    co = {m[0]: c for m, c in zip(P.monoms(), P.coeffs())}
    conds.append(co.get(0, 0))
    c = {}
    for m0 in range(1, dg + 1, 2):
        run = sp.Integer(0)
        m = m0
        while m <= dg:
            run = run + co.get(m, 0)
            c[m] = -run
            m *= 2
        conds.append(run)
    return sp.expand(sum(c[m] * s1**m for m in c))


def div_s1(H, conds):
    out = sp.zeros(2, 2)
    for i in range(2):
        for j in range(2):
            h = sp.expand(H[i, j])
            conds.append(h.subs(s1, 0))
            out[i, j] = sp.expand((h - h.subs(s1, 0)) / s1)
    return out


def solve_Lambda(base, h, conds, cname):
    """V psi1(z) - z V = h with V = f N0 - s1 = -s1 g psi1(g)^-1: psi1(zeta) - zeta = -g^-1 h psi1(g) / s1 and
    z = g zeta g^-1, zeta = particular + a constant matrix C (returned symbolically)."""
    rhs = div_s1(mexp(-(base.gi * h * base.gh)), conds)
    zeta = rhs.applyfunc(lambda e: psi_inverse(e, conds))
    C = sp.Matrix(2, 2, sp.symbols(cname + '11 ' + cname + '12 ' + cname + '21 ' + cname + '22'))
    return mexp(base.g * (zeta + C) * base.gi), list(C)


def solve_order(base, X, Xp, Y, Yp, kk, with_star=False):
    """Solve the order-kk equations (the lower orders given): E3 gives X'_kk, E2 gives Y'_kk, E1 gives Y_kk and L
    gives X_kk. Returns the new jets, the new constants and the conditions (solvability, determinant conditions
    and, optionally, the two determinant identities at order kk)."""
    K = kk + 1
    L, E1, E2, E3, dets, til = equations(X, Xp, Y, Yp, K)
    RL = L.applyfunc(lambda e: coeff_s2(e, kk))
    R1 = E1.applyfunc(lambda e: coeff_s2(e, kk))
    R2 = E2.applyfunc(lambda e: coeff_s2(e, kk))
    R3 = E3.applyfunc(lambda e: coeff_s2(e, kk))
    conds = []
    p = div_s1(div_s1(-R3, conds), conds)
    q, Wc = solve_Lambda(base, mexp(-R2 - s1 * p), conds, 'W%d_' % kk)
    y, Hc = solve_Lambda(base, mexp(-(R1 + p + psi1(q) - q + s1 * RL)), conds, 'H%d_' % kk)
    x = mexp(y - psi1(y) + RL)
    Xn, Xpn, Yn, Ypn = X + s2**kk * x, Xp + s2**kk * p, Y + s2**kk * y, Yp + s2**kk * q
    L, E1, E2, E3, dets, til = equations(Xn, Xpn, Yn, Ypn, K)
    for e in dets:
        c = coeff_s2(e, kk)
        if c != 0:
            conds += list(sp.Poly(c, s1).coeffs())
    if with_star:
        for v in star_values(Xn, Xpn, Yn, Ypn, til, K, [kk]):
            if v[0] != 0:
                conds += list(sp.Poly(v[0], s1).coeffs())
    conds = [sp.expand(c) for c in conds if sp.expand(c) != 0]
    return (Xn, Xpn, Yn, Ypn), Wc + Hc, conds, (x, p, y, q)


def deviation_jet(base, k):
    """Orders 1..k-1 separated (Y_j = c_j N0, Y'_j = cp_j N0); order k the order-one family in e1, e2, e3, be."""
    X = base.X0.copy()
    Xp = sp.zeros(2, 2)
    Y = sp.zeros(2, 2)
    Yp = sp.zeros(2, 2)
    lower = []
    for j in range(1, k):
        cj, cpj = sp.symbols('c%d cp%d' % (j, j))
        lower += [cj, cpj]
        Y = Y + s2**j * cj * N0
        Yp = Yp + s2**j * cpj * N0
    eta = sp.Matrix([[e1, e2], [e3, -e1]])
    yk = mexp(base.g * eta * base.gi)
    X = X + s2**k * (yk - psi1(yk))
    Y = Y + s2**k * yk
    Yp = Yp + s2**k * be * N0
    return X, Xp, Y, Yp, lower


def jet_holds(X, Xp, Y, Yp, k):
    L, E1, E2, E3, dets, til = equations(X, Xp, Y, Yp, k + 1)
    ok = True
    for M in (L, E1, E2, E3):
        for e in M:
            for j in range(k + 1):
                ok = ok and coeff_s2(e, j) == 0
    for e in dets:
        for j in range(k + 1):
            ok = ok and coeff_s2(e, j) == 0
    return ok


def eliminate(conds, unknowns):
    """The ideal of the conditions, linear in the unknown constants, intersected with the parameters (lex Groebner
    basis with the unknowns first, then e1, e3, then the other parameters)."""
    syms = set()
    for c in conds:
        syms |= c.free_symbols
    par = sorted(syms - set(unknowns), key=lambda s: s.name)
    rest = [p for p in par if p not in (e1, e3)]
    order = [u for u in unknowns if u in syms] + [e1, e3] + rest
    G = sp.groebner(conds, *order, order='lex')
    elim = [g for g in G.exprs if not (g.free_symbols & set(unknowns))]
    return G, elim


def deviation_conditions(base, k, extra=2):
    X, Xp, Y, Yp, lower = deviation_jet(base, k)
    holds = jet_holds(X, Xp, Y, Yp, k)
    allc, unk = [], []
    for kk in range(k + 1, k + extra + 1):
        (X, Xp, Y, Yp), new, conds, _ = solve_order(base, X, Xp, Y, Yp, kk)
        allc += conds
        unk += new
    return holds, allc, unk


def coboundary_base(f):
    """True exactly when f = s1 (psi1(gamma) - gamma) for a polynomial gamma in Q[s1]: f(0) = 0 and f / s1 lies in
    the image of psi1 - 1 (the conditions of psi_inverse)."""
    f = sp.expand(f)
    if f == 0:
        return True
    if f.subs(s1, 0) != 0:
        return False
    conds = []
    psi_inverse(sp.expand(f / s1), conds)
    return all(sp.expand(c) == 0 for c in conds)


def order1_kernel_bounded(f, B):
    """The first-order solutions at the base (f N0, 0, 0, 0) with polynomial entries of degree at most B in s1,
    by undetermined coefficients: returns whether the base holds at order 0, the number of free constants, and the
    general solution (x, p, y, q)."""
    unknowns = []

    def mat(name):
        ents = []
        for i in range(4):
            cs = sp.symbols('%s%d_0:%d' % (name, i, B + 1))
            unknowns.extend(cs)
            ents.append(sum((c * s1**j for j, c in enumerate(cs)), sp.Integer(0)))
        return sp.Matrix(2, 2, ents)
    x, p, y, q = mat('x'), mat('p'), mat('y'), mat('q')
    L, E1, E2, E3, dets, til = equations(f * N0 + s2 * x, s2 * p, s2 * y, s2 * q, 2)
    eqs = []
    ok0 = True
    for e in list(L) + list(E1) + list(E2) + list(E3) + dets:
        ok0 = ok0 and coeff_s2(e, 0) == 0
        c = coeff_s2(e, 1)
        if c != 0:
            eqs += list(sp.Poly(c, s1).coeffs())
    (tup,) = list(sp.linsolve(eqs, unknowns))
    sub = dict(zip(unknowns, tup))
    free = set()
    for t in tup:
        free |= sp.sympify(t).free_symbols & set(unknowns)
    return (ok0, len(free)) + tuple(M.subs(sub).applyfunc(sp.expand) for M in (x, p, y, q))


# ------------------------------------------------------------------------------------------------- sections
def section1():
    say('Section 1. The linear system and the map Phi.')
    X, Xp, Y, Yp, xs, ys = generic()
    D, D1, D2 = [sp.Matrix(2, 2, sp.symbols(n + '_1:5')) for n in ('D', 'Da', 'Db')]
    de = s2 - s1
    Xt, Yt, Xpt, Ypt = X + D, Y + D, Xp + D1, Yp + D2
    E1 = X * Yt - Y * Xt + de * D - D1 + D2
    E2 = X * Ypt - Yp * Xt + Xp * Yt - Y * Xpt + de * (D1 + D2)
    E3 = Xp * Ypt - Yp * Xpt - de**2 * D1 - de * (Xp * Yt - Y * Xpt)
    lhs = Mmat(X, Xp, Y, Yp, de) * blk([[D], [D1], [D2]]) - Cvec(X, Xp, Y, Yp, de)
    check('the rows of M (D; D1\'; D2\') - C are E1, E2 and -E3, after L', mzero(lhs - blk([[E1], [E2], [-E3]])))
    a = (T - s1)**2 * I2 + (T - s1) * X + Xp
    b = (T - s2)**2 * I2 + (T - s2) * Y + Yp
    at, bt = (T - s1)**2 * I2 + (T - s1) * Xt + Xpt, (T - s2)**2 * I2 + (T - s2) * Yt + Ypt
    Phi_of = mexp(b * ((T - s1) * D + D1) - a * ((T - s2) * D + D2))
    check('a b~ - b a~ = [a, b] - Phi(D, D1\', D2\') identically',
          mzero(mexp(a * bt - b * at) - mexp(comm(a, b) - Phi_of)))
    check('the T^3 coefficient of Phi(D, D1\', D2\') is zero', mzero(Phi_of.applyfunc(lambda e: sp.expand(e).coeff(T, 3))))
    # the 6 x 6 matrix of Phi on one column (d; d1; d2) -> (T^0, T^1, T^2 coefficients)
    dv = sp.symbols('v1:7')
    dcol, d1col, d2col = sp.Matrix(dv[0:2]), sp.Matrix(dv[2:4]), sp.Matrix(dv[4:6])
    w = mexp(b * ((T - s1) * dcol + d1col) - a * ((T - s2) * dcol + d2col))
    rows = []
    for k in range(3):
        for i in range(2):
            ek = sp.expand(w[i]).coeff(T, k)
            rows.append([sp.expand(ek).coeff(v) for v in dv])
    Phi = sp.Matrix(rows)
    t0 = time.time()
    dM = sp.expand(Mmat(X, Xp, Y, Yp, de).det(method='berkowitz'))
    dP = sp.expand(Phi.det(method='berkowitz'))
    say('  det M and det Phi expanded (%.1f s); %d and %d terms' % (time.time() - t0, len(dM.args), len(dP.args)))
    check('det M = det Phi for generic X, X\', Y, Y\' (tr X = tr Y = 0, tr X\' = -det X, tr Y\' = -det Y)',
          sp.expand(dM - dP) == 0)


def section2():
    say('Section 2. det M as a polynomial in an independent d.')
    X, Xp, Y, Yp, xs, ys = generic()
    dM = sp.Poly(sp.expand(Mmat(X, Xp, Y, Yp, d).det(method='berkowitz')), d)
    check('degree 8 in d, leading coefficient 1', dM.degree() == 8 and dM.LC() == 1)
    check('no d^7 term', sp.expand(dM.coeff_monomial(d**7)) == 0)
    c6 = sp.expand(dM.coeff_monomial(d**6))
    check('the d^6 coefficient is tr(X Y)', sp.expand(c6 - (X * Y).trace()) == 0)


def section3():
    say('Section 3. det M = d^8 on the three line types, modulo the determinant conditions.')
    X, Xp, Y, Yp, xs, ys = generic()
    GX = sp.groebner([sp.expand((X * Xp).trace()), sp.expand(Xp.det())], *xs, d, order='grevlex')
    GY = sp.groebner([sp.expand((Y * Yp).trace()), sp.expand(Yp.det())], *ys, d, order='grevlex')
    e = sp.expand(Mmat(X, Xp, Z2, Z2, d).det(method='berkowitz') - d**8)
    check('(T2) Y = Y\' = 0: det M - d^8 lies in the ideal of tr(X X\') and det X\'', GX.reduce(e)[1] == 0)
    e = sp.expand(Mmat(X.T, Xp.T, Z2, Z2, d).det(method='berkowitz') - d**8)
    check('(T2) transposed: the same for X^T, X\'^T', GX.reduce(e)[1] == 0)
    e = sp.expand(Mmat(Z2, Z2, Y, Yp, d).det(method='berkowitz') - d**8)
    check('(T1) X = X\' = 0: det M - d^8 lies in the ideal of tr(Y Y\') and det Y\'', GY.reduce(e)[1] == 0)
    e = sp.expand(Mmat(Z2, Z2, Y.T, Yp.T, d).det(method='berkowitz') - d**8)
    check('(T1) transposed', GY.reduce(e)[1] == 0)
    gens = tuple(xs) + (d,)
    G2 = sp.groebner([sp.expand((X * Xp).trace()), sp.expand(Xp.det())], *gens, order='grevlex', modulus=2)
    for name, args in (('(T2)', (X, Xp, Z2, Z2)), ('(T2) transposed', (X.T, Xp.T, Z2, Z2)),
                       ('(T1), second twist written X, X\'', (Z2, Z2, X, Xp)),
                       ('(T1) transposed, second twist written X, X\'', (Z2, Z2, X.T, Xp.T))):
        e = sp.expand(Mmat(*args, d).det(method='berkowitz') - d**8)
        r = G2.reduce(sp.Poly(e, *gens, modulus=2).as_expr())[1]
        check('%s modulo 2: det M - d^8 lies in the ideal of tr(X X\') and det X\' over F_2' % name,
              sp.Poly(r, *gens, modulus=2).is_zero)
    r = G2.reduce(sp.Poly(xs[0] * d, *gens, modulus=2).as_expr())[1]
    check('control: x1 d does not lie in that ideal over F_2', not sp.Poly(r, *gens, modulus=2).is_zero)
    mu, n1, n2, xx, xp, yy, yp = sp.symbols('mu n1 n2 xx xp yy yp')
    N = mu * sp.Matrix([n1, n2]) * sp.Matrix([[-n2, n1]])
    check('N = mu n (J n)^T is square-zero', mzero(N * N))
    e = sp.expand(Mmat(xx * N, xp * N, yy * N, yp * N, d).det(method='berkowitz') - d**8)
    check('(U) all four matrices multiples of N: det M = d^8 identically', e == 0)
    e = sp.expand(Mmat(xx * N.T, xp * N.T, yy * N.T, yp * N.T, d).det(method='berkowitz') - d**8)
    check('(U) transposed', e == 0)


def section4():
    say('Section 4. A non-commuting configuration: the identity is a condition.')
    X, Xp, Y, Yp = s1 * N0, Z2, s2 * N0.T, Z2
    de = s2 - s1
    e = sp.factor(Mmat(X, Xp, Y, Yp, de).det(method='berkowitz') - de**8)
    say('  X = s1 N0, Y = s2 N0^T, X\' = Y\' = 0: det M - delta^8 = %s' % e)
    check('it is non-zero', e != 0)
    check('and the pair does not commute: [X, Y] != 0', not mzero(comm(X, Y)))


def section5():
    say('Section 5. The two identities to first order along the family of the closing list.')
    base = Base(s1)
    X, Xp, Y, Yp, lower = deviation_jet(base, 1)
    check('the family holds modulo s2^2 for every e1, e2, e3, be', jet_holds(X, Xp, Y, Yp, 1))
    L, E1, E2, E3, dets, til = equations(X, Xp, Y, Yp, 2)
    st = star_values(X, Xp, Y, Yp, til, 2, [0, 1])
    for name, v in zip(('det M - delta^8', 'the row form'), st):
        say('  %s modulo s2^2: %s + s2 (%s)' % (name, sp.factor(v[0]), sp.factor(v[1])))
        check('%s: order 0 vanishes, order 1 is e3 s1^8 (s1 - 1)' % name,
              v[0] == 0 and sp.expand(v[1] - e3 * s1**8 * (s1 - 1)) == 0)
    v1 = sp.Poly(st[0][1].subs({e3: 1}), s1, modulus=2)
    check('modulo 2 with e3 = 1 the order-1 coefficient is s1^8 (s1 + 1), non-zero',
          v1 == sp.Poly(s1**9 + s1**8, s1, modulus=2))
    Cv = Cvec(X, Xp, Y, Yp, s2 - s1)
    C0 = Cv.applyfunc(lambda e: coeff_s2(e, 0))
    C1 = Cv.applyfunc(lambda e: coeff_s2(e, 1))
    say('  the untwisted commutator C modulo s2^2: s2 times %s' % list(C1.applyfunc(sp.factor)))
    check('C vanishes at order 0, and at order 1 exactly when e1 = e3 = 0',
          mzero(C0) and sp.solve(list(C1), [e1, e3], dict=True) == [{e1: 0, e3: 0}])
    check('for e3 = 0 and e1 = 1 both identities hold modulo s2^2 while C does not vanish modulo s2^2',
          sp.expand(st[0][1].subs(e3, 0)) == 0 and sp.expand(st[1][1].subs(e3, 0)) == 0
          and not mzero(C1.subs({e3: 0, e1: 1})))


def section6():
    say('Section 6. The first-order solutions at the base f N0, f = s1^3 - s1^2.')
    base = Base(s1)
    check('f = s1^3 - s1^2', sp.expand(base.f - (s1**3 - s1**2)) == 0)
    (X, Xp, Y, Yp), unk, conds, parts = solve_order(base, base.X0, Z2, Z2, Z2, 1)
    sol = sp.solve(conds, unk, dict=True)
    check('the order-1 conditions are consistent, with one solution family', len(sol) == 1)
    sol = sol[0]
    free = [u for u in unk if u not in sol]
    say('  constants left free: %s' % free)
    check('four constants are left free', len(free) == 4)
    x, p, y, q = [M.applyfunc(lambda e: sp.expand(e.subs(sol))) for M in parts]
    H = sp.Matrix(2, 2, sp.symbols('H1_11 H1_12 H1_21 H1_22')).subs(sol)
    W = sp.Matrix(2, 2, sp.symbols('W1_11 W1_12 W1_21 W1_22')).subs(sol)
    say('  H = %s, W = %s' % (list(H), list(W)))
    check('W = be N0 for one free constant be, and H is traceless', W[0, 0] == 0 and W[1, 0] == 0 and W[1, 1] == 0
          and sp.expand(H.trace()) == 0)
    check('Y_1 = g H g^-1 and X_1 = Y_1 - psi1(Y_1), X\'_1 = 0, Y\'_1 = W',
          mzero(y - base.g * H * base.gi) and mzero(x - (y - psi1(y))) and mzero(p) and mzero(q - W))
    # D modulo s2^2 and the correction of Result 12
    eta = sp.Matrix([[e1, e2], [e3, -e1]])
    yk = mexp(base.g * eta * base.gi)
    Dm = mexp(-(yk - psi1(yk)))
    say('  D modulo s2^2 is s2 times %s' % list(Dm.applyfunc(sp.factor)))
    check('D_1 = 0 exactly when e1 = e3 = 0', sp.solve(list(Dm), [e1, e3], dict=True) == [{e1: 0, e3: 0}])
    X1 = mexp(base.X0 + s2 * (yk - psi1(yk)))
    check('for e3 = 2, e1 = 0: D_1 != 0 and X is not a multiple of N0 (its (1, 1) entry is non-zero)',
          not mzero(Dm.subs({e3: 2, e1: 0})) and sp.expand(X1[0, 0].subs({e3: 2, e1: 0})) != 0)
    say('  (1, 1) entry of X modulo s2^2: %s' % sp.factor(X1[0, 0]))


def section7():
    say('Section 7. Bases X0 = f N0 with X0\' = 0: the twisted conjugation and the coboundary bases.')
    fsym = sp.Function('f')(s1)
    a_, b_, c_ = sp.Function('a')(s1), sp.Function('b')(s1), sp.Function('c')(s1)
    q = sp.Matrix([[a_, b_], [c_, -a_]])
    qh = q.subs(s1, s1**2)
    E = mexp((s1 * I2 - fsym * N0) * qh - q * (s1 * I2 - fsym * N0))
    ah, bh, ch = a_.subs(s1, s1**2), b_.subs(s1, s1**2), c_.subs(s1, s1**2)
    check('entry (2, 1): s1 (psi1(c) - c)', sp.expand(E[1, 0] - s1 * (ch - c_)) == 0)
    check('entry (1, 1): s1 (psi1(a) - a) - f psi1(c), and entry (2, 2) = -s1 (psi1(a) - a) + f c',
          sp.expand(E[0, 0] - (s1 * (ah - a_) - fsym * ch)) == 0 and sp.expand(E[1, 1] - (-s1 * (ah - a_) + fsym * c_)) == 0)
    check('entry (1, 2): s1 (psi1(b) - b) + f (psi1(a) + a)', sp.expand(E[0, 1] - (s1 * (bh - b_) + fsym * (ah + a_))) == 0)
    for gam in (s1, s1**2, s1 + s1**2, 3 * s1 - s1**2, s1**3):
        base = Base(gam)
        V = base.X0 - s1 * I2
        check('gamma = %s: V = f N0 - s1 = -s1 g psi1(g)^-1' % gam, mzero(V + s1 * base.g * (I2 - base.gamma.subs(s1, s1**2) * N0)))
        h = I2 - base.gamma * N0
        check('gamma = %s: s1^2 - s1 f N0 = h^-1 s1^2 psi1(h), h = I - gamma N0' % gam,
              mzero(s1**2 * I2 - s1 * base.f * N0 - mexp(h.inv() * s1**2 * psi1(h))))
    for f, expected in ((s1**3 - s1**2, True), (s1 * ((s1 + s1**2).subs(s1, s1**2) - s1 - s1**2), True),
                        (s1, False), (s1**2, False), (1 + s1, False), (s1**3 - s1, False)):
        check('f = %s: of the form s1 (psi1(gamma) - gamma) with gamma in Q[s1]: %s' % (sp.factor(f), expected),
              coboundary_base(f) == expected)
    for f, nfree, separated in ((s1, 2, True), (s1**2, 2, True), (1 + s1, 2, True), (s1**3 - s1**2, 4, False)):
        t0 = time.time()
        ok0, nf, x, p, y, q = order1_kernel_bounded(f, 6)
        sep = (mzero(x) and mzero(p) and y[0, 0] == 0 and y[1, 0] == 0 and y[1, 1] == 0 and not y[0, 1].has(s1)
               and q[0, 0] == 0 and q[1, 0] == 0 and q[1, 1] == 0 and not q[0, 1].has(s1))
        say('  f = %s: order-1 solutions with entries of degree at most 6: %d constants (%.1f s)' % (f, nf, time.time() - t0))
        check('f = %s: the base holds at order 0; %d free constants; the solutions are %s' % (
              f, nfree, 'all separated, (0, 0, e2 N0, be N0)' if separated else 'not all separated'),
              ok0 and nf == nfree and sep == separated)


def ideal_is(elim, target):
    A = sorted([sp.Poly(sp.expand(g), e1, e3).monic().as_expr() for g in elim], key=sp.default_sort_key)
    B = sorted([sp.Poly(sp.expand(g), e1, e3).monic().as_expr() for g in target], key=sp.default_sort_key)
    return [sp.expand(x) for x in A] == [sp.expand(x) for x in B]


def run_deviation(base, k, label):
    t0 = time.time()
    holds, conds, unk = deviation_conditions(base, k)
    G, elim = eliminate(conds, unk)
    say('  %s, k = %d: %d conditions at orders %d and %d; elimination ideal %s (%.1f s)'
        % (label, k, len(conds), k + 1, k + 2, [sp.factor(g) for g in elim], time.time() - t0))
    check('%s, k = %d: the jet with the order-one family at order %d holds through order %d' % (label, k, k, k), holds)
    if k == 1:
        check('%s, k = 1: the ideal is (e3, e1 (e1^2 + 2 e1 + 2)); e1 alone is not in it' % label,
              ideal_is(elim, [e3, e1 * (e1**2 + 2 * e1 + 2)]) and not G.contains(e1))
    else:
        check('%s, k = %d: the ideal is (e1, e3)' % (label, k), ideal_is(elim, [e1, e3]))
    return conds, unk


def section8():
    say('Section 8. Deviations at the base f = s1^3 - s1^2.')
    base = Base(s1)
    # the order-k solution set computed anew, k = 2, with separated order 1
    c1, cp1 = sp.symbols('c1 cp1')
    X, Xp, Y, Yp = base.X0, Z2, s2 * c1 * N0, s2 * cp1 * N0
    check('the separated jet of order 1 holds through order 1', jet_holds(X, Xp, Y, Yp, 1))
    (Xn, Xpn, Yn, Ypn), unk, conds, parts = solve_order(base, X, Xp, Y, Yp, 2)
    sol = sp.solve(conds, unk, dict=True)
    free = [u for u in unk if u not in sol[0]] if len(sol) == 1 else None
    check('k = 2 computed anew: the order-2 solutions form a family with four free constants', free is not None and len(free) == 4)
    if free is not None:
        x, p, y, q = [M.applyfunc(lambda e: sp.expand(e.subs(sol[0]))) for M in parts]
        H = sp.Matrix(2, 2, sp.symbols('H2_11 H2_12 H2_21 H2_22')).subs(sol[0])
        check('k = 2 computed anew: Y_2 = g H g^-1 with H traceless, X_2 = Y_2 - psi1(Y_2), X\'_2 = 0, Y\'_2 a multiple of N0',
              mzero(y - base.g * H * base.gi) and sp.expand(H.trace()) == 0 and mzero(x - (y - psi1(y))) and mzero(p)
              and q[0, 0] == 0 and q[1, 0] == 0 and q[1, 1] == 0)
    check('e1^2 + 2 e1 + 2 has discriminant -4, so no rational root', sp.discriminant(e1**2 + 2 * e1 + 2, e1) == -4)
    normalized = {}
    for k in (1, 2, 3, 4, 5):
        conds, unk = run_deviation(base, k, 'gamma = s1')
        if k >= 3:
            ren = {}
            for u in unk:
                nm = u.name
                ren[u] = sp.Symbol(nm.replace('W%d_' % (k + 1), 'Wa_').replace('H%d_' % (k + 1), 'Ha_')
                                   .replace('W%d_' % (k + 2), 'Wb_').replace('H%d_' % (k + 2), 'Hb_'))
            normalized[k] = set(sp.srepr(sp.expand(c.subs(ren))) for c in conds)
    check('k = 3, 4, 5: the conditions at orders k + 1 and k + 2 are the same after renaming the constants',
          normalized[3] == normalized[4] == normalized[5])


def section9():
    say('Section 9. det M - delta^8 at the first deviation order.')
    base = Base(s1)
    for k in (1, 2, 3):
        X, Xp, Y, Yp, lower = deviation_jet(base, k)
        L, E1, E2, E3, dets, til = equations(X, Xp, Y, Yp, k + 1)
        st = star_values(X, Xp, Y, Yp, til, k + 1, list(range(k + 1)))
        for name, v in zip(('det M - delta^8', 'the row form'), st):
            check('k = %d, %s: orders below k vanish and order k is e3 s1^8 (s1 - 1)' % (k, name),
                  all(c == 0 for c in v[:k]) and sp.expand(v[k] - e3 * s1**8 * (s1 - 1)) == 0)


def section10():
    say('Section 10. Other coboundary bases f = s1 (psi1(gamma) - gamma).')
    bb = sp.Symbol('bb')
    for gam in (s1 + bb * s1**2, s1**2, s1**3):
        base = Base(gam)
        (X, Xp, Y, Yp), unk, conds, parts = solve_order(base, base.X0, Z2, Z2, Z2, 1)
        sol = sp.solve(conds, unk, dict=True)
        ok = len(sol) == 1
        if ok:
            free = [u for u in unk if u not in sol[0]]
            x, p, y, q = [M.applyfunc(lambda e: sp.expand(e.subs(sol[0]))) for M in parts]
            H = sp.Matrix(2, 2, sp.symbols('H1_11 H1_12 H1_21 H1_22')).subs(sol[0])
            ok = (len(free) == 4 and mzero(y - base.g * H * base.gi) and sp.expand(H.trace()) == 0
                  and mzero(x - (y - psi1(y))) and mzero(p) and q[0, 0] == 0 and q[1, 0] == 0 and q[1, 1] == 0
                  and not q[0, 1].has(s1))
        check('gamma = %s: the order-1 solutions are the four-parameter family (Y_1 = g H g^-1 with H traceless, '
              'X_1 = Y_1 - psi1(Y_1), X\'_1 = 0, Y\'_1 a constant multiple of N0)' % gam, ok)
        for k in (1, 2, 3):
            run_deviation(base, k, 'gamma = %s' % gam)


def section11():
    say('Section 11. Cross-check: orders 2 and 3 as one linear system, entries of degree at most 8 in s1.')
    Rg, S1, S2 = ring('s1,s2', QQ)
    K = 4
    B = 8

    def tr(p):
        return Rg({m: c for m, c in p.items() if m[1] < K})

    def p1(p):
        return Rg({(2 * m[0], m[1]): c for m, c in p.items()})

    def p2(p):
        return tr(Rg({(m[0], 2 * m[1]): c for m, c in p.items()}))

    def mm(A, Bm):
        return [[tr(A[i][0] * Bm[0][j] + A[i][1] * Bm[1][j]) for j in range(2)] for i in range(2)]

    def ad(A, Bm, sgn=1):
        return [[A[i][j] + sgn * Bm[i][j] for j in range(2)] for i in range(2)]

    def sc(c, A):
        return [[tr(c * A[i][j]) for j in range(2)] for i in range(2)]

    def ap(fn, A):
        return [[fn(A[i][j]) for j in range(2)] for i in range(2)]

    def run(E1v, E2v, E3v, BEv):
        f = S1**3 - S1**2
        y = [[Rg(E1v) + Rg(E3v) * S1, Rg(E2v) - 2 * E1v * S1 - E3v * S1**2], [Rg(E3v), Rg(-E1v) - E3v * S1]]
        yh = ap(p1, y)
        nunk = 2 * 14 * (B + 1)

        def build(u):
            P = [sum((Rg(u[i * (B + 1) + j]) * S1**j for j in range(B + 1)), Rg(0)) for i in range(28)]

            def mats(o):
                return ([[P[o], P[o + 1]], [P[o + 2], -P[o]]], [[P[o + 3], P[o + 4]], [P[o + 5], P[o + 6]]],
                        [[P[o + 7], P[o + 8]], [P[o + 9], -P[o + 7]]], [[P[o + 10], P[o + 11]], [P[o + 12], P[o + 13]]])
            X2, P2, Y2, Q2 = mats(0)
            X3, P3, Y3, Q3 = mats(14)
            X = [[(f if (i, j) == (0, 1) else 0) + S2 * (y[i][j] - yh[i][j]) + S2**2 * X2[i][j] + S2**3 * X3[i][j]
                  for j in range(2)] for i in range(2)]
            Xp = [[S2**2 * P2[i][j] + S2**3 * P3[i][j] for j in range(2)] for i in range(2)]
            Y = [[S2 * y[i][j] + S2**2 * Y2[i][j] + S2**3 * Y3[i][j] for j in range(2)] for i in range(2)]
            Yp = [[(BEv * S2 if (i, j) == (0, 1) else 0) + S2**2 * Q2[i][j] + S2**3 * Q3[i][j] for j in range(2)]
                  for i in range(2)]
            return [ap(tr, M) for M in (X, Xp, Y, Yp)]

        def eqs(u):
            X, Xp, Y, Yp = build(u)
            Xt, Xpt, Yt, Ypt = ap(p2, X), ap(p2, Xp), ap(p1, Y), ap(p1, Yp)
            de = S2 - S1
            D, D1, D2 = ad(Xt, X, -1), ad(Xpt, Xp, -1), ad(Ypt, Yp, -1)
            out = sum(ad(D, ad(Yt, Y, -1), -1), [])
            P = ad(mm(X, Yt), mm(Y, Xt), -1)
            Q = ad(mm(X, Ypt), mm(Yp, Xt), -1)
            R = ad(mm(Xp, Yt), mm(Y, Xpt), -1)
            S = ad(mm(Xp, Ypt), mm(Yp, Xpt), -1)
            out += sum(ad(ad(ad(P, sc(de, D)), D1, -1), D2), [])
            out += sum(ad(ad(Q, R), sc(de, ad(D1, D2))), [])
            out += sum(ad(ad(S, sc(tr(de * de), D1), -1), sc(de, R), -1), [])
            for A, Ap in ((X, Xp), (Y, Yp)):
                tA = A[0][0] + A[1][1]
                tAp = Ap[0][0] + Ap[1][1]
                dA = tr(A[0][0] * A[1][1] - A[0][1] * A[1][0])
                dAp = tr(Ap[0][0] * Ap[1][1] - Ap[0][1] * Ap[1][0])
                AAp = mm(A, Ap)
                out += [tA, tr(tAp + dA), tr(AAp[0][0] + AAp[1][1]), dAp]
            return [tr(e) for e in out]

        MAXD = 8 * B + 80

        def vec(es):
            v = []
            for e in es:
                for m, c in e.items():
                    if m[1] < 2:
                        raise AssertionError('order 0 or 1 fails')
                for kk in (2, 3):
                    v += [e.get((i, kk), QQ(0)) for i in range(MAXD)]
            return v
        zero = [QQ(0)] * nunk
        base_v = vec(eqs(zero))
        cols = []
        for idx in range(nunk):
            u = list(zero)
            u[idx] = QQ(1)
            cols.append([a - b for a, b in zip(vec(eqs(u)), base_v)])
        rows, rhs = [], []
        for r in range(len(base_v)):
            row = [cols[c][r] for c in range(nunk)]
            if base_v[r] != 0 or any(x != 0 for x in row):
                rows.append(row)
                rhs.append([-base_v[r]])
        A = DomainMatrix(rows, (len(rows), nunk), QQ)
        Ab = A.hstack(DomainMatrix(rhs, (len(rhs), 1), QQ))
        return A.rank(), Ab.rank()
    ra, rab = run(1, 0, 0, 0)
    say('  (e1, e2, e3, be) = (1, 0, 0, 0): rank %d, augmented %d' % (ra, rab))
    check('(1, 0, 0, 0): inconsistent', rab == ra + 1)
    ra, rab = run(0, 1, 0, 1)
    say('  (e1, e2, e3, be) = (0, 1, 0, 1): rank %d, augmented %d' % (ra, rab))
    check('(0, 1, 0, 1): consistent', rab == ra)


def main():
    say('Theorem 13.1.28 to Remark 13.1.31: the determinant of the linear system is delta^8, and the bases f N0.')
    say('python %s, sympy %s' % (sys.version.split()[0], sp.__version__))
    for section in (section1, section2, section3, section4, section5, section6, section7, section8, section9,
                    section10, section11):
        guarded(section)
    say()
    say('%d checks, %d failed, %d sections stopped by an error; %.1f s'
        % (CHECKS, FAILURES, ERRORS, time.time() - START))
    sys.exit(0 if FAILURES == 0 and ERRORS == 0 else 1)


if __name__ == '__main__':
    main()
