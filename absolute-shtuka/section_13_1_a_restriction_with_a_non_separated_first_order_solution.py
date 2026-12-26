#!/usr/bin/env python3
"""
A restriction to the line s2 = 0 other than f N0 whose first-order system has a non-separated solution, which the
order 2 excludes at the first order k = 1: Proposition 13.1.35 (25 December 2026).

The question: whether the restrictions to the line s2 = 0 other than f N0 can be decided by the first-order
solver and a truncation lemma.

Written from a hand computation of 25 December 2026, after the run of section_13_1_the_restrictions_f_n0_have_separated_legs_for_every_f.py. One run of an earlier copy, which
differs from this program in its docstring only, passed its 12 checks in 3.0 s. Run it with plain python3 under
nice -n 10. Each section runs inside a guard. The helpers up to the line "the helpers of this program" are those of
section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py, unchanged.

Builds on: section_13_1_the_restrictions_f_n0_have_separated_legs_for_every_f.py (Proposition 13.1.34: the first-order system at a restriction (A1 restricted, I), with A0 = s1^2 I -
s1 X0 + X0' and B0 = X0 - 2 s1 I).

The restriction. On the line s2 = 0, A2 restricts to I and A1 to I + X0 u + X0' u^2 with X0 = 2 s1 H and
X0' = 2 s1^2 E, H = diag(1, -1), E = [[1, 1], [1, 1]]. Then A0 = s1^2 C with C = [[1, 2], [2, 5]], det C = 1, and
K = C - 3 I = [[-2, 2], [2, 2]] has trace zero, K^2 = 8 I and [C, K] = 0. J = [[0, -1], [1, 0]].

Pinned, all exact:
 Section 1. The restriction satisfies the determinant conditions of a twist bounded by 2 alpha; A0 = s1^2 C; the
   identities for C, K, J; [X0, K] = -8 s1 J; [E, H] != 0. The relations of Proposition 13.1.34(c) below the first order
   that is not separated have only the zero solution for constant coefficients, so those coefficients vanish.
 Section 2. The first-order solutions with entries of degree at most 4: one free constant mu, and the solution is
   (x, x', y, y') = mu (0, 8 s1 J, K, 0); for mu != 0 it is not separated (x' != 0).
 Section 3. At the first order k = 1, for every second-order coefficients (generic polynomials of degree at most 3),
   the coefficient of s2^2 T s1 in a b~ - b a~ has diagonal entries -16 mu^2 and 16 mu^2; so no commuting pair
   reduces to the first-order solution with mu != 0.

READING, open (may or may not be physics in terms of our current understanding): none is made here.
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


# -------------------------------------------------------------------------------- the helpers of this program
def genpoly(name, deg):
    ents = []
    for i in range(4):
        cs = sp.symbols('%s%d_0:%d' % (name, i, deg + 1))
        ents.append(sum((c * s1**j for j, c in enumerate(cs)), sp.Integer(0)))
    return sp.Matrix(2, 2, ents)


H = sp.Matrix([[1, 0], [0, -1]])
E = sp.Matrix([[1, 1], [1, 1]])
C0 = sp.Matrix([[1, 2], [2, 5]])
K0 = C0 - 3 * I2
J0 = sp.Matrix([[0, -1], [1, 0]])
X0r = 2 * s1 * H
Xp0r = 2 * s1**2 * E
mu = sp.Symbol('mu')


def section1():
    say('Section 1. The restriction X0 = 2 s1 H, X0\' = 2 s1^2 E, with A2 restricted to I.')
    dets = [X0r.trace(), Xp0r.trace() + X0r.det(), (X0r * Xp0r).trace(), Xp0r.det()]
    check('the determinant conditions hold: tr X0 = 0, tr X0\' = -det X0, tr(X0 X0\') = 0, det X0\' = 0',
          all(sp.expand(e) == 0 for e in dets))
    L, E1, E2, E3, dd, til = equations(X0r, Xp0r, Z2, Z2, 1)
    check('the restriction satisfies (L), (E1), (E2), (E3) on the line', all(sp.expand(e) == 0 for M in (L, E1, E2, E3) for e in M))
    A0 = s1**2 * I2 - s1 * X0r + Xp0r
    check('A0 = s1^2 C with C = [[1, 2], [2, 5]], det C = 1', mzero(A0 - s1**2 * C0) and C0.det() == 1)
    check('K = C - 3 I has trace zero, K^2 = 8 I, [C, K] = 0', K0.trace() == 0 and mzero(K0 * K0 - 8 * I2) and mzero(comm(C0, K0)))
    check('[X0, K] = -8 s1 J and [E, H] != 0', mzero(comm(X0r, K0) + 8 * s1 * J0) and not mzero(comm(E, H)))
    a, b, c, p, q, r, t = sp.symbols('ya yb yc qa qb qc qd')
    Yj = sp.Matrix([[a, b], [c, -a]])
    Ypj = sp.Matrix([[p, q], [r, t]])
    rel = list(comm(Yj, X0r)) + list(comm(X0r, Ypj) + comm(Xp0r, Yj)) + list(comm(Xp0r, Ypj) + s1 * comm(Xp0r, Yj))
    eqs = []
    for e in rel:
        e = sp.expand(e)
        if e != 0:
            eqs += list(sp.Poly(e, s1).coeffs())
    sol = sp.solve(eqs + [Ypj.trace()], [a, b, c, p, q, r, t], dict=True)
    check('below the first order that is not separated, constant coefficients with Y_(j-1) = 0 satisfy the relations '
          'of Proposition 13.1.34(c) only when Y_j = Y\'_j = 0 (so, by induction, all vanish)',
          sol == [{a: 0, b: 0, c: 0, p: 0, q: 0, r: 0, t: 0}])


def section2():
    say('Section 2. The first-order solutions with entries of degree at most 4.')
    B = 4
    unknowns = []

    def mat(name):
        ents = []
        for i in range(4):
            cs = sp.symbols('%s%d_0:%d' % (name, i, B + 1))
            unknowns.extend(cs)
            ents.append(sum((cc * s1**j for j, cc in enumerate(cs)), sp.Integer(0)))
        return sp.Matrix(2, 2, ents)
    x, p, y, q = mat('x'), mat('p'), mat('y'), mat('q')
    L, E1, E2, E3, dets, til = equations(X0r + s2 * x, Xp0r + s2 * p, s2 * y, s2 * q, 2)
    eqs = []
    for e in list(L) + list(E1) + list(E2) + list(E3) + dets:
        cc = coeff_s2(e, 1)
        if cc != 0:
            eqs += list(sp.Poly(cc, s1).coeffs())
    (tup,) = list(sp.linsolve(eqs, unknowns))
    sub = dict(zip(unknowns, tup))
    free = set()
    for tt in tup:
        free |= sp.sympify(tt).free_symbols & set(unknowns)
    xs, ps, ys, qs = [M.subs(sub).applyfunc(sp.expand) for M in (x, p, y, q)]
    say('  free constants: %d; y = %s, x\' = %s' % (len(free), list(ys), list(ps)))
    check('one free constant', len(free) == 1)
    if len(free) == 1:
        (fc,) = free
        m = sp.expand(ys[0, 1] / 2)
        check('the solutions are mu (0, 8 s1 J, K, 0), with mu = y12 / 2',
              mzero(xs) and mzero(qs) and mzero(ys - m * K0) and mzero(ps - 8 * m * s1 * J0))
    Xg, Xpg, Yg, Ypg = X0r, Xp0r + s2 * 8 * mu * s1 * J0, s2 * mu * K0, Z2
    check('for symbolic mu the jet (X0, X0\' + 8 mu s1 s2 J, mu s2 K, 0) holds through order 1', jet_holds(Xg, Xpg, Yg, Ypg, 1))
    check('for mu != 0 the coefficient of s2 in X\' is 8 mu s1 J, which is not zero, so the jet is not separated',
          not mzero(8 * s1 * J0))


def section3():
    say('Section 3. The order 2 at the first order k = 1.')
    x2, p2, y2, q2 = genpoly('u', 3), genpoly('v', 3), genpoly('w', 3), genpoly('z', 3)
    X = X0r + s2**2 * x2
    Xp = Xp0r + s2 * 8 * mu * s1 * J0 + s2**2 * p2
    Y = s2 * mu * K0 + s2**2 * y2
    Yp = s2**2 * q2
    a = (T - s1)**2 * I2 + (T - s1) * X + Xp
    b = (T - s2)**2 * I2 + (T - s2) * Y + Yp
    at = psi2(a, 3)
    bt = b.applyfunc(lambda e: sp.expand(e).subs(s1, s1**2))
    W = (a * bt - b * at).applyfunc(lambda e: coeff_s2(e, 2))
    check('a b~ - b a~ vanishes modulo s2^2 (the first-order solution)',
          all(coeff_s2(e, j) == 0 for e in (a * bt - b * at).applyfunc(sp.expand) for j in (0, 1)))
    Wt = W.applyfunc(lambda e: sp.expand(sp.expand(e).coeff(T, 1)).coeff(s1, 1))
    say('  coefficient of s2^2 T s1, diagonal: %s, %s' % (sp.factor(Wt[0, 0]), sp.factor(Wt[1, 1])))
    check('its diagonal entries are -16 mu^2 and 16 mu^2, whatever the second-order coefficients',
          sp.expand(Wt[0, 0] + 16 * mu**2) == 0 and sp.expand(Wt[1, 1] - 16 * mu**2) == 0)


def main():
    say('Proposition 13.1.35: a restriction other than f N0 with a non-separated first-order solution.')
    say('python %s, sympy %s' % (sys.version.split()[0], sp.__version__))
    for section in (section1, section2, section3):
        guarded(section)
    say()
    say('%d checks, %d failed, %d sections stopped by an error; %.1f s'
        % (CHECKS, FAILURES, ERRORS, time.time() - START))
    sys.exit(0 if FAILURES == 0 and ERRORS == 0 else 1)


if __name__ == '__main__':
    main()
