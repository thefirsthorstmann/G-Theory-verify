#!/usr/bin/env python3
"""
The third case of the line, in which the four restricted matrices are multiples of N0 and neither twist restricts
to I: the first-order system solved, and the legs separated when omega is not s1^2 (psi1(kappa) - kappa):
Proposition 13.1.48 and the paragraph after its proof (25 December 2026).

The question: the third case of the line, by solving its first-order system (Remark 13.1.41); a proof, or an exact
statement of what remains.

An earlier run of a draft of this program passed 14 of its 15 checks; the failed one asserted that y = a N' + b N0,
y' = q N0 solves the system for every phi', which holds only for omega = 0, as the proof says. The check now takes
phi' = s1 phi, and this program differs from that draft only in it, in its docstring line and in this paragraph. Run it
with plain python3 under nice -n 10. The helpers up to the line "the helpers of this program" are those of
section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py, unchanged.

Builds on: section_13_1_restrictions_with_a0_s1_squared_c_and_with_n0_multiples.py, Section 6 (the first-order system of the third case,
Remark 13.1.41); section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py (the function equations).

Setting. On the line s2 = 0: X0 = phi N0, X0' = phi' N0, Y0 = y0 N0, Y0' = y0' N0, omega = phi' - s1 phi,
A0 = s1^2 I + omega N0, B0 = phi N0 - 2 s1 I; y = [[a, b], [c, -a]], y' = [[p, q], [r, t]].

Pinned, all exact:
 Section 1. In the order of the proof: the lower left entries s1^2 (psi1(r) - r) of the coefficient of T^0 and
   s1^2 (psi1(c) - c) - 2 s1 (psi1(r) - r) of T; with r, c constant, the diagonal entries s1^2 (psi1(p) - p) + omega r
   and s1^2 (psi1(t) - t) - omega r of T^0; with r = 0 and c, p, t constant, the upper right entry of T^0 and the upper
   entries of T; for omega = 0, the solutions y = a N' + b N0, y' = q N0 with x' = 2 a phi N0; the determinant conditions at the first order
   k = 1, 2 with Y0 and Y0'; the lower coefficients are multiples of N0 (two restrictions).
 Section 2. Five restrictions of the third case with omega not of the form s1^2 (psi1(kappa) - kappa): every first-order
   solution of degree at most 3 is separated; one with omega = 0, where a first-order solution is not separated.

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
def genpoly1(name, deg):
    cs = sp.symbols('%s_0:%d' % (name, deg + 1))
    return sum((c * s1**j for j, c in enumerate(cs)), sp.Integer(0))


def system_coeffs(phi, phip, y0, yp0, y, yp):
    """The four T-coefficients of the first-order system of the third case (Remark 13.1.41), with x and x' given by the
    coefficients of T^3 and T^2."""
    A0 = s1**2 * I2 + sp.expand(phip - s1 * phi) * N0
    B0 = phi * N0 - 2 * s1 * I2
    x = mexp(y - psi1(y))
    xp = mexp(s1 * x - B0 * psi1(y) - psi1(yp) + y * B0 + yp - y0 * x * N0)
    T1 = mexp(A0 * psi1(y) - y * A0 + B0 * psi1(yp) - yp * B0 + y0 * (xp - s1 * x) * N0 + yp0 * x * N0)
    T0 = mexp(A0 * psi1(yp) - yp * A0 + yp0 * (xp - s1 * x) * N0)
    return x, xp, T1, T0


def first_order_third_case(phi, phip, y0, yp0, B):
    unknowns = []

    def mat(name):
        ents = []
        for i in range(4):
            cs = sp.symbols('%s%d_0:%d' % (name, i, B + 1))
            unknowns.extend(cs)
            ents.append(sum((cc * s1**j for j, cc in enumerate(cs)), sp.Integer(0)))
        return sp.Matrix(2, 2, ents)
    x, p, y, q = mat('x'), mat('p'), mat('y'), mat('q')
    L, E1, E2, E3, dets, til = equations(phi * N0 + s2 * x, phip * N0 + s2 * p, y0 * N0 + s2 * y, yp0 * N0 + s2 * q, 2)
    ok0 = all(coeff_s2(e, 0) == 0 for e in list(L) + list(E1) + list(E2) + list(E3) + dets)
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
    return ok0, free, [M.subs(sub).applyfunc(sp.expand) for M in (x, p, y, q)]


# ------------------------------------------------------------------------------------------------- sections
def section1():
    say('Section 1. The entries of the first-order system of the third case, in the order of the proof.')
    phi, phip = genpoly1('f', 2), genpoly1('g', 2)
    y0, yp0 = sp.symbols('y0 yp0')
    om = sp.expand(phip - s1 * phi)
    a, b, c = genpoly1('a', 2), genpoly1('b', 2), genpoly1('c', 2)
    p, q, r, t = genpoly1('p', 2), genpoly1('q', 2), genpoly1('r', 2), genpoly1('t', 2)
    ps = lambda e: sp.expand(e).subs(s1, s1**2)
    y = sp.Matrix([[a, b], [c, -a]])
    yp = sp.Matrix([[p, q], [r, t]])
    x, xp, T1, T0 = system_coeffs(phi, phip, y0, yp0, y, yp)
    check('the lower left entry of the coefficient of T^0 is s1^2 (psi1(r) - r), and that of T is s1^2 (psi1(c) - c) - '
          '2 s1 (psi1(r) - r)', sp.expand(T0[1, 0] - s1**2 * (ps(r) - r)) == 0
          and sp.expand(T1[1, 0] - (s1**2 * (ps(c) - c) - 2 * s1 * (ps(r) - r))) == 0)
    r0, c0 = sp.symbols('r0 c0')
    y = sp.Matrix([[a, b], [c0, -a]])
    yp = sp.Matrix([[p, q], [r0, t]])
    x, xp, T1, T0 = system_coeffs(phi, phip, y0, yp0, y, yp)
    check('with r and c constant: the coefficient of T^0 has upper left entry s1^2 (psi1(p) - p) + omega r and lower right '
          'entry s1^2 (psi1(t) - t) - omega r', sp.expand(T0[0, 0] - (s1**2 * (ps(p) - p) + om * r0)) == 0
          and sp.expand(T0[1, 1] - (s1**2 * (ps(t) - t) - om * r0)) == 0)
    p0, t0 = sp.symbols('p0 t0')
    y = sp.Matrix([[a, b], [c0, -a]])
    yp = sp.Matrix([[p0, q], [0, t0]])
    x, xp, T1, T0 = system_coeffs(phi, phip, y0, yp0, y, yp)
    check('with r = 0 and c, p, t constant: the coefficient of T^0 has upper right entry s1^2 (psi1(q) - q) + omega (t - p) '
          '- y0\' (2 s1 (a - psi1(a)) + phi c)',
          sp.expand(T0[0, 1] - (s1**2 * (ps(q) - q) + om * (t0 - p0) - yp0 * (2 * s1 * (a - ps(a)) + phi * c0))) == 0)
    check('and the coefficient of T has upper left entry s1^2 (psi1(a) - a) + omega c and upper right entry s1^2 (psi1(b) - b) '
          '- omega (psi1(a) + a) + phi (t - p) - 2 s1 (psi1(q) - q) - y0 (2 s1 (a - psi1(a)) + phi c) + y0\' (a - psi1(a))',
          sp.expand(T1[0, 0] - (s1**2 * (ps(a) - a) + om * c0)) == 0
          and sp.expand(T1[0, 1] - (s1**2 * (ps(b) - b) - om * (ps(a) + a) + phi * (t0 - p0) - 2 * s1 * (ps(q) - q)
                                    - y0 * (2 * s1 * (a - ps(a)) + phi * c0) + yp0 * (a - ps(a)))) == 0)
    a0, b0, q0 = sp.symbols('a0 b0 q0')
    y = sp.Matrix([[a0, b0], [0, -a0]])
    yp = sp.Matrix([[0, q0], [0, 0]])
    x, xp, T1, T0 = system_coeffs(phi, s1 * phi, y0, yp0, y, yp)
    check('for omega = 0 (phi\' = s1 phi): y = a N\' + b N0 with a, b constant (N\' = diag(1, -1)) and y\' = q N0 constant solve '
          'the system, with x = 0 and x\' = 2 a phi N0, so the solution is not separated when a != 0',
          mzero(T1) and mzero(T0) and mzero(x) and mzero(xp - 2 * a0 * phi * N0))
    # the determinant conditions at the first order k, with Y0 = y0 N0 and Y0' = y0' N0
    for k in (1, 2):
        cs = {j: sp.symbols('c%d cp%d' % (j, j)) for j in range(1, k)}
        Y = y0 * N0
        Yp = yp0 * N0
        for j in range(1, k):
            Y = Y + s2**j * cs[j][0] * N0
            Yp = Yp + s2**j * cs[j][1] * N0
        yk = sp.Matrix(2, 2, sp.symbols('u11 u12 u21 u22'))
        yk = yk.subs(yk[1, 1], -yk[0, 0])
        ypk = sp.Matrix(2, 2, sp.symbols('v11 v12 v21 v22'))
        Yc, Ypc = Y + s2**k * yk, Yp + s2**k * ypk
        dk = [sp.expand(coeff_s2(e, k)) for e in (Ypc.trace() + Yc.det(), (Yc * Ypc).trace(), Ypc.det())]
        check('k = %d: at the order k, tr Y\' + det Y = tr y\' - y0 y21, tr(Y Y\') = y0 y\'21 + y0\' y21 and det Y\' = -y0\' y\'21'
              % k, sp.expand(dk[0] - (ypk.trace() - y0 * yk[1, 0])) == 0
              and sp.expand(dk[1] - (y0 * ypk[1, 0] + yp0 * yk[1, 0])) == 0 and sp.expand(dk[2] + yp0 * ypk[1, 0]) == 0)
    # the lower coefficients
    ya, yb, yc, qa, qb, qc, qd = sp.symbols('ya yb yc qa qb qc qd')
    Yj = sp.Matrix([[ya, yb], [yc, -ya]])
    Ypj = sp.Matrix([[qa, qb], [qc, qd]])
    for name, (ph, php) in (('phi = 1 + s1, phi\' = s1', (1 + s1, s1)), ('phi = 0, phi\' = s1^2', (sp.Integer(0), s1**2))):
        X0, Xp0 = ph * N0, php * N0
        rel = list(comm(Yj, X0)) + list(comm(X0, Ypj) + comm(Xp0, Yj)) + list(comm(Xp0, Ypj) + s1 * comm(Xp0, Yj))
        eqs = []
        for e in rel:
            e = sp.expand(e)
            if e != 0:
                eqs += list(sp.Poly(e, s1).coeffs())
        sol = sp.solve(eqs + [Ypj.trace()], [ya, yb, yc, qa, qb, qc, qd], dict=True)
        check('%s: below the first order that is not separated, the constant coefficients are multiples of N0' % name,
              len(sol) == 1 and sol[0].get(ya, ya) == 0 and sol[0].get(yc, yc) == 0 and sol[0].get(qa, qa) == 0
              and sol[0].get(qc, qc) == 0 and sp.expand(sol[0].get(qd, qd)) == 0)


def section2():
    say('Section 2. First-order solutions at restrictions of the third case.')
    examples = [((sp.Integer(1), sp.Integer(0), 1, 0), True), ((s1, sp.Integer(0), 0, 1), True),
                ((sp.Integer(0), s1, 1, 1), True), ((sp.Integer(1), 2 * s1, 2, 0), True),
                ((s1, s1**3, 1, -1), True), ((sp.Integer(1), s1, 1, 0), False)]
    for (ph, php, y0, yp0), expect_sep in examples:
        om = sp.expand(php - s1 * ph)
        t0 = time.time()
        ok0, free, (x, p, y, q) = first_order_third_case(ph, php, y0, yp0, 3)
        sep = mzero(x) and mzero(p) and all(not sp.sympify(e).has(s1) for e in list(y) + list(q))
        say('  phi = %s, phi\' = %s, y0 = %s, y0\' = %s, omega = %s: %d free constants, separated: %s (%.1f s)'
            % (ph, php, y0, yp0, om, len(free), sep, time.time() - t0))
        if expect_sep:
            check('phi = %s, phi\' = %s, y0 = %s, y0\' = %s (omega = %s, not of the form s1^2 (psi1(kappa) - kappa)): the '
                  'restriction holds and every first-order solution of degree at most 3 is separated'
                  % (ph, php, y0, yp0, om), ok0 and sep)
        else:
            check('phi = %s, phi\' = %s, y0 = %s, y0\' = %s (omega = 0): the restriction holds and some first-order solution '
                  'is not separated' % (ph, php, y0, yp0), ok0 and not sep)


def main():
    say('Proposition 13.1.48: the third case of the line.')
    say('python %s, sympy %s' % (sys.version.split()[0], sp.__version__))
    for section in (section1, section2):
        guarded(section)
    say()
    say('%d checks, %d failed, %d sections stopped by an error; %.1f s'
        % (CHECKS, FAILURES, ERRORS, time.time() - START))
    sys.exit(0 if FAILURES == 0 and ERRORS == 0 else 1)


if __name__ == '__main__':
    main()
