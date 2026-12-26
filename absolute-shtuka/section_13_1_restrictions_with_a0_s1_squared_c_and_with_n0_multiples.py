#!/usr/bin/env python3
"""
Restrictions to the line s2 = 0 with A2 restricted to I: those whose four restricted matrices are multiples of N0,
and those with A0 = s1^2 C for a constant C other than I: Propositions 13.1.37 to 13.1.39 and Remark 13.1.41
(25 December 2026).

The question: the cases that Remark 13.1.36 leaves, cheapest first: (1) the restrictions where A2 restricts to I,
through the classification of A0 up to h^-1 A0 psi1(h), starting with the family A0 = s1^2 C; (2) the third case of
the line; (3) bundles other than O^2.

Earlier runs of drafts of this program passed Section 1 (9 checks, none failed), Sections 2 to 4 (71 checks, none
failed, 342 s) and Sections 5 and 6 (20 checks, none failed, 53 s); the test of t^2 - 4 in Section 2 uses integer
square roots. Run it with plain python3 under nice -n 10, in the background. Each section runs inside a guard. The
helpers up to the line "the helpers of this program" are those of section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py, unchanged.

Builds on: section_13_1_the_restrictions_f_n0_have_separated_legs_for_every_f.py (Proposition 13.1.34: the first-order system at a restriction (A1 restricted, I) is governed by
A0 = s1^2 I - s1 X0 + X0' and B0 = X0 - 2 s1 I); section_13_1_a_restriction_with_a_non_separated_first_order_solution.py and section_13_1_the_restriction_of_proposition_13_1_35_has_separated_legs.py (Proposition 13.1.35, the case C = [[1, 2], [2, 5]]).

Pinned, all exact:
 Section 1. For A0 = s1^2 I + omega N0, the entries of A0 psi1(z) - z A0. For five restrictions X0 = phi N0,
   X0' = phi' N0 with omega / s1^2 = (phi' - s1 phi) / s1^2 not in the image of 1 - psi1, the first-order solutions of
   degree at most 5 are (0, 0, e2 N0, be N0); over F_2, for two of them, every first-order solution of degree at most 4
   is separated. With separated coefficients c1 N0, c'1 N0 of order 1, the coefficient of s2^2 is the first-order
   expression in the coefficients of order 2.
 Section 2. With X0' = s1^2 (C - I) + s1 X0, the determinant conditions read det X0 = -(t - 2) s1^2,
   tr(X0 C) = -2 (t - 2) s1 and det(X0 + s1 (C - I)) = 0, t = tr C; det [C0, W] = 4 det C0 det W for C0 and W of
   trace zero with tr(C0 W) = 0; the square-zero matrices orthogonal to C0 are given by a binary form of discriminant
   -4 det C0 = t^2 - 4, which is not a square for 3 <= |t| <= 100000; eight examples of restrictions with A0 = s1^2 C,
   for t = -1, 0, 1, 3, 4, 6 and two with t = -2.
 Section 3. At each example: Q0 = [C0, M(0)] is invertible; the coefficients below the first order that is not
   separated vanish; the first-order solutions are mu (0, [C0, X0], C0, 0); at k = 1, the coefficient of s2^2 T^0 is
   s1^2 (C psi1(y'_2) - y'_2 C), and, with y'_2 in the commutant of C, Q0^-1 times the coefficient of s2^2 T s1 is
   -(nu + mu) I + mu^2 C0; at k = 2 and 3, the coefficient of s2^(k+2) T^0 s1 is mu Q0 whatever the coefficients of the
   orders k + 1 and k + 2.
 Section 4. For tr C = 2, C = I + nu N0 and X0 = phi N0 give omega = nu s1^2; a matrix of trace zero with determinant
   zero and tr(M N0) = 0 is a multiple of N0.
 Section 5. For X0 = phi N0 and X0' = s1 phi N0 (A0 = s1^2 I), phi of degree 2 with symbolic coefficients: at the first
   orders k = 2, 3 and k = 1, the coefficients of T^0 and T at the next two orders in the frame forms s1^2 (psi1(z) - z)
   + phi K, the determinant conditions, and the ideals: e1 and e3 for k = 2, 3, and (e3, e1 (e1^2 + 2 e1 + 2)) for k = 1.
 Section 6. The third case of the line: the coefficient of s2 in a b~ - b a~ at a restriction whose four matrices are
   multiples of N0, with Y0 = y0 N0 and Y0' = y0' N0 constant.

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
from sympy.polys.matrices import DomainMatrix as DM


def genpoly(name, deg):
    ents = []
    for i in range(4):
        cs = sp.symbols('%s%d_0:%d' % (name, i, deg + 1))
        ents.append(sum((c * s1**j for j, c in enumerate(cs)), sp.Integer(0)))
    return sp.Matrix(2, 2, ents)


def first_order_system(X0, Xp0, B, modulus=None):
    """The coefficient-of-s2 equations at the restriction (X0, X0', 0, 0), with unknown x, x', y, y' of degree at most
    B: returns the unknowns, the four unknown matrices and the list of linear equations."""
    unknowns = []

    def mat(name):
        ents = []
        for i in range(4):
            cs = sp.symbols('%s%d_0:%d' % (name, i, B + 1))
            unknowns.extend(cs)
            ents.append(sum((cc * s1**j for j, cc in enumerate(cs)), sp.Integer(0)))
        return sp.Matrix(2, 2, ents)
    x, p, y, q = mat('x'), mat('p'), mat('y'), mat('q')
    L, E1, E2, E3, dets, til = equations(X0 + s2 * x, Xp0 + s2 * p, s2 * y, s2 * q, 2)
    eqs = []
    ok0 = True
    for e in list(L) + list(E1) + list(E2) + list(E3) + dets:
        ok0 = ok0 and coeff_s2(e, 0) == 0
        cc = coeff_s2(e, 1)
        if cc != 0:
            eqs += list(sp.Poly(cc, s1).coeffs())
    return ok0, unknowns, (x, p, y, q), eqs


def solve_first_order(X0, Xp0, B):
    ok0, unknowns, mats, eqs = first_order_system(X0, Xp0, B)
    (tup,) = list(sp.linsolve(eqs, unknowns))
    sub = dict(zip(unknowns, tup))
    free = set()
    for tt in tup:
        free |= sp.sympify(tt).free_symbols & set(unknowns)
    return ok0, free, [M.subs(sub).applyfunc(sp.expand) for M in mats]


def nullspace_mod2(X0, Xp0, B):
    """The first-order solutions over F_2: the null space of the linear equations reduced modulo 2."""
    ok0, unknowns, mats, eqs = first_order_system(X0, Xp0, B)
    rows = []
    for e in eqs:
        P = sp.Poly(e, *unknowns)
        row = [int(P.coeff_monomial(u)) % 2 for u in unknowns]
        if any(row):
            rows.append(row)
    A = DM([[sp.GF(2)(v) for v in r] for r in rows], (len(rows), len(unknowns)), sp.GF(2))
    N = A.nullspace().to_Matrix()
    vecs = []
    for i in range(N.rows):
        sub = {u: int(N[i, j]) % 2 for j, u in enumerate(unknowns)}
        vecs.append([M.subs(sub).applyfunc(lambda e: sp.Poly(sp.expand(e), s1, modulus=2).as_expr() if e != 0 else 0)
                     for M in mats])
    return ok0, vecs


def is_separated_order(sol, span_I=False):
    """x = x' = 0 and y, y' constant (multiples of N0, or of I and N0 when span_I)."""
    x, p, y, q = sol
    allowed = (lambda M: M[1, 0] == 0 and M[0, 0] == M[1, 1]) if span_I else (lambda M: M[1, 0] == 0 and M[0, 0] == 0
                                                                              and M[1, 1] == 0)
    const = all(not sp.sympify(e).has(s1) for M in (y, q) for e in M)
    return mzero(x) and mzero(p) and const and allowed(y) and allowed(q)


# ------------------------------------------------------------------------------------------------- sections
def section1():
    say('Section 1. Restrictions whose four matrices are multiples of N0: X0 = phi N0, X0\' = phi\' N0 (Proposition 13.1.37).')
    om = sp.Function('omega')(s1)
    a_, b_, c_, d_ = [sp.Function(n)(s1) for n in 'abcd']
    z = sp.Matrix([[a_, b_], [c_, d_]])
    A0 = s1**2 * I2 + om * N0
    E = mexp(A0 * z.subs(s1, s1**2) - z * A0)
    ah, bh, ch, dh = [w.subs(s1, s1**2) for w in (a_, b_, c_, d_)]
    check('A0 psi1(z) - z A0 for A0 = s1^2 I + omega N0 has entries s1^2 (psi1(a) - a) + omega psi1(c), '
          's1^2 (psi1(b) - b) + omega (psi1(d) - a), s1^2 (psi1(c) - c), s1^2 (psi1(d) - d) - omega c',
          sp.expand(E[0, 0] - (s1**2 * (ah - a_) + om * ch)) == 0 and sp.expand(E[0, 1] - (s1**2 * (bh - b_) + om * (dh - a_))) == 0
          and sp.expand(E[1, 0] - s1**2 * (ch - c_)) == 0 and sp.expand(E[1, 1] - (s1**2 * (dh - d_) - om * c_)) == 0)
    bases = [(sp.Integer(0), s1), (s1, s1**3), (sp.Integer(0), s1**2), (sp.Integer(1), 2 * s1), (s1, 2 * s1**2)]
    for phi, phip in bases:
        omega = sp.expand(phip - s1 * phi)
        q_, r_ = sp.div(sp.Poly(omega, s1), sp.Poly(s1**2, s1))
        if not r_.is_zero:
            inimg = False
        else:
            conds = []
            psi_inverse(sp.expand(-q_.as_expr()), conds)
            inimg = all(sp.expand(cc) == 0 for cc in conds)
        t0 = time.time()
        ok0, free, sol = solve_first_order(phi * N0, phip * N0, 5)
        say('  phi = %s, phi\' = %s, omega = %s: omega / s1^2 in the image of 1 - psi1: %s; %d free constants (%.1f s)'
            % (phi, phip, omega, inimg, len(free), time.time() - t0))
        check('phi = %s, phi\' = %s: omega / s1^2 is not in the image of 1 - psi1; the first-order solutions of degree at most 5 '
              'are (0, 0, e2 N0, be N0), two constants, all separated' % (phi, phip),
              ok0 and not inimg and len(free) == 2 and is_separated_order(sol))
    for phi, phip in bases[:2]:
        t0 = time.time()
        ok0, vecs = nullspace_mod2(phi * N0, phip * N0, 4)
        sep = all(is_separated_order(v, span_I=True) for v in vecs)
        say('  over F_2, phi = %s, phi\' = %s: null space of dimension %d (%.1f s)' % (phi, phip, len(vecs), time.time() - t0))
        check('over F_2, phi = %s, phi\' = %s: every first-order solution of degree at most 4 is separated, '
              'with y and y\' in the span of I and N0' % (phi, phip), ok0 and sep and len(vecs) >= 1)
    # the order-2 equations with separated order-1 coefficients c1 N0, c'1 N0 are the first-order system
    phi, phip = genpoly('f', 2)[0, 0], genpoly('g', 2)[0, 0]
    c1, cp1 = sp.symbols('c1 cp1')
    x2, p2, y2, q2 = genpoly('u', 1), genpoly('v', 1), genpoly('w', 1), genpoly('z', 1)
    X = phi * N0 + s2**2 * x2
    Xp = phip * N0 + s2**2 * p2
    Y = s2 * c1 * N0 + s2**2 * y2
    Yp = s2 * cp1 * N0 + s2**2 * q2
    a = (T - s1)**2 * I2 + (T - s1) * X + Xp
    b = (T - s2)**2 * I2 + (T - s2) * Y + Yp
    W = (a * b.applyfunc(lambda e: sp.expand(e).subs(s1, s1**2)) - b * psi2(a, 3)).applyfunc(lambda e: trunc(e, 3))
    a0 = (T - s1)**2 * I2 + (T - s1) * phi * N0 + phip * N0
    first = mexp(a0 * psi1(T * y2 + q2) - (T * y2 + q2) * a0 + T**2 * ((T - s1) * x2 + p2))
    check('with X0 = phi N0, X0\' = phi\' N0 of degree 2 with symbolic coefficients and separated order-1 coefficients c1 N0, '
          'c\'1 N0: a b~ - b a~ vanishes modulo s2^2, and its coefficient of s2^2 is the first-order expression in the '
          'coefficients of order 2',
          all(coeff_s2(e, j) == 0 for e in W for j in (0, 1)) and mzero(W.applyfunc(lambda e: coeff_s2(e, 2)) - first))


EXAMPLES = [
    ('t = -1', sp.Matrix([[-2, -3], [1, 1]]), sp.Matrix([[0, 3], [-1, 0]])),
    ('t = 0', sp.Matrix([[-1, -2], [1, 1]]), sp.Matrix([[0, 2], [-1, 0]])),
    ('t = 1', sp.Matrix([[-1, -3], [1, 2]]), sp.Matrix([[1, 2], [-1, -1]])),
    ('t = 3', sp.Matrix([[0, -1], [1, 3]]), sp.Matrix([[1, 0], [-1, -1]])),
    ('t = 4', sp.Matrix([[1, -2], [-1, 3]]), sp.Matrix([[0, 2], [1, 0]])),
    ('t = 6', sp.Matrix([[1, 2], [2, 5]]), sp.Matrix([[2, 0], [0, -2]])),
    ('t = -2, M constant', -I2 + N0, sp.Matrix([[2, -1], [8, -2]])),
    ('t = -2, M not constant', -I2 + N0, sp.Matrix([[2 + 4 * s1, -(1 + 2 * s1 + 2 * s1**2)], [8, -2 - 4 * s1]])),
]


def section2():
    say('Section 2. Restrictions with A0 = s1^2 C: the identities (Proposition 13.1.38).')
    x1_, x2_, x3_ = sp.symbols('xa xb xc')
    c11, c12, c21, c22 = sp.symbols('ca cb cc cd')
    X0 = sp.Matrix([[x1_, x2_], [x3_, -x1_]]) * sp.Integer(1)
    X0 = X0.applyfunc(lambda e: e)  # constant symbols times one; polynomial dependence is not needed for the identities
    C = sp.Matrix([[c11, c12], [c21, c22]])
    Xp0 = s1**2 * (C - I2) + s1 * X0
    check('with X0\' = s1^2 (C - I) + s1 X0 and tr X0 = 0: s1^2 I - s1 X0 + X0\' = s1^2 C, tr X0\' + det X0 = s1^2 (tr C - 2) + det X0, '
          'tr(X0 X0\') = s1^2 tr(X0 C) - 2 s1 det X0, det X0\' = s1^2 det(X0 + s1 (C - I))',
          mzero(s1**2 * I2 - s1 * X0 + Xp0 - s1**2 * C)
          and sp.expand(Xp0.trace() + X0.det() - s1**2 * (C.trace() - 2) - X0.det()) == 0
          and sp.expand((X0 * Xp0).trace() - s1**2 * (X0 * C).trace() + 2 * s1 * X0.det()) == 0
          and sp.expand(Xp0.det() - s1**2 * (X0 + s1 * (C - I2)).det()) == 0)
    a_, b_, c_, p_, q_ = sp.symbols('na nb nc wa wb')
    C0 = sp.Matrix([[a_, b_], [c_, -a_]])
    # W traceless with tr(C0 W) = 0: W = [[p, q], [r, -p]] with 2 a p + b r + c q = 0, solved for r when b != 0
    r_ = -(2 * a_ * p_ + c_ * q_) / b_
    Wm = sp.Matrix([[p_, q_], [r_, -p_]])
    check('for C0 and W of trace zero with tr(C0 W) = 0: det [C0, W] = 4 det C0 det W',
          sp.simplify((C0 * Wm - Wm * C0).det() - 4 * C0.det() * Wm.det()) == 0)
    n1, n2 = sp.symbols('n1 n2')
    J = sp.Matrix([[0, -1], [1, 0]])
    nv = sp.Matrix([n1, n2])
    form = sp.expand((nv.T * J.T * C0 * nv)[0, 0])
    check('a square-zero matrix n (J n)^T is orthogonal to C0 exactly when c n1^2 - 2 a n1 n2 - b n2^2 = 0, a binary form of '
          'discriminant -4 det C0', sp.expand(form - (c_ * n1**2 - 2 * a_ * n1 * n2 - b_ * n2**2)) == 0
          and sp.expand(sp.discriminant(form.subs(n2, 1), n1) + 4 * C0.det()) == 0)
    t = sp.Symbol('t')
    Cg = sp.Matrix([[c11, c12], [c21, c22]])
    check('for det C = 1 and t = tr C, -4 det(C - (t/2) I) = t^2 - 4',
          sp.expand((-4 * (Cg - Cg.trace() / 2 * I2).det() - (Cg.trace()**2 - 4 * Cg.det()))) == 0)
    import math
    bad = [tt for tt in range(-100000, 100001) if abs(tt) > 2 and math.isqrt(tt * tt - 4)**2 == tt * tt - 4]
    check('t^2 - 4 is not a square for the integers 3 <= |t| <= 100000', bad == [])
    for name, Cm, Mm in EXAMPLES:
        X0e = mexp(s1 * Mm)
        Xp0e = mexp(s1**2 * (Cm - I2) + s1 * X0e)
        dets = [X0e.trace(), Xp0e.trace() + X0e.det(), (X0e * Xp0e).trace(), Xp0e.det()]
        check('%s: C = %s, det C = 1; X0 = s1 M, X0\' = s1^2 (C - I) + s1 X0 satisfy the determinant conditions'
              % (name, list(Cm)), Cm.det() == 1 and all(sp.expand(e) == 0 for e in dets))


def obstruction_checks(name, Cm, Mm):
    X0 = mexp(s1 * Mm)
    Xp0 = mexp(s1**2 * (Cm - I2) + s1 * X0)
    tC = Cm.trace()
    C0 = Cm - tC / 2 * I2
    M0 = Mm.subs(s1, 0)
    Q0 = comm(C0, M0)
    check('%s: Q0 = [C0, M(0)] = %s is invertible' % (name, list(Q0)), Q0.det() != 0)
    if not Mm.has(s1):
        a, b, c, p, q, r, t_ = sp.symbols('ya yb yc qa qb qc qd')
        Yj = sp.Matrix([[a, b], [c, -a]])
        Ypj = sp.Matrix([[p, q], [r, t_]])
        rel = list(comm(Yj, X0)) + list(comm(X0, Ypj) + comm(Xp0, Yj)) + list(comm(Xp0, Ypj) + s1 * comm(Xp0, Yj))
        eqs = []
        for e in rel:
            e = sp.expand(e)
            if e != 0:
                eqs += list(sp.Poly(e, s1).coeffs())
        sol = sp.solve(eqs + [Ypj.trace()], [a, b, c, p, q, r, t_], dict=True)
        check('%s: the relations below the first order that is not separated have only the zero solution' % name,
              sol == [{a: 0, b: 0, c: 0, p: 0, q: 0, r: 0, t_: 0}])
    else:
        check('%s: X0 is not a polynomial multiple of a constant matrix (its entries are not proportional)' % name,
              sp.expand(X0[0, 0] * X0[1, 0].subs(s1, 2) - X0[1, 0] * X0[0, 0].subs(s1, 2)) != 0)
    t0 = time.time()
    ok0, free, sol = solve_first_order(X0, Xp0, 3)
    x, p, y, q = sol
    ok = ok0 and len(free) == 1
    if ok:
        mu_ = sp.expand(y[0, 1] / C0[0, 1]) if C0[0, 1] != 0 else sp.expand(y[1, 0] / C0[1, 0])
        ok = mzero(x) and mzero(q) and mzero(y - mu_ * C0) and mzero(p - mu_ * comm(C0, X0))
    say('  %s: first-order solutions of degree at most 3: %d free constant(s) (%.1f s)' % (name, len(free), time.time() - t0))
    check('%s: the first-order solutions are mu (0, [C0, X0], C0, 0), one constant, not separated for mu != 0' % name,
          ok and not mzero(comm(C0, X0)))
    mu = sp.Symbol('mu')
    nu, tau = sp.symbols('nu tau')
    x2, p2, y2 = genpoly('u', 2), genpoly('v', 2), genpoly('w', 2)
    q2 = genpoly('z', 2)
    for q2c, label in ((q2, 'generic'), (nu * C0 + tau * I2, 'nu C0 + tau I')):
        X = X0 + s2**2 * x2
        Xp = Xp0 + s2 * mu * comm(C0, X0) + s2**2 * p2
        Y = s2 * mu * C0 + s2**2 * y2
        Yp = s2**2 * q2c
        a_ = (T - s1)**2 * I2 + (T - s1) * X + Xp
        b_ = (T - s2)**2 * I2 + (T - s2) * Y + Yp
        W = (a_ * b_.applyfunc(lambda e: sp.expand(e).subs(s1, s1**2)) - b_ * psi2(a_, 3)).applyfunc(lambda e: trunc(e, 3))
        W2 = W.applyfunc(lambda e: coeff_s2(e, 2))
        if label == 'generic':
            T0 = W2.applyfunc(lambda e: sp.expand(e).coeff(T, 0))
            check('%s, k = 1: a b~ - b a~ vanishes modulo s2^2, and its coefficient of s2^2 T^0 is s1^2 (C psi1(y\'_2) - y\'_2 C)'
                  % name, all(coeff_s2(e, j) == 0 for e in W for j in (0, 1))
                  and mzero(T0 - mexp(s1**2 * (Cm * psi1(q2c) - q2c * Cm))))
        else:
            Et = W2.applyfunc(lambda e: sp.expand(sp.expand(e).coeff(T, 1)).coeff(s1, 1))
            G = mexp(Q0.inv() * Et)
            check('%s, k = 1, y\'_2 = nu C0 + tau I: Q0^-1 times the coefficient of s2^2 T s1 is -(nu + mu) I + mu^2 C0, '
                  'so mu = 0' % name, mzero(G - (-(nu + mu) * I2 + mu**2 * C0)))
    for k in (2, 3):
        xa, pa, ya, qa = genpoly('xa', 2), genpoly('pa', 2), genpoly('ya', 2), genpoly('qa', 2)
        xb, pb, yb, qb = genpoly('xb', 1), genpoly('pb', 1), genpoly('yb', 1), genpoly('qb', 1)
        X = X0 + s2**(k + 1) * xa + s2**(k + 2) * xb
        Xp = Xp0 + s2**k * mu * comm(C0, X0) + s2**(k + 1) * pa + s2**(k + 2) * pb
        Y = s2**k * mu * C0 + s2**(k + 1) * ya + s2**(k + 2) * yb
        Yp = s2**(k + 1) * qa + s2**(k + 2) * qb
        a_ = (T - s1)**2 * I2 + (T - s1) * X + Xp
        b_ = (T - s2)**2 * I2 + (T - s2) * Y + Yp
        W = (a_ * b_.applyfunc(lambda e: sp.expand(e).subs(s1, s1**2)) - b_ * psi2(a_, k + 3)).applyfunc(lambda e: trunc(e, k + 3))
        Wk = W.applyfunc(lambda e: sp.expand(sp.expand(coeff_s2(e, k + 2)).coeff(T, 0)).coeff(s1, 1))
        check('%s, k = %d: a b~ - b a~ vanishes modulo s2^(k+1), and its coefficient of s2^(k+2) T^0 s1 is mu Q0, '
              'whatever the coefficients of the orders k + 1 and k + 2' % (name, k),
              all(coeff_s2(e, j) == 0 for e in W for j in range(k + 1)) and mzero(Wk - mu * Q0))


def section3():
    say('Section 3. The obstructions at the examples of Section 2.')
    for name, Cm, Mm in EXAMPLES:
        t0 = time.time()
        obstruction_checks(name, Cm, Mm)
        say('  (%s: %.1f s)' % (name, time.time() - t0))


def section4():
    say('Section 4. tr C = 2: C = I + N with N square-zero, and the restriction falls under Proposition 13.1.37.')
    phi = genpoly('f', 2)[0, 0]
    nu_ = sp.Symbol('nu')
    Cm = I2 + nu_ * N0
    X0 = phi * N0
    Xp0 = mexp(s1**2 * (Cm - I2) + s1 * X0)
    check('for C = I + nu N0 and X0 = phi N0: X0\' = (nu s1^2 + s1 phi) N0, and omega = phi\' - s1 phi = nu s1^2',
          mzero(Xp0 - (nu_ * s1**2 + s1 * phi) * N0))
    a, b, c = sp.symbols('ma mb mc')
    Mg = sp.Matrix([[a, b], [c, -a]])
    sol = sp.solve([Mg.det(), (Mg * N0).trace()], [a, b, c], dict=True)
    check('a matrix of trace zero with det 0 and tr(M N0) = 0 is a multiple of N0', all(s.get(a, a) == 0 and s.get(c, c) == 0
                                                                                      for s in sol) and len(sol) >= 1)


def const(name):
    return sp.Matrix(2, 2, sp.symbols('%s11 %s12 %s21 %s22' % (name, name, name, name)))


def ab_minus_ba(X, Xp, Y, Yp, K):
    a = (T - s1)**2 * I2 + (T - s1) * X + Xp
    b = (T - s2)**2 * I2 + (T - s2) * Y + Yp
    return (a * b.applyfunc(lambda e: sp.expand(e).subs(s1, s1**2)) - b * psi2(a, K)).applyfunc(lambda e: trunc(e, K))


def tcoef(W, j, d):
    return W.applyfunc(lambda e: sp.expand(sp.expand(coeff_s2(e, j)).coeff(T, d)))


def section5():
    say('Section 5. A0 = s1^2 I with X0 = phi N0 and X0\' = s1 phi N0, phi of degree 2 with symbolic coefficients '
        '(Proposition 13.1.39).')
    phi = genpoly('f', 2)[0, 0]
    X0, Xp0 = phi * N0, s1 * phi * N0
    check('the restriction satisfies the determinant conditions, and A0 = s1^2 I - s1 X0 + X0\' = s1^2 I',
          all(sp.expand(e) == 0 for e in [X0.trace(), Xp0.trace() + X0.det(), (X0 * Xp0).trace(), Xp0.det()])
          and mzero(s1**2 * I2 - s1 * X0 + Xp0 - s1**2 * I2))
    eta = sp.Matrix([[e1, e2], [e3, -e1]])
    P = comm(eta, N0)
    for k in (2, 3):
        cs = {j: sp.symbols('c%d cp%d' % (j, j)) for j in range(1, k)}
        c1, cp1 = cs[1]
        c2, cp2 = cs[2] if k >= 3 else (sp.Integer(0), be)
        X, Xp, Y, Yp = X0, Xp0 + s2**k * phi * P, s2**k * eta, s2**k * be * N0
        for j in range(1, k):
            Y = Y + s2**j * cs[j][0] * N0
            Yp = Yp + s2**j * cs[j][1] * N0
        xa, pa, ya, qa = genpoly('xa', 1), genpoly('pa', 1), genpoly('ya', 2), genpoly('qa', 2)
        W = ab_minus_ba(X + s2**(k + 1) * xa, Xp + s2**(k + 1) * pa, Y + s2**(k + 1) * ya, Yp + s2**(k + 1) * qa, k + 2)
        check('k = %d: the jet (lower orders c_j N0, c\'_j N0; order k (0, phi [eta, N0], eta, be N0)) satisfies a b~ - b a~ = 0 '
              'through the order k' % k, all(coeff_s2(e, j) == 0 for e in W for j in range(k + 1)))
        check('k = %d: at the order k + 1, the coefficient of T^0 is s1^2 (psi1(y\') - y\') - c\'_1 phi e3 N0' % k,
              mzero(tcoef(W, k + 1, 0) - mexp(s1**2 * (psi1(qa) - qa) - cp1 * phi * e3 * N0)))
        Q = const('Q')
        W = ab_minus_ba(X + s2**(k + 1) * xa, Xp + s2**(k + 1) * pa, Y + s2**(k + 1) * ya, Yp + s2**(k + 1) * Q, k + 2)
        check('k = %d: with y\' = Q constant, the coefficient of T at the order k + 1 is s1^2 (psi1(y) - y) - phi ([eta + Q, N0] '
              '+ c1 e3 N0)' % k, mzero(tcoef(W, k + 1, 1) - mexp(s1**2 * (psi1(ya) - ya) - phi * (comm(eta + Q, N0) + c1 * e3 * N0))))
        h = const('h')
        qb, yb, xb, pb = genpoly('qb', 2), genpoly('yb', 1), genpoly('xb', 1), genpoly('pb', 1)
        Xc = X + s2**(k + 2) * xb
        Xpc = Xp + s2**(k + 1) * phi * comm(h, N0) + s2**(k + 2) * pb
        Yc = Y + s2**(k + 1) * h + s2**(k + 2) * yb
        Ypc = Yp + s2**(k + 1) * Q + s2**(k + 2) * qb
        W = ab_minus_ba(Xc, Xpc, Yc, Ypc, k + 3)
        K2 = P - (cp2 - c1) * e3 * N0 - cp1 * h[1, 0] * N0
        check('k = %d: with the order k + 1 solved (y = h, y\' = Q constant, x = 0, x\' = phi [h, N0]), the coefficient of T^0 at '
              'the order k + 2 is s1^2 (psi1(y\') - y\') + phi ([eta, N0] - (c\'_2 - c1) e3 N0 - c\'_1 h21 N0), with c\'_2 read '
              'as be for k = 2' % k, mzero(tcoef(W, k + 2, 0) - mexp(s1**2 * (psi1(qb) - qb) + phi * K2)))
        L, E1, E2, E3, dets, til = equations(Xc, Xpc, Yc, Ypc, k + 3)
        dk1 = [coeff_s2(e, k + 1) for e in dets]
        t2 = sp.expand(coeff_s2((Yc * Ypc).trace(), k + 2))
        check('k = %d: the determinant conditions give tr Q = c1 e3 and c\'_1 e3 = 0 at the order k + 1, and tr(Y Y\') = '
              'c1 Q21 + c\'_2 e3 + c\'_1 h21 at the order k + 2' % k,
              sp.expand(dk1[5] - (Q.trace() - c1 * e3)) == 0 and sp.expand(dk1[6] - cp1 * e3) == 0
              and sp.expand(t2 - (c1 * Q[1, 0] + cp2 * e3 + cp1 * h[1, 0])) == 0)
        conds = [cp1 * e3] + list(comm(eta + Q, N0) + c1 * e3 * N0) + [Q.trace() - c1 * e3] + list(K2) + [t2]
        conds = [sp.expand(c) for c in conds if sp.expand(c) != 0]
        G = sp.groebner(conds, *sorted(set().union(*[c.free_symbols for c in conds]), key=lambda s: s.name), order='grevlex')
        check('k = %d: e1 and e3 lie in the ideal of these conditions' % k, G.contains(e1) and G.contains(e3))
    # k = 1
    X, Xp, Y, Yp = X0, Xp0 + s2 * phi * P, s2 * eta, s2 * be * N0
    y2, q2, x2, p2 = genpoly('ya', 2), genpoly('qa', 2), genpoly('xa', 1), genpoly('pa', 1)
    W = ab_minus_ba(X + s2**2 * x2, Xp + s2**2 * p2, Y + s2**2 * y2, Yp + s2**2 * q2, 3)
    check('k = 1: the order-one family holds through order 1', all(coeff_s2(e, j) == 0 for e in W for j in (0, 1)))
    check('k = 1: the coefficient of T^0 at the order 2 is s1^2 (psi1(y\') - y\') - be phi e3 N0',
          mzero(tcoef(W, 2, 0) - mexp(s1**2 * (psi1(q2) - q2) - be * phi * e3 * N0)))
    Q = const('Q')
    W = ab_minus_ba(X + s2**2 * x2, Xp + s2**2 * p2, Y + s2**2 * y2, Yp + s2**2 * Q, 3)
    K1 = comm(eta + Q, N0) - P * eta
    check('k = 1: with y\' = Q constant, the coefficient of T at the order 2 is s1^2 (psi1(y) - y) - phi ([eta + Q, N0] - '
          '[eta, N0] eta)', mzero(tcoef(W, 2, 1) - mexp(s1**2 * (psi1(y2) - y2) - phi * K1)))
    h = const('h')
    q3, y3, x3, p3 = genpoly('qb', 2), genpoly('yb', 1), genpoly('xb', 1), genpoly('pb', 1)
    Xc = X + s2**3 * x3
    Xpc = Xp + s2**2 * phi * (P + comm(h, N0)) + s2**3 * p3
    Yc = Y + s2**2 * h + s2**3 * y3
    Ypc = Yp + s2**2 * Q + s2**3 * q3
    W = ab_minus_ba(Xc, Xpc, Yc, Ypc, 4)
    K2 = P * (I2 - eta + Q) + be * (P + comm(h, N0)) * N0 - be * N0 * P
    check('k = 1: with the order 2 solved (y = h, y\' = Q constant, x = 0, x\' = phi ([eta, N0] + [h, N0])), the coefficient '
          'of T^0 at the order 3 is s1^2 (psi1(y\') - y\') + phi K2, K2 = [eta, N0] (I - eta + Q) + be ([eta, N0] + [h, N0]) N0 '
          '- be N0 [eta, N0]', mzero(tcoef(W, 3, 0) - mexp(s1**2 * (psi1(q3) - q3) + phi * K2)))
    L, E1, E2, E3, dets, til = equations(Xc, Xpc, Yc, Ypc, 4)
    d2 = [coeff_s2(e, 2) for e in dets]
    t3 = sp.expand(coeff_s2((Yc * Ypc).trace(), 3))
    check('k = 1: tr Y\' + det Y at the order 2 is tr Q + det eta, and tr(Y Y\') at the order 3 is tr(eta Q) + be h21',
          sp.expand(d2[5] - Q.trace() - eta.det()) == 0 and sp.expand(t3 - (eta * Q).trace() - be * h[1, 0]) == 0)
    conds = [be * e3] + list(K1) + [Q.trace() + eta.det()] + list(K2) + [t3]
    conds = [sp.expand(c) for c in conds if sp.expand(c) != 0]
    others = sorted(set().union(*[c.free_symbols for c in conds]) - {e1, e3}, key=lambda s: s.name)
    G = sp.groebner(conds, *others, e1, e3, order='lex')
    elim = [gg for gg in G.exprs if not (gg.free_symbols - {e1, e3})]
    say('  k = 1: elimination ideal in e1, e3: %s' % [sp.factor(x) for x in elim])
    check('k = 1: the elimination ideal is generated by e3 and e1 (e1^2 + 2 e1 + 2)',
          sorted([sp.Poly(g, e1, e3).monic().as_expr() for g in elim], key=sp.default_sort_key)
          == sorted([sp.Poly(g, e1, e3).monic().as_expr() for g in (e3, e1 * (e1**2 + 2 * e1 + 2))], key=sp.default_sort_key))


def section6():
    say('Section 6. The third case of the line: the first-order system with Y0 = y0 N0 and Y0\' = y0\' N0 constant.')
    X0, Xp0 = genpoly('A', 1)[0, 1] * N0, genpoly('B', 1)[0, 1] * N0
    y0, yp0 = sp.symbols('y0 yp0')
    x, xp, y, yp = genpoly('x', 1), genpoly('p', 1), genpoly('y', 1), genpoly('q', 1)
    W = ab_minus_ba(X0 + s2 * x, Xp0 + s2 * xp, y0 * N0 + s2 * y, yp0 * N0 + s2 * yp, 2)
    A0 = s1**2 * I2 - s1 * X0 + Xp0
    B0 = X0 - 2 * s1 * I2
    yh, yph = psi1(y), psi1(yp)
    pred = [x + yh - y,
            xp - s1 * x + B0 * yh + yph - y * B0 - yp + y0 * x * N0,
            A0 * yh - y * A0 + B0 * yph - yp * B0 + y0 * (xp - s1 * x) * N0 + yp0 * x * N0,
            A0 * yph - yp * A0 + yp0 * (xp - s1 * x) * N0]
    check('the restriction (multiples of N0 for all four matrices) commutes, and the coefficient of s2 in a b~ - b a~ has the '
          'coefficients of T^3, T^2, T and 1: x + psi1(y) - y; x\' - s1 x + B0 psi1(y) + psi1(y\') - y B0 - y\' + y0 x N0; '
          'A0 psi1(y) - y A0 + B0 psi1(y\') - y\' B0 + y0 (x\' - s1 x) N0 + y0\' x N0; A0 psi1(y\') - y\' A0 + y0\' (x\' - s1 x) N0',
          all(coeff_s2(e, 0) == 0 for e in W) and all(mzero(tcoef(W, 1, 3 - i) - mexp(pred[i])) for i in range(4)))


def main():
    say('Propositions 13.1.37 to 13.1.39 and Remark 13.1.41: the restrictions with all four matrices multiples of N0, and with A0 = s1^2 C.')
    say('python %s, sympy %s' % (sys.version.split()[0], sp.__version__))
    for section in (section1, section2, section3, section4, section5, section6):
        guarded(section)
    say()
    say('%d checks, %d failed, %d sections stopped by an error; %.1f s'
        % (CHECKS, FAILURES, ERRORS, time.time() - START))
    sys.exit(0 if FAILURES == 0 and ERRORS == 0 else 1)


if __name__ == '__main__':
    main()
