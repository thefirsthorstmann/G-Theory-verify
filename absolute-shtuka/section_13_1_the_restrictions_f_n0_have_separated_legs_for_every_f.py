#!/usr/bin/env python3
"""
The restrictions I + f N0 / (T - s1) and I to the line s2 = 0 have separated legs for every non-zero f, over Z and
over F_2; the first-order system at any restriction: Lemma 13.1.32, Theorem 13.1.33 and Proposition 13.1.34
(25 December 2026).

The question: the cases that remained after Proposition 13.1.30, taken cheapest first: (1) the coboundaries gamma
of degree three and more in Proposition 13.1.30(c); (2) the other restrictions, by the first-order solver and a
truncation lemma; (3) the third case of the line; (4) F_2; (5) bundles other than O^2.

Three exploratory programs of 25 December preceded this program, which was assembled from them. In their runs: the
identities of Sections 3 and 4 for gamma of degree 3 with symbolic coefficients, all as stated, 36 s and 11 s; the
F_2 eliminations of Section 6 for gamma = s1, k = 1 to 4, 49 s, and for gamma = s1^2 + s1^3, k = 2, with the field
equations, 115 s (the radical test for that gamma at k = 1 ran past four minutes and was stopped); Sections 1, 2 and
7, 25 checks. Run it with plain python3 (python3 -I hides the user site-packages that hold sympy), under nice -n 10,
in the background. Each section runs inside a guard: an error stops that section only, is printed with its
traceback, and makes the exit status 1. The helpers up to the line "the helpers of this program" are those of section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py,
unchanged.

Builds on: section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py (Proposition 13.1.30, the solver solve_order, the bases f N0 = s1 (psi1(gamma) - gamma) N0); section_13_1_commuting_partial_twists_bounded_by_two_alpha.py
(the system L, E1, E2, E3 of Proposition 13.1.24(a)).

Setting. As in the program of Theorem 13.1.28: R = Z[s1, s2] or F_2[s1, s2]; psi1 sends s1 to s1^2, psi2 sends
s2 to s2^2; A1 = I + X u + X' u^2,
A2 = I + Y v + Y' v^2; on the line s2 = 0, A1 restricts to I + f N0 u and A2 to I. For f = s1 (psi1(gamma) - gamma):
g = I + gamma N0, rho = (psi1(gamma) - gamma) / s1, so that f = s1^2 rho, V = f N0 - s1 = -s1 g psi1(g)^-1 and
g^-1 psi1(g) = I + s1 rho N0. In the frame z = g zeta g^-1 every equation V psi1(z) - z V = w reads
psi1(zeta) - zeta = -g^-1 w psi1(g) / s1.

Pinned, all exact:
 Section 1. The chain lemma: for gamma = sum gamma_m s1^m of degree M, the constant term of rho is -gamma_1 (M = 1),
   and for M >= 2 the sum of the coefficients of rho at s1^(2M-1), s1^(2(2M-1)), ... is gamma_M; so rho is never of the
   form psi1(kappa) - kappa for non-constant gamma [degrees 1 to 12, symbolic; 300 random gamma over Z and over F_2].
 Section 2. The frame identities for gamma of degree 4 with symbolic coefficients: f = s1^2 rho, V = -s1 g psi1(g)^-1,
   g^-1 psi1(g) = I + s1 rho N0, V psi1(z) - z V = -s1 g (psi1(zeta) - zeta) psi1(g)^-1 for zeta generic of degree 2;
   for constant eta and x = g eta g^-1 - psi1(g eta g^-1): g^-1 x psi1(g) = s1 rho [eta, N0] and
   g^-1 x N0 psi1(g) = -s1 rho eta21 N0; modulo 2, g eta g^-1 = eta + e3 (gamma I + gamma^2 N0) for
   eta = [[e1, e2], [e3, e1]].
 Section 3. First deviation at order k = 2, 3, 4 (separated coefficients c_j N0, c'_j N0 below k, the order-one family
   at k), gamma of degree 3 with symbolic coefficients, unknowns of order k + 1 and k + 2 generic polynomials of degree 2:
   (E3), (E2), (E1), (L) and the determinant conditions at the orders k + 1 and k + 2 are the stated frame forms; the
   conditions K = 0 and the determinant conditions put e1 and e3 in their ideal; 2 e1 is the difference of the upper
   right entry of K at order k + 2 and tr(Y Y') at order k + 2.
 Section 4. First deviation at order k = 1: the same at the orders 2 and 3; the elimination ideal in e1, e3 is
   (e3, e1 (e1^2 + 2 e1 + 2)), and e1^2 + 2 e1 + 2 has discriminant -4.
 Section 5. Cross-check by the order-by-order solver of the program of Theorem 13.1.28 for gamma = s1^2 + s1^3,
   which has no linear term, and gamma = s1 - 2 s1^4: the order-1 solutions are the four-parameter family; the
   eliminations at k = 1, 2, 3 give the ideals of Sections 3 and 4.
 Section 6. Over F_2, with the components along I that the characteristic allows (Y_j = a_j I + c_j N0,
   Y'_j = a'_j I + c'_j N0 below k, Y'_k = a'_k I + be N0, eta = [[e1, e2], [e3, e1]]): for gamma = s1 and k = 1, 2, 3, 4,
   e3 lies in the radical of the conditions of all orders up to k + 2; for gamma = s1^2 + s1^3 and k = 2 the conditions
   have no solution over F_2 with e3 = 1.
 Section 7. At a restriction (X0, X0', 0, 0) with X0 and X0' generic of degree one, the coefficient of s2 in
   a b~ - b a~ is T^3 (x + psi1(y) - y) + T^2 (x' - s1 x + B0 psi1(y) + psi1(y') - y B0 - y') + T (A0 psi1(y) - y A0
   + B0 psi1(y') - y' B0) + (A0 psi1(y') - y' A0), with A0 = s1^2 - s1 X0 + X0' (that is, (T - s1)^2 A1 on the line
   at T = 0) and B0 = X0 - 2 s1; at a restriction with constant Y0 and Y0' it is a0 psi1(b1) - b1 a0 + a1 b0; the
   truncation identity for separated coefficients below the order 3.

The counts and ideals in brackets were obtained in the earlier runs; they are compared, not read.

READING, open (may or may not be physics in terms of our current understanding): none is made here; the program pins
the algebra of Lemma 13.1.32 to Proposition 13.1.34.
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
def ideal_is(elim, target):
    A = sorted([sp.Poly(sp.expand(g), e1, e3).monic().as_expr() for g in elim], key=sp.default_sort_key)
    B = sorted([sp.Poly(sp.expand(g), e1, e3).monic().as_expr() for g in target], key=sp.default_sort_key)
    return [sp.expand(x) for x in A] == [sp.expand(x) for x in B]


def genpoly(name, deg):
    """A 2 x 2 matrix whose entries are polynomials in s1 of degree at most deg with symbolic coefficients."""
    ents = []
    for i in range(4):
        cs = sp.symbols('%s%d_0:%d' % (name, i, deg + 1))
        ents.append(sum((c * s1**j for j, c in enumerate(cs)), sp.Integer(0)))
    return sp.Matrix(2, 2, ents)


def const(name):
    return sp.Matrix(2, 2, sp.symbols('%s11 %s12 %s21 %s22' % (name, name, name, name)))


def coeffs(M, j):
    return M.applyfunc(lambda e: coeff_s2(e, j))


def coeff_list(e):
    e = sp.expand(e)
    if e == 0:
        return []
    return list(sp.Poly(e, s1).coeffs())


def mod2_list(conds):
    """The conditions reduced modulo 2; an odd integer becomes 1."""
    out = []
    for c in conds:
        c = sp.expand(c)
        if not c.free_symbols:
            if sp.Integer(c) % 2 != 0:
                out.append(sp.Integer(1))
            continue
        p = sp.Poly(c, *sorted(c.free_symbols, key=lambda s: s.name), modulus=2)
        if not p.is_zero:
            out.append(p.as_expr())
    return out


def in_radical_mod2(conds, var):
    """True exactly when var lies in the radical of the ideal of conds over F_2 (Rabinowitsch: 1 lies in the
    ideal of conds and 1 + t var)."""
    tt = sp.Symbol('tt')
    syms = sorted(set().union(*[c.free_symbols for c in conds]) | {var, tt}, key=lambda s: s.name)
    G = sp.groebner(conds + [1 + tt * var], *syms, order='grevlex', modulus=2)
    return list(G.exprs) == [1]


class Frame:
    """The frame of a base f = s1 (psi1(gamma) - gamma): g = I + gamma N0, rho = (psi1(gamma) - gamma) / s1."""

    def __init__(self, gamma):
        self.base = Base(gamma)
        self.g, self.gi = self.base.g, self.base.gi
        self.ghi = I2 - sp.expand(gamma).subs(s1, s1**2) * N0
        self.rho = sp.expand((sp.expand(gamma).subs(s1, s1**2) - sp.expand(gamma)) / s1)

    def conj(self, Z):
        return mexp(self.g * Z * self.gi)

    def frame(self, Z):
        return mexp(-s1 * self.g * Z * self.ghi)


# ------------------------------------------------------------------------------------------------- sections
def section1():
    say('Section 1. The chain lemma: (psi1(gamma) - gamma) / s1 is not of the form psi1(kappa) - kappa.')
    import random
    for M in range(1, 13):
        gs = sp.symbols('gm1:%d' % (M + 1))
        gam = sum((gs[m - 1] * s1**m for m in range(1, M + 1)), sp.Integer(0))
        rho = sp.expand((gam.subs(s1, s1**2) - gam) / s1)
        P = sp.Poly(rho, s1)
        co = {m[0]: c for m, c in zip(P.monoms(), P.coeffs())}
        if M == 1:
            ok = sp.expand(co.get(0, 0) + gs[0]) == 0
        else:
            m0, tot = 2 * M - 1, sp.Integer(0)
            while m0 <= P.degree():
                tot += co.get(m0, 0)
                m0 *= 2
            ok = sp.expand(tot - gs[M - 1]) == 0
        check('degree %d: %s' % (M, 'the constant term is -gamma_1' if M == 1 else
                                   'the sum of the coefficients along the chain of %d is gamma_%d' % (2 * M - 1, M)), ok)
    rnd = random.Random(20261225)
    bad_q, bad_2 = 0, 0
    for _ in range(300):
        M = rnd.randint(1, 9)
        cs = [rnd.randint(-3, 3) for _ in range(M)]
        if cs[-1] == 0:
            cs[-1] = 1
        gam = sum((c * s1**(m + 1) for m, c in enumerate(cs)), sp.Integer(0))
        conds = []
        psi_inverse(sp.expand((gam.subs(s1, s1**2) - gam) / s1), conds)
        if all(sp.expand(c) == 0 for c in conds):
            bad_q += 1
        cs2 = [rnd.randint(0, 1) for _ in range(M - 1)] + [1]
        gam2 = sum((c * s1**(m + 1) for m, c in enumerate(cs2)), sp.Integer(0))
        conds = []
        psi_inverse(sp.expand((gam2.subs(s1, s1**2) - gam2) / s1), conds)
        if all(sp.Integer(c) % 2 == 0 for c in conds):
            bad_2 += 1
    check('300 random non-constant gamma over Z: none is a coboundary case', bad_q == 0)
    check('300 random non-constant gamma over F_2: none is a coboundary case modulo 2', bad_2 == 0)


def section2():
    say('Section 2. The frame identities for gamma of degree 4 with symbolic coefficients.')
    gs = sp.symbols('gm1:5')
    fr = Frame(sum((gs[m - 1] * s1**m for m in range(1, 5)), sp.Integer(0)))
    g, gi, ghi, rho, f = fr.g, fr.gi, fr.ghi, fr.rho, fr.base.f
    V = f * N0 - s1 * I2
    check('f = s1^2 rho', sp.expand(f - s1**2 * rho) == 0)
    check('V = f N0 - s1 = -s1 g psi1(g)^-1', mzero(V + s1 * g * ghi))
    check('g^-1 psi1(g) = I + s1 rho N0', mzero(gi * psi1(g) - I2 - s1 * rho * N0))
    zeta = genpoly('z', 2)
    z = fr.conj(zeta)
    check('V psi1(g zeta g^-1) - g zeta g^-1 V = -s1 g (psi1(zeta) - zeta) psi1(g)^-1, zeta generic of degree 2',
          mzero(V * psi1(z) - z * V - fr.frame(psi1(zeta) - zeta)))
    eta = const('n')
    x = mexp(fr.conj(eta) - psi1(fr.conj(eta)))
    check('x = g eta g^-1 - psi1(g eta g^-1), eta constant: g^-1 x psi1(g) = s1 rho [eta, N0]',
          mzero(gi * x * psi1(g) - s1 * rho * comm(eta, N0)))
    check('and g^-1 x N0 psi1(g) = -s1 rho eta21 N0', mzero(gi * x * N0 * psi1(g) + s1 * rho * eta[1, 0] * N0))
    check('modulo 2, for eta = [[e1, e2], [e3, e1]]: g eta g^-1 = eta + e3 (gamma I + gamma^2 N0)',
          all(sp.Poly(sp.expand(v), *gs, s1, e1, e2, e3, modulus=2).is_zero for v in
              fr.conj(sp.Matrix([[e1, e2], [e3, e1]])) - sp.Matrix([[e1, e2], [e3, e1]])
              - e3 * (fr.base.gamma * I2 + fr.base.gamma**2 * N0)))


def section3():
    say('Section 3. First order k >= 2: the orders k + 1 and k + 2, gamma of degree 3 with symbolic coefficients.')
    gs = sp.symbols('gm1:4')
    fr = Frame(sum((gs[m - 1] * s1**m for m in range(1, 4)), sp.Integer(0)))
    rho = fr.rho
    f = fr.base.f
    eta = sp.Matrix([[e1, e2], [e3, -e1]])
    for k in (2, 3, 4):
        cs = {j: sp.symbols('c%d cp%d' % (j, j)) for j in range(1, k)}
        X = fr.base.X0.copy()
        Xp, Y, Yp = sp.zeros(2, 2), sp.zeros(2, 2), sp.zeros(2, 2)
        for j in range(1, k):
            Y += s2**j * cs[j][0] * N0
            Yp += s2**j * cs[j][1] * N0
        yk = fr.conj(eta)
        xk = mexp(yk - psi1(yk))
        X += s2**k * xk
        Y += s2**k * yk
        Yp += s2**k * be * N0
        c1, cp1 = cs[1]
        c2, cp2 = cs[2] if k >= 3 else (sp.Integer(0), be)
        P, Zp, Z = genpoly('P', 1), genpoly('Zp', 2), genpoly('Z', 2)
        y1 = fr.conj(Z)
        x1 = mexp(y1 - psi1(y1))
        L, E1, E2, E3, dets, til = equations(X + s2**(k + 1) * x1, Xp + s2**(k + 1) * P, Y + s2**(k + 1) * y1,
                                             Yp + s2**(k + 1) * fr.conj(Zp), k + 2)
        check('k = %d: the jet holds through order k' % k,
              all(coeff_s2(e, j) == 0 for M in (L, E1, E2, E3) for e in M for j in range(k + 1))
              and all(coeff_s2(e, j) == 0 for e in dets for j in range(k + 1)))
        check('k = %d: at order k + 1, (L) holds with X_(k+1) = Y_(k+1) - psi1(Y_(k+1)), and (E3) is s1^2 X\'_(k+1)' % k,
              mzero(coeffs(L, k + 1)) and mzero(coeffs(E3, k + 1) - s1**2 * P))
        check('k = %d: (E2) at order k + 1 is -s1 g (psi1(Z\') - Z\' + c\'_1 e3 rho N0) psi1(g)^-1 + s1 X\'_(k+1)' % k,
              mzero(coeffs(E2, k + 1) - fr.frame(psi1(Zp) - Zp + cp1 * e3 * rho * N0) - s1 * P))
        Q = const('Q')
        L, E1, E2, E3, dets, til = equations(X + s2**(k + 1) * x1, Xp + s2**(k + 1) * P, Y + s2**(k + 1) * y1,
                                             Yp + s2**(k + 1) * fr.conj(Q), k + 2)
        check('k = %d: (E1) at order k + 1, Z\' = Q constant, is -s1 g (psi1(Z) - Z + rho ([eta + Q, N0] + c1 e3 N0)) psi1(g)^-1 '
              '+ X\'_(k+1)' % k,
              mzero(coeffs(E1, k + 1) - fr.frame(psi1(Z) - Z + rho * (comm(eta + Q, N0) + c1 * e3 * N0)) - P))
        dk = [coeff_s2(e, k + 1) for e in dets]
        pred = [Z.trace() - psi1(Z).trace(), P.trace() - f * (Z[1, 0] - psi1(Z)[1, 0]), f * P[1, 0], 0,
                Z.trace(), Q.trace() - c1 * e3, cp1 * e3, 0]
        check('k = %d: the determinant conditions at order k + 1 (tr Y\' + det Y gives tr Q - c1 e3, tr(Y Y\') gives c\'_1 e3)' % k,
              all(sp.expand(a - b) == 0 for a, b in zip(dk, pred)))
        h, R, Wp, W = const('h'), genpoly('R', 1), genpoly('Wp', 2), genpoly('W', 2)
        y1 = fr.conj(h)
        x1 = mexp(y1 - psi1(y1))
        y2 = fr.conj(W)
        x2 = mexp(y2 - psi1(y2) + (xk if k == 2 else sp.zeros(2, 2)))
        Xc = X + s2**(k + 1) * x1 + s2**(k + 2) * x2
        Xpc = Xp + s2**(k + 2) * R
        Yc = Y + s2**(k + 1) * y1 + s2**(k + 2) * y2
        Ypc = Yp + s2**(k + 1) * fr.conj(Q) + s2**(k + 2) * fr.conj(Wp)
        L, E1, E2, E3, dets, til = equations(Xc, Xpc, Yc, Ypc, k + 3)
        check('k = %d: at order k + 2, (L) holds and (E3) is s1^2 X\'_(k+2)' % k,
              mzero(coeffs(L, k + 2)) and mzero(coeffs(E3, k + 2) - s1**2 * R))
        K2 = (cp2 * e3 + cp1 * h[1, 0]) * N0 + comm(Q, N0)
        check('k = %d: (E2) at order k + 2 is -s1 g (psi1(W\') - W\' + rho ((c\'_2 e3 + c\'_1 h21) N0 + [Q, N0])) psi1(g)^-1 '
              '+ s1 X\'_(k+2), with c\'_2 read as be for k = 2' % k,
              mzero(coeffs(E2, k + 2) - fr.frame(psi1(Wp) - Wp + rho * K2) - s1 * R))
        t2 = sp.expand(coeff_s2((Yc * Ypc).trace(), k + 2))
        check('k = %d: tr(Y Y\') at order k + 2 is c1 Q21 + c\'_2 e3 + c\'_1 h21' % k,
              sp.expand(t2 - (c1 * Q[1, 0] + cp2 * e3 + cp1 * h[1, 0])) == 0)
        if k >= 3:
            Vc = const('U')
            L, E1, E2, E3, dets, til = equations(Xc, Xpc, Yc, Yp + s2**(k + 1) * fr.conj(Q) + s2**(k + 2) * fr.conj(Vc), k + 3)
            check('k = %d: (E1) at order k + 2, W\' = U constant, is -s1 g (psi1(W) - W + rho ((c2 e3 + c1 h21) N0 + '
                  '[h + U, N0])) psi1(g)^-1 + X\'_(k+2)' % k,
                  mzero(coeffs(E1, k + 2) - fr.frame(psi1(W) - W + rho * ((c2 * e3 + c1 * h[1, 0]) * N0 + comm(h + Vc, N0))) - R))
        K1 = comm(eta + Q, N0) + c1 * e3 * N0
        conds = [cp1 * e3] + list(K1) + [Q.trace() - c1 * e3] + list(K2) + [t2]
        conds = [sp.expand(c) for c in conds if sp.expand(c) != 0]
        syms = sorted(set().union(*[c.free_symbols for c in conds]), key=lambda s: s.name)
        G = sp.groebner(conds, *syms, order='grevlex')
        check('k = %d: e1 and e3 lie in the ideal of the conditions K = 0 and the determinant conditions' % k,
              G.contains(e1) and G.contains(e3))
        check('k = %d: 2 e1 = (upper right entry of K at order k + 2) - (tr(Y Y\') at order k + 2), given the order k + 1 '
              'conditions Q21 = -e3, Q11 - Q22 = -2 e1 - c1 e3' % k,
              sp.expand((K2[0, 1] - t2).subs({Q[1, 0]: -e3, Q[0, 0]: Q[1, 1] - 2 * e1 - c1 * e3}) + 2 * e1) == 0)


def section4():
    say('Section 4. First order k = 1: the orders 2 and 3, gamma of degree 3 with symbolic coefficients.')
    gs = sp.symbols('gm1:4')
    fr = Frame(sum((gs[m - 1] * s1**m for m in range(1, 4)), sp.Integer(0)))
    rho = fr.rho
    eta = sp.Matrix([[e1, e2], [e3, -e1]])
    y1 = fr.conj(eta)
    x1 = mexp(y1 - psi1(y1))
    X, Xp, Y, Yp = fr.base.X0 + s2 * x1, sp.zeros(2, 2), s2 * y1, s2 * be * N0
    check('the order-one family holds through order 1', jet_holds(X, Xp, Y, Yp, 1))
    P, Zp, Z = genpoly('P', 1), genpoly('Zp', 2), genpoly('Z', 2)
    y2 = fr.conj(Z)
    x2 = mexp(y2 - psi1(y2) + x1)
    L, E1, E2, E3, dets, til = equations(X + s2**2 * x2, Xp + s2**2 * P, Y + s2**2 * y2, Yp + s2**2 * fr.conj(Zp), 3)
    check('order 2: (L) holds with X_2 = Y_2 - psi1(Y_2) + X_1, and (E3) is s1^2 X\'_2',
          mzero(coeffs(L, 2)) and mzero(coeffs(E3, 2) - s1**2 * P))
    check('order 2: (E2) is -s1 g (psi1(Z\') - Z\' + be e3 rho N0) psi1(g)^-1 + s1 X\'_2',
          mzero(coeffs(E2, 2) - fr.frame(psi1(Zp) - Zp + be * e3 * rho * N0) - s1 * P))
    Q = const('Q')
    L, E1, E2, E3, dets, til = equations(X + s2**2 * x2, Xp + s2**2 * P, Y + s2**2 * y2, Yp + s2**2 * fr.conj(Q), 3)
    K1 = comm(eta + Q, N0) - comm(eta, N0) * eta
    check('order 2: (E1), Z\' = Q constant, is -s1 g (psi1(Z) - Z + rho ([eta + Q, N0] - [eta, N0] eta)) psi1(g)^-1 + X\'_2',
          mzero(coeffs(E1, 2) - fr.frame(psi1(Z) - Z + rho * K1) - P))
    d2 = [coeff_s2(e, 2) for e in dets]
    check('order 2: tr Y\' + det Y gives tr Q + det eta, tr(Y Y\') gives be e3, det Y\' gives 0',
          sp.expand(d2[5] - Q.trace() - eta.det()) == 0 and sp.expand(d2[6] - be * e3) == 0 and d2[7] == 0)
    h, R, Wp, W = const('h'), genpoly('R', 1), genpoly('Wp', 2), genpoly('W', 2)
    y2 = fr.conj(h)
    x2 = mexp(y2 - psi1(y2) + x1)
    y3 = fr.conj(W)
    Xc = X + s2**2 * x2 + s2**3 * mexp(y3 - psi1(y3))
    Yc = Y + s2**2 * y2 + s2**3 * y3
    Ypc = Yp + s2**2 * fr.conj(Q) + s2**3 * fr.conj(Wp)
    L, E1, E2, E3, dets, til = equations(Xc, s2**3 * R, Yc, Ypc, 4)
    check('order 3: (L) holds and (E3) is s1^2 X\'_3', mzero(coeffs(L, 3)) and mzero(coeffs(E3, 3) - s1**2 * R))
    K2 = comm(eta, N0) * Q - be * (h[1, 0] + 2 * e3) * N0 - comm(Q, N0)
    check('order 3: (E2) is -s1 g (psi1(W\') - W\' - rho ([eta, N0] Q - be (h21 + 2 e3) N0 - [Q, N0])) psi1(g)^-1 + s1 X\'_3',
          mzero(coeffs(E2, 3) - fr.frame(psi1(Wp) - Wp - rho * K2) - s1 * R))
    t3 = sp.expand(coeff_s2((Yc * Ypc).trace(), 3))
    check('order 3: tr(Y Y\') is tr(eta Q) + be h21', sp.expand(t3 - (eta * Q).trace() - be * h[1, 0]) == 0)
    conds = [be * e3] + list(K1) + [Q.trace() + eta.det()] + list(K2) + [t3]
    conds = [sp.expand(c) for c in conds if sp.expand(c) != 0]
    others = sorted(set().union(*[c.free_symbols for c in conds]) - {e1, e3}, key=lambda s: s.name)
    G = sp.groebner(conds, *others, e1, e3, order='lex')
    elim = [gg for gg in G.exprs if not (gg.free_symbols - {e1, e3})]
    say('  elimination ideal in e1, e3: %s' % [sp.factor(x) for x in elim])
    check('the elimination ideal is generated by e3 and e1 (e1^2 + 2 e1 + 2)', ideal_is(elim, [e3, e1 * (e1**2 + 2 * e1 + 2)]))
    check('e1^2 + 2 e1 + 2 has no rational root (discriminant -4)', sp.discriminant(e1**2 + 2 * e1 + 2, e1) == -4)


def deviation_f2(base, k, extra=2):
    """The deviation at the first order k over F_2, computed over Z and to be reduced modulo 2: lower orders
    Y_j = a_j I + c_j N0, Y'_j = a'_j I + c'_j N0; at order k, Y_k = g eta g^-1 with eta = [[e1, e2], [e3, e1]],
    X_k = Y_k - psi1(Y_k), X'_k = 0, Y'_k = a'_k I + be N0. Returns the conditions of all orders up to k + extra."""
    X = base.X0.copy()
    Xp, Y, Yp = sp.zeros(2, 2), sp.zeros(2, 2), sp.zeros(2, 2)
    for j in range(1, k):
        a, c, ap, cp = sp.symbols('a%d c%d ap%d cp%d' % (j, j, j, j))
        Y = Y + s2**j * (a * I2 + c * N0)
        Yp = Yp + s2**j * (ap * I2 + cp * N0)
    eta = sp.Matrix([[e1, e2], [e3, e1]])
    yk = mexp(base.g * eta * base.gi)
    X = X + s2**k * (yk - psi1(yk))
    Y = Y + s2**k * yk
    Yp = Yp + s2**k * (sp.Symbol('ap%d' % k) * I2 + be * N0)
    L, E1, E2, E3, dets, til = equations(X, Xp, Y, Yp, k + 1)
    conds = []
    for M in (L, E1, E2, E3):
        for e in M:
            for j in range(k + 1):
                conds += coeff_list(coeff_s2(e, j))
    for e in dets:
        for j in range(k + 1):
            conds += coeff_list(coeff_s2(e, j))
    for kk in range(k + 1, k + extra + 1):
        (X, Xp, Y, Yp), new, cs, _ = solve_order(base, X, Xp, Y, Yp, kk)
        conds += cs
    return conds


def no_point_with_e3_one(conds):
    """True exactly when the conditions have no solution over F_2 with e3 = 1 (the field equations v^2 = v for every
    unknown and every parameter, which hold for elements of F_2, are added)."""
    syms = sorted(set().union(*[c.free_symbols for c in conds]) | {e3}, key=lambda s: s.name)
    G = sp.groebner(conds + [e3 + 1] + [v**2 + v for v in syms], *syms, order='grevlex', modulus=2)
    return list(G.exprs) == [1]


def section6():
    say('Section 6. Over F_2: the deviation conditions with the components along I.')
    base = Base(s1)
    for k in (1, 2, 3, 4):
        t0 = time.time()
        conds = mod2_list(deviation_f2(base, k))
        ok = in_radical_mod2(conds, e3)
        say('  gamma = s1, k = %d: %d conditions modulo 2 (%.1f s)' % (k, len(conds), time.time() - t0))
        check('gamma = s1, k = %d: e3 lies in the radical of the conditions over F_2' % k, ok)
    base = Base(s1**2 + s1**3)
    t0 = time.time()
    conds = mod2_list(deviation_f2(base, 2))
    ok = no_point_with_e3_one(conds)
    say('  gamma = s1^2 + s1^3, k = 2: %d conditions modulo 2 (%.1f s)' % (len(conds), time.time() - t0))
    check('gamma = s1^2 + s1^3, k = 2: no solution over F_2 with e3 = 1', ok)


def section5():
    say('Section 5. Cross-check by the order-by-order solver of the program of Theorem 13.1.28, for gamma = s1^2 + s1^3 and s1 - 2 s1^4.')
    for gam in (s1**2 + s1**3, s1 - 2 * s1**4):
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
        check('gamma = %s: the order-1 solutions are the four-parameter family y = g eta g^-1, y\' = be N0' % gam, ok)
        for k in (1, 2, 3):
            t0 = time.time()
            holds, conds, unk = deviation_conditions(base, k)
            G, elim = eliminate(conds, unk)
            say('  gamma = %s, k = %d: %d conditions at orders %d and %d; elimination ideal %s (%.1f s)'
                % (gam, k, len(conds), k + 1, k + 2, [sp.factor(g) for g in elim], time.time() - t0))
            check('gamma = %s, k = %d: the jet with the order-one family at order k holds through order k' % (gam, k), holds)
            if k == 1:
                check('gamma = %s, k = 1: the ideal is (e3, e1 (e1^2 + 2 e1 + 2))' % gam,
                      ideal_is(elim, [e3, e1 * (e1**2 + 2 * e1 + 2)]))
            else:
                check('gamma = %s, k = %d: the ideal is (e1, e3)' % (gam, k), ideal_is(elim, [e1, e3]))


def section7():
    say('Section 7. The first-order system at a restriction (X0, X0\', 0, 0), for X0 and X0\' of degree at most one.')
    X0, Xp0 = genpoly('A', 1), genpoly('B', 1)
    x, xp, y, yp = genpoly('x', 1), genpoly('p', 1), genpoly('y', 1), genpoly('q', 1)
    X, Xp, Y, Yp = X0 + s2 * x, Xp0 + s2 * xp, s2 * y, s2 * yp
    a = (T - s1)**2 * I2 + (T - s1) * X + Xp
    b = (T - s2)**2 * I2 + (T - s2) * Y + Yp
    at = psi2(a, 2)
    bt = b.applyfunc(lambda e: sp.expand(e).subs(s1, s1**2))
    W1 = (a * bt - b * at).applyfunc(lambda e: coeff_s2(e, 1))
    A0 = s1**2 * I2 - s1 * X0 + Xp0
    B0 = X0 - 2 * s1 * I2
    yh, yph = psi1(y), psi1(yp)
    pred = (T**3 * (x + yh - y) + T**2 * (xp - s1 * x + B0 * yh + yph - y * B0 - yp)
            + T * (A0 * yh + B0 * yph - y * A0 - yp * B0) + (A0 * yph - yp * A0))
    check('the coefficient of s2 in a b~ - b a~ is T^3 (x + psi1(y) - y) + T^2 (x\' - s1 x + B0 psi1(y) + psi1(y\') - y B0 - y\') '
          '+ T (A0 psi1(y) - y A0 + B0 psi1(y\') - y\' B0) + (A0 psi1(y\') - y\' A0), with A0 = s1^2 - s1 X0 + X0\' and '
          'B0 = X0 - 2 s1', mzero(W1 - pred))
    check('A0 is (T - s1)^2 A1 restricted to s2 = 0 and evaluated at T = 0',
          mzero(A0 - ((T - s1)**2 * I2 + (T - s1) * X0 + Xp0).subs(T, 0)))
    Y0, Yp0 = const('C'), const('D')
    Xg, Xpg = X0 + s2 * x, Xp0 + s2 * xp
    Yg, Ypg = Y0 + s2 * y, Yp0 + s2 * yp
    a = (T - s1)**2 * I2 + (T - s1) * Xg + Xpg
    b = (T - s2)**2 * I2 + (T - s2) * Yg + Ypg
    at = psi2(a, 2)
    bt = b.applyfunc(lambda e: sp.expand(e).subs(s1, s1**2))
    W1 = (a * bt - b * at).applyfunc(lambda e: coeff_s2(e, 1))
    a0, a1 = a.applyfunc(lambda e: coeff_s2(e, 0)), a.applyfunc(lambda e: coeff_s2(e, 1))
    b0, b1 = b.applyfunc(lambda e: coeff_s2(e, 0)), b.applyfunc(lambda e: coeff_s2(e, 1))
    check('at a restriction with constant Y0 and Y0\', the coefficient of s2 in a b~ - b a~ is a0 psi1(b1) - b1 a0 + a1 b0',
          mzero(W1 - mexp(a0 * psi1(b1) - b1 * a0 + a1 * b0)))
    # the truncation identity for separated jets below the order k = 3
    Ys = {j: const('Y%d_' % j) for j in (1, 2)}
    Yps = {j: const('Yq%d_' % j) for j in (1, 2)}
    Yt = s2 * Ys[1] + s2**2 * Ys[2]
    Ypt = s2 * Yps[1] + s2**2 * Yps[2]
    c3 = mexp(comm(Xp0, Ypt) - (s2 - s1) * comm(Xp0, Yt))
    rel = sp.zeros(2, 2)
    for j in (1, 2):
        rel += s2**j * (comm(Xp0, Yps[j]) + s1 * comm(Xp0, Ys[j]) - (comm(Xp0, Ys[j - 1]) if j > 1 else sp.zeros(2, 2)))
    check('for separated coefficients below the order 3, the third component of C for the truncated pair is the sum of '
          's2^j ([X0\', Y\'_j] + s1 [X0\', Y_j] - [X0\', Y_(j-1)]) minus s2^3 [X0\', Y_2]',
          mzero(c3 - mexp(rel) + s2**3 * comm(Xp0, Ys[2])))


def main():
    say('Lemma 13.1.32 to Proposition 13.1.34: the restrictions f N0 have separated legs for every f, over Z and F_2.')
    say('python %s, sympy %s' % (sys.version.split()[0], sp.__version__))
    for section in (section1, section2, section3, section4, section5, section6, section7):
        guarded(section)
    say()
    say('%d checks, %d failed, %d sections stopped by an error; %.1f s'
        % (CHECKS, FAILURES, ERRORS, time.time() - START))
    sys.exit(0 if FAILURES == 0 and ERRORS == 0 else 1)


if __name__ == '__main__':
    main()
