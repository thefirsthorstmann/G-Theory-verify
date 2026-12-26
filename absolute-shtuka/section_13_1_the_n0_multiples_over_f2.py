#!/usr/bin/env python3
"""
Over F_2, the restrictions of Proposition 13.1.39 at the first orders k = 1, 2 and 3, with the components
along I: Proposition 13.1.44 (25 December 2026).

Two earlier drafts preceded this program: the first (k = 1 and 2 only) failed one check, because it wrote the term
theta e3 (a'1 I + be N0) without the frame g ( ) psi1(g)^-1 (the conclusion a'1 e3 = be e3 = 0 is the same); the
second, with that check corrected and k = 3 added, passed 14 checks, none failed, 156.3 s. Run it with plain python3
under nice -n 10. The helpers up to the line "the helpers of this program" are those of section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py, and those after it, up
to the sections, are those of section_13_1_the_n0_multiples_with_omega_a_coboundary.py, unchanged.

Builds on: section_13_1_the_n0_multiples_with_omega_a_coboundary.py (the frame of Proposition 13.1.39: N0Family, ab_minus_ba, tcoef, unchanged); section_13_1_the_restrictions_f_n0_have_separated_legs_for_every_f.py (Theorem 13.1.33
over F_2).

Pinned, all exact modulo 2, for phi and gamma of degree 2 with symbolic coefficients (computed over Z, then read
modulo 2), eta = [[e1, e2], [e3, e1]]:
 k = 1: the order-one family with y' = a'1 I + be N0 holds through order 1; the coefficient of T^0 at the order 2 is
   s1^2 g (psi1(Z') - Z') psi1(g)^-1 + theta e3 g (a'1 I + be N0) psi1(g)^-1; for e3 = 1 (so a'1 = be = 0) the coefficient of T is
   s1^2 g (psi1(Z) - Z) psi1(g)^-1 + theta g K1 psi1(g)^-1 with K1 of lower left entry 1.
 k = 2: the jet holds through order 2; the coefficient of T^0 at the order 3 is s1^2 g (psi1(Z') - Z') psi1(g)^-1 +
   c'1 e3 theta N0; for e3 = 1 (so c'1 = 0) the coefficient of T gives Q21 = 1, Q11 + Q22 = c1; with the order 3 solved,
   the coefficient of T^0 at the order 4 is s1^2 g (psi1(Z'') - Z'') psi1(g)^-1 + theta g ((1 + a'2) I + (be + c1) N0)
   psi1(g)^-1, and det Y' = 0 at the order 4 reads a'2^2 = 0.
 k = 3: the jet holds through order 3; the coefficient of T^0 at the order 4 is s1^2 g (psi1(Z') - Z') psi1(g)^-1 +
   c'1 e3 theta N0; for e3 = 1 (so c'1 = 0) the coefficient of T gives Q21 = 1 and Q11 + Q22 = c1; the determinant
   conditions at the order 4 read tr Q + a2^2 + c1 and a'2^2, so a2 = a'2 = 0; with the order 4 solved, the coefficient
   of T^0 at the order 5 is s1^2 g (psi1(Z'') - Z'') psi1(g)^-1 + theta g ((1 + a'2) I + (c'2 + c1) N0) psi1(g)^-1.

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


def const(name):
    return sp.Matrix(2, 2, sp.symbols('%s11 %s12 %s21 %s22' % (name, name, name, name)))


def ab_minus_ba(X, Xp, Y, Yp, K):
    a = (T - s1)**2 * I2 + (T - s1) * X + Xp
    b = (T - s2)**2 * I2 + (T - s2) * Y + Yp
    return (a * b.applyfunc(lambda e: sp.expand(e).subs(s1, s1**2)) - b * psi2(a, K)).applyfunc(lambda e: trunc(e, K))


def tcoef(W, j, d):
    return W.applyfunc(lambda e: sp.expand(sp.expand(coeff_s2(e, j)).coeff(T, d)))


class N0Family:
    """X0 = phi N0, X0' = phi' N0 with omega = phi' - s1 phi = s1^2 (gamma - psi1(gamma)); g = I + gamma N0,
    rho = (psi1(gamma) - gamma) / s1, theta = phi - 2 s1^2 rho, lam = phi - s1^2 rho."""

    def __init__(self, phi, gamma):
        self.phi = sp.expand(phi)
        self.gamma = sp.expand(gamma)
        gh = self.gamma.subs(s1, s1**2)
        self.rho = sp.expand((gh - self.gamma) / s1)
        self.phip = sp.expand(s1 * self.phi + s1**2 * (self.gamma - gh))
        self.theta = sp.expand(self.phi - 2 * s1**2 * self.rho)
        self.lam = sp.expand(self.phi - s1**2 * self.rho)
        self.g = I2 + self.gamma * N0
        self.gi = I2 - self.gamma * N0
        self.ghi = I2 - gh * N0
        self.X0 = self.phi * N0
        self.Xp0 = self.phip * N0

    def conj(self, Z):
        return mexp(self.g * Z * self.gi)

    def fr(self, Z):
        return mexp(self.g * Z * self.ghi)


# ------------------------------------------------------------------------------------------------- sections


def z2(e):
    e = sp.expand(e)
    if e == 0:
        return True
    gens = sorted(e.free_symbols, key=lambda s: s.name) or [s1]
    return sp.Poly(e, *gens, modulus=2).is_zero


def mz2(M):
    return all(z2(e) for e in M)


def section1():
    say('Section 1. Over F_2, the restrictions of Proposition 13.1.39 at the first orders k = 1 and 2, with the components '
        'along I; phi and gamma of degree 2 with symbolic coefficients, computed over Z and read modulo 2.')
    phi = genpoly('f', 2)[0, 0]
    gs = sp.symbols('gm1:3')
    F = N0Family(phi, gs[0] * s1 + gs[1] * s1**2)
    eta = sp.Matrix([[e1, e2], [e3, e1]])
    P = comm(eta, N0)
    check('modulo 2, [eta, N0] = e3 I for eta = [[e1, e2], [e3, e1]]', mz2(P - e3 * I2))
    yk = F.conj(eta)
    xk = mexp(yk - psi1(yk))
    xpk = F.fr(F.lam * P)
    # k = 1
    ap1 = sp.Symbol('ap1')
    X, Xp, Y, Yp = F.X0 + s2 * xk, F.Xp0 + s2 * xpk, s2 * yk, s2 * (ap1 * I2 + be * N0)
    W = ab_minus_ba(X, Xp, Y, Yp, 2)
    L, E1, E2, E3, dets, til = equations(X, Xp, Y, Yp, 2)
    check('k = 1: the order-one family with y\' = a\'1 I + be N0 satisfies the commutation and the determinant conditions '
          'through order 1, modulo 2', all(z2(coeff_s2(e, j)) for e in W for j in (0, 1))
          and all(z2(coeff_s2(e, j)) for e in dets for j in (0, 1)))
    x2, p2, Zp, Z = genpoly('xa', 1), genpoly('pa', 1), genpoly('Zp', 1), genpoly('Z', 1)
    W = ab_minus_ba(X + s2**2 * x2, Xp + s2**2 * p2, Y + s2**2 * F.conj(Z), Yp + s2**2 * F.conj(Zp), 3)
    check('k = 1: the coefficient of T^0 at the order 2 is s1^2 g (psi1(Z\') - Z\') psi1(g)^-1 + theta e3 g (a\'1 I + be N0) '
          'psi1(g)^-1, modulo 2', mz2(tcoef(W, 2, 0) - (s1**2 * F.fr(psi1(Zp) - Zp) + F.theta * e3 * F.fr(ap1 * I2 + be * N0))))
    Q = const('Q')
    sub = {e3: 1, ap1: 0, be: 0}
    W = ab_minus_ba((X + s2**2 * x2).subs(sub), (Xp + s2**2 * p2).subs(sub), (Y + s2**2 * F.conj(Z)).subs(sub),
                    (Yp + s2**2 * F.conj(Q)).subs(sub), 3)
    K1 = (comm(eta + Q, N0) + P * eta).subs(sub)
    check('k = 1, e3 = 1 (so that a\'1 = be = 0): with Z\' = Q constant the coefficient of T at the order 2 is s1^2 g '
          '(psi1(Z) - Z) psi1(g)^-1 + theta g K1 psi1(g)^-1 modulo 2, K1 = [eta + Q, N0] + [eta, N0] eta, whose lower left '
          'entry is 1', mz2(tcoef(W, 2, 1) - (s1**2 * F.fr(psi1(Z) - Z) + F.theta * F.fr(K1)).subs(sub)) and z2(K1[1, 0] - 1))
    # k = 2
    c1, cp1, ap2 = sp.symbols('c1 cp1 ap2')
    X, Xp = F.X0 + s2**2 * xk, F.Xp0 + s2**2 * xpk
    Y = s2 * c1 * N0 + s2**2 * yk
    Yp = s2 * cp1 * N0 + s2**2 * (ap2 * I2 + be * N0)
    L, E1, E2, E3, dets, til = equations(X, Xp, Y, Yp, 3)
    W = ab_minus_ba(X, Xp, Y, Yp, 3)
    check('k = 2: the jet (order 1: c1 N0, c\'1 N0; order 2: the family with y\' = a\'2 I + be N0) satisfies the commutation '
          'and the determinant conditions through order 2, modulo 2', all(z2(coeff_s2(e, j)) for e in W for j in (0, 1, 2))
          and all(z2(coeff_s2(e, j)) for e in dets for j in (0, 1, 2)))
    xa, pa = genpoly('xa', 1), genpoly('pa', 1)
    W = ab_minus_ba(X + s2**3 * xa, Xp + s2**3 * pa, Y + s2**3 * F.conj(Z), Yp + s2**3 * F.conj(Zp), 4)
    check('k = 2: the coefficient of T^0 at the order 3 is s1^2 g (psi1(Z\') - Z\') psi1(g)^-1 + c\'1 e3 theta N0, modulo 2',
          mz2(tcoef(W, 3, 0) - (s1**2 * F.fr(psi1(Zp) - Zp) + cp1 * e3 * F.theta * N0)))
    sub = {e3: 1, cp1: 0}
    W = ab_minus_ba((X + s2**3 * xa).subs(sub), (Xp + s2**3 * pa).subs(sub), (Y + s2**3 * F.conj(Z)).subs(sub),
                    (Yp + s2**3 * F.conj(Q)).subs(sub), 4)
    K1 = (comm(eta + Q, N0) + c1 * e3 * N0).subs(sub)
    check('k = 2, e3 = 1 (so that c\'1 = 0): with Z\' = Q constant the coefficient of T at the order 3 is s1^2 g (psi1(Z) - Z) '
          'psi1(g)^-1 + theta g ([eta + Q, N0] + c1 e3 N0) psi1(g)^-1 modulo 2, so that Q21 = 1 and Q11 + Q22 = c1',
          mz2(tcoef(W, 3, 1) - (s1**2 * F.fr(psi1(Z) - Z) + F.theta * F.fr(K1)).subs(sub)))
    h = const('h')
    Qs = Q.subs({Q[1, 0]: 1, Q[0, 0]: Q[1, 1] + c1})
    Zpp, xb, pb, yb = genpoly('Zq', 1), genpoly('xb', 1), genpoly('pb', 1), genpoly('yb', 1)
    y3 = F.conj(h)
    Xc = (X + s2**3 * mexp(y3 - psi1(y3)) + s2**4 * xb).subs(sub)
    Xpc = (Xp + s2**3 * F.fr(F.lam * comm(h, N0)) + s2**4 * pb).subs(sub)
    Yc = (Y + s2**3 * y3 + s2**4 * yb).subs(sub)
    Ypc = (Yp + s2**3 * F.conj(Qs) + s2**4 * F.conj(Zpp)).subs(sub)
    W = ab_minus_ba(Xc, Xpc, Yc, Ypc, 5)
    K2 = (1 + ap2) * I2 + (be + c1) * N0
    check('k = 2, e3 = 1, c\'1 = 0, with the order 3 solved: the coefficient of T^0 at the order 4 is s1^2 g (psi1(Z\'\') - Z\'\') '
          'psi1(g)^-1 + theta g ((1 + a\'2) I + (be + c1) N0) psi1(g)^-1, modulo 2',
          mz2(tcoef(W, 4, 0) - (s1**2 * F.fr(psi1(Zpp) - Zpp) + F.theta * F.fr(K2))))
    Ld, E1d, E2d, E3d, dets, til = equations(Xc, Xpc, Yc, Ypc, 5)
    d4 = [coeff_s2(e, 4) for e in dets]
    check('k = 2, e3 = 1, c\'1 = 0: the condition det Y\' = 0 at the order 4 reads a\'2^2 = 0 modulo 2, so a\'2 = 0 and the '
          'diagonal entries 1 + a\'2 of the coefficient of T^0 at the order 4 are 1', z2(d4[7] - ap2**2))

    # k = 3
    c1, cp1, c2, cp2, a2, ap2, ap3 = sp.symbols('c1 cp1 c2 cp2 a2 ap2 ap3')
    X, Xp = F.X0 + s2**3 * xk, F.Xp0 + s2**3 * xpk
    Y = s2 * c1 * N0 + s2**2 * (a2 * I2 + c2 * N0) + s2**3 * yk
    Yp = s2 * cp1 * N0 + s2**2 * (ap2 * I2 + cp2 * N0) + s2**3 * (ap3 * I2 + be * N0)
    Z, Zp = genpoly('Z', 1), genpoly('Zp', 1)
    xa, pa = genpoly('xa', 1), genpoly('pa', 1)
    W = ab_minus_ba(X + s2**4 * xa, Xp + s2**4 * pa, Y + s2**4 * F.conj(Z), Yp + s2**4 * F.conj(Zp), 5)
    check('k = 3: the jet (orders 1 and 2 with components a2 I and a\'2 I; order 3 the family with y\' = a\'3 I + be N0) '
          'satisfies the commutation through order 3, modulo 2', all(z2(coeff_s2(e, j)) for e in W for j in range(4)))
    check('k = 3: the coefficient of T^0 at the order 4 is s1^2 g (psi1(Z\') - Z\') psi1(g)^-1 + c\'1 e3 theta N0, modulo 2',
          mz2(tcoef(W, 4, 0) - (s1**2 * F.fr(psi1(Zp) - Zp) + cp1 * e3 * F.theta * N0)))
    Q = const('Q')
    sub = {e3: 1, cp1: 0}
    W = ab_minus_ba((X + s2**4 * xa).subs(sub), (Xp + s2**4 * pa).subs(sub), (Y + s2**4 * F.conj(Z)).subs(sub),
                    (Yp + s2**4 * F.conj(Q)).subs(sub), 5)
    K1 = (comm(eta + Q, N0) + c1 * e3 * N0).subs(sub)
    check('k = 3, e3 = 1 (so that c\'1 = 0): with Z\' = Q constant the coefficient of T at the order 4 is s1^2 g (psi1(Z) - Z) '
          'psi1(g)^-1 + theta g ([eta + Q, N0] + c1 e3 N0) psi1(g)^-1 modulo 2, so that Q21 = 1 and Q11 + Q22 = c1',
          mz2(tcoef(W, 4, 1) - (s1**2 * F.fr(psi1(Z) - Z) + F.theta * F.fr(K1)).subs(sub)))
    L, E1, E2, E3, dets, til = equations((X + s2**4 * xa).subs(sub), (Xp + s2**4 * pa).subs(sub), (Y + s2**4 * F.conj(Z)).subs(sub),
                                         (Yp + s2**4 * F.conj(Q)).subs(sub), 5)
    d4 = [coeff_s2(e, 4) for e in dets]
    check('k = 3, e3 = 1, c\'1 = 0: at the order 4, tr Y\' + det Y reads tr Q + a2^2 + c1 and det Y\' reads a\'2^2, modulo 2; '
          'with tr Q = c1 this gives a2 = a\'2 = 0', z2(d4[5] - (Q.trace() + a2**2 + c1)) and z2(d4[7] - ap2**2))
    h = const('h')
    Qs = Q.subs({Q[1, 0]: 1, Q[0, 0]: Q[1, 1] + c1})
    Zpp, xb, pb, yb = genpoly('Zq', 1), genpoly('xb', 1), genpoly('pb', 1), genpoly('yb', 1)
    y4 = F.conj(h)
    sub2 = {e3: 1, cp1: 0, a2: 0}
    Xc = (X + s2**4 * mexp(y4 - psi1(y4)) + s2**5 * xb).subs(sub2)
    Xpc = (Xp + s2**4 * F.fr(F.lam * comm(h, N0)) + s2**5 * pb).subs(sub2)
    Yc = (Y + s2**4 * y4 + s2**5 * yb).subs(sub2)
    Ypc = (Yp + s2**4 * F.conj(Qs) + s2**5 * F.conj(Zpp)).subs(sub2)
    W = ab_minus_ba(Xc, Xpc, Yc, Ypc, 6)
    K2 = (1 + ap2) * I2 + (cp2 + c1) * N0
    check('k = 3, e3 = 1, c\'1 = a2 = 0, with the order 4 solved: the coefficient of T^0 at the order 5 is s1^2 g (psi1(Z\'\') '
          '- Z\'\') psi1(g)^-1 + theta g ((1 + a\'2) I + (c\'2 + c1) N0) psi1(g)^-1, modulo 2, whose diagonal is 1 once a\'2 = 0',
          mz2(tcoef(W, 5, 0) - (s1**2 * F.fr(psi1(Zpp) - Zpp) + F.theta * F.fr(K2))))


def main():
    say('Proposition 13.1.44: over F_2, Proposition 13.1.39 at k = 1, 2 and 3.')
    say('python %s, sympy %s' % (sys.version.split()[0], sp.__version__))
    guarded(section1)
    say()
    say('%d checks, %d failed, %d sections stopped by an error; %.1f s'
        % (CHECKS, FAILURES, ERRORS, time.time() - START))
    sys.exit(0 if FAILURES == 0 and ERRORS == 0 else 1)


if __name__ == '__main__':
    main()
