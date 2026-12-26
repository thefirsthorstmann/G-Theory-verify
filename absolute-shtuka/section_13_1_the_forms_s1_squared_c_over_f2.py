#!/usr/bin/env python3
"""
Over F_2, the restrictions to the line s2 = 0 with A2 restricted to I and A0 = s1^2 C for C of order three:
Proposition 13.1.42 (25 December 2026).

The question: the cases that Remark 13.1.41 leaves, cheapest first: (a) the F_2 versions of Propositions 13.1.38
and 13.1.39; (b) the F_2 forms s1^2 C with C not unipotent.

One earlier run of a draft of this program passed its 31 checks in 64.7 s. Run it with plain python3 under
nice -n 10. The helpers up to the line "the helpers of this program" are those of section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py, unchanged.

Builds on: section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py (the function equations); section_13_1_restrictions_with_a0_s1_squared_c_and_with_n0_multiples.py (Proposition 13.1.38 over Z); section_13_1_coefficients_counts_gluings_and_density.py (the example of its
Section 4).

Pinned, all exact, over F_2:
 Section 1. The two elements C of order three in SL2(F_2) have trace 1. For X = [[a, b], [c, a]], tr(X C) = a + b + c,
   and with a = b + c, det X = b^2 + b c + c^2, a form with no zero other than (0, 0). With entries of degree at most
   three, the restrictions with A0 = s1^2 C are exactly X0 = s1 M for the three M of order two, for each C. For each of
   the six pairs (C, M): [C, M] != 0; the constant coefficients below the first order that is not separated are
   multiples of I; every first-order solution with entries of degree at most three is separated, with y and y'
   multiples of I; for y' = b C the right side of the equation for y is s1 b [C, M].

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
import itertools
from sympy.polys.matrices import DomainMatrix as DM


def z2(e):
    e = sp.expand(e)
    if e == 0:
        return True
    gens = sorted(e.free_symbols, key=lambda s: s.name) or [s1]
    return sp.Poly(e, *gens, modulus=2).is_zero


def mz2(M):
    return all(z2(e) for e in M)


def polys_upto(d):
    return [sum((b * s1**i for i, b in enumerate(bits)), sp.Integer(0)) for bits in itertools.product((0, 1), repeat=d + 1)]


def first_order_nullspace_mod2(X0, Xp0, B):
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
    ok0 = all(z2(coeff_s2(e, 0)) for e in list(L) + list(E1) + list(E2) + list(E3) + dets)
    rows = []
    for e in list(L) + list(E1) + list(E2) + list(E3) + dets:
        cc = coeff_s2(e, 1)
        if cc != 0:
            for co in sp.Poly(cc, s1).coeffs():
                Pc = sp.Poly(co, *unknowns)
                row = [int(Pc.coeff_monomial(u)) % 2 for u in unknowns]
                if any(row):
                    rows.append(row)
    A = DM([[sp.GF(2)(v) for v in r] for r in rows], (len(rows), len(unknowns)), sp.GF(2))
    N = A.nullspace().to_Matrix()
    vecs = []
    for i in range(N.rows):
        sub = {u: int(N[i, j]) % 2 for j, u in enumerate(unknowns)}
        vecs.append([M.subs(sub).applyfunc(lambda e: sp.Poly(sp.expand(e), s1, modulus=2).as_expr() if e != 0 else 0)
                     for M in (x, p, y, q)])
    return ok0, vecs


# ------------------------------------------------------------------------------------------------- sections
CS = [sp.Matrix([[0, 1], [1, 1]]), sp.Matrix([[1, 1], [1, 0]])]
MS = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[1, 0], [1, 1]]), sp.Matrix([[1, 1], [0, 1]])]


def section1():
    say('Section 1. Over F_2, the restrictions with A0 = s1^2 C for C of order three.')
    for C in CS:
        check('C = %s: det C = 1 and tr C = 1 over F_2, and C^3 = I' % list(C), C.det() % 2 == 1 and C.trace() % 2 == 1
              and mz2(C**3 - I2))
    a, b, c = sp.symbols('ea eb ec')
    X = sp.Matrix([[a, b], [c, a]])
    for C in CS:
        trXC = sp.expand((X * C).trace())
        check('C = %s: tr(X C) = a + b + c modulo 2 for X = [[a, b], [c, a]], and with a = b + c, det X = b^2 + b c + c^2 '
              'modulo 2' % list(C), z2(trXC - (a + b + c)) and z2(X.det().subs(a, b + c) - (b**2 + b * c + c**2)))
    check('the form b^2 + b c + c^2 has no zero over F_2 other than (0, 0)',
          all((bb * bb + bb * cc + cc * cc) % 2 == 1 for bb, cc in ((1, 0), (0, 1), (1, 1))))
    P3 = polys_upto(3)
    for C in CS:
        t0 = time.time()
        sols = []
        for aa in P3:
            for bb in P3:
                for cc in P3:
                    X0 = sp.Matrix([[aa, bb], [cc, aa]])
                    Xp0 = s1**2 * (C + I2) + s1 * X0
                    if all(z2(e) for e in [X0.trace(), Xp0.trace() + X0.det(), (X0 * Xp0).trace(), Xp0.det()]):
                        sols.append(X0)
        found = sorted([tuple(sp.expand(e / s1) for e in X0) for X0 in sols], key=str)
        expect = sorted([tuple(M) for M in MS], key=str)
        say('  C = %s: %d restrictions with entries of degree at most 3 (%.1f s)' % (list(C), len(sols), time.time() - t0))
        check('C = %s: with entries of degree at most 3 the restrictions are exactly X0 = s1 M for the three M = '
              '[[0, 1], [1, 0]], [[1, 0], [1, 1]], [[1, 1], [0, 1]]' % list(C), found == [tuple(sp.Integer(v) for v in M) for M in expect])
    for C in CS:
        for M in MS:
            X0 = s1 * M
            Xp0 = mexp(s1**2 * (C + I2) + s1 * X0)
            name = 'C = %s, M = %s' % (list(C), list(M))
            check('%s: A0 = s1^2 I - s1 X0 + X0\' = s1^2 C and [C, M] != 0 over F_2' % name,
                  mz2(s1**2 * I2 - s1 * X0 + Xp0 - s1**2 * C) and not mz2(comm(C, M)))
            pairs = []
            for vals in itertools.product((0, 1), repeat=8):
                Yj = sp.Matrix([[vals[0], vals[1]], [vals[2], vals[3]]])
                Ypj = sp.Matrix([[vals[4], vals[5]], [vals[6], vals[7]]])
                if Yj.trace() % 2 != 0:
                    continue
                rel = list(comm(Yj, X0)) + list(comm(X0, Ypj) + comm(Xp0, Yj)) + list(comm(Xp0, Ypj) + s1 * comm(Xp0, Yj))
                if all(z2(e) for e in rel):
                    pairs.append((tuple(Yj), tuple(Ypj)))
            scal = all(Y[1] == 0 and Y[2] == 0 and Y[0] == Y[3] and Yp[1] == 0 and Yp[2] == 0 and Yp[0] == Yp[3]
                       for Y, Yp in pairs)
            check('%s: below the first order that is not separated, the constant coefficients Y_j, Y\'_j satisfying the '
                  'relations of Proposition 13.1.34(c) are multiples of I (%d pairs)' % (name, len(pairs)), scal and len(pairs) == 4)
            ok0, vecs = first_order_nullspace_mod2(X0, Xp0, 3)
            sep = all(mz2(x) and mz2(p) and all(not sp.sympify(e).has(s1) for e in list(y) + list(q))
                      and z2(y[0, 1]) and z2(y[1, 0]) and z2(y[0, 0] - y[1, 1]) and z2(q[0, 1]) and z2(q[1, 0])
                      and z2(q[0, 0] - q[1, 1]) for x, p, y, q in vecs)
            check('%s: every first-order solution over F_2 with entries of degree at most 3 has x = x\' = 0 and y, y\' '
                  'constant multiples of I (null space of dimension %d)' % (name, len(vecs)), ok0 and sep and len(vecs) == 2)
            bsym = sp.Symbol('bb')
            yp = bsym * C
            B0 = X0 - 2 * s1 * I2
            rhs = mexp(yp * B0 - B0 * psi1(yp))
            ycoef = rhs.applyfunc(lambda e: sp.expand(e).coeff(s1, 1))
            check('%s: for y\' = b C, the right side y\' B0 - B0 psi1(y\') is s1 b [C, M] modulo 2, not zero for b = 1, '
                  'while s1^2 (C psi1(y) - y C) has no term in s1' % name,
                  mz2(rhs - s1 * bsym * comm(C, M)) and not mz2(ycoef.subs(bsym, 1)))


def main():
    say('Proposition 13.1.42: over F_2, the restrictions with A0 = s1^2 C, C of order three.')
    say('python %s, sympy %s' % (sys.version.split()[0], sp.__version__))
    guarded(section1)
    say()
    say('%d checks, %d failed, %d sections stopped by an error; %.1f s'
        % (CHECKS, FAILURES, ERRORS, time.time() - START))
    sys.exit(0 if FAILURES == 0 and ERRORS == 0 else 1)


if __name__ == '__main__':
    main()
