#!/usr/bin/env python3
"""
At one restriction of each case left open, at the first order k = 1: without a bound on the degree, the low
coefficients of the order-2 equations: Remark 13.1.43 (25 December 2026; Section 1 repeats
section_13_1_the_open_cases_at_the_first_order_one.py).

The question: the cases of the line left open, each to be proved, or what remains of it stated exactly.

Earlier runs of 25 December preceded this program: Section 1 is the section of
section_13_1_the_open_cases_at_the_first_order_one.py, unchanged; Section 2 ran from a harness on two drafts. The first draft
computed the first-order solutions of the N0-multiples with entries of degree at most three, which misses the solutions
whose x' has degree up to six; with degree at most seven the family has six parameters, and the low coefficients force
only some of its non-separated constants (the first draft's check for that restriction expected all of them and
failed). This program is the second draft, whose four checks of Section 2 passed. Run it with plain python3 under
nice -n 10.

Builds on: section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py (the function equations);
section_13_1_the_third_case_of_the_line.py (the third case).

Pinned, all exact over Q, at four restrictions (the third case with omega = 0 and (y0, y0') = (1, 0) and (0, 1); the
N0-multiples with gamma = 0 and theta = s1^4 - s1^3; A0 = s1^2 I with X0 = [[-s1, s1^2], [-1, s1]]): the first-order
solutions of degree at most three include non-separated ones; for each non-separated basis vector and for three
seeded combinations, the equations of the orders 2 and 3, with unknown entries of degree at most four, are inconsistent
(the augmented rank exceeds the rank by one).

Section 2 (new). The coefficient of s1^m in the order-2 equations involves only the coefficients of degree at most m
of the order-2 unknowns, so the conditions it gives hold with no bound on the degree. At k = 1, with J = 4: at
A0 = s1^2 I with X0 = [[-s1, s1^2], [-1, s1]] they force every non-separated first-order constant to vanish. At the
N0-multiples with theta = s1^4 - s1^3, whose first-order solutions form a six-parameter family with entries of degree at
most seven (larger than the family of degree at most three used in Section 1), they force some of them, and at the
third case with omega = 0 they force some (y0' = 0) or none (y0 = 0); the order 3 is needed there.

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
import random
from sympy.polys.matrices import DomainMatrix as DM


def mats(prefix, B, unknowns):
    out = []
    for nm in ('x', 'p', 'y', 'q'):
        ents = []
        for i in range(4):
            cs = sp.symbols('%s%s%d_0:%d' % (prefix, nm, i, B + 1))
            unknowns.extend(cs)
            ents.append(sum((cc * s1**j for j, cc in enumerate(cs)), sp.Integer(0)))
        out.append(sp.Matrix(2, 2, ents))
    return out


def first_order(X0, Xp0, Y0, Yp0, B):
    unk = []
    x, p, y, q = mats('o1', B, unk)
    L, E1, E2, E3, dets, til = equations(X0 + s2 * x, Xp0 + s2 * p, Y0 + s2 * y, Yp0 + s2 * q, 2)
    ok0 = True
    eqs = []
    for e in list(L) + list(E1) + list(E2) + list(E3) + dets:
        ok0 = ok0 and coeff_s2(e, 0) == 0
        cc = coeff_s2(e, 1)
        if cc != 0:
            eqs += list(sp.Poly(cc, s1).coeffs())
    (tup,) = list(sp.linsolve(eqs, unk))
    sub = dict(zip(unk, tup))
    free = sorted(set().union(*[sp.sympify(t).free_symbols for t in tup]) & set(unk), key=lambda s: s.name)
    return ok0, free, [M.subs(sub).applyfunc(sp.expand) for M in (x, p, y, q)]


def extends(X0, Xp0, Y0, Yp0, o1, D):
    """Whether the first-order coefficients o1 extend to coefficients of the orders 2 and 3 with entries of degree at
    most D: the ranks of the linear system and of its augmented matrix, over Q."""
    x1, p1, y1, q1 = o1
    unk = []
    x2, p2, y2, q2 = mats('o2', D, unk)
    x3, p3, y3, q3 = mats('o3', D, unk)
    X = X0 + s2 * x1 + s2**2 * x2 + s2**3 * x3
    Xp = Xp0 + s2 * p1 + s2**2 * p2 + s2**3 * p3
    Y = Y0 + s2 * y1 + s2**2 * y2 + s2**3 * y3
    Yp = Yp0 + s2 * q1 + s2**2 * q2 + s2**3 * q3
    L, E1, E2, E3, dets, til = equations(X, Xp, Y, Yp, 4)
    eqs = []
    low_ok = True
    for e in list(L) + list(E1) + list(E2) + list(E3) + dets:
        for j in (0, 1):
            low_ok = low_ok and sp.expand(coeff_s2(e, j)) == 0
        for j in (2, 3):
            cc = coeff_s2(e, j)
            if cc != 0:
                eqs += list(sp.Poly(cc, s1).coeffs())
    A, bvec = sp.linear_eq_to_matrix(eqs, unk)
    ra = DM.from_Matrix(A).convert_to(sp.QQ).rank()
    rab = DM.from_Matrix(A.row_join(bvec)).convert_to(sp.QQ).rank()
    return low_ok, ra, rab


def separated(o1):
    x, p, y, q = o1
    return mzero(x) and mzero(p) and all(not sp.sympify(e).has(s1) for e in list(y) + list(q))


CASES = [
    ('the third case with omega = 0, y0 = 1, y0\' = 0 (phi = 1, phi\' = s1)', N0, s1 * N0, N0, Z2),
    ('the third case with omega = 0, y0 = 0, y0\' = 1 (phi = 1, phi\' = s1)', N0, s1 * N0, Z2, N0),
    ('the N0-multiples with gamma = 0 and theta = phi = s1^4 - s1^3 = s1^2 (psi1(s1) - s1)', (s1**4 - s1**3) * N0,
     (s1**5 - s1**4) * N0, Z2, Z2),
    ('A0 = s1^2 I with X0 = [[-s1, s1^2], [-1, s1]], X0\' = s1 X0', sp.Matrix([[-s1, s1**2], [-1, s1]]),
     sp.Matrix([[-s1**2, s1**3], [-s1, s1**2]]), Z2, Z2),
]


# ------------------------------------------------------------------------------------------------- sections
def section1():
    say('Section 1. At one restriction of each open case: the first-order solutions, and whether those that are not '
        'separated extend to the orders 2 and 3 at the first order k = 1, with entries of degree at most four.')
    rnd = random.Random(20261225)
    for name, X0, Xp0, Y0, Yp0 in CASES:
        t0 = time.time()
        ok0, free, o1 = first_order(X0, Xp0, Y0, Yp0, 3)
        say('  %s: %d free constants in the first-order solutions of degree at most 3' % (name, len(free)))
        trials = []
        for fv in free:
            sub = {f: (1 if f == fv else 0) for f in free}
            trials.append(('basis vector %s' % fv.name, [M.subs(sub) for M in o1]))
        for i in range(3):
            sub = {f: rnd.choice([-3, -2, -1, 1, 2, 3]) for f in free}
            trials.append(('seeded combination %d' % (i + 1), [M.subs(sub) for M in o1]))
        nonsep = [(lab, v) for lab, v in trials if not separated(v)]
        results = []
        for lab, v in nonsep:
            low_ok, ra, rab = extends(X0, Xp0, Y0, Yp0, v, 4)
            results.append((lab, low_ok, ra, rab))
            say('    %s: holds through order 1: %s; rank %d, augmented %d' % (lab, low_ok, ra, rab))
        check('%s: the restriction holds, some first-order solution is not separated, and none of the %d non-separated '
              'trials extends to the orders 2 and 3 with entries of degree at most four (%.1f s)'
              % (name, len(nonsep), time.time() - t0),
              ok0 and len(nonsep) > 0 and all(lo and rab == ra + 1 for lab, lo, ra, rab in results))


def order2_low(X0, Xp0, Y0, Yp0, o1, J):
    """The coefficients of s1^m, m <= J, of the order-2 equations, with the order-2 unknowns of degree at most J: only
    coefficients of degree at most m of the unknowns can enter the coefficient of s1^m, so no bound on their degree is
    assumed."""
    x1, p1, y1, q1 = o1
    unk = []
    x2, p2, y2, q2 = mats('o2', J, unk)
    L, E1, E2, E3, dets, til = equations(X0 + s2 * x1 + s2**2 * x2, Xp0 + s2 * p1 + s2**2 * p2, Y0 + s2 * y1 + s2**2 * y2,
                                         Yp0 + s2 * q1 + s2**2 * q2, 3)
    eqs = []
    for e in list(L) + list(E1) + list(E2) + list(E3) + dets:
        cc = sp.expand(coeff_s2(e, 2))
        for m in range(J + 1):
            c = sp.expand(cc.coeff(s1, m))
            if c != 0:
                eqs.append(c)
    return eqs, unk


def section2():
    say('Section 2. Without a bound on the degree: the coefficients of s1^m, m <= J, of the order-2 equations at k = 1.')
    for idx, J, B, expect in ((2, 4, 7, 'some'), (3, 4, 4, 'all'), (0, 4, 4, 'some'), (1, 4, 4, 'none')):
        name, X0, Xp0, Y0, Yp0 = CASES[idx]
        t0 = time.time()
        ok0, free, o1 = first_order(X0, Xp0, Y0, Yp0, B)
        say('  %s: %d free constants in the first-order solutions with entries of degree at most %d' % (name, len(free), B))
        pars = sp.symbols('m1:%d' % (len(free) + 1))
        o1s = [M.subs(dict(zip(free, pars))) for M in o1]
        nonsep = []
        for fv, pv in zip(free, pars):
            sub = {f: (1 if f == fv else 0) for f in free}
            if not separated([M.subs(sub) for M in o1]):
                nonsep.append(pv)
        eqs, unk = order2_low(X0, Xp0, Y0, Yp0, o1s, J)
        A, bv = sp.linear_eq_to_matrix(eqs, unk)
        indep = not (A.free_symbols & set(pars))
        left = DM.from_Matrix(A).convert_to(sp.QQ).transpose().nullspace().to_Matrix()
        conds = [sp.expand((left[i, :] * bv)[0, 0]) for i in range(left.rows)]
        conds = [c for c in conds if c != 0]
        G = sp.groebner(conds, *pars, order='lex') if conds else None
        forced = [pv for pv in nonsep if G is not None and any(sp.expand(g - pv**k) == 0 for g in G.exprs for k in (1, 2))]
        say('  %s, J = %d: non-separated parameters %s; conditions %s; forced to vanish: %s (%.1f s)'
            % (name, J, [str(p) for p in nonsep], (list(G.exprs) if G else []), [str(p) for p in forced], time.time() - t0))
        if expect == 'all':
            check('%s: the coefficients of s1^m, m <= %d, of the order-2 equations, whose matrix does not depend on the '
                  'first-order constants, force every non-separated first-order constant to vanish, at k = 1 and with no '
                  'bound on the degree' % (name, J), ok0 and indep and set(forced) == set(nonsep) and len(nonsep) > 0)
        elif expect == 'some':
            check('%s: they force some but not all non-separated constants to vanish (the order 3 is needed for the rest)'
                  % name, ok0 and indep and 0 < len(forced) < len(nonsep))
        else:
            check('%s: they force none of them (the order 3 is needed)' % name, ok0 and indep and len(forced) == 0)


def main():
    say('Remark 13.1.43: the open cases at k = 1, low coefficients of the order 2.')
    say('python %s, sympy %s' % (sys.version.split()[0], sp.__version__))
    guarded(section1)
    guarded(section2)
    say()
    say('%d checks, %d failed, %d sections stopped by an error; %.1f s'
        % (CHECKS, FAILURES, ERRORS, time.time() - START))
    sys.exit(0 if FAILURES == 0 and ERRORS == 0 else 1)


if __name__ == '__main__':
    main()
