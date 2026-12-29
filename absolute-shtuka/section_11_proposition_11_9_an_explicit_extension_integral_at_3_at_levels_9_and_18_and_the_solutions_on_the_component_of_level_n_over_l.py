#!/usr/bin/env python3
"""
An explicit extension of the twist that is invertible over the
localization of S at the ramified prime 3 (levels 9 and 18) and carries a psi_3-semilinear map Psi with
Psi o Phi' = Phi'^(3m) o Psi that is nonzero on the component of level N; and the vanishing of every solution on the
component of level N/l whenever the component of level N is nonzero (all four levels).

What is constructed (levels 9 and 18, for each datum and each m in 1, -1, 3).
 1. In the component K' = Q(zeta_3, i) of level N/3, with s = sqrt(-3), delta^2 = -255, lambda = (1 + delta)/16 and
    z as in part 3, let Phi_0(w) = z^m tau(w) on K'(delta) = K'^2 (basis 1, delta); its matrix is Y_0'.
 2. With r an integer, r^2 = 85 modulo a power of 3, the vector f = (1/2, -s/(6r)) approximates 3-adically an
    eigenvector of multiplication by delta. Put f' = Phi_0(f), and take the basis
           g_1 = f + eps f' ,     g_2 = s^k f' ,       eps = 1 or -1,
    where s^k exactly divides 1 - lambda^m at the place where delta = r s: k = 1 when 3 does not divide m, and
    k = 3 + 2 v_3(m) when it does (k = 5 for m = 3). The matrix U of Phi_0 in this basis is checked to have entries
    integral at 3 and a determinant that is a unit at 3.
 3. Modulo 3 the ring Z_(3)[i, s] is F_9[e]/(e^2). A matrix g = a + s b with a invertible modulo 3 is found, by
    enumeration over F_9, with g U = G_0 sigma(g) modulo 3, where G_0 is the component of level N/3 of the torsion
    extension. Put Y_low = g U sigma(g)^(-1).
 4. Checked exactly: Y_low has entries integral at 3; Y_low = G_0 modulo 3; Y_low sigma_b(Y_low) has trace t_m and
    determinant 1.
 5. The extension is Y = Y_tors + c(T) h(T), where h(zeta) = (Y_low - G_0)/3 on the component of level N/3 and
    c = Phi_9(T) at level 9, c = ((1 - T^9)/2) Phi_18(T) at level 18. Checked exactly: Y has coefficients integral
    at 3 in the basis T^k; its component of level N is the twist F E_z(a); its component of level N/3 is Y_low;
    det Y has an inverse with coefficients integral at 3.
 6. For selected data the relation Psi o Phi' = Phi'^j o Psi is solved directly on every component, for j from -13
    to 13: the solutions on the component of level N have dimension 12 over Q exactly for j = 3m and j = -3m, and
    the solutions on the component of level N/3 are 0 for those j. A solution is lifted to S (x) Q, it vanishes
    on every level below N, and the relation is verified on vectors.

What is checked besides.
 7. lambda is not a square in Q(i, delta): at a prime p = 1 mod 4 at which -255 is a square, the roots of
    8y^2 - y + 8 are not squares.
 8. Levels 7 and 14: for the extensions of part 3 (companion matrix on the component of level N/7) the solutions
    on the component of level N/7 are 0 for j = 6m and j = -6m, where the component of level N has solutions.
 9. t_m = 2 modulo 7 for the step at levels 7 and 14 (|m| <= 13), and t_m = 2 modulo 3 at levels 9 and 18.

All arithmetic is exact (fractions). The program exits with status 0 only if every check holds.
"""
import sys
import time
import random
import itertools
from fractions import Fraction as Fr
from math import gcd
from multiprocessing import Pool
from section_11_library_exact_arithmetic_in_the_ring_of_the_levels_and_its_components import (Alg, cyclotomic, divisors, phi, hom, mmul, mmap, mident, mzero, mtrace, mdet, msub, madd,
                      mscal, mis_zero, mflat, munflat, third_turns, third_turn_matrix, LEVELS, unit_classes,
                      sigma_on, torsion_Y, power_matrix, operator_matrix, rank_and_nullspace)

JRANGE = list(range(-13, 14))


def mobius(n):
    r, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            r = -r
        p += 1
    if n > 1:
        r = -r
    return r


def idempotent(G, N, d):
    co = []
    for k in range(N):
        g = gcd(d, k) if k else d
        q = d // g
        c = Fr(mobius(q) * phi(d), phi(q) * N)
        co.append((c, 0))
    return G.from_poly(co)


def bpow(b, j, m):
    if m == 1:
        return 0
    return pow(b, j, m)


def dickson(j, x):
    j = abs(j)
    a, b2 = Fr(2), Fr(x)
    if j == 0:
        return a
    for _ in range(j - 1):
        a, b2 = b2, x * b2 - a
    return b2


def solve_A(Kd, Kdp, l, b, Yd, Ydp, j, d, dp, want_null=False):
    """Solutions M_d of M_d iota(Y_d') = (matrix of Phi'^j on level d) sigma_b^j(M_d); 0 when the two ring maps
    psi_l sigma_b and sigma_b^j psi_l differ on the component of level d."""
    if bpow(b, j, dp) != b % dp:
        return 0, []
    A = mmap(lambda z: hom(z, Kdp, Kd, l, True), Ydp)
    sig = sigma_on(Kd, b)
    if j >= 0:
        G_ = power_matrix(Kd, Yd, sig, j)
        e = bpow(b, j, d) if d > 1 else 0
        sj = (lambda z: hom(z, Kd, Kd, e, False))
        op = lambda M: msub(Kd, mmul(Kd, M, A), mmul(Kd, G_, mmap(sj, M)))
    else:
        n = -j
        G_ = power_matrix(Kd, Yd, sig, n)
        e = bpow(b, n, d) if d > 1 else 0
        sn = (lambda z: hom(z, Kd, Kd, e, False))
        op = lambda M: msub(Kd, mmul(Kd, G_, mmap(sn, mmul(Kd, M, A))), M)
    rows, dim = operator_matrix(Kd, op)
    rank, null = rank_and_nullspace(rows, dim, Kd.p, want_null)
    return dim - rank, (null or [])


def lift_el(G, Kd, ed, x):
    co = [(x[2 * k], x[2 * k + 1]) for k in range(Kd.n)]
    return G.mul(ed, G.from_poly(co))


def v3(q):
    """3-adic valuation of a nonzero rational."""
    q = Fr(q)
    assert q != 0
    v = 0
    n, d = q.numerator, q.denominator
    while n % 3 == 0:
        n //= 3
        v += 1
    while d % 3 == 0:
        d //= 3
        v -= 1
    return v


def int3(x):
    """All coordinates of the element (a tuple of rationals) are integral at 3."""
    return all(Fr(c).denominator % 3 != 0 for c in x)


def mint3(X):
    return all(int3(x) for x in X)


def red3(q):
    q = Fr(q)
    assert q.denominator % 3 != 0
    return (q.numerator * pow(q.denominator, -1, 3)) % 3


# ---------------- F_9 = F_3[i] and 2 x 2 matrices over it ----------------

F9 = [(a, b) for a in range(3) for b in range(3)]


def f9mul(x, y):
    return ((x[0] * y[0] - x[1] * y[1]) % 3, (x[0] * y[1] + x[1] * y[0]) % 3)


def f9add(x, y):
    return ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3)


def f9sub(x, y):
    return ((x[0] - y[0]) % 3, (x[1] - y[1]) % 3)


def f9mm(X, Y):
    a, b, c, d = X
    e, f, g, h = Y
    return (f9add(f9mul(a, e), f9mul(b, g)), f9add(f9mul(a, f), f9mul(b, h)),
            f9add(f9mul(c, e), f9mul(d, g)), f9add(f9mul(c, f), f9mul(d, h)))


def f9madd(X, Y):
    return tuple(f9add(x, y) for x, y in zip(X, Y))


def f9msub(X, Y):
    return tuple(f9sub(x, y) for x, y in zip(X, Y))


def f9det(X):
    return f9sub(f9mul(X[0], X[3]), f9mul(X[1], X[2]))


# ---------------- the construction on the component of level N/3 ----------------

class Lower:
    """The field K' = Q(zeta_3, i) as the component of level 3 or 6, with s = sqrt(-3) and tau: s -> -s."""

    def __init__(self, Kp, Np, letter):
        self.K = Kp
        if Np == 3:
            self.s = Kp.sub(Kp.monomial(0, 1), Kp.monomial(0, 2))
        else:
            self.s = Kp.sub(Kp.monomial(0, 2), Kp.monomial(0, 4))
        assert Kp.mul(self.s, self.s) == Kp.const(-3)
        assert self.s[1] == 0 and self.s[3] == 0
        self.alpha, self.beta = self.s[0], self.s[2]          # s = alpha + beta T
        self.tau = lambda x: hom(x, Kp, Kp, letter, False)
        assert self.tau(self.s) == Kp.neg(self.s)
        assert self.tau(Kp.monomial(1, 0)) == Kp.monomial(1, 0)

    def split(self, x):
        """x = x0 + x1 s with x0, x1 in Q(i): returns ((re, im), (re, im))."""
        p = (x[0], x[1])
        q = (x[2], x[3])
        x1 = (q[0] / self.beta, q[1] / self.beta)
        x0 = (p[0] - x1[0] * self.alpha, p[1] - x1[1] * self.alpha)
        return x0, x1

    def inv(self, x):
        K = self.K
        n = K.mul(x, self.tau(x))
        assert n[2] == 0 and n[3] == 0, "the norm to Q(i) is not in Q(i)"
        a, b = n[0], n[1]
        d = a * a + b * b
        assert d != 0
        return K.mul(self.tau(x), K.const(a / d, -b / d))

    def minv(self, X):
        K = self.K
        di = self.inv(mdet(K, X))
        return mscal(K, di, (X[3], K.neg(X[1]), K.neg(X[2]), X[0]))

    def red(self, x):
        """Reduction modulo 3 of an element integral at 3: a pair (c0, c1) of elements of F_9, x = c0 + c1 e."""
        x0, x1 = self.split(x)
        return (red3(x0[0]), red3(x0[1])), (red3(x1[0]), red3(x1[1]))

    def mred(self, X):
        r = [self.red(x) for x in X]
        return tuple(c[0] for c in r), tuple(c[1] for c in r)


def sqrt85_mod(P):
    """An integer r = 2 modulo 3 with r^2 = 85 modulo 3^P."""
    mod = 3 ** P
    r = 2
    for _ in range(P):
        r = (r - (r * r - 85) * pow(2 * r, -1, mod)) % mod
    assert (r * r - 85) % mod == 0 and r % 3 == 2
    return r


def build_lower(L, Y0p, lam_m_trace, m, G0, P):
    """Returns (Y_low, eps, U, g) with Y_low = g U tau(g)^(-1), or raises AssertionError."""
    K = L.K
    s = L.s
    tau = L.tau
    r = 2 if P <= 4 else sqrt85_mod(P)
    mm, e3 = abs(m), 0
    while mm % 3 == 0:
        mm //= 3
        e3 += 1
    k = 1 if e3 == 0 else 3 + 2 * e3
    f = (K.const(Fr(1, 2)), K.scal(Fr(-1, 6 * r), s))
    tf = (tau(f[0]), tau(f[1]))
    fp = (K.add(K.mul(Y0p[0], tf[0]), K.mul(Y0p[1], tf[1])), K.add(K.mul(Y0p[2], tf[0]), K.mul(Y0p[3], tf[1])))
    sk = K.power(s, k)
    V0, V1 = L.mred(G0)
    found = []
    for eps in (1, -1):
        g1 = (K.add(f[0], K.scal(eps, fp[0])), K.add(f[1], K.scal(eps, fp[1])))
        g2 = (K.mul(sk, fp[0]), K.mul(sk, fp[1]))
        B = (g1[0], g2[0], g1[1], g2[1])
        if K.is_zero(mdet(K, B)):
            continue
        U = mmul(K, mmul(K, L.minv(B), Y0p), mmap(tau, B))
        if not mint3(U):
            continue
        dU = mdet(K, U)
        nU = K.mul(dU, tau(dU))
        if v3(nU[0] * nU[0] + nU[1] * nU[1]) != 0:
            continue
        U0, U1 = L.mred(U)
        a0 = None
        for cand in itertools.product(F9, repeat=4):
            if f9det(cand) == (0, 0):
                continue
            if f9mm(cand, U0) == f9mm(V0, cand):
                a0 = cand
                break
        if a0 is None:
            continue
        rhs = f9msub(f9mm(V1, a0), f9mm(a0, U1))
        sols = [cand for cand in itertools.product(F9, repeat=4)
                if f9madd(f9mm(cand, U0), f9mm(V0, cand)) == rhs]
        assert len(sols) == 1, "the equation for b has %d solutions" % len(sols)
        b0 = sols[0]
        g = tuple(K.add(K.const(a0[t][0], a0[t][1]), K.mul(s, K.const(b0[t][0], b0[t][1]))) for t in range(4))
        Ylow = mmul(K, mmul(K, g, U), L.minv(mmap(tau, g)))
        found.append((Ylow, eps, U, g, k, r))
    assert len(found) == 1, "%d signs eps give a solution" % len(found)
    return found[0]


def fmt_gauss(c):
    re, im = c
    if im == 0:
        return "%s" % re
    if re == 0:
        return "(%s)i" % im
    return "%s + (%s)i" % (re, im)


def fmt_el(L, x):
    x0, x1 = L.split(x)
    return "[%s] + [%s] s" % (fmt_gauss(x0), fmt_gauss(x1))


def solve_inverse(G, y):
    """w with w y = 1 in the algebra G, by linear algebra over Q; None if y is not invertible."""
    dim = 2 * G.n
    cols = []
    for t in range(dim):
        e = [Fr(0)] * dim
        e[t] = Fr(1)
        cols.append(G.mul(tuple(e), y))
    rows = [[cols[t][i] for t in range(dim)] + [-G.one[i]] for i in range(dim)]
    rank, null = rank_and_nullspace(rows, dim + 1, None, True)
    if len(null) != 1 or null[0][dim] == 0:
        return None
    w = tuple(c / null[0][dim] for c in null[0][:dim])
    assert G.mul(w, y) == G.one
    return w


def run_level_3(N):
    out = []
    ok = True

    def say(s_):
        out.append(s_)

    def check(cond, msg):
        nonlocal ok
        if not cond:
            ok = False
            out.append("  FAILED: " + msg)
        return cond

    info = LEVELS[N]
    l = info["l"]
    assert l == 3
    Np = N // l
    G = Alg([-1] + [0] * (N - 1) + [1], N, None)
    comps = {d: Alg(cyclotomic(d), d, None) for d in divisors(N)}
    KN, Kp = comps[N], comps[Np]
    proj = {d: (lambda z, d=d: hom(z, G, comps[d], 1, False)) for d in divisors(N)}
    E = {d: idempotent(G, N, d) for d in divisors(N)}
    L = Lower(Kp, Np, info["letters"][0])
    K = Kp
    s = L.s
    tau = L.tau
    for b in info["letters"]:
        check(hom(s, K, K, b, False) == K.neg(s) and hom(K.monomial(1, 0), K, K, b, False) == K.monomial(1, 0),
              "both letters act as tau on the component of level %d" % Np)
    tN = Fr(1, 8)
    say("=" * 100)
    say("level %d, l = 3, component of level N/3 = %d" % (N, Np))

    # z, lambda as in part 3
    I = K.monomial(1, 0)

    def qmul(x, y):
        return (K.sub(K.mul(x[0], y[0]), K.scal(255, K.mul(x[1], y[1]))),
                K.add(K.mul(x[0], y[1]), K.mul(x[1], y[0])))

    def qtau(x):
        return (tau(x[0]), tau(x[1]))

    pref = K.scal(Fr(1, 24), K.sub(K.one, K.mul(I, s)))
    z = (K.mul(pref, K.sub(K.const(-30), K.scal(17, s))), K.mul(pref, K.sub(K.const(2), s)))
    lam = (K.const(Fr(1, 16)), K.const(Fr(1, 16)))
    laminv = (K.const(Fr(1, 16)), K.const(Fr(-1, 16)))
    check(qmul(z, qtau(z)) == lam, "z tau(z) = lambda")
    zinv = qmul(qtau(z), laminv)
    check(qmul(z, zinv) == (K.one, K.zero), "z^-1")

    # the multiplier c(T): 0 on level N, 3 on level N/3
    if N == 9:
        cT = G.from_poly([(1, 0), (0, 0), (0, 0), (1, 0), (0, 0), (0, 0), (1, 0)])
        block = [1, 3, 9]
    else:
        half = G.scal(Fr(1, 2), G.sub(G.one, G.monomial(0, 9)))
        cT = G.mul(half, G.from_poly([(1, 0), (0, 0), (0, 0), (-1, 0), (0, 0), (0, 0), (1, 0)]))
        block = [2, 6, 18]
    check(int3(cT), "c(T) is integral at 3")
    for d in divisors(N):
        pc = proj[d](cT)
        if d == N or d not in block:
            check(comps[d].is_zero(pc), "c(T) vanishes on level %d" % d)
        else:
            check(pc == comps[d].const(3), "c(T) is 3 on level %d" % d)
    say("  c(T) = %s: 0 on level %d and outside the levels %s, 3 on the levels %s" %
        ("Phi_9(T)" if N == 9 else "((1 - T^9)/2) Phi_18(T)", N, block, [d for d in block if d != N]))

    tts = third_turns()
    all_data = []
    for (signs, ent) in tts:
        for b in info["letters"]:
            for a in unit_classes(N):
                for (c, k) in info["units"]:
                    all_data.append((signs, ent, b, a, (c, k)))
    selected = set()
    for (signs, ent) in (tts[0], tts[11]):
        for b in info["letters"]:
            selected.add((signs, b, 1, info["units"][0]))
    rnd = random.Random(5000 + N)

    def rand_vec():
        return (tuple(Fr(rnd.randint(-2, 2)) for _ in range(2 * G.n)), tuple(Fr(rnd.randint(-2, 2)) for _ in range(2 * G.n)))

    def mat_vec(X, v):
        return (G.add(G.mul(X[0], v[0]), G.mul(X[1], v[1])), G.add(G.mul(X[2], v[0]), G.mul(X[3], v[1])))

    cache = {}
    n_built = 0
    printed = False
    for m in (1, -1, 3):
        zm = (K.one, K.zero)
        base = z if m > 0 else zinv
        for _ in range(abs(m)):
            zm = qmul(zm, base)
        Y0p = (zm[0], K.scal(-255, zm[1]), zm[1], zm[0])
        tm = dickson(m, tN)
        check(red3(tm) == 2, "t_m = 2 modulo 3")
        PP0 = mmul(K, Y0p, mmap(tau, Y0p))
        check(mtrace(K, PP0) == K.const(tm) and mdet(K, PP0) == K.one, "the model has trace t_m and determinant 1")
        P = 4 if abs(m) == 1 else 12
        say("-" * 100)
        say("level %d, m = %d (j = %d and %d), t_m = %s; 3-adic precision of sqrt(85): 3^%d" % (N, m, 3 * m, -3 * m, tm, P))
        count = 0
        eps_seen = {}
        for (signs, ent, b, a, (c, k)) in all_data:
            Yt = torsion_Y(G, third_turn_matrix(G, ent), c, k, a)
            G0 = mmap(proj[Np], Yt)
            key = (m, G0)
            if key not in cache:
                check(mint3(G0), "G_0 integral at 3")
                try:
                    cache[key] = build_lower(L, Y0p, tm, m, G0, P)
                    n_built += 1
                except AssertionError as ex:
                    check(False, "construction failed for third turn %s, a = %d, u = i^%d T^%d, m = %d: %s" % (signs, a, c, k, m, ex))
                    continue
            Ylow, eps, U, g, kk, r = cache[key]
            eps_seen[eps] = eps_seen.get(eps, 0) + 1
            # 4. exact checks on the component of level N/3
            check(mint3(Ylow), "Y_low integral at 3")
            Z = tuple(K.scal(Fr(1, 3), K.sub(x, y)) for x, y in zip(Ylow, G0))
            check(mint3(Z), "Y_low = G_0 modulo 3")
            sb = lambda x: hom(x, K, K, b, False)
            PP = mmul(K, Ylow, mmap(sb, Ylow))
            check(mtrace(K, PP) == K.const(tm) and mdet(K, PP) == K.one, "Y_low sigma_b(Y_low): trace t_m and determinant 1")
            # 5. the extension over S (x) Z_(3)
            h = tuple(G.from_poly([(x[0], x[1]), (x[2], x[3])]) for x in Z)
            Y = madd(G, Yt, mscal(G, cT, h))
            check(mint3(Y), "Y has coefficients integral at 3")
            Yd = {d: mmap(proj[d], Y) for d in divisors(N)}
            check(Yd[N] == mmap(proj[N], Yt), "component of level N is the twist")
            check(Yd[Np] == Ylow, "component of level N/3 is Y_low")
            for d in divisors(N):
                if d not in block:
                    check(Yd[d] == mmap(proj[d], Yt), "level %d unchanged" % d)
            count += 1
            if (signs, b, a, (c, k)) not in selected:
                # the unit property by the residue fields: det at T = 1 and T = -1 modulo 3
                for d in (1, 2):
                    if d in comps:
                        dd = mdet(comps[d], Yd[d])
                        check(v3(dd[0] * dd[0] + dd[1] * dd[1]) == 0, "det Y is a unit at the residue point of level %d" % d)
                continue
            # selected data: the inverse of det Y, and the relation on every component
            dY = mdet(G, Y)
            w = solve_inverse(G, dY)
            check(w is not None and int3(w), "det Y has an inverse with coefficients integral at 3")
            if w is not None:
                Yinv = mscal(G, w, (Y[3], G.neg(Y[1]), G.neg(Y[2]), Y[0]))
                check(mmul(G, Y, Yinv) == mident(G) and mint3(Yinv), "Y^-1 has coefficients integral at 3")
            if not printed and m == 1:
                printed = True
                say("  example: third turn %s, letter %d, a = %d, u = i^%d T^%d; r = %d, k = %d, eps = %d" % (signs, b, a, c, k, r, kk, eps))
                say("    G_0 (component of level %d of the torsion extension), entries x0 + x1 s with s = sqrt(-3):" % Np)
                for nm, x in zip(("11", "12", "21", "22"), G0):
                    say("      G_0[%s] = %s" % (nm, fmt_el(L, x)))
                say("    Y_low:")
                for nm, x in zip(("11", "12", "21", "22"), Ylow):
                    say("      Y_low[%s] = %s" % (nm, fmt_el(L, x)))
                say("    g:")
                for nm, x in zip(("11", "12", "21", "22"), g):
                    say("      g[%s] = %s" % (nm, fmt_el(L, x)))
            sig = lambda zz: hom(zz, G, G, b, False)
            psi = lambda zz: hom(zz, G, G, l, True)
            dims = {d: {} for d in divisors(N)}
            for j in JRANGE:
                for d in divisors(N):
                    dp = d // gcd(d, l)
                    want = (d == N and abs(j) == 3 * abs(m))
                    dim, null = solve_A(comps[d], comps[dp], l, b, Yd[d], Yd[dp], j, d, dp, want_null=want)
                    dims[d][j] = dim
                    if d == N:
                        expect = 12 if abs(j) == 3 * abs(m) else 0
                        check(dim == expect, "level %d, m = %d, j = %d: dimension %d, expected %d" % (N, m, j, dim, expect))
                        if dim > 0 and null:
                            vec = [Fr(0)] * len(null[0])
                            for idx, nv in enumerate(null):
                                wgt = Fr((idx % 3) + 1)
                                vec = [x + wgt * y for x, y in zip(vec, nv)]
                            MN = munflat(KN, vec)
                            check(not mis_zero(KN, MN), "M_N nonzero")
                            M = tuple(lift_el(G, KN, E[N], x) for x in MN)
                            check(mmap(proj[N], M) == MN, "the lift has component M_N at level N")
                            for d2 in divisors(N):
                                if d2 != N:
                                    check(mis_zero(comps[d2], mmap(proj[d2], M)), "the lift vanishes on level %d" % d2)
                            Phi = lambda v: mat_vec(Y, (sig(v[0]), sig(v[1])))
                            Psi = lambda v: mat_vec(M, (psi(v[0]), psi(v[1])))
                            nontrivial = False
                            for trial in range(3):
                                v = rand_vec()
                                lhs = Psi(Phi(v))
                                rhs = Psi(v)
                                if j >= 0:
                                    for _ in range(j):
                                        rhs = Phi(rhs)
                                else:
                                    for _ in range(-j):
                                        lhs = Phi(lhs)
                                check(lhs == rhs, "the relation on a vector, j = %d" % j)
                                nontrivial = nontrivial or any(not G.is_zero(x) for x in rhs)
                            check(nontrivial, "Psi(v) is nonzero on a test vector, j = %d" % j)
            for j in JRANGE:
                if dims[N][j] > 0:
                    check(dims[Np][j] == 0, "level %d, j = %d: the component of level %d has solutions" % (N, j, Np))
                    for d2 in block:
                        if d2 != N:
                            check(dims[d2][j] == 0, "level %d, j = %d: the component of level %d has solutions" % (N, j, d2))
            desc = []
            for d in divisors(N):
                nz = ["j = %d: %d" % (j, v) for j, v in sorted(dims[d].items()) if v]
                desc.append("level %d: %s" % (d, ", ".join(nz) if nz else "none"))
            say("  third turn %s, letter %d, a = %d, u = i^%d T^%d (eps = %d): dimensions over Q of the solutions, j in [%d, %d]: %s"
                % (signs, b, a, c, k, eps, JRANGE[0], JRANGE[-1], "; ".join(desc)))
        say("  for each j with solutions on level %d, the solutions on the levels %s are 0 (checked above)" % (N, [d for d in block if d != N]))
        say("  m = %d: %d data (all third turns, letters, unit classes and units); every check of steps 4 and 5 holds: %s; "
            "signs eps used: %s" % (m, count, count == len(all_data), dict(sorted(eps_seen.items()))))
        check(count == len(all_data), "every datum constructed")
    say("  distinct pairs (m, G_0) constructed: %d" % n_built)
    return N, out, ok


def run_level_7(N):
    out = []
    ok = True

    def say(s_):
        out.append(s_)

    def check(cond, msg):
        nonlocal ok
        if not cond:
            ok = False
            out.append("  FAILED: " + msg)
        return cond

    info = LEVELS[N]
    l = info["l"]
    assert l == 7
    Np = N // l
    G = Alg([-1] + [0] * (N - 1) + [1], N, None)
    comps = {d: Alg(cyclotomic(d), d, None) for d in divisors(N)}
    KN, Kp = comps[N], comps[Np]
    proj = {d: (lambda z, d=d: hom(z, G, comps[d], 1, False)) for d in divisors(N)}
    E = {d: idempotent(G, N, d) for d in divisors(N)}
    tN = Fr(-5, 8)
    say("=" * 100)
    say("level %d, l = 7: the extensions of part 3 (companion matrix of y^2 - t_m y + 1 on the component of level %d)" % (N, Np))
    tts = third_turns()
    for m in (1, 2):
        tm = dickson(m, tN)
        C = (Kp.zero, Kp.const(-1), Kp.one, Kp.const(tm))
        for (signs, ent) in (tts[0], tts[11]):
            for b in info["letters"]:
                (c, k) = info["units"][0]
                Yt = torsion_Y(G, third_turn_matrix(G, ent), c, k, 1)
                Ysp = mscal(G, E[N], Yt)
                Ysp = madd(G, Ysp, tuple(lift_el(G, Kp, E[Np], x) for x in C))
                for d in divisors(N):
                    if d not in (N, Np):
                        Ysp = madd(G, Ysp, mscal(G, E[d], mident(G)))
                Yd = {d: mmap(proj[d], Ysp) for d in divisors(N)}
                res = []
                for j in (6 * m, -6 * m):
                    dimN, _ = solve_A(KN, Kp, l, b, Yd[N], Yd[Np], j, N, Np)
                    dimP, _ = solve_A(Kp, Kp, l, b, Yd[Np], Yd[Np], j, Np, Np)
                    check(dimN == 24, "level %d, j = %d: dimension %d on level N, expected 24" % (N, j, dimN))
                    check(dimP == 0, "level %d, j = %d: dimension %d on level %d, expected 0" % (N, j, dimP, Np))
                    res.append("j = %d: %d on level %d, %d on level %d" % (j, dimN, N, dimP, Np))
                say("  m = %d, third turn %s, letter %d: %s" % (m, signs, b, "; ".join(res)))
    return N, out, ok


def certificates():
    out = []
    ok = True
    # 7. lambda is not a square in Q(i, sqrt(-255))
    found = []
    p = 5
    while len(found) < 3:
        if p % 4 == 1 and all(p % q for q in range(2, int(p ** 0.5) + 1)) and p not in (3, 5, 17):
            if pow(-255 % p, (p - 1) // 2, p) == 1:
                roots = [y for y in range(p) if (8 * y * y - y + 8) % p == 0]
                if len(roots) == 2:
                    ns = [pow(y, (p - 1) // 2, p) == p - 1 for y in roots]
                    if all(ns):
                        found.append((p, roots))
        p += 4
    out.append("=" * 100)
    out.append("lambda is not a square in Q(i, sqrt(-255)): primes p = 1 mod 4 at which -255 is a square and both roots "
               "of 8y^2 - y + 8 are non-squares:")
    for p, roots in found:
        out.append("  p = %d, roots %s, Euler criterion y^((p-1)/2) = -1 for both" % (p, roots))
    # the equations of the hand proof: (a + b delta)^2 = 1 + delta forces a^2 = 17/2 or -15/2
    for a2 in (Fr(17, 2), Fr(-15, 2)):
        if 4 * a2 * a2 - 4 * a2 - 255 != 0:
            ok = False
            out.append("  FAILED: a^2 = %s is not a root of 4x^2 - 4x - 255" % a2)
    out.append("  the roots of 4x^2 - 4x - 255 are 17/2 and -15/2 (the two values of a^2 in (a + b delta)^2 = 1 + delta): True")
    # 9. t_m modulo 7 and modulo 3
    t7 = all((dickson(m, Fr(-5, 8)).numerator * pow(dickson(m, Fr(-5, 8)).denominator, -1, 7)) % 7 == 2 for m in range(0, 14))
    t3 = all(red3(dickson(m, Fr(1, 8))) == 2 for m in range(0, 14))
    if not (t7 and t3):
        ok = False
        out.append("  FAILED: t_m modulo 7 or modulo 3")
    out.append("t_m = 2 modulo 7 for the step of levels 7 and 14, |m| <= 13: %s; t_m = 2 modulo 3 for the step of levels 9 and 18, |m| <= 13: %s" % (t7, t3))
    return out, ok


def run(N):
    if N in (9, 18):
        return run_level_3(N)
    return run_level_7(N)


if __name__ == "__main__":
    t0 = time.time()
    cert_out, cert_ok = certificates()
    with Pool(4) as pool:
        res = pool.map(run, [9, 18, 7, 14], chunksize=1)
    allok = cert_ok
    print("\n".join(cert_out))
    for N, out, ok in res:
        print("\n".join(out))
        allok = allok and ok
    print()
    print("elapsed: %.0f s" % (time.time() - t0))
    if not allok:
        print("FAILED")
        sys.exit(1)
    print("ALL CHECKS PASSED")
