#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""The walk at level 7 as a point of the special fibre of the two-legged model: the exact lattice computation
(24 December 2026; Open problem 2 of version 7, Step A, part (iii)).

Builds on: version 7, Section 9 (Propositions 9.15 to 9.24) and the archive program
section_9_the_lifts_of_the_crossings_in_characteristic_zero.py, whose conventions are kept
(Q(zeta_28) in the power basis of z, i = z^7, zeta_14 = z^2, zeta_7 = z^4, E_z(m) = diag(z^-2m, z^2m);
the letter b = 3 is sigma_17, b = 5 is sigma_5; the third turns 2F = [[1 + sz i, sy + sx i], [-sy + sx i, 1 - sz i]]).
This program is written independently of the archive's code and computes what the archive did not:
exact valuations at the two places over 2, the walk's positions, midpoints and Newton points, and the
generic lifts read as families over the two-legged base.

Pinned, all exact (Fractions in Q(zeta_28); valuations from divisibility tests, cross-checked by norms):
- V1. The valuation routine: v+(eta) = 2, v-(eta) = 0 with eta = zeta7 + zeta7^2 + zeta7^4, v(pi) = 1 at both
  places, zeta7 reduces at P+ to a root of x^3 + x + 1, and v+(x) + v-(x) = v_2(N(x))/3 for every element valued.
- V2. Each third turn F = A diag(eps1/pi, eps2 pi) B with A = [[1,0],[alpha,1]], B = [[1,beta],[0,1]] over Z[i],
  eps1 eps2 = 1 (Proposition 9.18).
- V3. For b = 3 and 5, the eight third turns and the six starting units (96 cases), at both places over 2:
  the first crossing Y1 = F E_z(a) and the second Y2 = sigma(F E_z(a)) have determinant 1 and position (1,-1)
  (tree distance 2); the square W = Y1 Y2 has position (2,-2) (tree distance 4); so Y1 L0 is the midpoint and the
  chain (L0, Y1 L0, W L0) is a point of the convolution of two open one-coroot cells over the open cell of (2,-2).
- V4. Newton point: Phi^6 = W sigma^2(W) sigma^4(W) has determinant 1 and trace of valuation -6 at both places,
  so its eigenvalues have valuations -6 and 6 and the Newton point of Phi^2 is (2,-2): equal to the Hodge point.
- V5. The generic lift of Proposition 9.19 (legs pi - u and pi - zeta7^-1 u), as a matrix R(u) over O[u][1/(l1 l2)]:
  numerators integral, det R = 1, the two leg polynomials coprime with the same value pi at u = 0, R exactly one
  coroot at each leg, R(0) = W; and the chain (L0, X+ L0, R L0) one coroot at each leg, each step supported on
  its own leg. At both places, both letters, all 96 cases.
- V6. The minuscule lift of Proposition 9.24 (legs l and conj(l) at each crossing): the generic square has
  four pairwise coprime legs, exponents (0,1) at pi-type legs and (-1,0) at conj-type legs, and value W at u = 0.
- V7. The lift X of Proposition 9.18 is integral and invertible at the conjugate leg pi-bar - u: its coweight for
  the restricted group is ((1,-1),(0,0)).

READING, open (may or may not be physics in terms of our current understanding): none is drawn here; the program
pins the lattice facts that the family argument of Proposition 13.2.3 turns into membership of the special fibre.

Exit status 0 when every check holds.
"""

import sys
import time
from fractions import Fraction
from math import gcd

T0 = time.time()
FAILS = []


def claim(tag, ok, detail=""):
    print(f"[{'HOLDS' if ok else 'FAILS'}] {tag}" + (f": {detail}" if detail else ""))
    if not ok:
        FAILS.append(tag)


def v2int(n):
    n = abs(n)
    assert n != 0
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    return v


def lcm(a, b):
    return a // gcd(a, b) * b


# ---------------------------------------------------------------------------------------------
# Q(zeta_M) with Fraction coordinates in the power basis of z.
# ---------------------------------------------------------------------------------------------
class Cyc:
    def __init__(self, M, phi):
        self.M, self.phi, self.d = M, phi, len(phi) - 1
        assert phi[-1] == 1
        self.zpow = []
        e = [Fraction(1)] + [Fraction(0)] * (self.d - 1)
        for _ in range(M):
            self.zpow.append(tuple(e))
            e = list(self.red([Fraction(0)] + list(e)))
        assert tuple(e) == self.one()
        assert all(self.zpow[k] != self.one() for k in range(1, M))

    def one(self):
        return (Fraction(1),) + (Fraction(0),) * (self.d - 1)

    def zero(self):
        return (Fraction(0),) * self.d

    def red(self, c):
        c = list(c)
        d, phi = self.d, self.phi
        for k in range(len(c) - 1, d - 1, -1):
            a = c[k]
            if a:
                c[k] = Fraction(0)
                for j in range(d):
                    if phi[j]:
                        c[k - d + j] -= a * phi[j]
        c = c[:d] + [Fraction(0)] * max(0, d - len(c))
        return tuple(c)

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(x - y for x, y in zip(a, b))

    def neg(self, a):
        return tuple(-x for x in a)

    def scal(self, n, a):
        return tuple(Fraction(n) * x for x in a)

    def mul(self, a, b):
        c = [Fraction(0)] * (2 * self.d - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        c[i + j] += x * y
        return self.red(c)

    def zp(self, j):
        return self.zpow[j % self.M]

    def sigma(self, a, c):
        out = [Fraction(0)] * self.d
        for k, x in enumerate(a):
            if x:
                zk = self.zpow[(k * c) % self.M]
                for j, y in enumerate(zk):
                    if y:
                        out[j] += x * y
        return tuple(out)

    def iszero(self, a):
        return not any(a)

    def multmatrix(self, a):
        d = self.d
        rows = [[Fraction(0)] * d for _ in range(d)]
        for j in range(d):
            v = self.mul(a, self.zpow[j])
            for i in range(d):
                rows[i][j] = v[i]
        return rows

    def norm(self, a):
        return det_frac(self.multmatrix(a))

    def inv(self, a):
        """Solve a * x = 1 exactly."""
        A = self.multmatrix(a)
        n = self.d
        aug = [A[r][:] + [Fraction(1 if r == 0 else 0)] for r in range(n)]
        for col in range(n):
            piv = next(r for r in range(col, n) if aug[r][col] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [x / pv for x in aug[col]]
            for r in range(n):
                if r != col and aug[r][col] != 0:
                    f = aug[r][col]
                    aug[r] = [x - f * y for x, y in zip(aug[r], aug[col])]
        x = tuple(aug[r][n] for r in range(n))
        assert self.mul(a, x) == self.one()
        return x

    def den(self, a):
        D = 1
        for x in a:
            D = lcm(D, x.denominator)
        return D


def det_frac(rows):
    n = len(rows)
    A = [[Fraction(x) for x in r] for r in rows]
    det = Fraction(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        det *= A[col][col]
        inv = 1 / A[col][col]
        for r in range(col + 1, n):
            f = A[r][col] * inv
            if f:
                for k in range(col, n):
                    A[r][k] -= f * A[col][k]
    return det


K = Cyc(28, [1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1])     # Phi_28(z) = Phi_7(-z^2)
ONE, ZERO = K.one(), K.zero()
I = K.zp(7)
PI = K.add(ONE, I)
PIB = K.sub(ONE, I)
Z7 = K.zp(4)                                              # zeta_7


def kz(j):
    return K.zp(j)


def ksum(*xs):
    s = ZERO
    for x in xs:
        s = K.add(s, x)
    return s


ETA = ksum(kz(4), kz(8), kz(16))          # zeta7 + zeta7^2 + zeta7^4
ETAB = ksum(kz(12), kz(20), kz(24))       # zeta7^3 + zeta7^5 + zeta7^6

# ---------------------------------------------------------------------------------------------
# Valuations at the two places over 2 (normalised by v(pi) = 1, so v(2) = 2).
# P+ is the place containing eta; P- the place containing eta-bar.
# Integral beta lies in P^(2j) iff 2^j | beta * etab^j (P+), and in P^(2j+1) iff 2^(j+1) | beta * pi * etab^(j+1).
# ---------------------------------------------------------------------------------------------
_ETAB_POW = {0: ONE}
_ETA_POW = {0: ONE}


def _pow_cached(cache, base, j):
    if j not in cache:
        cache[j] = K.mul(_pow_cached(cache, base, j - 1), base)
    return cache[j]


def _div_by_2pow(a, j):
    m = 2 ** j
    return all(x.denominator == 1 and x.numerator % m == 0 for x in a)


def _in_power(beta, r, plus):
    cache, base = (_ETAB_POW, ETAB) if plus else (_ETA_POW, ETA)
    if r % 2 == 0:
        j = r // 2
        return _div_by_2pow(K.mul(beta, _pow_cached(cache, base, j)), j)
    j = (r - 1) // 2
    return _div_by_2pow(K.mul(K.mul(beta, PI), _pow_cached(cache, base, j + 1)), j + 1)


NORMCHECKS = [0, 0]


def vP(alpha, plus=True, check=True):
    if K.iszero(alpha):
        return None
    D = K.den(alpha)
    t = v2int(D)
    beta = K.scal(D, alpha)
    nb = K.norm(beta)
    assert nb.denominator == 1 and nb != 0
    bound = v2int(nb.numerator) // 3 + 1
    r = 0
    while r <= bound and _in_power(beta, r + 1, plus):
        r += 1
    assert r <= bound
    if check:
        r_other = 0
        while r_other <= bound and _in_power(beta, r_other + 1, not plus):
            r_other += 1
        NORMCHECKS[1] += 1
        if 3 * (r + r_other) == v2int(nb.numerator):
            NORMCHECKS[0] += 1
    return r - 2 * t


print("=" * 100)
print("Proposition 13.2.3: the walk at level 7 as a point of the special fibre of the two-legged model (exact)")
print("=" * 100)

# V1 ------------------------------------------------------------------------------------------
z7c = K.add(K.add(K.mul(K.mul(Z7, Z7), Z7), Z7), ONE)               # zeta^3 + zeta + 1
z7d = K.add(K.add(K.mul(K.mul(Z7, Z7), Z7), K.mul(Z7, Z7)), ONE)    # zeta^3 + zeta^2 + 1
eta_rel = K.add(K.add(K.mul(ETA, ETA), ETA), K.scal(2, ONE))
claim("V1 eta^2 + eta + 2 = 0 and eta * eta-bar = 2", K.iszero(eta_rel) and K.mul(ETA, ETAB) == K.scal(2, ONE))
v1 = dict(eta_p=vP(ETA, True), eta_m=vP(ETA, False), pi_p=vP(PI, True), pi_m=vP(PI, False),
          two_p=vP(K.scal(2, ONE), True), c_p=vP(z7c, True), d_p=vP(z7d, True), c_m=vP(z7c, False),
          d_m=vP(z7d, False))
claim("V1 v+(eta) = 2, v-(eta) = 0, v(pi) = 1 and v(2) = 2 at P+, v(pi) = 1 at P-",
      v1["eta_p"] == 2 and v1["eta_m"] == 0 and v1["pi_p"] == 1 and v1["pi_m"] == 1 and v1["two_p"] == 2, str(v1))
claim("V1 at P+ zeta7 reduces to a root of x^3 + x + 1 (the paper's P+), at P- to a root of x^3 + x^2 + 1",
      v1["c_p"] >= 1 and v1["d_p"] == 0 and v1["c_m"] == 0 and v1["d_m"] >= 1)

# V2 ------------------------------------------------------------------------------------------
HALF = Fraction(1, 2)


def lin(a, b):
    return K.add(K.scal(a, ONE), K.scal(b, I))


def mm(A, B):
    return [[K.add(K.mul(A[r][0], B[0][c]), K.mul(A[r][1], B[1][c])) for c in range(2)] for r in range(2)]


def mdet(A):
    return K.sub(K.mul(A[0][0], A[1][1]), K.mul(A[0][1], A[1][0]))


def msig(A, c):
    return [[K.sigma(x, c) for x in row] for row in A]


def Ez(m):
    return [[kz(-2 * m), ZERO], [ZERO, kz(2 * m)]]


TURNS = []
ok_fact = True
ok_int = True
for sx in (1, -1):
    for sy in (1, -1):
        for sz in (1, -1):
            G = [[lin(1, sz), lin(sy, sx)], [lin(-sy, sx), lin(1, -sz)]]
            F = [[K.scal(HALF, g) for g in row] for row in G]
            f11inv = K.inv(F[0][0])
            eps1 = K.mul(PI, F[0][0])
            alpha = K.mul(F[1][0], f11inv)
            beta = K.mul(F[0][1], f11inv)
            eps2 = K.inv(eps1)
            A = [[ONE, ZERO], [alpha, ONE]]
            B = [[ONE, beta], [ZERO, ONE]]
            Dg = [[K.mul(eps1, K.inv(PI)), ZERO], [ZERO, K.mul(eps2, PI)]]
            ok_fact &= (mm(mm(A, Dg), B) == F) and mdet(F) == ONE
            units = [ONE, I, K.neg(ONE), K.neg(I)]
            ok_int &= (eps1 in units) and all(K.den(x) == 1 for x in (alpha, beta, eps2))
            TURNS.append(dict(signs=(sx, sy, sz), F=F, A=A, B=B, eps1=eps1, eps2=eps2))
claim("V2 each third turn F = A diag(eps1/pi, eps2 pi) B, det F = 1, eps1 eps2 = 1", ok_fact)
claim("V2 eps1 a fourth root of unity; alpha, beta, eps2 in Z[i] (A, B unipotent over Z[i])", ok_int)

# V3 and V4 -----------------------------------------------------------------------------------
LETTERS = {3: (17, 1), 5: (5, 2)}      # b -> (c, n): sigma_c on Q(zeta_28), letter squares to phi^(+-1)


def position(Mx, plus):
    """(e_max, e_min) exponents of the elementary divisors at the place, and the tree distance."""
    vd = vP(mdet(Mx), plus)
    vmin = min(vP(x, plus) for row in Mx for x in row if not K.iszero(x))
    return (vd - vmin, vmin), (vd - 2 * vmin)


tally = {}
newton = {}
ok_v3 = True
cases = 0
for b, (c, n) in LETTERS.items():
    c2, c4 = (c * c) % 28, (c ** 4) % 28
    for t in TURNS:
        for a in range(1, 7):
            cases += 1
            Y1 = mm(t["F"], Ez(a))
            Y2 = msig(Y1, c)
            W = mm(Y1, Y2)
            V = mm(mm(W, msig(W, c2)), msig(W, c4))
            okdet = mdet(Y1) == ONE and mdet(Y2) == ONE and mdet(W) == ONE and mdet(V) == ONE
            for plus in (True, False):
                p1, d1 = position(Y1, plus)
                p2, d2 = position(Y2, plus)
                pw, dw = position(W, plus)
                key = (b, "+" if plus else "-", p1, p2, pw)
                tally[key] = tally.get(key, 0) + 1
                ok_v3 &= okdet and p1 == (1, -1) and p2 == (1, -1) and pw == (2, -2) and (d1, d2, dw) == (2, 2, 4)
                trv = vP(K.add(V[0][0], V[1][1]), plus)
                newton[(b, plus, trv)] = newton.get((b, plus, trv), 0) + 1
claim("V3 for b = 3, 5, eight third turns, six units, at P+ and P-: Y1 = F E_z(a) and Y2 = sigma(Y1) are one "
      "coroot (tree distance 2), the square W = Y1 Y2 is twice the coroot (distance 4), determinants 1",
      ok_v3, f"{cases} cases x 2 places; tally {sorted(set(tally.values()))} per (letter, place)")
claim("V3 hence Y1 L0 is the midpoint of L0 and W L0 (d = 2 + 2 = 4 in a tree), and the chain (L0, Y1 L0, W L0) "
      "lies in the convolution of two open one-coroot cells over the open cell of (2,-2)", ok_v3)
ok_v4 = set(k[2] for k in newton) == {-6} and sum(newton.values()) == 2 * cases
claim("V4 Phi^6 = W sigma^2(W) sigma^4(W) has det 1 and v(trace) = -6 at both places: eigenvalue valuations "
      "-6 and 6, Newton point of Phi^2 = (2,-2) = Hodge point", ok_v4, str(newton))

# V5, V6, V7: polynomials in u over K -----------------------------------------------------------


def ptrim(p):
    p = list(p)
    while p and K.iszero(p[-1]):
        p.pop()
    return p


def padd(p, q):
    n = max(len(p), len(q))
    return ptrim([K.add(p[k] if k < len(p) else ZERO, q[k] if k < len(q) else ZERO) for k in range(n)])


def pneg(p):
    return [K.neg(x) for x in p]


def pmul(p, q):
    if not p or not q:
        return []
    out = [ZERO] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if not K.iszero(x):
            for j, y in enumerate(q):
                if not K.iszero(y):
                    out[i + j] = K.add(out[i + j], K.mul(x, y))
    return ptrim(out)


def pc(x):
    return ptrim([x])


def psig(p, c):
    return ptrim([K.sigma(x, c) for x in p])


def psubs(p, e):
    if not p:
        return []
    out = [ZERO] * ((len(p) - 1) * e + 1)
    for k, x in enumerate(p):
        out[k * e] = x
    return ptrim(out)


def peval(p, x):
    acc = ZERO
    for co in reversed(p):
        acc = K.add(K.mul(acc, x), co)
    return acc


def pmod(p, l):
    p, l = ptrim(p), ptrim(l)
    dl = len(l) - 1
    inv = K.inv(l[-1])
    while p and len(p) - 1 >= dl:
        co = K.mul(p[-1], inv)
        sh = len(p) - 1 - dl
        for k, x in enumerate(l):
            p[sh + k] = K.sub(p[sh + k], K.mul(co, x))
        p = ptrim(p)
    return p


def PM(A, B):
    return [[padd(pmul(A[r][0], B[0][c]), pmul(A[r][1], B[1][c])) for c in range(2)] for r in range(2)]


def PDET(A):
    return padd(pmul(A[0][0], A[1][1]), pneg(pmul(A[0][1], A[1][0])))


def PSIG(A, c):
    return [[psig(x, c) for x in row] for row in A]


def PSUBS(A, e):
    return [[psubs(x, e) for x in row] for row in A]


def PCONST(A):
    return [[pc(x) for x in row] for row in A]


def P0(A):
    return [[(ptrim(x)[0] if ptrim(x) else ZERO) for x in row] for row in A]


def integral(A):
    return all(K.den(co) == 1 for row in A for x in row for co in x)


def nonzero_mod(A, l):
    return any(pmod(x, l) for row in A for x in row)


def Qnum(t, lam):
    """Numerator of X = Q / lam: Q = A diag(eps1, eps2 lam^2) B, so X = A diag(eps1/lam, eps2 lam) B."""
    D = [[pc(t["eps1"]), []], [[], pmul(pc(t["eps2"]), pmul(lam, lam))]]
    return PM(PM(PCONST(t["A"]), D), PCONST(t["B"]))


def Qnum_minuscule(t, lam, lamb):
    """Numerator of X' = Q' / lamb: Q' = A diag(eps1', eps2 lam lamb) B with eps1' = -i eps1."""
    e1p = K.neg(K.mul(I, t["eps1"]))
    D = [[pc(e1p), []], [[], pmul(pc(t["eps2"]), pmul(lam, lamb))]]
    return PM(PM(PCONST(t["A"]), D), PCONST(t["B"]))


def lam_lin(const, coef):
    """const - coef * u"""
    return ptrim([const, K.neg(coef)])


Z7INV = kz(-4)
ok5 = dict(integral=True, det=True, coprime=True, value0=True, one_coroot=True, at0=True, chain=True)
ok6 = dict(coprime=True, exps=True, at0=True, det=True)
n5 = n6 = 0
for b, (c, n) in LETTERS.items():
    for t in TURNS:
        for a in range(1, 7):
            E, Es = PCONST(Ez(a)), PCONST(msig(Ez(a), c))
            W = mm(mm(t["F"], Ez(a)), msig(mm(t["F"], Ez(a)), c))
            lp, lm = lam_lin(PI, ONE), lam_lin(PI, Z7INV)           # generic lift: pi - u, pi - zeta7^-1 u
            # place +: R = X+(u) * sigma(X-)(u); place -: R = X-(u) * sigma(X+)(u^(2^n))
            for place in ("+", "-"):
                if place == "+":
                    l1, l2 = lp, psig(lm, c)
                    N1 = PM(Qnum(t, l1), E)
                    N2 = PM(Qnum(t, l2), Es)
                else:
                    l1, l2 = lm, psubs(psig(lp, c), 2 ** n)
                    N1 = PM(Qnum(t, l1), E)
                    N2 = PM(Qnum(t, l2), Es)
                Num = PM(N1, N2)                                   # R = Num / (l1 l2)
                n5 += 1
                ok5["integral"] &= integral(Num) and integral(N1) and integral(N2)
                ok5["det"] &= PDET(Num) == pmul(pmul(l1, l1), pmul(l2, l2))
                root1 = K.mul(l1[0], K.inv(K.neg(l1[1])))           # l1 is linear in both places
                ok5["coprime"] &= not K.iszero(peval(l2, root1))
                ok5["value0"] &= ptrim(l1)[0] == PI and ptrim(l2)[0] == PI
                ok5["one_coroot"] &= nonzero_mod(Num, l1) and nonzero_mod(Num, l2)
                # value at u = 0: Num(0) / (l1(0) l2(0)) = W, i.e. Num(0) = pi^2 W
                pi2 = K.mul(PI, PI)
                ok5["at0"] &= P0(Num) == [[K.mul(pi2, x) for x in row] for row in W]
                # chain: first step N1/l1 is one coroot at l1 and has no other denominator (det = 1);
                # the second step N2/l2 likewise at l2
                ok5["chain"] &= (nonzero_mod(N1, l1) and nonzero_mod(N2, l2)
                                 and PDET(N1) == pmul(l1, l1) and PDET(N2) == pmul(l2, l2))
            # V6: minuscule lift at place + (four legs: pi - u, pibar - u, pi - c' u, pibar - c' u)
            c_prime = K.sigma(Z7INV, c)
            legs = [lam_lin(PI, ONE), lam_lin(PIB, ONE), lam_lin(PI, c_prime), lam_lin(PIB, c_prime)]
            M1 = PM(Qnum_minuscule(t, legs[0], legs[1]), E)                 # X'(lp) E = M1 / lpbar
            M2 = PM(Qnum_minuscule(t, legs[2], legs[3]), Es)                # sigma(X'(lm)) E_sigma = M2 / ...
            Num6 = PM(M1, M2)                                               # R' = Num6 / (lpbar * l2bar)
            n6 += 1
            roots = [K.mul(l[0], K.inv(K.neg(l[1]))) for l in legs]
            ok6["coprime"] &= all(not K.iszero(peval(legs[j], roots[i])) for i in range(4) for j in range(4) if i != j)
            # det R' = (-i)^2 (l / lbar)(l2 / l2bar): det Num6 = (-i)^2 * l * lbar * l2 * l2bar
            mi2 = K.mul(K.neg(I), K.neg(I))
            prod4 = pmul(pmul(legs[0], legs[1]), pmul(legs[2], legs[3]))
            ok6["det"] &= PDET(Num6) == pmul(pc(mi2), prod4)
            # exponents: at a pi-type leg l (not dividing the denominator), min ord of Num6 = 0 and ord det = 1 -> (0,1)
            # at a conj-type leg lbar (dividing the denominator once), min ord Num6 = 0 -> min ord R' = -1, det ord -1
            ok6["exps"] &= all(nonzero_mod(Num6, l) for l in legs)
            pib2 = K.mul(PIB, PIB)
            ok6["at0"] &= P0(Num6) == [[K.mul(pib2, x) for x in row] for row in W]
claim("V5 generic lift, both places, both letters: numerators integral over Z[zeta_28][u]", ok5["integral"],
      f"{n5} squares")
claim("V5 det R = 1 (det of the numerator = l1^2 l2^2)", ok5["det"])
claim("V5 the two legs are coprime (no common root) and both take the value pi at u = 0", ok5["coprime"] and ok5["value0"])
claim("V5 R is exactly one coroot at each leg (numerator nonzero modulo each leg, det 1)", ok5["one_coroot"])
claim("V5 R(0) = W, the walk's square", ok5["at0"])
claim("V5 the chain (L0, X+ L0, R L0): each step one coroot at its own leg, no other denominator", ok5["chain"])
claim("V6 minuscule generic lift at P+: four pairwise coprime legs", ok6["coprime"], f"{n6} squares")
claim("V6 det R' = (-i)^2 (l/lbar)(l2/l2bar), so exponent sums +1 at pi-type and -1 at conj-type legs", ok6["det"])
claim("V6 numerator nonzero modulo every leg: exponents (0,1) at pi-type legs, (-1,0) at conj-type legs", ok6["exps"])
claim("V6 R'(0) = W (value pibar^2 W of the numerator at u = 0)", ok6["at0"])

# V7: X of Proposition 9.18 at the conjugate leg pibar - u
ok7 = True
for t in TURNS:
    for m in [m for m in range(1, 14) if m % 7]:
        X = PM(Qnum(t, lam_lin(PI, ONE)), PCONST(Ez(m)))       # X = Num / (pi - u)
        lb = lam_lin(PIB, ONE)
        rootb = K.mul(PIB, ONE)                                  # u = pibar
        val_l = peval(lam_lin(PI, ONE), rootb)                   # (pi - u) at u = pibar = 2i, nonzero
        ok7 &= not K.iszero(val_l) and nonzero_mod(X, lb) and PDET(X) == pmul(lam_lin(PI, ONE), lam_lin(PI, ONE))
claim("V7 X = A diag(eps1/l, eps2 l) B E_z(m) is integral and invertible at u = pibar (l(pibar) = 2i != 0): "
      "coweight ((1,-1),(0,0)) for the restricted group", ok7, "8 turns x 12 momenta")

claim("V1 norm cross-check v+(x) + v-(x) = v_2(N(x))/3 for every element valued",
      NORMCHECKS[0] == NORMCHECKS[1] and NORMCHECKS[1] > 0, f"{NORMCHECKS[0]} of {NORMCHECKS[1]}")
print("-" * 100)
print(f"claims failing: {len(FAILS)}" + (f" -> {FAILS}" if FAILS else ""))
print(f"runtime {time.time() - T0:.1f} s")
sys.exit(1 if FAILS else 0)
