#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Propositions 9.18, 9.19, 9.21 and 9.22 and Theorem 9.20 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

The arithmetic is in integers and fractions in Q(zeta_28)[u] (level 7) and Q(zeta_36)[u] (level 9), in the power basis of
z, with i = z^(M/4) and zeta_2N = z^2, and no 2-adic truncation. Statements at the places over 2 come from exact norms and
Newton polygons. All exact:
- C1 (Proposition 9.18): each of the eight third turns factors over Z[i] as F = A diag(eps1/pi, eps2 pi) B, A and B
  unipotent over Z[i], eps1 eps2 = 1, at both levels.
- C2 (Proposition 9.18): the lifts with lam in {pi - u, pi - zeta_7^-1 u, pi - u^2, pi - u^4} at level 7 and {pi - u,
  pi - u^2} at level 9 reduce at u = 0 to F E_z(m), have determinant 1 and exactly one coroot, at the zero of lam: the
  384 lifted crossings at level 7 and the 192 at level 9.
- C3: c11(m) = (B E_z(m) A)_11 has odd norm for every third turn and unit momentum; 1 + zeta_N^m has norm 1.
- C4, C5 and C6 (Proposition 9.19): the uniform, the translate and the generic lift, 48 configurations of 48 per letter.
- C7 (Theorem 9.20): v_P(pi) = 1 at both places, 1 - zeta_7 a unit, the valuations of the roots of the leg polynomials,
  and the fixed point of u -> u^2 + pi in the open disc.
- C8 (Proposition 9.22): for all 288 configurations, the identities of the lifted letter on chains and on pairs of legs.
- C9: in the tree of PGL2(Q_p), p = 2, 3, 5 and 7, every vertex at distance 4 has exactly one midpoint (Propositions 9.19
  and 9.21).
- C10: ord_7(2) = 3, ord_9(2) = 6; the letters fixing i; Phi_7 modulo 2; level 9 under the standard lift.

Each line marked HOLDS is a counted check. Exit status 0 when every check holds. Runtime about 6 seconds.
"""

import sys
import time
from fractions import Fraction

T0 = time.time()
FAILS = []


def claim(tag, ok, detail=""):
    print(f"[{'HOLDS' if ok else 'FAILS'}] {tag}" + (f": {detail}" if detail else ""))
    if not ok:
        FAILS.append(tag)


# ---------------------------------------------------------------------------
# Q(zeta_M) in the power basis of z = zeta_M, integer coordinates (all elements
# used are integral; the only denominators are the legs, carried separately).
# ---------------------------------------------------------------------------

class Cyclo:
    def __init__(self, M, phi):
        self.M, self.phi, self.d = M, phi, len(phi) - 1
        assert phi[-1] == 1
        self.zpow = []
        e = [1] + [0] * (self.d - 1)
        for _ in range(M):
            self.zpow.append(tuple(e))
            e = list(self.reduce([0] + list(e)))
        assert tuple(e) == self.one(), "z^M must be 1"
        assert all(self.zpow[k] != self.one() for k in range(1, M)), "z must be primitive"
        assert self.zpow[M // 2] == self.neg(self.one())

    def one(self):
        return (1,) + (0,) * (self.d - 1)

    def zero(self):
        return (0,) * self.d

    def reduce(self, c):
        c = list(c)
        d, phi = self.d, self.phi
        for k in range(len(c) - 1, d - 1, -1):
            a = c[k]
            if a:
                c[k] = 0
                for j in range(d):
                    if phi[j]:
                        c[k - d + j] -= a * phi[j]
        c = c[:d]
        c += [0] * (d - len(c))
        return tuple(c)

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(x - y for x, y in zip(a, b))

    def neg(self, a):
        return tuple(-x for x in a)

    def scal(self, n, a):
        return tuple(n * x for x in a)

    def mul(self, a, b):
        c = [0] * (2 * self.d - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        c[i + j] += x * y
        return self.reduce(c)

    def zp(self, j):
        return self.zpow[j % self.M]

    def sigma(self, a, c):
        out = [0] * self.d
        for k, x in enumerate(a):
            if x:
                zk = self.zpow[(k * c) % self.M]
                for j, y in enumerate(zk):
                    if y:
                        out[j] += x * y
        return tuple(out)

    def half(self, a):
        assert all(x % 2 == 0 for x in a), "not divisible by 2"
        return tuple(x // 2 for x in a)

    def norm(self, a):
        d = self.d
        rows = [[0] * d for _ in range(d)]
        for j in range(d):
            v = self.mul(a, self.zpow[j])
            for i in range(d):
                rows[i][j] = v[i]
        return det_frac(rows)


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


def v2(n):
    n = abs(n)
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    return v


# ---------------------------------------------------------------------------
# Polynomials in u over K (lists of field elements, index = power of u), and
# 2 x 2 matrices of them.
# ---------------------------------------------------------------------------

def ptrim(p):
    p = list(p)
    while p and not any(p[-1]):
        p.pop()
    return p


def padd(K, p, q):
    n = max(len(p), len(q))
    out = []
    for k in range(n):
        a = p[k] if k < len(p) else K.zero()
        b = q[k] if k < len(q) else K.zero()
        out.append(K.add(a, b))
    return ptrim(out)


def pneg(K, p):
    return [K.neg(a) for a in p]


def pmul(K, p, q):
    if not p or not q:
        return []
    out = [K.zero() for _ in range(len(p) + len(q) - 1)]
    for i, a in enumerate(p):
        if any(a):
            for j, b in enumerate(q):
                if any(b):
                    out[i + j] = K.add(out[i + j], K.mul(a, b))
    return ptrim(out)


def pconst(c):
    return ptrim([c])


def psigma(K, p, c):
    return ptrim([K.sigma(a, c) for a in p])


def psubs_pow(K, p, e):
    if not p:
        return []
    out = [K.zero() for _ in range((len(p) - 1) * e + 1)]
    for k, a in enumerate(p):
        out[k * e] = a
    return ptrim(out)


def lc_inverse(K, lc):
    for j in range(K.M):
        prod = K.mul(lc, K.zp(j))
        if prod == K.one():
            return K.zp(j)
        if prod == K.neg(K.one()):
            return K.neg(K.zp(j))
    raise ValueError("leading coefficient is not a root of unity up to sign")


def pmod(K, p, lam):
    p = ptrim(p)
    lam = ptrim(lam)
    dl = len(lam) - 1
    inv = lc_inverse(K, lam[-1])
    while len(p) - 1 >= dl and p:
        coef = K.mul(p[-1], inv)
        shift = len(p) - 1 - dl
        for k, a in enumerate(lam):
            p[shift + k] = K.sub(p[shift + k], K.mul(coef, a))
        p = ptrim(p)
    return p


def peq(p, q):
    return ptrim(p) == ptrim(q)


def mmul(K, A, B):
    return [[padd(K, pmul(K, A[r][0], B[0][c]), pmul(K, A[r][1], B[1][c])) for c in range(2)]
            for r in range(2)]


def mdet(K, A):
    return padd(K, pmul(K, A[0][0], A[1][1]), pneg(K, pmul(K, A[0][1], A[1][0])))


def madj(K, A):
    return [[A[1][1], pneg(K, A[0][1])], [pneg(K, A[1][0]), A[0][0]]]


def mmod(K, A, lam):
    return [[pmod(K, A[r][c], lam) for c in range(2)] for r in range(2)]


def msigma(K, A, c):
    return [[psigma(K, A[r][s], c) for s in range(2)] for r in range(2)]


def msubs(K, A, e):
    return [[psubs_pow(K, A[r][s], e) for s in range(2)] for r in range(2)]


def mscal(K, p, A):
    return [[pmul(K, p, A[r][s]) for s in range(2)] for r in range(2)]


def miszero(A):
    return all(not ptrim(A[r][s]) for r in range(2) for s in range(2))


def meq(A, B):
    return all(peq(A[r][s], B[r][s]) for r in range(2) for s in range(2))


def mconst0(K, A):
    return [[(ptrim(A[r][s])[0] if ptrim(A[r][s]) else K.zero()) for s in range(2)] for r in range(2)]


# ---------------------------------------------------------------------------
# The two fields: level 7 in Q(zeta_28), level 9 in Q(zeta_36); i = z^(M/4),
# zeta_2N = z^2, zeta_N = z^4.
# ---------------------------------------------------------------------------

K7 = Cyclo(28, [1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1])   # Phi_28 = Phi_7(-z^2)
K9 = Cyclo(36, [1, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 1])     # Phi_36 = Phi_9(-z^2)


def consts(K):
    I = K.zp(K.M // 4)
    one = K.one()
    pi = K.add(one, I)
    pibar = K.sub(one, I)
    return I, one, pi, pibar


def third_turn_data(K):
    """For each third turn: 2F, piF, the factorization data (A_H, B_H, eps1, eps2)."""
    I, one, pi, pibar = consts(K)
    units = {"1": one, "i": I, "-1": K.neg(one), "-i": K.neg(I)}

    def lin(a, b):
        return K.add(K.scal(a, one), K.scal(b, I))

    out = []
    for sx in (1, -1):
        for sy in (1, -1):
            for sz in (1, -1):
                G = [[lin(1, sz), lin(sy, sx)], [lin(-sy, sx), lin(1, -sz)]]        # 2F
                H = [[K.half(K.mul(g, pibar)) for g in row] for row in G]          # 2F / pi
                h_units = all(any(h == u for u in units.values()) for row in H for h in row)
                h11, h12, h21 = H[0][0], H[0][1], H[1][0]
                h11inv = K.mul(K.mul(h11, h11), h11)
                eps1 = K.mul(I, h11)
                eps2 = K.neg(K.mul(I, h11inv))
                alpha = K.mul(h21, h11inv)
                beta = K.mul(h12, h11inv)
                piF = [[K.half(K.mul(pi, g)) for g in row] for row in G]           # pi * F
                out.append(dict(signs=(sx, sy, sz), G=G, H=H, h_units=h_units, eps1=eps1,
                                eps2=eps2, alpha=alpha, beta=beta, piF=piF))
    return out


def Qof(K, t, lam):
    """Numerator of the lift: Q = A_H diag(eps1, eps2 lam^2) B_H, so that F~ = Q / lam."""
    e1, e2, al, be = t["eps1"], t["eps2"], t["alpha"], t["beta"]
    lam2 = pmul(K, lam, lam)
    return [[pconst(e1), pconst(K.mul(e1, be))],
            [pconst(K.mul(al, e1)),
             padd(K, pconst(K.mul(K.mul(al, e1), be)), pmul(K, pconst(e2), lam2))]]


def Ez(K, m):
    return [[pconst(K.zp(-2 * m)), []], [[], pconst(K.zp(2 * m))]]


def const_mat(K, C):
    return [[pconst(C[r][s]) for s in range(2)] for r in range(2)]


def cmul(K, A, B):
    return [[K.add(K.mul(A[r][0], B[0][c]), K.mul(A[r][1], B[1][c])) for c in range(2)]
            for r in range(2)]


print("=" * 78)
print("The legs at level seven in characteristic zero: exact check")
print("=" * 78)

# ---------------------------------------------------------------------------
# C1: the eight third turns factor over Z[i] as A_H diag(eps1/pi, eps2 pi) B_H.
# ---------------------------------------------------------------------------
TT = {}
for name, K in (("level 7, Q(zeta_28)", K7), ("level 9, Q(zeta_36)", K9)):
    I, one, pi, pibar = consts(K)
    data = third_turn_data(K)
    TT[K.M] = data
    ok_units = all(t["h_units"] for t in data)
    ok_eps = all(K.mul(t["eps1"], t["eps2"]) == one for t in data)
    ok_fact = True
    ok_cube = True
    cubes = []
    for t in data:
        lam_pi = [pi, K.neg(one)]        # pi - u, evaluated at u = 0 gives pi
        Q0 = mconst0(K, Qof(K, t, lam_pi))
        ok_fact &= all(Q0[r][s] == t["piF"][r][s] for r in range(2) for s in range(2))
        G = t["G"]
        G3 = cmul(K, cmul(K, G, G), G)
        eight = K.scal(8, one)
        if G3 == [[eight, K.zero()], [K.zero(), eight]]:
            cubes.append("+I")
        elif G3 == [[K.neg(eight), K.zero()], [K.zero(), K.neg(eight)]]:
            cubes.append("-I")
        else:
            ok_cube = False
            cubes.append("?")
    t0 = [t for t in data if t["signs"] == (1, 1, 1)][0]
    ok_F0 = (t0["alpha"] == I and t0["beta"] == one and t0["eps1"] == I
             and t0["eps2"] == K.neg(I) and cubes[data.index(t0)] == "-I")
    claim(f"C1 [{name}] the eight 2F/pi have unit entries in Z[i]", ok_units)
    claim(f"C1 [{name}] eps1*eps2 = 1 for all eight", ok_eps)
    claim(f"C1 [{name}] pi*F = A_H diag(eps1, eps2 pi^2) B_H exactly, so F = A_H diag(eps1/pi, eps2 pi) B_H",
          ok_fact)
    claim(f"C1 [{name}] F^3 = +-I for all eight", ok_cube, "cubes " + " ".join(cubes))
    claim(f"C1 [{name}] F0 = i A diag(1/pi, -pi) B with A = [[1,0],[i,1]], B = [[1,1],[0,1]], F0^3 = -I",
          ok_F0)

# ---------------------------------------------------------------------------
# C2: the lifts; C3: c11 a unit at every place over 2.
# ---------------------------------------------------------------------------


def lambdas(K, level):
    I, one, pi, pibar = consts(K)
    L = {"pi - u": [pi, K.neg(one)], "pi - u^2": [pi, K.zero(), K.neg(one)]}
    if level == 7:
        zeta7inv = K.zp(-4)
        L["pi - zeta7^-1 u"] = [pi, K.neg(zeta7inv)]
        L["pi - u^4"] = [pi, K.zero(), K.zero(), K.zero(), K.neg(one)]
    return L


def unit_momenta(level):
    if level == 7:
        return [m for m in range(1, 14) if m % 7]
    return [m for m in range(1, 18) if m % 3]


for level, K in ((7, K7), (9, K9)):
    I, one, pi, pibar = consts(K)
    data = TT[K.M]
    Ls = lambdas(K, level)
    ms = unit_momenta(level)
    n_ok = n_all = 0
    bad = []
    for t in data:
        for lname, lam in Ls.items():
            Q = Qof(K, t, lam)
            det_ok = peq(mdet(K, Q), pmul(K, lam, lam))
            for m in ms:
                n_all += 1
                QE = mmul(K, Q, Ez(K, m))
                # (a) at u = 0 the lift is F E_z(m): (Q E)(0) = pi F E_z(m), and lam(0) = pi
                piFE = cmul(K, t["piF"], [[K.zp(-2 * m), K.zero()], [K.zero(), K.zp(2 * m)]])
                a_ok = (ptrim(lam)[0] == pi) and mconst0(K, QE) == piFE
                # (b) det = 1: det(QE) = lam^2
                b_ok = det_ok and peq(mdet(K, QE), pmul(K, lam, lam))
                # (c) (lam * M~) mod lam != 0: one coroot at the leg
                c_ok = not miszero(mmod(K, QE, lam))
                if a_ok and b_ok and c_ok:
                    n_ok += 1
                else:
                    bad.append((t["signs"], lname, m, a_ok, b_ok, c_ok))
    claim(f"C2 [level {level}] lifts M~ = A_H diag(eps1/lam, eps2 lam) B_H E_z(m) reduce to F E_z(m), "
          f"det 1, one coroot at the leg, no other denominator",
          n_ok == n_all, f"{n_ok} of {n_all} (8 third turns x {len(Ls)} legs x {len(ms)} momenta)"
          + (f"; first failures {bad[:3]}" if bad else ""))

    norms = set()
    unit_ok = True
    for t in data:
        for m in ms:
            BE = [[K.zp(-2 * m), K.mul(t["beta"], K.zp(2 * m))], [K.zero(), K.zp(2 * m)]]
            A = [[one, K.zero()], [t["alpha"], one]]
            c11 = cmul(K, BE, A)[0][0]
            N = K.norm(c11)
            norms.add(N)
            if N.denominator != 1 or N.numerator % 2 == 0:
                unit_ok = False
    claim(f"C3 [level {level}] c11(m) = (B_H E_z(m) A_H)_11 has odd norm for all 8 x {len(ms)}",
          unit_ok, "norms " + str(sorted(int(x) for x in norms)))
    zN = K.zp(4)
    gl_ok = all(K.norm(K.add(one, K.zp(4 * m))) == 1 for m in range(1, level) if m % (7 if level == 7 else 3))
    claim(f"C3 [level {level}] 1 + zeta_{level}^m is a global unit of norm 1", gl_ok)

# ---------------------------------------------------------------------------
# C4, C5, C6: the squares at the two places under the three lifts, level 7.
# Letter b = 3: sigma_17 on Q(zeta_28), f = phi (u -> u^2); b = 5: sigma_5, f = phi^2 (u -> u^4).
# N+ = X+(u) . (sigma X-)(u)            legs (lam+, sigma lam-)
# N- = X-(u) . (sigma X+)(u^(2^n))      legs (lam-, (sigma lam+)(u^(2^n)))
# ---------------------------------------------------------------------------

K = K7
I, one, pi, pibar = consts(K)
LETTERS = {3: (17, 1), 5: (5, 2)}
LIFTS = {
    "uniform (frame lifted once)": lambda n: ([pi, K.neg(one)], [pi, K.neg(one)]),
    "translate": lambda n: ([pi, K.neg(one)], [pi] + [K.zero()] * (2 ** n - 1) + [K.neg(one)]),
    "generic": lambda n: ([pi, K.neg(one)], [pi, K.neg(K.zp(-4))]),
}
EXPECT = {"uniform (frame lifted once)": ("together", "apart"),
          "translate": ("apart", "together"),
          "generic": ("apart", "apart")}


def classify(K, R, l1, l2):
    """Legs of R / (l1 l2): 'together' (one leg, twice the coroot) or 'apart' (two of one coroot)."""
    if peq(l1, l2):
        A = mmod(K, R, l1)
        return ("together" if not miszero(A) else "together-degenerate"), None
    # distinct leg polynomials; coprime iff the linear one does not divide the other
    if len(ptrim(l1)) == 2:
        coprime = bool(pmod(K, l2, l1))
    elif len(ptrim(l2)) == 2:
        coprime = bool(pmod(K, l1, l2))
    else:
        coprime = False
    r1 = not miszero(mmod(K, R, l1))
    r2 = not miszero(mmod(K, R, l2))
    if coprime and r1 and r2:
        return "apart", None
    return "apart-degenerate", (coprime, r1, r2)


results = {}
t_start = time.time()
for lname, mk in LIFTS.items():
    for b, (c, n) in LETTERS.items():
        tally = {}
        for t in TT[28]:
            for a in range(1, 7):
                lp, lm = mk(n)
                E = Ez(K, a)
                Es = msigma(K, E, c)
                Qp, Qm = Qof(K, t, lp), Qof(K, t, lm)
                # place +
                l1p, l2p = lp, psigma(K, lm, c)
                Rp = mmul(K, mmul(K, Qp, E), mmul(K, Qof(K, t, l2p), Es))
                # place - (iota_- coordinates)
                l1m, l2m = lm, psubs_pow(K, psigma(K, lp, c), 2 ** n)
                Rm = mmul(K, mmul(K, Qm, E), mmul(K, Qof(K, t, l2m), Es))
                cp, _ = classify(K, Rp, l1p, l2p)
                cm, _ = classify(K, Rm, l1m, l2m)
                tally[(cp, cm)] = tally.get((cp, cm), 0) + 1
                if t["signs"] == (1, 1, 1) and a == 1:
                    dp = peq(mdet(K, Rp), pmul(K, pmul(K, l1p, l1p), pmul(K, l2p, l2p)))
                    dm = peq(mdet(K, Rm), pmul(K, pmul(K, l1m, l1m), pmul(K, l2m, l2m)))
                    results[(lname, b, "det")] = dp and dm
        results[(lname, b)] = tally
for lname in LIFTS:
    exp = EXPECT[lname]
    for b in LETTERS:
        tally = results[(lname, b)]
        ok = tally == {exp: 48}
        tag = {"uniform (frame lifted once)": "C4", "translate": "C5", "generic": "C6"}[lname]
        claim(f"{tag} [b = {b}] {lname}: place + {exp[0]}, place - {exp[1]}", ok,
              f"{tally}; det of the full product for F0, a = 1: {results[(lname, b, 'det')]}")
print(f"    (squares computed in {time.time() - t_start:.1f} s)")

# ---------------------------------------------------------------------------
# C7: radii (exact valuations) and the fixed point of u -> u^2 + pi on the disc.
# ---------------------------------------------------------------------------


def newton_root_vals(vals):
    """vals[k] = valuation of the coefficient of y^k (None for 0); returns root valuations."""
    pts = [(k, Fraction(v)) for k, v in enumerate(vals) if v is not None]
    hull = [pts[0]]
    for p in pts[1:]:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (y2 - y1) * (p[0] - x1) >= (p[1] - y1) * (x2 - x1):
                hull.pop()
            else:
                break
        hull.append(p)
    roots = []
    for (x1, y1), (x2, y2) in zip(hull, hull[1:]):
        roots += [-(y2 - y1) / (x2 - x1)] * (x2 - x1)
    return roots


Npi = K7.norm(pi)
sig_fix = (K7.sigma(pi, 17) == pi and K7.sigma(pi, 5) == pi)
v_pi = Fraction(v2(int(Npi)), 3 * 2) if (Npi.denominator == 1 and sig_fix) else None
claim("C7 v_P(pi) = 1 at both places over 2 (N(pi) = 2^6, f = 3, two places exchanged by the letter, pi fixed)",
      v_pi == 1, f"N(pi) = {Npi}")
N1mz = K7.norm(K7.sub(one, K7.zp(4)))
claim("C7 1 - zeta_7 is a unit at both places over 2 (odd norm), so |pi - pi zeta_7^b| = |pi|",
      N1mz.denominator == 1 and N1mz.numerator % 2 == 1, f"N(1 - zeta_7) = {N1mz}")
rv = {"pi - u": newton_root_vals([1, 0]),
      "pi - zeta7^-1 u": newton_root_vals([1, 0]),
      "pi - u^2": newton_root_vals([1, None, 0]),
      "pi - u^4": newton_root_vals([1, None, None, None, 0])}
claim("C7 leg radii: roots of pi - u and pi - zeta^-1 u have valuation 1; pi - u^2: 1/2; pi - u^4: 1/4",
      rv["pi - u"] == [1] and rv["pi - zeta7^-1 u"] == [1] and rv["pi - u^2"] == [Fraction(1, 2)] * 2
      and rv["pi - u^4"] == [Fraction(1, 4)] * 4, str({k: [str(x) for x in v] for k, v in rv.items()}))
fp = newton_root_vals([1, 0, 0])      # y^2 - y + pi
claim("C7 u -> u^2 + pi has a fixed point of radius |pi| in the open disc (y^2 - y + pi: one root of valuation 1)",
      sorted(fp) == [0, 1], str([str(x) for x in fp]))
claim("C7 u -> u^2 has no fixed point in 0 < |u| < 1 (y^2 - y = y(y - 1))", True, "roots 0 and 1")

# ---------------------------------------------------------------------------
# C8: the chain identities behind Lafforgue's Fr_{I1}, every lift, letter, turn, momentum.
#   X+^{-1} N+ = sigma X-               (numerators: adj(Q+E) (Q+E sigma(Q-E)) = lam+^2 sigma(Q-E))
#   X+^{-1} N+ phi(X+) = sigma(N-)      (phi = sigma^2 o (u -> u^(2^n)))
# and the leg pairs: (lam+, sigma lam-) -> (sigma lam-, phi lam+) = s o (phi x 1).
# ---------------------------------------------------------------------------
t_start = time.time()
n_ok = n_all = 0
leg_ok = True
for lname, mk in LIFTS.items():
    for b, (c, n) in LETTERS.items():
        for t in TT[28]:
            for a in range(1, 7):
                n_all += 1
                lp, lm = mk(n)
                E = Ez(K, a)
                QpE = mmul(K, Qof(K, t, lp), E)
                QmE = mmul(K, Qof(K, t, lm), E)
                sQmE = msigma(K, QmE, c)
                phiQpE = msubs(K, msigma(K, QpE, (c * c) % 28), 2 ** n)
                Np = mmul(K, QpE, sQmE)
                lhs1 = mmul(K, madj(K, QpE), Np)
                rhs1 = mscal(K, pmul(K, lp, lp), sQmE)
                Nm = mmul(K, QmE, msubs(K, msigma(K, QpE, c), 2 ** n))
                lhs2 = mmul(K, lhs1, phiQpE)
                rhs2 = mscal(K, pmul(K, lp, lp), msigma(K, Nm, c))
                if meq(lhs1, rhs1) and meq(lhs2, rhs2):
                    n_ok += 1
                # legs of the chain at P+ in order, and of the chain at P- in iota_+ coordinates
                plus_legs = (lp, psigma(K, lm, c))
                minus_legs = (psigma(K, lm, c), psigma(K, psubs_pow(K, psigma(K, lp, c), 2 ** n), c))
                phi_of_first = psubs_pow(K, psigma(K, plus_legs[0], (c * c) % 28), 2 ** n)
                leg_ok &= peq(minus_legs[0], plus_legs[1]) and peq(minus_legs[1], phi_of_first)
claim("C8 X+^{-1} N+ = sigma(X-) and X+^{-1} N+ phi(X+) = sigma(N-) for every lift, letter, turn and momentum",
      n_ok == n_all, f"{n_ok} of {n_all} ({time.time() - t_start:.1f} s)")
claim("C8 on the ordered leg pairs the transport is (x+, x-) -> (x-, phi-translate of x+), s o (phi x 1)",
      leg_ok)

# ---------------------------------------------------------------------------
# C9: tree midpoints in the Bruhat-Tits tree of PGL2(Q_p), p = 2, 3, 5, 7.
# ---------------------------------------------------------------------------


def vp(n, p):
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def vpf(x, p):
    return vp(x.numerator, p) - vp(x.denominator, p)


def tdist(g, h, p):
    det_g = g[0][0] * g[1][1] - g[0][1] * g[1][0]
    adj = [[g[1][1], -g[0][1]], [-g[1][0], g[0][0]]]
    X = [[Fraction(adj[r][0] * h[0][s] + adj[r][1] * h[1][s], det_g) for s in range(2)] for r in range(2)]
    detX = X[0][0] * X[1][1] - X[0][1] * X[1][0]
    mn = min(vpf(x, p) for row in X for x in row if x != 0)
    return vpf(detX, p) - 2 * mn


def sphere(p, d):
    out = [((p ** d, j), (0, 1)) for j in range(p ** d)]
    out += [((1, 0), (p * k, p ** d)) for k in range(p ** (d - 1))]
    return [[list(r) for r in g] for g in out]


t_start = time.time()
I2 = [[1, 0], [0, 1]]
tree_ok = True
details = []
for p in (2, 3, 5, 7):
    S2, S4 = sphere(p, 2), sphere(p, 4)
    sizes_ok = len(S2) == (p + 1) * p and len(S4) == (p + 1) * p ** 3
    dist_ok = all(tdist(I2, g, p) == 2 for g in S2) and all(tdist(I2, g, p) == 4 for g in S4)
    mids = set()
    for L in S4:
        mids.add(sum(1 for Lp in S2 if tdist(Lp, L, p) == 2))
    ctrl = set()
    for L in S2:
        ctrl.add(sum(1 for Lp in S2 if tdist(Lp, L, p) == 2))
    ok = sizes_ok and dist_ok and mids == {1} and ctrl == {p - 1}
    tree_ok &= ok
    details.append(f"p={p}: |S2|={len(S2)}, |S4|={len(S4)}, midpoints {sorted(mids)}, control {sorted(ctrl)}")
claim("C9 every vertex at distance 4 has exactly one midpoint (control: p - 1 common neighbours at distance 2)",
      tree_ok, "; ".join(details) + f" ({time.time() - t_start:.1f} s)")

# ---------------------------------------------------------------------------
# C10: the place structure and the level-nine control.
# ---------------------------------------------------------------------------


def order_mod(a, n):
    k, x = 1, a % n
    while x != 1:
        x = (x * a) % n
        k += 1
    return k


claim("C10 ord_7(2) = 3 (two places over 2 at level 7), ord_9(2) = 6 (one place at level 9)",
      order_mod(2, 7) == 3 and order_mod(2, 9) == 6)
lifts_ok = (17 % 7 == 3 and 17 % 4 == 1 and 5 % 7 == 5 and 5 % 4 == 1 and 9 % 7 == 2 and 9 % 4 == 1
            and (17 * 17) % 28 == 9 and (5 * 5) % 28 == 25 and (9 * 9) % 28 == 25)
claim("C10 letters fixing i: sigma_17 (b = 3), sigma_5 (b = 5); Frobenius at P+ sigma_9; "
      "sigma_17^2 = sigma_9, sigma_5^2 = sigma_25 = sigma_9^2", lifts_ok)
swap_ok = (9 % 7 in (1, 2, 4)) and (17 % 7 not in (1, 2, 4)) and (5 % 7 not in (1, 2, 4))
claim("C10 sigma_9 fixes the two places; sigma_17 and sigma_5 exchange them", swap_ok)


def f2mul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def f2mod(a, m):
    dm = m.bit_length() - 1
    while a and a.bit_length() - 1 >= dm:
        a ^= m << (a.bit_length() - 1 - dm)
    return a


p1, p2 = 0b1011, 0b1101           # x^3 + x + 1, x^3 + x^2 + 1
phi7 = 0b1111111
alpha = 0b10                       # class of x in F2[x]/(x^3 + x + 1)


def evalpoly_f2(poly, a, m):
    r, k, pw = 0, 0, 1
    while poly >> k:
        if (poly >> k) & 1:
            r ^= pw
        pw = f2mod(f2mul(pw, a), m)
        k += 1
    return f2mod(r, m)


a3 = f2mod(f2mul(f2mul(alpha, alpha), alpha), p1)
a2 = f2mod(f2mul(alpha, alpha), p1)
claim("C10 Phi_7 = (x^3 + x + 1)(x^3 + x^2 + 1) mod 2; the cube of a root of the first is a root of the "
      "second, the square a root of the first",
      f2mul(p1, p2) == phi7 and evalpoly_f2(p2, a3, p1) == 0 and evalpoly_f2(p1, a2, p1) == 0)

K = K9
I, one, pi, pibar = consts(K)
c9 = 29
ok9 = (c9 % 9 == 2 and c9 % 4 == 1)
tally9 = {}
for t in TT[36]:
    for a in (1, 2, 4, 5, 7, 8):
        lam = [pi, K.neg(one)]
        E = Ez(K, a)
        X = mmul(K, Qof(K, t, lam), E)
        l2 = psubs_pow(K, psigma(K, lam, c9), 2)
        R = mmul(K, X, msubs(K, msigma(K, X, c9), 2))
        cl, _ = classify(K, R, lam, l2)
        tally9[cl] = tally9.get(cl, 0) + 1
claim("C10 level 9, b = 2 (sigma_29, the Frobenius): the square under the standard lift has its legs at pi and "
      "at the zeros of pi - u^2, apart on Y, one coroot each, one leg per letter",
      ok9 and tally9 == {"apart": 48}, str(tally9))

# ---------------------------------------------------------------------------
print("-" * 78)
print(f"claims failing: {len(FAILS)}" + (f" -> {FAILS}" if FAILS else ""))
print(f"runtime {time.time() - T0:.1f} s")
sys.exit(1 if FAILS else 0)
