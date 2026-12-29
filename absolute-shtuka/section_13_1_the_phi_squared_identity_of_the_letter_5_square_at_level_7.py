#!/usr/bin/env python3
"""27 December 2026. The phi^2 identity of Remark 13.1.72, in all 96 walks with the letter 5.

Statement checked. Let Y = F.E_z(m) be a crossing at level 7 (F one of the sixteen frames, m a unit modulo 14),
V = (Y sigma_5)^6, S = (16V + 5)/sqrt(-231), e+- = (1 +- S)/2, W = Y sigma_5(Y), and X(u) = (lam/pi) e+ Y + (pi/lam) e- Y
with lam = pi - u, pi = 1 + i.  Put Z5(u1, u2) = X(u1) sigma_5(X)(u2).  Then
    (1) Z5(u1, u2) = ((lam1 lam2/pi^2) e+ + (pi^2/(lam1 lam2)) e-) W ;
    (2) X(u1)^-1 . Z5(u1, u2) . sigma_2^2(X)(u1^4) = sigma_5( Z5(u2, u1^4) ) ,
where the automorphisms act on the coefficients only, sigma_2 = sigma_9 and sigma_5 are zeta_28 -> zeta_28^9, ^5, both
fix i and sqrt(-231).  The left side of (2) is X_1^-1 . Z5 . phi_A^2(X_1), since phi_A is sigma_2 on coefficients and
u -> u^2 on the variable.  (2) is checked as an identity of Laurent polynomials in three independent central
scalars c1 = lam(u1)/pi, c2 = lam(u2)/pi, c3 = lam(u1^4)/pi, which implies it for every value of u1 and u2, and then
literally at integer values of (u1, u2).  Controls: phi_A in place of phi_A^2; no sigma_5, and sigma_3, on the right;
u1^2 in place of u1^4 on the left only.  Exact arithmetic: integers over a common denominator in
Q[x, s]/(x^14 + 1, s^2 + 231), x = zeta_28, equality tested modulo Phi_28(x).  Imports nothing from other programs.
"""
import sys
from math import gcd
from itertools import product

PHI = [1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1]          # Phi_28, low degree first
Z14 = [0] * 14

def kmul(a, b):
    r = [0] * 14
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    k = i + j
                    if k >= 14: r[k - 14] -= ai * bj
                    else: r[k] += ai * bj
    return r

def kzero(v):
    v = list(v)
    for k in (13, 12):
        c = v[k]
        if c:
            for j, p in enumerate(PHI): v[k - 12 + j] -= c * p
    return not any(v)

def norm(a, b, d):
    g = d
    for c in a + b: g = gcd(g, c)
    return ([c // g for c in a], [c // g for c in b], d // g)

def el(coeffs, d=1, spart=None):                           # coeffs: {exponent of x: integer}
    a = [0] * 14
    for e, c in coeffs.items():
        e %= 28
        if e >= 14: a[e - 14] -= c
        else: a[e] += c
    return norm(a, list(spart) if spart else list(Z14), d)

def emul(p, q):
    aa, bb = kmul(p[0], q[0]), kmul(p[1], q[1])
    ab, ba = kmul(p[0], q[1]), kmul(p[1], q[0])
    return norm([x - 231 * y for x, y in zip(aa, bb)], [x + y for x, y in zip(ab, ba)], p[2] * q[2])

def eadd(p, q, sg=1):
    return norm([x * q[2] + sg * y * p[2] for x, y in zip(p[0], q[0])],
                [x * q[2] + sg * y * p[2] for x, y in zip(p[1], q[1])], p[2] * q[2])

def esig(p, k):                                            # x -> x^k, s fixed
    def sg(v):
        r = [0] * 14
        for j, c in enumerate(v):
            if c:
                e = (j * k) % 28
                if e >= 14: r[e - 14] -= c
                else: r[e] += c
        return r
    return (sg(p[0]), sg(p[1]), p[2])

ezero = lambda p: kzero(p[0]) and kzero(p[1])
ZERO, ONE, I_ = el({}), el({0: 1}), el({7: 1})
PI, PIINV = el({0: 1, 7: 1}), el({0: 1, 7: -1}, 2)
SINV = ([0] * 14, [-1] + [0] * 13, 231)                    # 1/s = -s/231
mmul = lambda A, B: (eadd(emul(A[0], B[0]), emul(A[1], B[2])), eadd(emul(A[0], B[1]), emul(A[1], B[3])),
                     eadd(emul(A[2], B[0]), emul(A[3], B[2])), eadd(emul(A[2], B[1]), emul(A[3], B[3])))
madd = lambda A, B, sg=1: tuple(eadd(x, y, sg) for x, y in zip(A, B))
mscal = lambda c, A: tuple(emul(c, x) for x in A)
msig = lambda A, k: tuple(esig(x, k) for x in A)
madj = lambda A: (A[3], mscal(el({0: -1}), A)[1], mscal(el({0: -1}), A)[2], A[0])
mzero = lambda A: all(ezero(x) for x in A)
ID = (ONE, ZERO, ZERO, ONE)

def lmul(P, Q):                                            # Laurent polynomials with matrix coefficients
    R = {}
    for (e1, A), (e2, B) in product(P.items(), Q.items()):
        e = tuple(x + y for x, y in zip(e1, e2))
        C = mmul(A, B)
        R[e] = madd(R[e], C) if e in R else C
    return R

def leq(P, Q):
    return all(mzero(madd(P.get(e, (ZERO,) * 4), Q.get(e, (ZERO,) * 4), -1)) for e in set(P) | set(Q))

lsig = lambda P, k: {e: msig(A, k) for e, A in P.items()}

def leval(P, cs):                                          # cs: three pairs (c, 1/c) in Q(i)
    R = (ZERO,) * 4
    for e, A in P.items():
        c = ONE
        for ex, (v, vi) in zip(e, cs):
            for _ in range(abs(ex)): c = emul(c, v if ex > 0 else vi)
        R = madd(R, mscal(c, A))
    return R

def cval(u):                                               # (lam/pi, pi/lam) for lam = pi - u, u an integer
    lam, lamc, n = el({0: 1 - u, 7: 1}), el({0: 1 - u, 7: -1}), (1 - u) ** 2 + 1
    return emul(lam, PIINV), emul(PI, (lamc[0], lamc[1], n))

FAILS = 0
def check(cond, label):
    global FAILS
    print(("PASS  " if cond else "FAIL  ") + label)
    FAILS += 0 if cond else 1

check(5 * 5 % 28 == 9 * 9 % 28 == 25 and 25 % 7 == 4 and 4 * 2 % 7 == 1 and 25 % 4 == 1 and 5 % 4 == 9 % 4 == 1,
      "5^2 = 9^2 = 25 mod 28; 25 = 4 = 2^-1 mod 7; 5, 9 and 25 are 1 mod 4 (the automorphisms fix i)")
walks = [(sg, m) for sg in product((1, -1), repeat=4) for m in range(14) if gcd(m, 14) == 1]
tally = {k: 0 for k in ("V", "idem", "comm", "det", "Z5", "phi2", "phi2prod", "c_phi1", "c_nosig", "c_sig3", "lit", "c_exp")}
samples = [(2, 3), (3, -2)]
for (a0, a1, a2, a3), m in walks:
    F = (el({0: a0, 7: a3}, 2), el({0: a2, 7: a1}, 2), el({0: -a2, 7: a1}, 2), el({0: a0, 7: -a3}, 2))
    Y = mmul(F, (el({-2 * m: 1}), ZERO, ZERO, el({2 * m: 1})))
    V = ID
    for k in (17, 9, 13, 25, 5, 1): V = mmul(msig(Y, k), V)   # Y s5(Y) s5^2(Y) ... s5^5(Y), exponents 5^j mod 28
    tr, det = eadd(V[0], V[3]), eadd(emul(V[0], V[3]), emul(V[1], V[2]), -1)
    detY = eadd(emul(Y[0], Y[3]), emul(Y[1], Y[2]), -1)
    tally["V"] += ezero(eadd(tr, el({0: -5}, 8), -1)) and ezero(eadd(det, ONE, -1)) and ezero(eadd(detY, ONE, -1))
    Sm = mscal(SINV, madd(mscal(el({0: 16}), V), mscal(el({0: 5}), ID)))
    ep, em = mscal(el({0: 1}, 2), madd(ID, Sm)), mscal(el({0: 1}, 2), madd(ID, Sm, -1))
    tally["idem"] += mzero(madd(mmul(ep, ep), ep, -1)) and mzero(mmul(ep, em)) and mzero(madd(madd(ep, em), ID, -1))
    tally["comm"] += mzero(madd(mmul(Y, msig(ep, 5)), mmul(ep, Y), -1)) and mzero(madd(mmul(Y, msig(em, 5)), mmul(em, Y), -1))
    A, B, W = mmul(ep, Y), mmul(em, Y), mmul(Y, msig(Y, 5))
    X1 = {(1, 0, 0): A, (-1, 0, 0): B}
    X1inv = {(1, 0, 0): madj(A), (-1, 0, 0): madj(B)}       # the adjugate is linear on 2 x 2 matrices
    tally["det"] += leq(lmul(X1, X1inv), {(0, 0, 0): ID})
    Z5c = {(1, 1, 0): mmul(ep, W), (-1, -1, 0): mmul(em, W)}
    Z5p = lmul(X1, {(0, 1, 0): msig(A, 5), (0, -1, 0): msig(B, 5)})
    tally["Z5"] += leq(Z5c, Z5p)
    s22 = lambda M: msig(msig(M, 9), 9)                     # sigma_2 applied twice
    Xphi2 = {(0, 0, 1): s22(A), (0, 0, -1): s22(B)}
    RHS = {(0, 1, 1): msig(mmul(ep, W), 5), (0, -1, -1): msig(mmul(em, W), 5)}
    LHS = lmul(lmul(X1inv, Z5c), Xphi2)
    tally["phi2"] += leq(LHS, RHS)
    tally["phi2prod"] += leq(lmul(lmul(X1inv, Z5p), Xphi2), RHS)
    tally["c_phi1"] += leq(lmul(lmul(X1inv, Z5c), {(0, 0, 1): msig(A, 9), (0, 0, -1): msig(B, 9)}), RHS)
    tally["c_nosig"] += leq(LHS, {(0, 1, 1): mmul(ep, W), (0, -1, -1): mmul(em, W)})
    tally["c_sig3"] += leq(LHS, lsig({(0, 1, 1): mmul(ep, W), (0, -1, -1): mmul(em, W)}, 17))
    for u1, u2 in samples:
        c1, c2, c4, c2w = cval(u1), cval(u2), cval(u1 ** 4), cval(u1 ** 2)
        lit = mmul(mmul(leval(X1inv, (c1, c2, c4)), leval(Z5c, (c1, c2, c4))), leval(Xphi2, (c1, c2, c4)))
        tally["lit"] += mzero(madd(lit, leval(RHS, (c1, c2, c4)), -1))
        wrong = mmul(mmul(leval(X1inv, (c1, c2, c2w)), leval(Z5c, (c1, c2, c2w))), leval(Xphi2, (c1, c2, c2w)))
        tally["c_exp"] += mzero(madd(wrong, leval(RHS, (c1, c2, c4)), -1))

n = len(walks)
check(n == 96, f"the walks with the letter 5 number {n} (sixteen frames, six units modulo 14)")
check(tally["V"] == n, f"det Y = 1, and V = (Y sigma_5)^6 has trace -5/8 and determinant 1: {tally['V']} of {n}")
check(tally["idem"] == n, f"e+ and e- are complementary idempotents: {tally['idem']} of {n}")
check(tally["comm"] == n, f"Y sigma_5(e+-) = e+- Y: {tally['comm']} of {n}")
check(tally["det"] == n, f"X(u) . adj X(u) = 1 as Laurent polynomials, so det X = 1: {tally['det']} of {n}")
check(tally["Z5"] == n, f"(1) X(u1) sigma_5(X)(u2) = (c1 c2 e+ + (c1 c2)^-1 e-) W: {tally['Z5']} of {n}")
check(tally["phi2"] == n, f"(2) the phi^2 identity, Z5 in closed form, three independent scalars: {tally['phi2']} of {n}")
check(tally["phi2prod"] == n, f"(2) the phi^2 identity, Z5 as the product of the two lifts: {tally['phi2prod']} of {n}")
check(tally["lit"] == 2 * n, f"(2) literally at (u1, u2) = (2, 3) and (3, -2), with u1^4: {tally['lit']} of {2 * n}")
check(tally["c_phi1"] == 0, f"control, phi_A in place of phi_A^2 (sigma_2 once): holds in {tally['c_phi1']} walks")
check(tally["c_nosig"] == 0, f"control, no sigma_5 on the right side: holds in {tally['c_nosig']} walks")
check(tally["c_sig3"] == 0, f"control, sigma_3 in place of sigma_5 on the right side: holds in {tally['c_sig3']} walks")
check(tally["c_exp"] == 0, f"control, u1^2 in place of u1^4 on the left side only: holds at {tally['c_exp']} of {2 * n} samples")
print(f"\nchecks: 14, FAILS: {FAILS}")
sys.exit(1 if FAILS else 0)
