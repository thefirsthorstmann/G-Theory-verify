#!/usr/bin/env python3
"""27 December 2026. Level 14, both letters, with level 7 recomputed beside it as a comparison.

At level N = 7 or 14 a crossing is Y = F.E_z(m): F one of the sixteen frames (a0 + i a1 sx + i a2 sy + i a3 sz)/2 with
a_j = +-1, E_z(m) = diag(eta^-m, eta^m), eta = zeta_28^2 at level 7 (m a unit modulo 14) and eta = zeta_28 at level 14
(m a unit modulo 28).  On Q(zeta_28) the letter 3 is s17: zeta_28 -> zeta_28^17 and the letter 5 is s5; both fix i.
Pinned, for every walk (96 at level 7, 192 at level 14), in exact arithmetic:
  letter 3:  V = (Y s17)^6 has trace -5/8 and determinant 1; with S = (16V + 5)/sqrt(-231), e+- = (1 +- S)/2 are
     complementary idempotents and Y s17(e+-) = e+- Y; the canonical lift X(u) = c e+Y + c^-1 e-Y satisfies
     X(u1) s17(X)(u2) = (c1 c2 e+ + (c1 c2)^-1 e-) Q with Q = Y s17(Y) (four matrix identities); the eight matrices
     e+Y/pi, pi e-Y, pi Y^-1 e+, Y^-1 e-/pi, e+Q/pi^2, pi^2 e-Q, pi^2 Q^-1 e+, Q^-1 e-/pi^2 lie in Z_2[zeta_28], that is,
     are integral at both places over 2, for the 2-adic root of -231 congruent to 5 modulo 128, and not all for the other.
  letter 5:  Y' = s17(Y)^-1 equals E_z(-17m) F^-1 = G Y'' s17(G)^-1 with G = E_z(-17m) and Y'' = F^-1 E_z(-9m), the
     crossing of the walk (F^-1, -9m) with the letter 3; the map of walks is a bijection; V' = (Y' s17)^6 = G V'' G^-1
     is the inverse of (Y s5)^6; Q' = Y' s17(Y') = G Q'' s9(G)^-1; e'+ = e-; the eight matrices of (Y', Q', e'+-)
     are integral at 2 for the same root.  Controls: E_z(-5m) in place of G, and +9m in place of -9m.  (At level 14
     E_z(-3m) = -E_z(-17m), since m is odd, and the sign cancels in G . s17(G)^-1; so E_z(-3m) serves as G there too.)
Elements are (a + b s)/d with a, b integer vectors in x = zeta_28 (x^14 = -1) and s^2 = -231; equality is tested
modulo Phi_28.  Integrality: Z[zeta_28] is the maximal order, so an element is integral at both places over 2 exactly
when its twelve coordinates in 1, x, ..., x^11 lie in Z_2; s is replaced by the 2-adic root modulo 2^KB.
Imports nothing from other programs.
"""
import sys
from math import gcd
from itertools import product

PHI = [1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1]          # Phi_28, low degree first
KB = 96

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

def kred(v):                                               # coordinates in 1, x, ..., x^11
    v = list(v)
    for k in (13, 12):
        c = v[k]
        if c:
            for j, p in enumerate(PHI): v[k - 12 + j] -= c * p
    return v[:12]

def norm(a, b, d):
    g = d
    for c in a + b: g = gcd(g, c)
    return ([c // g for c in a], [c // g for c in b], d // g)

def el(coeffs, d=1):                                       # coeffs: {exponent of x: integer}
    a = [0] * 14
    for e, c in coeffs.items():
        e %= 28
        if e >= 14: a[e - 14] -= c
        else: a[e] += c
    return norm(a, [0] * 14, d)

def emul(p, q):
    aa, bb, ab, ba = kmul(p[0], q[0]), kmul(p[1], q[1]), kmul(p[0], q[1]), kmul(p[1], q[0])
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

ezero = lambda p: not any(kred(p[0])) and not any(kred(p[1]))
ZERO, ONE = el({}), el({0: 1})
PI, PIINV = el({0: 1, 7: 1}), el({0: 1, 7: -1}, 2)
SINV = ([0] * 14, [-1] + [0] * 13, 231)                    # 1/s = -s/231
mmul = lambda A, B: (eadd(emul(A[0], B[0]), emul(A[1], B[2])), eadd(emul(A[0], B[1]), emul(A[1], B[3])),
                     eadd(emul(A[2], B[0]), emul(A[3], B[2])), eadd(emul(A[2], B[1]), emul(A[3], B[3])))
madd = lambda A, B, sg=1: tuple(eadd(x, y, sg) for x, y in zip(A, B))
mscal = lambda c, A: tuple(emul(c, x) for x in A)
msig = lambda A, k: tuple(esig(x, k) for x in A)
madj = lambda A: (A[3], emul(el({0: -1}), A[1]), emul(el({0: -1}), A[2]), A[0])
meq = lambda A, B: all(ezero(x) for x in madd(A, B, -1))
det = lambda A: eadd(emul(A[0], A[3]), emul(A[1], A[2]), -1)
ID, Z2 = (ONE, ZERO, ZERO, ONE), (ZERO,) * 4

def root():                                                # the root of -231 in Z_2 congruent to 5 modulo 128
    r = 5
    for n in range(8, KB + 4):
        if (r * r + 231) % (1 << (n + 1)): r += 1 << (n - 1)
    assert (r * r + 231) % (1 << (KB + 4)) == 0 and r % 128 == 5
    return r % (1 << KB)

def integral(p, r):
    t = (p[2] & -p[2]).bit_length() - 1                    # the 2-adic valuation of the denominator
    assert t <= KB
    return all((x + y * r) % (1 << t) == 0 for x, y in zip(kred(p[0]), kred(p[1])))

def step6(Y, e):                                           # (Y s_e)^6 = Y s_e(Y) ... s_e^5(Y)
    V = ID
    for j in (5, 4, 3, 2, 1, 0): V = mmul(msig(Y, pow(e, j, 28)), V)
    return V

def idem(V):
    Sm = mscal(SINV, madd(mscal(el({0: 16}), V), mscal(el({0: 5}), ID)))
    return mscal(el({0: 1}, 2), madd(ID, Sm)), mscal(el({0: 1}, 2), madd(ID, Sm, -1))

def eight(Y, ep, em):
    Q = mmul(Y, msig(Y, 17)); Yi, Qi, P2, P2I = madj(Y), madj(Q), emul(PI, PI), emul(PIINV, PIINV)
    return [mscal(PIINV, mmul(ep, Y)), mscal(PI, mmul(em, Y)), mscal(PI, mmul(Yi, ep)), mscal(PIINV, mmul(Yi, em)),
            mscal(P2I, mmul(ep, Q)), mscal(P2, mmul(em, Q)), mscal(P2, mmul(Qi, ep)), mscal(P2I, mmul(Qi, em))]

frame = lambda a: (el({0: a[0], 7: a[3]}, 2), el({0: a[2], 7: a[1]}, 2), el({0: -a[2], 7: a[1]}, 2), el({0: a[0], 7: -a[3]}, 2))
allint = lambda Ms, r: all(integral(x, r) for M in Ms for x in M)
FAILS, NCHK, R = 0, 0, root()
def check(cond, label):
    global FAILS, NCHK
    NCHK += 1; FAILS += 0 if cond else 1
    print(("PASS  " if cond else "FAIL  ") + label)

check(17 * 5 % 28 == 1 and 17 * 17 % 28 == 9 and 17 % 14 == 3 and 9 % 14 == 9 and 9 % 7 == 2 and pow(5, -2, 14) == 9
      and pow(5, 4, 14) == 9 and 17 % 4 == 5 % 4 == 1 and (R * R + 231) % (1 << KB) == 0 and R % 128 == 5,
      "s17 = s5^-1, s17^2 = s9, 17 = 3 mod 14, 5^-2 = 5^4 = 9 mod 14, both fix i; the 2-adic root is 5 mod 128")
for N, st, M in ((7, 2, 14), (14, 1, 28)):
    Ez = lambda k: (el({-st * k: 1}), ZERO, ZERO, el({st * k: 1}))
    walks = [(a, m) for a in product((1, -1), repeat=4) for m in range(M) if gcd(m, M) == 1]
    n, t, image = len(walks), {k: 0 for k in "V I C Z E O v y g b w q e i c5 c9".split()}, set()
    for a, m in walks:
        F = frame(a); Y = mmul(F, Ez(m))
        V = step6(Y, 17); ep, em = idem(V)                                     # the letter 3
        t["V"] += ezero(eadd(eadd(V[0], V[3]), el({0: -5}, 8), -1)) and ezero(eadd(det(V), ONE, -1)) and ezero(eadd(det(Y), ONE, -1))
        t["I"] += meq(mmul(ep, ep), ep) and meq(mmul(ep, em), Z2) and meq(madd(ep, em), ID)
        t["C"] += meq(mmul(Y, msig(ep, 17)), mmul(ep, Y)) and meq(mmul(Y, msig(em, 17)), mmul(em, Y))
        A, B, Q = mmul(ep, Y), mmul(em, Y), mmul(Y, msig(Y, 17))
        t["Z"] += (meq(mmul(A, msig(A, 17)), mmul(ep, Q)) and meq(mmul(B, msig(B, 17)), mmul(em, Q))
                   and meq(mmul(A, msig(B, 17)), Z2) and meq(mmul(B, msig(A, 17)), Z2))
        E8 = eight(Y, ep, em)
        t["E"] += allint(E8, R); t["O"] += allint(E8, -R % (1 << KB))
        V5 = step6(Y, 5); e5p, e5m = idem(V5)                                  # the letter 5
        t["v"] += ezero(eadd(eadd(V5[0], V5[3]), el({0: -5}, 8), -1)) and ezero(eadd(det(V5), ONE, -1))
        Fi, G = madj(F), Ez(-17 * m); Yp, Ypp = madj(msig(Y, 17)), mmul(Fi, Ez(-9 * m))
        conj = lambda g, y, k: mmul(mmul(g, y), madj(msig(g, k)))
        t["y"] += meq(Yp, mmul(G, Fi)); t["g"] += meq(Yp, conj(G, Ypp, 17))
        im = ((a[0], -a[1], -a[2], -a[3]), (-9 * m) % M)
        image.add(im); t["b"] += meq(Ypp, mmul(frame(im[0]), Ez(im[1]))) and im in walks
        Vp, Vpp = step6(Yp, 17), step6(Ypp, 17)
        t["w"] += meq(mmul(Vp, V5), ID) and meq(Vp, mmul(mmul(G, Vpp), madj(G)))
        t["q"] += meq(mmul(Yp, msig(Yp, 17)), conj(G, mmul(Ypp, msig(Ypp, 17)), 9))
        epp, emp = idem(Vp)
        t["e"] += meq(epp, e5m) and meq(emp, e5p); t["i"] += allint(eight(Yp, epp, emp), R)
        t["c5"] += meq(Yp, conj(Ez(-5 * m), Ypp, 17)); t["c9"] += meq(Yp, conj(G, mmul(Fi, Ez(9 * m)), 17))
    L = f"level {N}: "
    check(n == 16 * (6 if N == 7 else 12), L + f"{n} walks for each letter")
    check(t["V"] == n, L + f"letter 3: det Y = 1, (Y s17)^6 has trace -5/8 and determinant 1: {t['V']} of {n}")
    check(t["I"] == n and t["C"] == n, L + f"letter 3: e+- complementary idempotents {t['I']}, Y s17(e+-) = e+- Y {t['C']} of {n}")
    check(t["Z"] == n, L + f"letter 3: X(u1) s17(X)(u2) = (c1 c2 e+ + (c1 c2)^-1 e-) Q, four identities: {t['Z']} of {n}")
    check(t["E"] == n, L + f"letter 3: the eight matrices are integral at 2 for the root 5 mod 128: {t['E']} of {n}")
    check(t["O"] == 0, L + f"letter 3, control: all eight integral for the other root in {t['O']} walks")
    check(t["v"] == n, L + f"letter 5: (Y s5)^6 has trace -5/8 and determinant 1: {t['v']} of {n}")
    check(t["y"] == n and t["g"] == n, L + f"letter 5: Y' = E_z(-17m) F^-1 {t['y']}, Y' = G Y'' s17(G)^-1 {t['g']} of {n}")
    check(t["b"] == n and image == set(walks), L + f"letter 5: (F, m) -> (F^-1, -9m) is a bijection of the walks: {len(image)} images")
    check(t["w"] == n and t["q"] == n, L + f"letter 5: V' = ((Y s5)^6)^-1 = G V'' G^-1 {t['w']}, Q' = G Q'' s9(G)^-1 {t['q']} of {n}")
    check(t["e"] == n and t["i"] == n, L + f"letter 5: e'+- = e-+ {t['e']}, the eight matrices of (Y', Q', e'+-) integral at 2 {t['i']} of {n}")
    check(t["c9"] == 0 and t["c5"] == 0,
          L + f"controls: +9m in place of -9m holds in {t['c9']} walks; E_z(-5m) in place of G holds in {t['c5']} walks")
print(f"\nchecks: {NCHK}, FAILS: {FAILS}")
sys.exit(1 if FAILS else 0)
