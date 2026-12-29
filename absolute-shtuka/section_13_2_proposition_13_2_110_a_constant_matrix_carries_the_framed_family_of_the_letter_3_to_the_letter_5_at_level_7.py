#!/usr/bin/env python3
"""27 December 2026.  Proposition 13.2.110, for the letter 5 at level 7, through the
constant matrix of Theorem 13.1.106(iv).  Imports nothing from other programs.

For each of the 96 crossings Y = F.E(m) (F = (1 + a1 i sx + a2 i sy + a3 i sz)/2 with signs a_j, m modulo 14 not 0 or
7; the same 96 matrices as the sixteen frames +-F with the six units m modulo 14):
  letter 5:  Y' = sigma_3(Y)^-1,  Q' = Y' sigma_3(Y')  (the structure at 2 is Phi^-2 = Q' sigma_2),  V' = (Y' sigma_3)^6;
  image walk, letter 3:  Y'' = F^-1 E(-9m),  W'' = Y'' sigma_3(Y''),  V'' = (Y'' sigma_3)^6;   G = E(-3m);
  S = (16 V + 5)/s with s^2 = -231,  e+- = (1 +- S)/2  (e'+- from V', e''+- from V'').
Part A, exact in Q(zeta_28)[s]/(s^2 + 231), x = zeta_28, i = x^7, sigma_3 : x -> x^17, sigma_2 : x -> x^9 (s fixed):
  A1 det Y = 1; G diagonal with entries x^(6m), x^(-6m); (F, m) -> (F^-1, -9m) permutes the 96 crossings;
  A2 Y' = G Y'' sigma_3(G)^-1;   A3 V' and V'' have trace -5/8, determinant 1, and V' = G V'' G^-1;
  A4 e'+- = G e''+- G^-1, complementary idempotents;   A5 Q' = G W'' sigma_2(G)^-1;
  A6 Q' sigma_2(e'+-) = e'+- Q';   A7 e'+- Q' = G (e''+- W'') sigma_2(G)^-1, so Z' = G Z'' sigma_2(G)^-1;
  A8 M' = pi^-2 e'+ Q' + pi^2 e'- Q' has determinant 1;   A9 V' is the inverse of (Y sigma_5)^6;
  controls: C1 Y' = Y'' (no G);  C2 W5 sigma_2(e) = e W5 for W5 = Y sigma_5(Y), e = e'+ (the lift Phi^2 of the letter 5).
Part B, at the two places over 2, in W(F_8)[i] modulo 2^K, x -> -i z^2 with z the Teichmueller lift of a root of
X^3 + X + 1 (place P+) or its inverse (place P-), s -> the root r of -231 in Z_2 congruent to 5 modulo 128, or -r:
  B1 e'+ and e'- integral, each not zero modulo pi;
  B2 pi^-2 e'+ Q' and pi^2 e'- Q' integral, each not zero modulo pi, and M'^-1 integral (letter 5);
  B3 the same for e''+-, W'' (letter 3, image walk);   B4 2Q' integral and pi Q' not integral;
  BX (exchanged) pi^-2 e'- Q' and pi^2 e'+ Q' integral.   Expected: B1, B4 at both roots; B2, B3 at r only; BX at -r only.
The Witt vector Frobenius of W(F_8)[i] fixes i and squares z, so it restricts to sigma_2 on the image of Z[zeta_28].
"""
import sys
from math import gcd
from itertools import product
from collections import Counter
K = 48; MOD = 1 << K
PHI = [1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1]                       # Phi_28, low degree first
def nmul(a, b):                                                         # product modulo x^14 + 1
    r = [0] * 14
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    if i + j >= 14: r[i + j - 14] -= ai * bj
                    else: r[i + j] += ai * bj
    return r
def norm(A, B, d):                                                      # (A + B s)/d in lowest terms, d > 0
    g = d
    for c in A + B: g = gcd(g, c)
    g = -abs(g) if d < 0 else abs(g)
    return ([c // g for c in A], [c // g for c in B], d // g)
def el(co, d=1):                                                        # sum of c x^e over d
    A = [0] * 14
    for e, c in co.items():
        e %= 28
        if e >= 14: A[e - 14] -= c
        else: A[e] += c
    return norm(A, [0] * 14, d)
def emul(p, q):
    return norm([u - 231 * v for u, v in zip(nmul(p[0], q[0]), nmul(p[1], q[1]))],
                [u + v for u, v in zip(nmul(p[0], q[1]), nmul(p[1], q[0]))], p[2] * q[2])
def eadd(p, q, sg=1):
    return norm([u * q[2] + sg * v * p[2] for u, v in zip(p[0], q[0])],
                [u * q[2] + sg * v * p[2] for u, v in zip(p[1], q[1])], p[2] * q[2])
def esig(p, k):                                                         # x -> x^k, s fixed
    def sg(v):
        r = [0] * 14
        for j, c in enumerate(v):
            if c:
                e = j * k % 28
                if e >= 14: r[e - 14] -= c
                else: r[e] += c
        return r
    return (sg(p[0]), sg(p[1]), p[2])
def red(v):                                                             # remainder modulo Phi_28
    v = list(v)
    for k in (13, 12):
        c = v[k]
        if c:
            for j, f in enumerate(PHI): v[k - 12 + j] -= c * f
    return v
def ezero(p): return not any(red(p[0])) and not any(red(p[1]))
def key(p): A, B, d = norm(red(p[0]), red(p[1]), p[2]); return (tuple(A), tuple(B), d)
ZERO, ONE, MINUS = el({}), el({0: 1}), el({0: -1})
SI = ([0] * 14, [-1] + [0] * 13, 231)                                   # 1/s = -s/231
PI, PI2, PIM2 = el({0: 1, 7: 1}), el({7: 2}), el({7: -1}, 2)            # pi = 1 + i, pi^2 = 2i, pi^-2 = -i/2
def mmul(A, B): return (eadd(emul(A[0], B[0]), emul(A[1], B[2])), eadd(emul(A[0], B[1]), emul(A[1], B[3])),
                        eadd(emul(A[2], B[0]), emul(A[3], B[2])), eadd(emul(A[2], B[1]), emul(A[3], B[3])))
def madd(A, B, sg=1): return tuple(eadd(u, v, sg) for u, v in zip(A, B))
def mscal(c, A): return tuple(emul(c, u) for u in A)
def msig(A, k): return tuple(esig(u, k) for u in A)
def madj(A): return (A[3], emul(MINUS, A[1]), emul(MINUS, A[2]), A[0])
def meq(A, B): return all(ezero(eadd(u, v, -1)) for u, v in zip(A, B))
def mdet(A): return eadd(emul(A[0], A[3]), emul(A[1], A[2]), -1)
ID, NUL = (ONE, ZERO, ZERO, ONE), (ZERO,) * 4
def E(k): return (el({-2 * k: 1}), ZERO, ZERO, el({2 * k: 1}))
def frame(a0, a1, a2, a3): return (el({0: a0, 7: a3}, 2), el({0: a2, 7: a1}, 2), el({0: -a2, 7: a1}, 2), el({0: a0, 7: -a3}, 2))
def data(Yc, ks=(5, 25, 13, 9, 17, 1)):                                 # two-step, V = (Yc sigma)^6, e+, e-
    V = ID
    for k in ks: V = mmul(msig(Yc, k), V)                               # Yc s(Yc) s^2(Yc) ... s^5(Yc)
    S = mscal(SI, madd(mscal(el({0: 16}), V), mscal(el({0: 5}), ID)))
    half = el({0: 1}, 2)
    return mmul(Yc, msig(Yc, ks[4])), V, mscal(half, madd(ID, S)), mscal(half, madd(ID, S, -1))
# ---------- W(F_8)[i] modulo 2^K: pairs (a, b) = a + b i of triples in Z[X]/(X^3 + X + 1)
def wmul(a, b):
    c = [a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[1] * b[1] + a[2] * b[0], a[1] * b[2] + a[2] * b[1], a[2] * b[2]]
    return ((c[0] - c[3]) % MOD, (c[1] - c[3] - c[4]) % MOD, (c[2] - c[4]) % MOD)
def omul(p, q):
    a, b, c, d = wmul(p[0], q[0]), wmul(p[1], q[1]), wmul(p[0], q[1]), wmul(p[1], q[0])
    return (tuple((u - v) % MOD for u, v in zip(a, b)), tuple((u + v) % MOD for u, v in zip(c, d)))
def emb(p, xp, r):                                                      # numerator image and the power of 2 below it
    v = (p[2] & -p[2]).bit_length() - 1
    assert v < K - 8
    n = [0] * 6
    for j in range(14):
        c = (p[0][j] + r * p[1][j]) % MOD
        if c:
            f = xp[j][0] + xp[j][1]
            for i in range(6): n[i] = (n[i] + c * f[i]) % MOD
    return n, v
def integral(p, xp, r): n, v = emb(p, xp, r); return all(c % (1 << v) == 0 for c in n)
def resid(p, xp, r): n, v = emb(p, xp, r); return tuple(((n[i] >> v) + (n[i + 3] >> v)) % 2 for i in range(3))
def mint(A, xp, r): return all(integral(u, xp, r) for u in A)
def mnz(A, xp, r): return any(any(resid(u, xp, r)) for u in A)         # for an integral matrix: not zero modulo pi
z = (0, 1, 0)
for _ in range(3 * K): z = wmul(z, z)                                   # X^(8^K): the Teichmueller lift
z2 = wmul(z, z); z4 = wmul(z2, z2); z6 = wmul(z4, z2)
assert wmul(z6, z) == (1, 0, 0) and tuple(c % 2 for c in z) == (0, 1, 0)
r = 5
for j in range(8, K + 2): r += (((r * r + 231) >> j) & 1) << (j - 1)
assert (r * r + 231) % (2 * MOD) == 0 and r % 128 == 5
places = {}
for name, zz in (("P+", z), ("P-", z6)):
    x1 = ((0, 0, 0), tuple(-c % MOD for c in wmul(zz, zz)))             # x -> -i z^2
    xp = [((1, 0, 0), (0, 0, 0))]
    for _ in range(14): xp.append(omul(xp[-1], x1))
    assert xp[14] == ((MOD - 1, 0, 0), (0, 0, 0)) and xp[7] == ((0, 0, 0), (1, 0, 0))
    assert integral(el({0: 1}), xp, r) and not any(emb(([1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1, 0], [0] * 14, 1), xp, r)[0])
    places[name] = xp[:14]
roots = (("r", r), ("-r", MOD - r))
crossings = [(a, m) for a in product((1, -1), repeat=3) for m in range(1, 14) if m != 7]
t = Counter(); images = set(); mats = set()
for a, m in crossings:
    F = frame(1, *a); Y = mmul(F, E(m)); mats.add(tuple(key(u) for u in Y))
    Yp, G, Ypp = madj(msig(Y, 17)), E(-3 * m), mmul(madj(F), E(-9 * m)); Gi = madj(G); G2i = madj(msig(G, 9))
    images.add((tuple(-c for c in a), -9 * m % 14))
    t["A1"] += ezero(eadd(mdet(Y), ONE, -1)) and meq(G, (el({6 * m: 1}), ZERO, ZERO, el({-6 * m: 1}))) and meq(mmul(G, Gi), ID)
    t["A2"] += meq(Yp, mmul(mmul(G, Ypp), madj(msig(G, 17))))
    Q, V1, ep, em = data(Yp); Wpp, V2, fp, fm = data(Ypp)
    tr = lambda V: ezero(eadd(eadd(V[0], V[3]), el({0: -5}, 8), -1)) and ezero(eadd(mdet(V), ONE, -1))
    t["A3"] += tr(V1) and tr(V2) and meq(V1, mmul(mmul(G, V2), Gi))
    t["A4"] += (meq(ep, mmul(mmul(G, fp), Gi)) and meq(em, mmul(mmul(G, fm), Gi)) and meq(mmul(ep, ep), ep)
                and meq(mmul(ep, em), NUL) and meq(madd(ep, em), ID))
    t["A5"] += meq(Q, mmul(mmul(G, Wpp), G2i))
    epQ, emQ, fpW, fmW = mmul(ep, Q), mmul(em, Q), mmul(fp, Wpp), mmul(fm, Wpp)
    t["A6"] += meq(mmul(Q, msig(ep, 9)), epQ) and meq(mmul(Q, msig(em, 9)), emQ)
    t["A7"] += meq(epQ, mmul(mmul(G, fpW), G2i)) and meq(emQ, mmul(mmul(G, fmW), G2i))
    A_, B_, C_, D_ = mscal(PIM2, epQ), mscal(PI2, emQ), mscal(PIM2, fpW), mscal(PI2, fmW)
    M, M3 = madd(A_, B_), madd(C_, D_)
    t["A8"] += ezero(eadd(mdet(M), ONE, -1)) and ezero(eadd(mdet(M3), ONE, -1))
    W5, V5, _, _ = data(Y, (17, 9, 13, 25, 5, 1))                       # the letter 5's own step: sigma_5 : x -> x^5
    t["A9"] += meq(mmul(V1, V5), ID)
    t["C1"] += meq(Yp, Ypp); t["C2"] += meq(mmul(W5, msig(ep, 9)), mmul(ep, W5))
    X_, X2 = mscal(PIM2, emQ), mscal(PI2, epQ)
    for pn, xp in places.items():
        for rn, rr in roots:
            k = (pn, rn)
            t[("B1",) + k] += mint(ep, xp, rr) and mint(em, xp, rr) and mnz(ep, xp, rr) and mnz(em, xp, rr)
            t[("B2",) + k] += (mint(A_, xp, rr) and mint(B_, xp, rr) and mnz(A_, xp, rr) and mnz(B_, xp, rr) and mint(madj(M), xp, rr))
            t[("B3",) + k] += (mint(C_, xp, rr) and mint(D_, xp, rr) and mnz(C_, xp, rr) and mnz(D_, xp, rr) and mint(madj(M3), xp, rr))
            t[("B4",) + k] += mint(mscal(el({0: 2}), Q), xp, rr) and not mint(mscal(PI, Q), xp, rr)
            t[("BX",) + k] += mint(X_, xp, rr) and mint(X2, xp, rr)
n = len(crossings); fails = 0
def check(cond, label):
    global fails
    print(("PASS  " if cond else "FAIL  ") + label); fails += not cond
sixteen = {tuple(key(u) for u in mmul(frame(*s), E(mm))) for s in product((1, -1), repeat=4) for mm in (1, 3, 5, 9, 11, 13)}
check(n == 96 and len(mats) == 96 and mats == sixteen, f"{n} crossings, {len(mats)} distinct matrices, equal to the set from sixteen frames and six units")
check(images == set(crossings), "(F, m) -> (F^-1, -9m) permutes the 96 crossings")
for c in ("A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8", "A9"): check(t[c] == n, f"{c}: holds in {t[c]} of {n}")
for c in ("C1", "C2"): check(t[c] == 0, f"control {c}: holds in {t[c]} of {n} (expected 0)")
for pn in places:
    for rn, _ in roots:
        want = {"B1": n, "B4": n, "B2": n if rn == "r" else 0, "B3": n if rn == "r" else 0, "BX": 0 if rn == "r" else n}
        for c in ("B1", "B2", "B3", "B4", "BX"):
            check(t[(c, pn, rn)] == want[c], f"{c} at {pn}, root {rn}: holds in {t[(c, pn, rn)]} of {n} (expected {want[c]})")
print(f"\nroot r modulo 2^16: {r % 65536}; K = {K}; checks failed: {fails}")
sys.exit(1 if fails else 0)
