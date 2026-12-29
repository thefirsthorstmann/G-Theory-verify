#!/usr/bin/env python3
"""27 December 2026. The lift Phi^4 of the letter 5 at level 7; the finite inputs of the proof of
Proposition 13.1.61 read with four untilts, recomputed in all 96 walks (Remark 13.1.73 states them).

Y = F.E_z(m), eta = zeta_28^2, the letter 5 is s5: zeta_28 -> zeta_28^5, s2 = s9, s3 = s17.  V = (Y s5)^6,
S = (16V + 5)/sqrt(-231), e+- = (1 +- S)/2, Q4 = Y s5(Y) s5^2(Y) s5^3(Y), so that Phi^4 = Q4 s2.  Pinned, exact:
  (1) Q4 s2(e+-) = e+- Q4, and Q4 = V Q' with Q' = Y' s3(Y'), Y' = s3(Y)^-1 (that is, Phi^4 = V Phi^-2);
  (2) e+Q4/pi^4, pi^4 e-Q4, pi^4 Q4^-1 e+, Q4^-1 e-/pi^4 are integral at 2 for the root of -231 congruent to 5 modulo
      128, and not all four for the other root; pi^4 Q4 and pi^4 Q4^-1 have entries in Z[zeta_28];
  (3) for the sixteen sign patterns s, e_s0 Y . s5(e_s1 Y) . s5^2(e_s2 Y) . s5^3(e_s3 Y) is e+Q4 for ++++, e-Q4 for
      ----, and 0 otherwise; so the product of the four canonical lifts is (c e+ + c^-1 e-) Q4, c = c1 c2 c3 c4;
  (4) with g = a e+ + a^-1 e-, Z(c) = (c e+ + c^-1 e-) Q4 and phi(g) = b s2(e+) + b^-1 s2(e-), the identity
      g Z(c) = Z(c v) phi(g) holds at rational samples with a = v b, and fails at samples with a != v b.
Elements are (a + b s)/d, a and b integer vectors in x = zeta_28 (x^14 = -1), s^2 = -231; equality modulo Phi_28;
integrality at both places over 2 as coordinates in Z_2 (Z[zeta_28] is the maximal order).  Imports nothing.
"""
import sys
from math import gcd
from itertools import product

PHI, KB = [1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1], 96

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

def kred(v):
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

def el(coeffs, d=1):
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

def esig(p, k):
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
ZERO, ONE, num = el({}), el({0: 1}), (lambda n, d=1: el({0: n}, d))
PI, PIINV = el({0: 1, 7: 1}), el({0: 1, 7: -1}, 2)
SINV = ([0] * 14, [-1] + [0] * 13, 231)
mmul = lambda A, B: (eadd(emul(A[0], B[0]), emul(A[1], B[2])), eadd(emul(A[0], B[1]), emul(A[1], B[3])),
                     eadd(emul(A[2], B[0]), emul(A[3], B[2])), eadd(emul(A[2], B[1]), emul(A[3], B[3])))
madd = lambda A, B, sg=1: tuple(eadd(x, y, sg) for x, y in zip(A, B))
mscal = lambda c, A: tuple(emul(c, x) for x in A)
msig = lambda A, k: tuple(esig(x, k) for x in A)
madj = lambda A: (A[3], emul(num(-1), A[1]), emul(num(-1), A[2]), A[0])
meq = lambda A, B: all(ezero(x) for x in madd(A, B, -1))
ID, Z2 = (ONE, ZERO, ZERO, ONE), (ZERO,) * 4

def root():
    r = 5
    for n in range(8, KB + 4):
        if (r * r + 231) % (1 << (n + 1)): r += 1 << (n - 1)
    assert (r * r + 231) % (1 << (KB + 4)) == 0 and r % 128 == 5
    return r % (1 << KB)

def integral(p, r):
    t = (p[2] & -p[2]).bit_length() - 1
    assert t <= KB
    return all((x + y * r) % (1 << t) == 0 for x, y in zip(kred(p[0]), kred(p[1])))

inZ = lambda p: not any(kred(p[1])) and all(c % p[2] == 0 for c in kred(p[0]))   # an element of Z[zeta_28]
allint = lambda Ms, r: all(integral(x, r) for M in Ms for x in M)
power = lambda c, n: ONE if n == 0 else emul(c, power(c, n - 1))
frame = lambda a: (el({0: a[0], 7: a[3]}, 2), el({0: a[2], 7: a[1]}, 2), el({0: -a[2], 7: a[1]}, 2), el({0: a[0], 7: -a[3]}, 2))
FAILS, NCHK, R = 0, 0, root()
def check(cond, label):
    global FAILS, NCHK
    NCHK += 1; FAILS += 0 if cond else 1
    print(("PASS  " if cond else "FAIL  ") + label)

check(pow(5, 4, 28) == 9 and pow(5, 4, 7) == 2 and 5 * 17 % 28 == 1 and pow(5, 6, 28) == 1,
      "s5^4 = s9 = s2, 5^4 = 2 mod 7, s17 = s5^-1, s5^6 = 1")
walks = [(a, m) for a in product((1, -1), repeat=4) for m in range(14) if gcd(m, 14) == 1]
n, t = len(walks), {k: 0 for k in "comm VQ int other Zint pure mixed coc ctl".split()}
P4, P4I = power(PI, 4), power(PIINV, 4)
for a, m in walks:
    Y = mmul(frame(a), (el({-2 * m: 1}), ZERO, ZERO, el({2 * m: 1})))
    sY = [msig(Y, pow(5, j, 28)) for j in range(6)]
    Q4 = mmul(mmul(sY[0], sY[1]), mmul(sY[2], sY[3])); V = mmul(Q4, mmul(sY[4], sY[5]))
    Sm = mscal(SINV, madd(mscal(num(16), V), mscal(num(5), ID)))
    ep, em = mscal(num(1, 2), madd(ID, Sm)), mscal(num(1, 2), madd(ID, Sm, -1))
    t["comm"] += meq(mmul(Q4, msig(ep, 9)), mmul(ep, Q4)) and meq(mmul(Q4, msig(em, 9)), mmul(em, Q4))
    Yp = madj(msig(Y, 17)); t["VQ"] += meq(Q4, mmul(V, mmul(Yp, msig(Yp, 17))))
    Q4i = madj(Q4)
    four = [mscal(P4I, mmul(ep, Q4)), mscal(P4, mmul(em, Q4)), mscal(P4, mmul(Q4i, ep)), mscal(P4I, mmul(Q4i, em))]
    t["int"] += allint(four, R); t["other"] += allint(four, -R % (1 << KB))
    t["Zint"] += all(inZ(x) for M in (mscal(P4, Q4), mscal(P4, Q4i)) for x in M)
    for s in product((0, 1), repeat=4):
        prod = ID
        for j in range(4): prod = mmul(prod, msig(mmul((ep, em)[s[j]], Y), pow(5, j, 28)))
        want = mmul(ep, Q4) if s == (0, 0, 0, 0) else mmul(em, Q4) if s == (1, 1, 1, 1) else Z2
        t["pure" if s in ((0, 0, 0, 0), (1, 1, 1, 1)) else "mixed"] += meq(prod, want)
    inv = {}
    def sc(p, q):                                                       # the rational p/q and its inverse
        x = num(p, q); inv[x_key(x)] = num(q, p); return x
    x_key = lambda x: (tuple(x[0]), x[2])
    Zc = lambda c: mmul(madd(mscal(c, ep), mscal(inv[x_key(c)], em)), Q4)
    def cocycle(av, bv, cv, vv):
        al, be, c, cvv = sc(*av), sc(*bv), sc(*cv), sc(cv[0] * vv[0], cv[1] * vv[1])
        g = madd(mscal(al, ep), mscal(inv[x_key(al)], em))
        pg = madd(mscal(be, msig(ep, 9)), mscal(inv[x_key(be)], msig(em, 9)))
        return meq(mmul(g, Zc(c)), mmul(Zc(cvv), pg))
    t["coc"] += cocycle((35, 1), (7, 1), (3, 1), (5, 1)) and cocycle((-6, 5), (2, 3), (7, 2), (-9, 5))   # a = v b
    t["ctl"] += cocycle((35, 1), (5, 1), (3, 1), (5, 1)) or cocycle((7, 1), (7, 1), (3, 1), (5, 1))      # a != v b
check(n == 96, f"the walks with the letter 5 number {n}")
check(t["comm"] == n, f"(1) Q4 s2(e+-) = e+- Q4: {t['comm']} of {n}")
check(t["VQ"] == n, f"(1) Q4 = V Q', that is Phi^4 = V Phi^-2: {t['VQ']} of {n}")
check(t["int"] == n, f"(2) the four matrices with Q4 and pi^4 are integral at 2 for the root 5 mod 128: {t['int']} of {n}")
check(t["other"] == 0, f"(2) control: all four integral for the other root in {t['other']} walks")
check(t["Zint"] == n, f"(2) pi^4 Q4 and pi^4 Q4^-1 have entries in Z[zeta_28]: {t['Zint']} of {n}")
check(t["pure"] == 2 * n and t["mixed"] == 14 * n, f"(3) the sixteen products: pure {t['pure']} of {2 * n}, mixed zero {t['mixed']} of {14 * n}")
check(t["coc"] == n, f"(4) g Z(c) = Z(cv) phi(g) at two samples with a = v b: {t['coc']} of {n}")
check(t["ctl"] == 0, f"(4) control: the identity with a != v b holds in {t['ctl']} walks")
print(f"\nchecks: {NCHK}, FAILS: {FAILS}")
sys.exit(1 if FAILS else 0)
