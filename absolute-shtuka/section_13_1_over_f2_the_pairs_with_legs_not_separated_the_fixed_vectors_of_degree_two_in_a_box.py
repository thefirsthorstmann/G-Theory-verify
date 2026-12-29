"""27 December 2026. Exhaustive search over F2, in a box, for fixed vectors of degree two in T.

WHAT IS TESTED. The case delta = 2 of Theorem 13.1.55u is proved by hand from the relations of Theorem
13.1.55j(c) alone: there is no w = (T^2 + p T + q, lam T + mu) over F2[s1, s2] with coprime entries whose
coefficients xi_1..xi_4 of xi = f_1/w_1 satisfy, for both legs, the relations
    (psi_1 + 1) xi_1 = a1,  (psi_1 + 1) xi_3 = s1^2 a1,  (psi_1 + 1) xi_2 = b1,  (psi_1 + 1) xi_4 = s1^2 b1,
with a1, b1 free of s2 and not both zero, and the same with the legs exchanged. Here N = mu^2 + lam mu p
+ lam^2 q is the resultant and N xi = (lam, mu, p mu + q lam, (p^2 + q) mu + p q lam). The program tests
every (lam, mu, p, q) whose monomials s1^i s2^j have i <= d1, j <= d2 and reports the number that pass
(the theorem says: none).

CONTROL (delta = 1). The same machinery, applied to w = (T + eps, mu), xi_1 = 1/mu, xi_2 = eps/mu, must
return exactly the set that Proposition 13.1.55k(a), (b), (d) describes: mu = m(s2) != 0 and
eps = e(s2) + gamma(s1) m(s2) with gamma not constant and e, m not both constant, or the same with the
variables exchanged.

Arithmetic: a polynomial is a Python integer with the coefficient of s1^i s2^j in the 8-bit digit number
i + 64 j; the product is the integer product with every digit reduced modulo 2, which is exact while no
digit exceeds 255 and no degree in s1 reaches 64 (checked below for the boxes used).
"""
import sys
import time

SP, B = 8, 64
MASK = ((1 << (SP * B * B)) - 1) // 255
BLK = SP * B


def pmul(a, b):
    return (a * b) & MASK


def tables(d1, d2):
    """Each polynomial of the box: packed; its image under s1 -> s1^2; and both with s1, s2 exchanged."""
    mons = [(i, j) for i in range(d1 + 1) for j in range(d2 + 1)]
    P, PH, S, SH = [], [], [], []
    for c in range(1 << len(mons)):
        a = ah = s = sh = 0
        for k, (i, j) in enumerate(mons):
            if (c >> k) & 1:
                a ^= 1 << (SP * (i + B * j))
                ah ^= 1 << (SP * (2 * i + B * j))
                s ^= 1 << (SP * (j + B * i))
                sh ^= 1 << (SP * (2 * j + B * i))
        P.append(a); PH.append(ah); S.append(s); SH.append(sh)
    return mons, P, PH, S, SH


def free2(U, V):
    """U / V is free of the second variable (V != 0)."""
    if U == 0:
        return True
    D = (V.bit_length() - 1) // BLK
    if U >> (BLK * (D + 1)):
        return False
    return pmul(U, V >> (BLK * D)) == pmul(U >> (BLK * D), V)


def leg_deg2(l, m, p, q, lh, mh, ph, qh):
    """-1: entries not coprime; 0: relations fail; 1: hold with a = b = 0; 2: hold with (a, b) != 0."""
    N = pmul(m, m) ^ pmul(pmul(l, m), p) ^ pmul(pmul(l, l), q)
    if N == 0:
        return -1
    Nh = pmul(mh, mh) ^ pmul(pmul(lh, mh), ph) ^ pmul(pmul(lh, lh), qh)
    V = pmul(N, Nh)
    U1 = pmul(lh, N) ^ pmul(l, Nh)
    if not free2(U1, V):
        return 0
    U2 = pmul(mh, N) ^ pmul(m, Nh)
    if not free2(U2, V):
        return 0
    x3, x3h = pmul(p, m) ^ pmul(q, l), pmul(ph, mh) ^ pmul(qh, lh)
    if pmul(x3h, N) ^ pmul(x3, Nh) != U1 << (2 * SP):
        return 0
    x4 = pmul(pmul(p, p) ^ q, m) ^ pmul(pmul(p, q), l)
    x4h = pmul(pmul(ph, ph) ^ qh, mh) ^ pmul(pmul(ph, qh), lh)
    if pmul(x4h, N) ^ pmul(x4, Nh) != U2 << (2 * SP):
        return 0
    return 2 if (U1 or U2) else 1


def leg_deg1(e, m, eh, mh):
    V = pmul(m, mh)
    U1, U2 = m ^ mh, pmul(eh, m) ^ pmul(e, mh)
    if not (free2(U1, V) and free2(U2, V)):
        return 0
    return 2 if (U1 or U2) else 1


def control_deg1(d1, d2):
    mons, P, PH, S, SH = tables(d1, d2)
    code = {mn: 1 << k for k, mn in enumerate(mons)}
    found = set()
    for ce in range(len(P)):
        for cm in range(1, len(P)):
            if leg_deg1(P[ce], P[cm], PH[ce], PH[cm]) == 2 and leg_deg1(S[ce], S[cm], SH[ce], SH[cm]) == 2:
                found.add((ce, cm))
    predicted = set()
    for first, da, db in ((0, d1, d2), (1, d2, d1)):       # gamma in the variable `first`, e and m in the other
        mon = (lambda i, j: (i, j)) if first == 0 else (lambda i, j: (j, i))
        for g in range(2, 1 << (da + 1)):                   # gamma not constant
            for e in range(1 << (db + 1)):
                for m in range(1, 1 << (db + 1)):
                    if e < 2 and m < 2:
                        continue                            # e and m both constant
                    eps = 0
                    for j in range(db + 1):
                        if (e >> j) & 1:
                            eps ^= code[mon(0, j)]
                        if (m >> j) & 1:
                            for i in range(da + 1):
                                if (g >> i) & 1:
                                    eps ^= code[mon(i, j)]
                    mu = 0
                    for j in range(db + 1):
                        if (m >> j) & 1:
                            mu ^= code[mon(0, j)]
                    predicted.add((eps, mu))
    return len(found), len(predicted), found == predicted


def search_deg2(d1, d2):
    mons, P, PH, S, SH = tables(d1, d2)
    R = range(len(P))
    coprime = leg1 = 0
    hits = []
    for cl in R:
        for cm in R:
            for cp in R:
                for cq in R:
                    c1 = leg_deg2(P[cl], P[cm], P[cp], P[cq], PH[cl], PH[cm], PH[cp], PH[cq])
                    if c1 < 0:
                        continue
                    coprime += 1
                    if c1 != 2:
                        continue
                    leg1 += 1
                    if leg_deg2(S[cl], S[cm], S[cp], S[cq], SH[cl], SH[cm], SH[cp], SH[cq]) == 2:
                        hits.append((cl, cm, cp, cq))
    return len(P) ** 4, coprime, leg1, hits


if __name__ == "__main__":
    d1, d2 = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (1, 1)
    assert 18 * max(d1, d2) < B, "degree in the first variable would reach 64"
    for box in ((1, 1), (2, 1), (2, 2), (3, 1)):
        nf, npred, same = control_deg1(*box)
        print("CONTROL delta=1 box %s: found %d, Proposition 13.1.55k predicts %d, equal sets: %s"
              % (box, nf, npred, same))
        assert same
    t0 = time.time()
    total, coprime, leg1, hits = search_deg2(d1, d2)
    print("SEARCH delta=2 box (%d, %d): %d candidates, %d with coprime entries, %d satisfy the relations of"
          " the first leg with (a1, b1) != 0, %d satisfy those of both legs" % (d1, d2, total, coprime, leg1, len(hits)))
    print("hits:", hits[:20])
    print("seconds: %.0f" % (time.time() - t0))
    assert not hits, "a fixed vector of degree two satisfies the relations: Theorem 13.1.55u fails"
    print("NO FIXED VECTOR OF DEGREE TWO IN THE BOX")
