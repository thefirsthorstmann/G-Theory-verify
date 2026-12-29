"""Proposition 13.4.45h for every modulus at once, at p = 5, 7, 11, 13, 17, on all placements
and all 64 sign data.

For a pair put  gR = gcd of the numbers A(r) - A(1), r != 0,  and
                gL = gcd of the numbers A(r) - A(0) - (r/p)(A(1) - A(0)), r != 0     (a gcd 0 means all are 0).
(R_m) holds exactly when the tail is I or Gc and m divides gR;
(L_m) holds exactly when the tail is as in (L), m divides gL and p divides A(0).
So Proposition 13.4.45h says: on a pair that does not close, an eligible gcd is at most 15, or equals 25 at p = 5;
for then no m >= 16 (other than 25 at p = 5) divides it.

Printed for each p: the pairs that close by the equalities (control 298, 288, 60, 228, 96); the values of gR on
the pairs of tail I or Gc that do not close, with the number of pairs at each value; the values of gL on the
pairs of the tails of (L) that do not close and have p | A(0); the same without the clause p | A(0); the largest
of each; and the moduli m <= 40 for which (R_m) or (L_m) holds on exactly the closing pairs.
"""
import itertools, sys
import numpy as np
EDGE = [(k, (k + 1) % 6) for k in range(6)]
POP = [bin(x).count("1") for x in range(64)]
EPAR = [sum(1 for a, c in EDGE if (J >> a) & 1 and (J >> c) & 1) & 1 for J in range(64)]
SGN = np.array([[-1 if (EPAR[J] + POP[J & b]) & 1 else 1 for J in range(64)] for b in range(64)], dtype=np.int64)
SIG = np.array([[-1 if (J >> k) & 1 else 1 for k in range(6)] for J in range(64)], dtype=np.int64)
TAIL = [(POP[b & 0b010101] & 1, POP[b & 0b101010] & 1) for b in range(64)]
EXPECT = {5: 298, 7: 288, 11: 60, 13: 228, 17: 96}
def add(hist, values):
    v, c = np.unique(values, return_counts=True)
    for a, n in zip(v.tolist(), c.tolist()): hist[a] = hist.get(a, 0) + n
ok = True
for p in (5, 7, 11, 13, 17):
    n = (p - 1) // 2
    leg = np.array([1 if pow(r, n, p) == 1 else -1 for r in range(1, p)], dtype=np.int64)
    tailR = np.array([TAIL[b] in ((0, 0), (1, 1)) for b in range(64)])
    tailL = np.array([(TAIL[b] == (1, 1) and p % 4 == 1) or (TAIL[b] in ((1, 0), (0, 1)) and p % 4 == 3) for b in range(64)])
    hR = {}; hL = {}; hL0 = {}; nclose = 0; a0 = True
    allT = np.array(list(itertools.product(range(1, n + 1), repeat=6)), dtype=np.int64)
    for start in range(0, len(allT), 4096):
        T = allT[start:start + 4096]
        c = (T @ SIG.T) % p
        onehot = (c[:, :, None] == np.arange(p)[None, None, :]).astype(np.int64)
        A = np.matmul(SGN[None, :, :], onehot)
        dR = A[:, :, 1:] - A[:, :, 1:2]
        dL = A[:, :, 1:] - A[:, :, 0:1] - leg[None, None, :] * (A[:, :, 1:2] - A[:, :, 0:1])
        gR = np.gcd.reduce(np.abs(dR), axis=2); gL = np.gcd.reduce(np.abs(dL), axis=2)
        Rex = (gR == 0) & tailR[None, :]; Lex = (gL == 0) & tailL[None, :]
        a0 &= bool(np.all(A[:, :, 0][Lex] == 0))
        closing = Rex | Lex; nclose += int(closing.sum())
        add(hR, gR[(~closing) & tailR[None, :]])
        add(hL, gL[(~closing) & tailL[None, :] & (A[:, :, 0] % p == 0)])
        add(hL0, gL[(~closing) & tailL[None, :]])
    def decides(m):
        bad = sum(v for g, v in hR.items() if g % m == 0) + sum(v for g, v in hL.items() if g % m == 0)
        return bad == 0
    allowed = lambda g: g <= 15 or (p == 5 and g == 25)
    good = nclose == EXPECT[p] and a0 and all(allowed(g) for g in hR) and all(allowed(g) for g in hL)
    ok &= good
    print("p = %d: pairs that close by the equalities: %d (control %s); A(0) = 0 on every pair with gL = 0: %s"
          % (p, nclose, nclose == EXPECT[p], a0))
    print("   gR on the pairs of tail I, Gc that do not close {value: pairs}: %s; largest %d" % (dict(sorted(hR.items())), max(hR, default=0)))
    print("   gL on the pairs of the tails of (L) that do not close, with p | A(0): %s; largest %d" % (dict(sorted(hL.items())), max(hL, default=0)))
    print("   gL without the clause p | A(0): %s; largest %d" % (dict(sorted(hL0.items())), max(hL0, default=0)))
    print("   moduli m <= 40 for which (R_m) or (L_m) holds on exactly the closing pairs:", [m for m in range(1, 41) if decides(m)])
    print("   Proposition 13.4.45h on these pairs, for every m >= 16 (other than 25 at p = 5):", good)
print("CONTROLS:", "PASS" if ok else "FAIL")
