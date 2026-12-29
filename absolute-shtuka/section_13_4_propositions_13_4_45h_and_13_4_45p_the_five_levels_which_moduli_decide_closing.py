"""At p = 5, 7, 11, 13, 17, on ALL placements t in {1..(p-1)/2}^6 and all 64 sign data:
the class sums A(r) (Lemma 13.4.26), closing decided by the equalities of Theorem 13.4.27, and, for a list of
moduli m, the congruences

  (R_m)  tail I or Gc, and A(r) = A(1) (mod m) for every r != 0;
  (L_m)  tail Gc and p = 1 (mod 4), or tail Ga, Gb and p = 3 (mod 4);
         A(r) - A(0) = (r/p)(A(1) - A(0)) (mod m) for every r != 0;  and A(0) = 0 (mod p).

Printed for each p: the number of closing pairs (control: 298, 288, 60, 228, 96) by branch and tail; the number
of pairs with F^2 rational, F = sum_r A(r) zeta^r (control: the same pairs); for each m the number of pairs that
satisfy (R_m) or (L_m) and whether they are exactly the closing pairs; the same for (L_m) without the clause
A(0) = 0 (mod p); the number of placements with every d(r), r != 0, odd (Lemma 13.4.30).
Arithmetic: integers (numpy int64), no floating point.  The closing pairs are written to
data/section_13_4_the_closing_pairs_at_the_levels_20_28_44_52_and_68.txt (p, classes, sign datum as six signs, tail, branch, A(0), A(1)).
"""
import itertools, sys
import numpy as np
EDGE = [(k, (k + 1) % 6) for k in range(6)]
POP = [bin(x).count("1") for x in range(64)]
EPAR = [sum(1 for a, c in EDGE if (J >> a) & 1 and (J >> c) & 1) & 1 for J in range(64)]
SGN = np.array([[-1 if (EPAR[J] + POP[J & b]) & 1 else 1 for J in range(64)] for b in range(64)], dtype=np.int64)
SIG = np.array([[-1 if (J >> k) & 1 else 1 for k in range(6)] for J in range(64)], dtype=np.int64)
TAIL = [(POP[b & 0b010101] & 1, POP[b & 0b101010] & 1) for b in range(64)]
NAME = {(0, 0): "I", (1, 0): "Ga", (0, 1): "Gb", (1, 1): "Gc"}
EXPECT = {5: 298, 7: 288, 11: 60, 13: 228, 17: 96}
out = open("data/section_13_4_the_closing_pairs_at_the_levels_20_28_44_52_and_68.txt", "w")
ok = True
for p in (5, 7, 11, 13, 17):
    n = (p - 1) // 2
    leg = np.array([1 if pow(r, n, p) == 1 else -1 for r in range(1, p)], dtype=np.int64)
    tailR = np.array([TAIL[b] in ((0, 0), (1, 1)) for b in range(64)])
    tailL = np.array([(TAIL[b] == (1, 1) and p % 4 == 1) or (TAIL[b] in ((1, 0), (0, 1)) and p % 4 == 3) for b in range(64)])
    MODS = [2, 4, 8, 16, p, 2 * p, 4 * p, 8 * p, 16 * p]
    cnt = {m: 0 for m in MODS}; bad = {m: 0 for m in MODS}; cnt0 = {m: 0 for m in MODS}
    nclose = 0; nkappa = 0; kappa_bad = 0; nadm = 0; bybranch = {}
    allT = np.array(list(itertools.product(range(1, n + 1), repeat=6)), dtype=np.int64)
    for start in range(0, len(allT), 4096):
        T = allT[start:start + 4096]; Bn = len(T)
        c = (T @ SIG.T) % p                                    # (Bn, 64): the residue of c(J)
        onehot = (c[:, :, None] == np.arange(p)[None, None, :]).astype(np.int64)
        A = np.matmul(SGN[None, :, :], onehot)                 # (Bn, 64, p): A[placement, b, r]
        d = onehot.sum(axis=1)                                 # (Bn, p): d(r)
        nadm += int(np.all(d[:, 1:] % 2 == 1, axis=1).sum())
        dR = A[:, :, 1:] - A[:, :, 1:2]
        dL = A[:, :, 1:] - A[:, :, 0:1] - leg[None, None, :] * (A[:, :, 1:2] - A[:, :, 0:1])
        Rex = np.all(dR == 0, axis=2) & tailR[None, :]
        Lex = np.all(dL == 0, axis=2) & tailL[None, :] & (A[:, :, 0] == 0)
        closing = Rex | Lex
        nclose += int(closing.sum())
        K = np.zeros_like(A)                                   # class sums of F^2
        for u in range(p):
            for r in range(p):
                K[:, :, u] += A[:, :, r] * A[:, :, (u - r) % p]
        kap = np.all(K[:, :, 1:] == K[:, :, 1:2], axis=2)
        nkappa += int(kap.sum()); kappa_bad += int((kap != closing).sum())
        for m in MODS:
            Rm = np.all(dR % m == 0, axis=2) & tailR[None, :]
            Lm0 = np.all(dL % m == 0, axis=2) & tailL[None, :]
            Lm = Lm0 & (A[:, :, 0] % p == 0)
            cm = Rm | Lm
            cnt[m] += int(cm.sum()); bad[m] += int((cm != closing).sum()); cnt0[m] += int((Rm | Lm0).sum())
        for i, b in zip(*np.nonzero(closing)):
            br = "rational" if Rex[i, b] else "character"
            key = (br, NAME[TAIL[b]]); bybranch[key] = bybranch.get(key, 0) + 1
            out.write("%d  %s  %s  %s  %s  A(0)=%d A(1)=%d\n" % (p, " ".join(map(str, T[i])),
                      "".join("-" if (b >> k) & 1 else "+" for k in range(6)), NAME[TAIL[b]], br, A[i, b, 0], A[i, b, 1]))
    good = nclose == EXPECT[p] and kappa_bad == 0
    ok &= good
    print("p = %d: placements %d, with every d(r) odd off 0: %d; closing pairs %d (control %s); by branch and tail %s"
          % (p, len(allT), nadm, nclose, nclose == EXPECT[p], sorted(bybranch.items())))
    print("   pairs with F^2 rational: %d; they are exactly the closing pairs: %s" % (nkappa, kappa_bad == 0))
    for m in MODS:
        print("   m = %3d: pairs with (R_m) or (L_m): %7d; exactly the closing pairs: %-5s; without the clause on A(0): %7d"
              % (m, cnt[m], bad[m] == 0, cnt0[m]))
out.close()
print("CONTROLS:", "PASS" if ok else "FAIL")
