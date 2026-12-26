"""The class conditions modulo 16 decide closing at the levels 4p (25 December 2026): one argument for the
class conditions at 20, 28, 44, 52 and 68, Theorem 13.4.27.

Builds on the paragraph "Necessity at 28, 44, 52 and 68 is read from class sums at a prime" of subsection 13.4
(placements t, sign data alpha, flip sets S,
c(S) = sum t - 2 sum_{k in S} t_k mod p, sgn(S) = prod_{k in S} alpha_k (-1)^E(S), reduced class sums M),
Lemma N.3 (M(-c) = (prod alpha) M(c)) and Lemma N.4 (closing is the rational pattern for the tails I and Gc,
the Legendre pattern for Gc when p = 1 (mod 4) and for Ga, Gb when p = 3 (mod 4)).

The conditions modulo 2^k (no target values are used):
  rational, tails I and Gc:   M(c) = M(1) (mod 2^k) for every c != 0;
  Legendre, the tails above:  M(c) - M(0) = chi(c) (M(1) - M(0)) (mod 2^k) for every c != 0.

Pinned, all exact (integer arithmetic):
- at p = 5, 7, 11, 13 and 17, on every placement (64, 729, 15,625, 46,656 and 262,144) and every sign datum,
  the pairs (t, alpha) satisfying the conditions modulo 16 are exactly the closing pairs; their numbers are
  298, 288, 60, 228 and 96, the pair counts of Rules 13.4.6 and 13.4.10 to 13.4.13;
- modulo 8 the conditions hold on 360, 540, 180, 228 and 192 pairs: they decide closing at p = 13 only, and a
  non-closing pair satisfying them is printed at 5, 7, 11 and 17;
- modulo 4 they hold on more pairs at every prime (printed);
- at p = 19, 23 and 29, on 20,000 seeded random placements each, the conditions modulo 16 hold exactly where the
  word closes (nowhere, in this sample).
The theorem that modulo 16 suffices at every odd prime is Theorem 13.4.27, proved by hand; this program checks
it.
"""
import itertools, random
import numpy as np
from sympy import jacobi_symbol

SUBS = np.array(list(itertools.product([0, 1], repeat=6)), dtype=np.int64)        # x_k = [k in S]
EDGE = np.array([sum(int(x[k]) * int(x[(k + 1) % 6]) for k in range(6)) for x in SUBS])
ALPHAS = np.array(list(itertools.product([1, -1], repeat=6)), dtype=np.int64)
BITS = (ALPHAS < 0).astype(np.int64)
SG = 1 - 2 * ((BITS @ SUBS.T + EDGE[None, :]) % 2)                                 # sgn(S) for every alpha
TAIL = {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}
TA = [TAIL[(int(a[0] * a[2] * a[4]), int(a[1] * a[3] * a[5]))] for a in ALPHAS]


def scan(p, placements, keep_example=False):
    chi = np.array([0] + [int(jacobi_symbol(c, p)) for c in range(1, p)])
    rat_tail = np.array([g in ('I', 'Gc') for g in TA])
    leg_tail = np.array([(g == 'Gc' and p % 4 == 1) or (g in ('Ga', 'Gb') and p % 4 == 3) for g in TA])
    counts = {4: 0, 8: 0, 16: 0, 'exact': 0}
    by_tail = {}
    mismatch16 = 0
    example = None
    compl_ok = True
    for t in placements:
        t = np.array(t, dtype=np.int64)
        c = (int(t.sum()) - 2 * (SUBS @ t)) % p
        onehot = np.zeros((64, p), dtype=np.int64)
        onehot[np.arange(64), c] = 1
        M = SG @ onehot
        neg = (-np.arange(p)) % p
        pa = ALPHAS.prod(axis=1)
        compl_ok &= bool(np.all(M[:, neg] == pa[:, None] * M))
        D = M[:, 1:] - M[:, [1]]
        L = (M[:, 1:] - M[:, [0]]) - chi[None, 1:] * (M[:, [1]] - M[:, [0]])
        res = {}
        for mod in (4, 8, 16, 'exact'):
            if mod == 'exact':
                r, l = np.all(D == 0, axis=1), np.all(L == 0, axis=1)
            else:
                r, l = np.all(D % mod == 0, axis=1), np.all(L % mod == 0, axis=1)
            res[mod] = (r & rat_tail) | (l & leg_tail)
            counts[mod] += int(res[mod].sum())
        mismatch16 += int((res[16] != res['exact']).sum())
        for ai in np.nonzero(res['exact'])[0]:
            by_tail[TA[ai]] = by_tail.get(TA[ai], 0) + 1
        if keep_example and example is None:
            bad = np.nonzero(res[8] & ~res['exact'])[0]
            if len(bad):
                ai = int(bad[0])
                example = (tuple(int(x) for x in t), ''.join('+' if a > 0 else '-' for a in ALPHAS[ai]),
                           TA[ai], [int(x) for x in M[ai]])
    return counts, by_tail, mismatch16, example, compl_ok


ok = True
expected = {5: 298, 7: 288, 11: 60, 13: 228, 17: 96}
expected8 = {5: 360, 7: 540, 11: 180, 13: 228, 17: 192}
for p in (5, 7, 11, 13, 17):
    h = (p - 1) // 2
    counts, by_tail, mm, ex, compl_ok = scan(p, itertools.product(range(1, h + 1), repeat=6), keep_example=True)
    good = (mm == 0 and counts['exact'] == expected[p] and counts[16] == expected[p]
            and counts[8] == expected8[p] and compl_ok)
    ok &= good
    print(f"p = {p:2d}: placements {h**6}; pairs satisfying the conditions modulo 4: {counts[4]}, modulo 8: {counts[8]}, "
          f"modulo 16: {counts[16]}; closing: {counts['exact']} {dict(sorted(by_tail.items()))}; "
          f"modulo 16 differs from closing on {mm} pairs; complement rule holds: {compl_ok}")
    if ex is None:
        print("        modulo 8: no pair satisfies the conditions without closing")
        ok &= (p == 13)
    else:
        print(f"        modulo 8, not closing: placement {ex[0]}, alpha {ex[1]}, tail {ex[2]}, M(0..{p-1}) = {ex[3]}")
        ok &= (p != 13)
random.seed(20261225)
for p in (19, 23, 29):
    h = (p - 1) // 2
    pl = [tuple(random.randint(1, h) for _ in range(6)) for _ in range(20000)]
    counts, by_tail, mm, ex, compl_ok = scan(p, pl)
    ok &= (mm == 0 and compl_ok)
    print(f"p = {p:2d}: 20,000 seeded random placements; modulo 8: {counts[8]}, modulo 16: {counts[16]}, closing: {counts['exact']}; "
          f"modulo 16 differs from closing on {mm} pairs")
print("ALL HOLD:", ok)
