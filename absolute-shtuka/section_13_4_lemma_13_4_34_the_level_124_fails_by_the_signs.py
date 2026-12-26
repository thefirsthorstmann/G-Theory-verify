"""The level 124 = 4 x 31 passes the parity condition and fails by the signs (25 December 2026; Lemma
13.4.34).

Builds on section_13_4_lemma_13_4_30_and_proposition_13_4_32_the_parity_condition_and_the_order_of_two.py (at p = 31 the multisets of six classes passing the parity
condition are the 15 images of {1, 1, 1, 4, 8, 15} under t -> 2t in the three orbits) and on Theorem 13.4.27:
a pair (t, alpha) closes exactly when its class sums M satisfy the rational pattern (tails I and Gc: M(c) = M(1) for every
c != 0) or the Legendre pattern (31 = 3 (mod 4): tails Ga and Gb, M(c) - M(0) = chi(c)(M(1) - M(0))), each holding
exactly; in both, |M(c)| takes one value on all c != 0.  Conventions as in section_13_4_theorem_13_4_27_the_class_conditions_modulo_16.py:
c(S) = sum t - 2 sum_(k in S) t_k (mod p), sgn(S) = prod_(k in S) alpha_k (-1)^E(S), E(S) the cyclically adjacent pairs.

Pinned, all exact (integer arithmetic):
- the 15 multisets are the images u.{1, 1, 1, 4, 8, 15} for u in (Z/31)^x (as multisets of classes);
- for {1, 1, 1, 4, 8, 15}: K(0) = 2; K(r) = 3 exactly on the 16 residues W + 1 and W - 1, W = {3, 4, 11, 12, 19, 20, 27, 28}
  the values of +-4 +-8 +-15; K(r) = 1 on the other 14 residues;
- the lemma of the three places: for every arrangement of {1, 1, 1, 4, 8, 15} on the six places (120) and every sign datum
  (64), some residue of W + 1 has |M| = 3 while |M(1)| = 1, so neither pattern holds; and for each of the 20 sets P of places
  carrying 4, 8 and 15, the map x -> (number of neighbours of j in x, mod 2) for j off P hits d or d + (1, 1, 1) for every d;
- on all 15 multisets, all their arrangements (120 each, 1,800 in all) and all 64 sign data (115,200 pairs), no pair
  satisfies the class conditions modulo 16, nor exactly.  (The first draft of this docstring said 691,200 pairs, counting
  720 arrangements per multiset; each multiset repeats one class three times, and a dry run of a copy gave 115,200.)
"""
import itertools
import numpy as np
from sympy import jacobi_symbol

p = 31
ok = True
SUBS = np.array(list(itertools.product([0, 1], repeat=6)), dtype=np.int64)
EDGE = np.array([sum(int(x[k]) * int(x[(k + 1) % 6]) for k in range(6)) for x in SUBS])
ALPHAS = np.array(list(itertools.product([1, -1], repeat=6)), dtype=np.int64)
BITS = (ALPHAS < 0).astype(np.int64)
SG = 1 - 2 * ((BITS @ SUBS.T + EDGE[None, :]) % 2)
TAIL = {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}
TA = [TAIL[(int(a[0] * a[2] * a[4]), int(a[1] * a[3] * a[5]))] for a in ALPHAS]
rat_tail = np.array([g in ('I', 'Gc') for g in TA])
leg_tail = np.array([g in ('Ga', 'Gb') for g in TA])
chi = np.array([0] + [int(jacobi_symbol(c, p)) for c in range(1, p)])
cls = lambda t: min(t % p, p - t % p)

base = (1, 1, 1, 4, 8, 15)
orbit = {tuple(sorted(cls(u * t) for t in base)) for u in range(1, p)}
pred = set()
for r0 in (1, 3, 5):
    for a in range(5):
        tup = [cls(pow(2, a, p) * r0)] * 3 + [cls(pow(2, b, p) * r0) for b in range(5) if b not in (a, (a + 1) % 5)]
        pred.add(tuple(sorted(tup)))
good = orbit == pred and len(orbit) == 15
ok &= good
print('the 15 parity multisets are the images u.{1,1,1,4,8,15}, u in (Z/31)^x:', good)

SIG = 1 - 2 * SUBS
K = np.bincount((SIG @ np.array(base)) % p, minlength=p)
W = sorted({(s4 * 4 + s8 * 8 + s15 * 15) % p for s4 in (1, -1) for s8 in (1, -1) for s15 in (1, -1)})
Wp = {(w + 1) % p for w in W}; Wm = {(w - 1) % p for w in W}
good = (K[0] == 2 and W == [3, 4, 11, 12, 19, 20, 27, 28] and all(K[r] == 3 for r in Wp | Wm)
        and all(K[r] == 1 for r in range(1, p) if r not in Wp | Wm) and len(Wp | Wm) == 16)
ok &= good
print('K(0) = 2, K = 3 on W + 1 and W - 1 (16 residues), K = 1 on the other 14:', good, '; W =', W)


def class_sums(t):
    t = np.array(t, dtype=np.int64)
    c = (int(t.sum()) - 2 * (SUBS @ t)) % p
    oh = np.zeros((64, p), dtype=np.int64)
    oh[np.arange(64), c] = 1
    return SG @ oh                                                                          # 64 sign data x p


def conditions(M, mod=None):
    D = M[:, 1:] - M[:, [1]]
    L = (M[:, 1:] - M[:, [0]]) - chi[None, 1:] * (M[:, [1]] - M[:, [0]])
    if mod is None:
        r, l = np.all(D == 0, axis=1), np.all(L == 0, axis=1)
    else:
        r, l = np.all(D % mod == 0, axis=1), np.all(L % mod == 0, axis=1)
    return (r & rat_tail) | (l & leg_tail)


# the lemma of the three places, on every arrangement of the base multiset
arrs = sorted(set(itertools.permutations(base)))
lemma = True
for t in arrs:
    M = class_sums(t)
    big = np.array([max(abs(int(M[a, r])) for r in Wp) for a in range(64)])
    lemma &= bool(np.all(big == 3) and np.all(np.abs(M[:, 1]) == 1))
ok &= lemma and len(arrs) == 120
print('every arrangement (%d) and sign datum: |M| = 3 on some residue of W + 1 and |M(1)| = 1:' % len(arrs), lemma)

# the adjacency map, for each set of places carrying 4, 8, 15
adj_ok = True
for P in itertools.combinations(range(6), 3):
    Q = [j for j in range(6) if j not in P]
    image = set()
    for xs in itertools.product([0, 1], repeat=3):
        xmap = dict(zip(P, xs))
        image.add(tuple(sum(xmap.get(nb, 0) for nb in ((j - 1) % 6, (j + 1) % 6)) % 2 for j in Q))
    adj_ok &= all((d in image) or (tuple(1 - v for v in d) in image) for d in itertools.product([0, 1], repeat=3))
ok &= adj_ok
print('for all 20 sets of places, the adjacency map hits d or d + (1,1,1) for every d:', adj_ok)

# all 15 multisets, all arrangements, all sign data
pairs = 0; hit16 = 0; hitex = 0
for ms in sorted(orbit):
    for t in sorted(set(itertools.permutations(ms))):
        M = class_sums(t)
        hit16 += int(conditions(M, 16).sum()); hitex += int(conditions(M).sum())
        pairs += 64
good = hit16 == 0 and hitex == 0
ok &= good
print('pairs examined:', pairs, '; satisfying the class conditions modulo 16:', hit16, '; exactly:', hitex)
print('ALL HOLD:', ok)
