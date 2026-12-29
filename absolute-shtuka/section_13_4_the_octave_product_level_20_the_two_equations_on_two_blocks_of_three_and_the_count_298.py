"""28 December 2026 (UTC). The steps of Proposition 13.4.43h (iii), checked exactly: level 20 (n = 5), the
class 1 on a set R of three places and the class 2 on its complement R', for all 20 sets R and all 64 sign data.
 (1) the monomial X^(3-2i) Y^(3-2j) falls on the residue -1 - 2(i + 2j) modulo 5, and for prod(delta) = +1
     A(1) = A(4) = 1 + q + sigma2, A(2) = A(3) = rho1 + rho3 + m, A(0) = 2(rho2 + sigma1), with
     rho_i = c(i,0), sigma_j = c(0,j), m = c(1,1), q = c(2,1);
 (2) the pair closes (decided exactly by the automorphisms of the fifth roots of unity) exactly when
     prod(delta) = +1 and either 1 + q + sigma2 = rho1 + rho3 + m, or the tail is Gc, rho2 + sigma1 = 0 and
     1 + q + sigma2 + rho1 + rho3 + m = 0;
 (3) the numbers of solutions for each arrangement of R, by tail and by whether F is rational;
 (4) with the 18 pairs of one class on six places (13.4.43h (ii)) the totals at level 20 by tail and branch."""
from itertools import product, combinations
from collections import Counter
import numpy as np
EDGES = [(k, (k + 1) % 6) for k in range(6)]
SUB = [tuple(k for k in range(6) if (m >> k) & 1) for m in range(64)]
DATA = list(product((1, -1), repeat=6))
def sgn(J, d):
    s = 1
    for k in J: s *= d[k]
    for a, b in EDGES:
        if a in J and b in J: s = -s
    return s
def tail(d): return {(1, 1): "I", (-1, 1): "Ga", (1, -1): "Gb", (-1, -1): "Gc"}[(d[0] * d[2] * d[4], d[1] * d[3] * d[5])]
RED = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [-1, -1, -1, -1]], dtype=np.int64)
def closes(A):
    x = np.array(A) @ RED
    for u in (2, 3, 4):
        xu = np.array([A[(pow(u, -1, 5) * r) % 5] for r in range(5)]) @ RED
        if not ((xu == x).all() or (xu == -x).all()): return False
    return True
def rational(A): return not (np.array(A) @ RED)[1:].any()
ok = True; per = {}; total = Counter()
for R in combinations(range(6), 3):
    Rp = tuple(k for k in range(6) if k not in R); t = [1 if k in R else 2 for k in range(6)]
    e = sum(1 for a, b in EDGES if a in R and b in R)
    name = {0: "odd or even places", 1: "edge and one apart", 2: "three consecutive"}[e]; found = Counter()
    for d in DATA:
        pi = int(np.prod(d)); c = {}; A = [0] * 5
        for J in SUB:
            i = sum(1 for k in J if k in R); j = sum(1 for k in J if k in Rp); s = sgn(J, d)
            c[(i, j)] = c.get((i, j), 0) + s
            r = sum(-t[k] if k in J else t[k] for k in range(6)) % 5
            ok &= r == (-1 - 2 * (i + 2 * j)) % 5; A[r] += s
        r1, r2, r3, s1, s2, m, q = c[(1, 0)], c[(2, 0)], c[(3, 0)], c[(0, 1)], c[(0, 2)], c[(1, 1)], c[(2, 1)]
        if pi == 1: ok &= A == [2 * (r2 + s1), 1 + q + s2, r1 + r3 + m, r1 + r3 + m, 1 + q + s2]
        rat = pi == 1 and 1 + q + s2 == r1 + r3 + m
        cha = pi == 1 and tail(d) == "Gc" and r2 + s1 == 0 and 1 + q + s2 + r1 + r3 + m == 0
        ok &= (rat or cha) == closes(A)
        if rat or cha:
            ok &= rational(A) == rat
            found[(tail(d), "rational" if rat else "not rational")] += 1
    per.setdefault(name, []).append(tuple(sorted(found.items()))); total.update(found)
for name, lst in per.items():
    print("R = %s: %d placements; closing sign data per placement by (tail, F): %s" % (name, len(lst), dict(Counter(lst))))
print("pairs on {1,1,1,2,2,2}:", sum(total.values()), dict(sorted(total.items())))
one = Counter()
for d in DATA:                                # one class on six places, the two multisets {1^6} and {2^6}
    for cl in (1, 2):
        A = [0] * 5
        for J in SUB: A[(cl * (6 - 2 * len(J))) % 5] += sgn(J, d)
        if closes(A): one[(tail(d), "rational" if rational(A) else "not rational")] += 1
print("pairs on {1,1,1,1,1,1} and {2,2,2,2,2,2}:", sum(one.values()), dict(sorted(one.items())))
both = total + one
print("level 20 in all:", sum(both.values()), dict(sorted(both.items())))
print("every identity and every equivalence holds on all 20 x 64 pairs:", ok)
