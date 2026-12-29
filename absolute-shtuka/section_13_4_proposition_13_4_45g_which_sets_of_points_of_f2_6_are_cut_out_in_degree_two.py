"""28 December 2026. A check of the counting fact behind Proposition 13.4.45g's remark.

Statement, exact: in F2^6, a set X imposes independent conditions on the polynomials of degree at most 2 exactly when no
nonzero word of the dual code has its support inside X. The code of the polynomials of degree at most 2 in six variables
(dimension 22, length 64) has a dual whose least weight is 8, and the dual has exactly 11,160 words of weight 8, which is
the number of affine subspaces of dimension 3 of F2^6 (1,395 linear subspaces, 8 cosets each); each such subspace is a
dual word, so the words of weight 8 are exactly those subspaces. Consequences: every set of at most 6 points is the set of
common zeros of the polynomials of degree at most 2 that vanish on it; a set of 7 points is so unless it is an affine
subspace of dimension 3 less one point.

Method: all 2^22 words of the code are enumerated in Gray order and their weights counted; the weight distribution of the
dual follows from the MacWilliams identity in exact integer arithmetic. Runs in under a minute."""
import itertools
from math import comb
pts = list(itertools.product((0, 1), repeat=6))
mons = [()] + [(i,) for i in range(6)] + [(i, j) for i in range(6) for j in range(i + 1, 6)]
rows = [sum((1 << k) for k, x in enumerate(pts) if all(x[i] for i in m)) for m in mons]
assert len(rows) == 22
A = [0] * 65
w = 0
A[0] += 1
for g in range(1, 1 << 22):
    w ^= rows[(g & -g).bit_length() - 1]
    A[bin(w).count("1")] += 1
print("weight distribution of the code of degree at most 2:", {i: a for i, a in enumerate(A) if a})
assert sum(A) == 1 << 22
def K(j, i, n=64): return sum((-1) ** s * comb(i, s) * comb(n - i, j - s) for s in range(0, j + 1))
Bd = []
for j in range(0, 9):
    num = sum(A[i] * K(j, i) for i in range(65))
    assert num % (1 << 22) == 0
    Bd.append(num // (1 << 22))
print("dual code, numbers of words of weight 0 to 8:", Bd)
flats = (63 * 31 * 15) // (7 * 3 * 1) * 8
print("affine subspaces of dimension 3 in F2^6:", flats)
ok = Bd[0] == 1 and all(b == 0 for b in Bd[1:8]) and Bd[8] == flats == 11160
print("least weight of the dual is 8 and its words of weight 8 number 11,160, the affine subspaces of dimension 3:", ok)
# each affine 3-subspace is a dual word: the sum of every monomial of degree <= 2 over it is 0 (checked on all 11,160)
def span3(a, b, c): return {tuple((ea * x ^ eb * y ^ ec * z) for x, y, z in zip(a, b, c)) for ea in (0, 1) for eb in (0, 1) for ec in (0, 1)}
subs = set()
nz = [p for p in pts if any(p)]
for a, b in itertools.combinations(nz, 2):
    for c in nz:
        s = span3(a, b, c)
        if len(s) == 8: subs.add(frozenset(s))
print("linear subspaces of dimension 3:", len(subs))
bad = 0
for s in subs:
    for o in pts:
        co = [tuple(x ^ y for x, y in zip(p, o)) for p in s]
        for m in mons:
            if sum(1 for x in co if all(x[i] for i in m)) % 2: bad += 1
print("pairs (coset, monomial) with an odd sum:", bad, "| ALL CHECKS PASSED:", ok and bad == 0 and len(subs) == 1395)
