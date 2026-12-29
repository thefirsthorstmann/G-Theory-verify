"""An independent check: every numeral is built explicitly (itertools.product), no pruning by the recurrence.
A finite systems, every subset of 1..M incl. the empty one; B windows of infinite systems; C bound varying by place;
D signed numerals, interval filled as a set / each value once; E 2,3,9,...; F side cases.

Statement of the paper: Definition 14.4a, Theorem 14.4b and Remark 14.4d, by a second program.
"""
from itertools import product, combinations
from collections import Counter
def subsets(M, kmax=None):
    for k in range(0, (kmax or M) + 1):
        for c in combinations(range(1, M + 1), k): yield c
def values(W, digits):   # digits: one range per place
    return Counter(sum(c * w for c, w in zip(cs, W)) for cs in product(*digits))
def a_finite(W, ds):
    v = values(W, [range(d + 1) for d in ds]); top = sum(d * w for d, w in zip(ds, W))
    return all(v[n] == 1 for n in range(1, top + 1))
def b(W, ds):
    return bool(W) and all(W[j] == 1 + sum(d * w for d, w in zip(ds[:j], W[:j])) for j in range(len(W)))
for d, M, k in ((1, 12, 12), (2, 14, 6), (3, 17, 4)):
    tot = 0; bad = []; good = []
    for W in subsets(M, k):
        tot += 1; x, y = a_finite(W, [d] * len(W)), b(W, [d] * len(W))
        if x != y: bad.append(W)
        if y: good.append(W)
    print("A d=%d: %d subsets of 1..%d (size<=%d); (a) in range != (b):" % (d, tot, M, k), bad, "| both:", good)
print("A' (a) read with every positive whole number, for finite W=(1,2): writes 4?", values((1, 2), [range(2)] * 2)[4] == 1, "while (b):", b((1, 2), [1, 1]))
for d, M in ((1, 14), (2, 12), (3, 10)):
    ok = []
    for W in subsets(M):
        cnt = Counter({0: 1})
        for w in W:
            new = Counter()
            for s, m in cnt.items():
                for c in range(d + 1):
                    if s + c * w <= M: new[s + c * w] += m
            cnt = new
        if all(cnt[n] == 1 for n in range(1, M + 1)): ok.append(W)
    print("B d=%d: windows W cut to 1..%d writing each of 1..%d once:" % (d, M, M), ok)
tot = 0; bad = []; good = 0
for W in subsets(13, 4):
    for ds in product((1, 2, 3), repeat=len(W)):
        tot += 1; x, y = a_finite(W, ds), b(W, ds)
        if x != y and W: bad.append((W, ds))
        if y:
            good += 1; p = 1
            for w, d in zip(W, ds):
                assert w == p; p *= d + 1
print("C varying bounds: %d pairs, disagreements %s, %d satisfy both, all with w_j = product of (d_i + 1), i < j" % (tot, bad, good))
once = []; filled = []
for W in subsets(10, 5):
    if not W: continue
    pre = [values(W[:j], [(-1, 0, 1)] * j) for j in range(1, len(W) + 1)]
    if all(len(v) == 2 * sum(W[:j + 1]) + 1 for j, v in enumerate(pre)):
        filled.append(W)
        if max(pre[-1].values()) == 1: once.append(W)
print("D signed, every prefix fills -T..T as a set:", len(filled), "sets, e.g.", filled[:6], "| each value once:", once)
v = values((2, 3, 9, 27, 81, 243), [(-1, 0, 1)] * 6)
print("E 2,3,9,..,243 signed: -200..200 once each:", all(v[n] == 1 for n in range(-200, 201)), "| prefix (2,3) misses 4:", values((2, 3), [(-1, 0, 1)] * 2)[4] == 0)
print("F places 1,2,6 with bounds 1,2,3 count once:", a_finite((1, 2, 6), (1, 2, 3)), "- two is written by the place 2 once")
fib = [1, 2, 3, 5, 8, 13]
z = Counter(sum(c * w for c, w in zip(cs, fib)) for cs in product((0, 1), repeat=6) if not any(p and q for p, q in zip(cs, cs[1:])))
print("F Fibonacci places, presence or absence, no two neighbours: 0..20 once each:", all(z[n] == 1 for n in range(21)) and len(z) == 21)
