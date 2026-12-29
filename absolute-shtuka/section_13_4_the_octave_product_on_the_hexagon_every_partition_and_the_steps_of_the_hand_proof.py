"""27 December 2026. Statement (a), checked independently of the other programs, with each step
of the hand proof checked beside it. Places 0..5 around a hexagon, k adjacent to k+1 (mod 6). For a sign datum d
and a set J of places, sgn(J) = (-1)^E(J) * prod_{k in J} d_k, E(J) the hexagon edges inside J. For a partition
of the places into blocks, the free trace is F = sum_J sgn(J) * prod_B X_B^(|B minus J| - |B and J|), and the
octave product is O = prod_B prod_{binary digits j of |B|} (X_B^(2^j) + X_B^(-2^j)).
Checked, all in exact integer arithmetic:
 (1) over the 203 partitions and the 64 sign data, F = O or F = -O in exactly twelve cases, which are printed;
 (2) the sum of sgn(J) over all J is +16 or -16 on the sixteen sign data of tail I and 0 on the other 48;
 (3) the value O(1, ..., 1) = 2^(number of binary digits 1 of the block sizes), by block sizes;
 (4) the sum of sgn(J) over the subsets J of four consecutive places has modulus at most 4 for every sign datum;
 (5) the own polynomial of a block (the sum over J inside the block) equals the block's octave factor exactly
     when: size 1, d = +; size 2, an edge with opposite signs; size 3, one edge and one place apart, d = + at
     the place apart and exactly one - on the edge; sizes 4, 5, 6 are reported;
 (6) c(1,1) = (sum of d on R)(sum of d on R') - 2 * (sum of d_j d_l over the hexagon edges joining R and R');
 (7) on the twelve cases every one of the sixteen coefficients c(i, j) is 1."""
from itertools import product, combinations
from collections import Counter
EDGES = [(k, (k + 1) % 6) for k in range(6)]
SUBSETS = [tuple(k for k in range(6) if (m >> k) & 1) for m in range(64)]
def sgn(J, d):
    s = 1
    for k in J: s *= d[k]
    for a, b in EDGES:
        if a in J and b in J: s = -s
    return s
def free_trace(labels, d):
    blocks = sorted(set(labels)); P = {}
    for J in SUBSETS:
        key = tuple(sum(-1 if k in J else 1 for k in range(6) if labels[k] == b) for b in blocks)
        P[key] = P.get(key, 0) + sgn(J, d)
    return {k: v for k, v in P.items() if v}
def octave(labels):
    blocks = sorted(set(labels)); P = {tuple([0] * len(blocks)): 1}
    for i, b in enumerate(blocks):
        m = labels.count(b); j = 0
        while m:
            if m & 1:
                Q = {}
                for key, v in P.items():
                    for sg in (1, -1):
                        k2 = list(key); k2[i] += sg * (1 << j); k2 = tuple(k2); Q[k2] = Q.get(k2, 0) + v
                P = Q
            m >>= 1; j += 1
    return P
def partitions(n):
    def rec(prefix, mx):
        if len(prefix) == n: yield tuple(prefix); return
        for v in range(mx + 2): yield from rec(prefix + [v], max(mx, v))
    yield from rec([], -1)
def tail(d):
    o, e = d[0] * d[2] * d[4], d[1] * d[3] * d[5]   # places 1,3,5 and 2,4,6 of the paper
    return {(1, 1): "I", (-1, 1): "Ga", (1, -1): "Gb", (-1, -1): "Gc"}[(o, e)]
DATA = list(product((1, -1), repeat=6)); show = lambda d: "".join("+" if v > 0 else "-" for v in d)
# (1)
hits = []; tried = Counter(); nparts = 0; minus = 0
for lab in partitions(6):
    nparts += 1; O = octave(lab); NO = {k: -v for k, v in O.items()}
    sizes = tuple(sorted((lab.count(b) for b in set(lab)), reverse=True))
    for d in DATA:
        tried[sizes] += 1; F = free_trace(lab, d)
        if F == O: hits.append((sizes, lab, d))
        if F == NO: minus += 1
print("(1) partitions:", nparts, "| cases tried:", sum(tried.values()), "| F = O:", len(hits), "| F = -O:", minus)
for sizes, lab, d in hits:
    print("    blocks %s on places 1..6 = %s  sign datum %s  tail %s" % (sizes, "".join(str(v + 1) for v in lab), show(d), tail(d)))
print("    block sizes of the hits:", sorted(set(h[0] for h in hits)), "| by block sizes tried:", dict(sorted(tried.items(), reverse=True)))
# (2)
sums = Counter((tail(d), sum(sgn(J, d) for J in SUBSETS)) for d in DATA)
print("(2) sum of sgn(J) over the 64 sets, by tail:", dict(sorted(sums.items())))
# (3)
print("(3) O(1,...,1) by block sizes:", {s: 2 ** sum(bin(m).count("1") for m in s) for s in sorted(tried, reverse=True)})
# (4)
def sub_sum(places, d): return sum(sgn(J, d) for J in SUBSETS if all(k in places for k in J))
for name, places in (("four consecutive places", (0, 1, 2, 3)), ("one place and three consecutive", (0, 2, 3, 4)), ("two opposite edges", (0, 1, 3, 4))):
    vals = sorted(set(sub_sum(places, d) for d in DATA))
    print("(4) sum of sgn(J) over J inside %s: values %s" % (name, vals))
# (5)
def own(block, d):
    P = {}
    for r in range(len(block) + 1):
        for J in combinations(block, r):
            e = len(block) - 2 * r; P[e] = P.get(e, 0) + sgn(J, d)
    return {k: v for k, v in P.items() if v}
def factor(m):
    P = {0: 1}; j = 0
    while m:
        if m & 1:
            Q = {}
            for e, v in P.items():
                for sg in (1, -1): Q[e + sg * (1 << j)] = Q.get(e + sg * (1 << j), 0) + v
            P = Q
        m >>= 1; j += 1
    return P
def edges_in(block): return sum(1 for a, b in EDGES if a in block and b in block)
for m in range(1, 7):
    good = Counter(); n_ok = 0; bad_rule = 0
    for block in combinations(range(6), m):
        for dd in product((1, -1), repeat=m):
            d = [1] * 6
            for k, v in zip(block, dd): d[k] = v
            ok = own(block, d) == factor(m)
            if m == 1: rule = dd[0] == 1
            elif m == 2: rule = edges_in(block) == 1 and dd[0] * dd[1] == -1
            elif m == 3:
                iso = [k for k in block if (k + 1) % 6 not in block and (k - 1) % 6 not in block]
                rule = edges_in(block) == 1 and d[iso[0]] == 1 and sum(dd) == 1
            else: rule = False
            if ok != rule: bad_rule += 1
            if ok: n_ok += 1; good[edges_in(block)] += 1
    print("(5) blocks of size %d: own polynomial = octave factor in %d cases (by edges inside: %s); disagreements with the stated rule: %d" % (m, n_ok, dict(good), bad_rule))
# (6) and (7)
bad6 = 0
for R in combinations(range(6), 3):
    Rp = tuple(k for k in range(6) if k not in R)
    for d in DATA:
        c11 = sum(sgn((j, l), d) for j in R for l in Rp)
        cross = sum(d[a] * d[b] for a, b in EDGES if (a in R) != (b in R))
        if c11 != sum(d[k] for k in R) * sum(d[k] for k in Rp) - 2 * cross: bad6 += 1
print("(6) the formula for c(1,1): disagreements over the 20 sets R and 64 sign data:", bad6)
allone = all(set(free_trace(lab, d).values()) == {1} and len(free_trace(lab, d)) == 16 for _, lab, d in hits)
print("(7) on the twelve cases all sixteen coefficients are 1:", allone, "| all of tail I:", all(tail(d) == "I" for _, _, d in hits))
