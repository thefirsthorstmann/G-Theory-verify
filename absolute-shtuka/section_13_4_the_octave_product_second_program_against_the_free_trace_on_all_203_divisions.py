"""Independent of the code of the first program. For every set partition of the six
hexagon places and every sign datum delta, build the free trace
  F_free = sum_J sgn(J) prod_B X_B^(|B\\J| - |B&J|),  sgn(J) = (-1)^E(J) prod_{k in J} delta_k,
E(J) = number of hexagon edges {k,k+1} inside J, and compare it with the octave product
  O = prod_B prod_{j: bit j of |B|} (X_B^(2^j) + X_B^(-2^j)).
Also checks the sum rule, Lemma 13.4.43c's three cases and the four-consecutive-places sum."""
from itertools import product, combinations
from collections import Counter

PL = range(6)
EDGES = [(k, (k + 1) % 6) for k in PL]

def partitions(s):
    s = list(s)
    if not s:
        yield []
        return
    first, rest = s[0], s[1:]
    for p in partitions(rest):
        yield [[first]] + p
        for i in range(len(p)):
            yield p[:i] + [[first] + p[i]] + p[i + 1:]

def E(J):
    return sum(1 for a, b in EDGES if a in J and b in J)

def sgn(J, d):
    v = (-1) ** E(J)
    for k in J:
        v *= d[k]
    return v

SUBSETS = [frozenset(c) for r in range(7) for c in combinations(PL, r)]

def free_trace(blocks, d):
    out = Counter()
    for J in SUBSETS:
        key = tuple(len(B) - 2 * len(J & set(B)) for B in blocks)
        out[key] += sgn(J, d)
    return {k: v for k, v in out.items() if v}

def octave(blocks):
    poly = {(): 1}
    for B in blocks:
        m = len(B)
        fac = {0: 1}
        j = 0
        while (1 << j) <= m:
            if m >> j & 1:
                nf = Counter()
                for e, c in fac.items():
                    nf[e + (1 << j)] += c
                    nf[e - (1 << j)] += c
                fac = dict(nf)
            j += 1
        new = Counter()
        for k, c in poly.items():
            for e, c2 in fac.items():
                new[k + (e,)] += c * c2
        poly = {k: v for k, v in new.items() if v}
    return poly

def tail(d):
    a, b = d[0] * d[2] * d[4], d[1] * d[3] * d[5]
    return {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}[(a, b)]

parts = list(partitions(PL))
print('divisions:', len(parts))
DS = list(product((1, -1), repeat=6))
plus, minus = [], []
for blocks in parts:
    O = octave(blocks)
    negO = {k: -v for k, v in O.items()}
    for d in DS:
        F = free_trace(blocks, d)
        if F == O:
            plus.append((sorted(sorted(b) for b in blocks), d, tail(d)))
        if F == negO:
            minus.append((blocks, d))
print('cases:', len(parts) * 64, ' F_free = +O:', len(plus), ' F_free = -O:', len(minus))
for p in plus:
    print('   ', [[k + 1 for k in b] for b in p[0]], ''.join('+' if x > 0 else '-' for x in p[1]), p[2])

# sum rule
sr = Counter()
for d in DS:
    sr[(tail(d), sum(sgn(J, d) for J in SUBSETS))] += 1
print('sum rule (tail, sum sgn): number of delta:', dict(sorted(sr.items())))

# Lemma 13.4.43c own polynomials
def own(B, d):
    c = Counter()
    for r in range(len(B) + 1):
        for J in combinations(B, r):
            c[len(B) - 2 * r] += sgn(set(J), d)
    return {k: v for k, v in c.items() if v}
bad = 0
for m in (1, 2, 3):
    target = octave([list(range(m))])
    target = {k[0]: v for k, v in target.items()}
    for B in combinations(PL, m):
        for d in DS:
            ok = own(B, d) == target
            if m == 1:
                pred = d[B[0]] == 1
            elif m == 2:
                pred = E(set(B)) == 1 and d[B[0]] == -d[B[1]]
            else:
                pred = False
                if E(set(B)) == 1:
                    e = [k for k in B if any((k, l) in EDGES or (l, k) in EDGES for l in B if l != k)]
                    b = [k for k in B if k not in e][0]
                    pred = d[b] == 1 and sorted(d[k] for k in e) == [-1, 1]
            bad += ok != pred
print('Lemma 13.4.43c, cases where the stated condition and the identity disagree:', bad)

# four consecutive places
vals = Counter()
for a in PL:
    Q = [(a + i) % 6 for i in range(4)]
    for d in DS:
        vals[sum(sgn(set(J), d) for r in range(5) for J in combinations(Q, r))] += 1
print('sum over the subsets of four consecutive places, values:', dict(sorted(vals.items())))
