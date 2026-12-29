"""1. Section 2: the alternation (no closed switch) in place of U', on the polygon of the six marks: settings in one stroke
and the fewest crossings, beside the 10,600 settings and 10 crossings of the 59 other lines.
2. Row 10: on 6 to 11 marks, every triangle with every triangle disjoint from it that the maps keeping the first keep:
the drawings in one stroke under U' with 6 crossings, by the crossings of their chords and their switches."""
from collections import Counter
from itertools import product, combinations
from section_14_8_the_premises_left_out_with_the_polygon_admitted import Fig, X, T, SIX, AB, lines_through, poly, sw, maps_keeping
for name, L in (("polygon", [l for l in lines_through(SIX) if poly(l)]), ("other lines", [l for l in lines_through(SIX) if not poly(l)])):
    n, best = 0, Counter()
    for l in L:
        F, x = Fig(9, (T, l)), X((T, l))
        for w in product('OX', repeat=9):
            if F.curves(dict(zip(range(1, 10), w))) == 1: n += 1; best[x+w.count('X'), w.count('X'), l if x+w.count('X') < 11 else '-'] += 1
    m = min(best)[0]; print(name, "one stroke without a closed switch:", n, "| least", m, [(k[1], k[2], v) for k, v in best.items() if k[0] == m])
for n in range(6, 12):
    c = Counter()
    for v in combinations(range(1, n+1), 3):
        G = maps_keeping(n, v)
        for l in combinations([m for m in range(1, n+1) if m not in v], 3):
            if any({g[m] for m in l} != set(l) for g in G): continue
            F, x = Fig(n, (v, l)), X((v, l))
            for a, b in AB:
                if x+3*((a == 'X')+(b == 'X')) == 6 and F.curves(sw((v, a), (l, b))) == 1: c[x, a+b] += 1
    print("marks", n, "two triangles, one stroke, 6 crossings, by (chord crossings, switches):", dict(c))
