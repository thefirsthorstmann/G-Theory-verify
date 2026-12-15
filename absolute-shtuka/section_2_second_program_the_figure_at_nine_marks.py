"""Checks Section 2.1 and Propositions 2.9 and 2.15 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program; it shares no code with the first programs.
- Proposition 2.9: the products of the points over the cosets of {1, 4, 7} at level 9 are the marks 3 and 6; at level 7
  every coset of every subgroup but {1} gives 1; the smallest levels with three distinct cyclotomic fields are 8 and 9.
- Section 2.1: on every one of the 60 lines, the stroke 9-3-6-9, the arcs from 9 down to 1, the line from 1 round to 1,
  then 1-9 uses each of the 18 segments once.
- Proposition 2.15: the crossing of 2-8 with 7-1 lies on the axis at 1/(2 cos 20 degrees) of the radius, to 40 digits,
  and 2 cos 20 degrees has minimal polynomial x^3 - 3x - 1 (exact, by sympy); the figure of 142857 has 15 crossings, 3 of
  the line with itself and 12 with the triangle; 16 of the 60 lines are mirror-symmetric drawings; in 142857's figure
  the mirror pairs 14 crossings into 7 twins and fixes the middle; no rotation carries 1-4-2 onto 8-5-7.
- An auxiliary count that the paper does not state: the first values 1, 2, 3, 5, 8 and 1, 2, 3, 4, 5 under two rules of
  sums.

Exit status 0 when every check holds. Runtime under one second.
"""
import itertools, math
from collections import Counter
import sympy as sp

OUT = []
def check(text, ok):
    OUT.append(bool(ok)); print(("OK    " if ok else "FAIL  ") + text, flush=True)

R = lambda k: 9 if k == 9 else 9 - k
def chords_of(L): return [(L[k], L[(k + 1) % len(L)]) for k in range(len(L))]
TRI = chords_of([3, 6, 9])
def cross(c, d):
    a0, a1 = sorted(c); b0, b1 = sorted(d)
    if len({a0, a1, b0, b1}) < 4: return False
    return (a0 < b0 < a1) != (a0 < b1 < a1)
def crossings(ch):
    return [(i, j) for i, j in itertools.combinations(range(len(ch)), 2) if cross(ch[i], ch[j])]
units9 = [1, 2, 4, 5, 7, 8]
lines = {}
for p in itertools.permutations(units9[1:]):
    L = [1] + list(p); lines.setdefault(frozenset(frozenset(c) for c in chords_of(L)), L)

# ---------------------------------------------------------------- Proposition 2.9
z9, z7 = sp.exp(2 * sp.pi * sp.I / 9), sp.exp(2 * sp.pi * sp.I / 7)
mark = lambda e, n: sum(e) % n
check("Proposition 2.9: the products over {1, 4, 7} and {2, 5, 8} are the ninth roots at the marks 3 and 6",
      mark((1, 4, 7), 9) == 3 and mark((2, 5, 8), 9) == 6 and sp.simplify(z9 ** 12 - z9 ** 3) == 0)
U7 = [1, 2, 3, 4, 5, 6]
subgroups = [H for k in range(1, 7) for H in itertools.combinations(U7, k) if all((a * b) % 7 in H for a in H for b in H)]
cos_ok = all(sum(c) % 7 == 0 for H in subgroups if H != (1,) for c in {tuple(sorted((g * h) % 7 for h in H)) for g in U7})
check("Proposition 2.9: at level 7 the subgroups are {1}, {1, 6}, {1, 2, 4} and all six, and every coset of each but {1} has product 1",
      len(subgroups) == 4 and cos_ok)
def distinct_fields(n):  # Q(zeta_d), d | n, with Q(zeta_d) = Q(zeta_2d) for odd d
    return len({d if d % 2 == 0 or d == 1 else 2 * d for d in range(1, n + 1) if n % d == 0} - {2} | {1})
three = [n for n in range(1, 40) if distinct_fields(n) >= 3]
check("Proposition 2.9: the smallest levels with three distinct cyclotomic fields are 8 and 9", three[:2] == [8, 9])

# ---------------------------------------------------------------- Section 2.1
def seg(a, b): return frozenset((a, b))
ARCS = [seg(k, k % 9 + 1) for k in range(1, 10)]
ok508 = True
for L in lines.values():
    segs = [("t", seg(*c)) for c in TRI] + [("a", s) for s in ARCS] + [("l", seg(*c)) for c in chords_of(L)]
    i = L.index(1); line = L[i:] + L[:i]
    walk = [("t", seg(9, 3)), ("t", seg(3, 6)), ("t", seg(6, 9))]
    walk += [("a", seg(k, k - 1)) for k in range(9, 1, -1)]
    walk += [("l", seg(line[k], line[(k + 1) % 6])) for k in range(6)]
    walk += [("a", seg(1, 9))]
    ok508 &= Counter(walk) == Counter(segs) and len(walk) == 18
check("Section 2.1: on every one of the 60 lines the stroke 9-3-6-9, 9 down to 1, the line from 1 round to 1, then 1-9 uses each of the 18 segments once",
      ok508 and len(lines) == 60)

# ---------------------------------------------------------------- Proposition 2.15
th = lambda k: sp.pi / 2 - 2 * sp.pi * k / 9
P = {k: (sp.cos(th(k)), sp.sin(th(k))) for k in range(1, 10)}
def y_on_axis(a, b):
    (x1, y1), (x2, y2) = P[a], P[b]
    return y1 + (0 - x1) * (y2 - y1) / (x2 - x1)
y = y_on_axis(2, 8)
x = sp.Symbol("x")
check("Proposition 2.15: 2-8 and 7-1 meet on the axis at 1/(2 cos 20 degrees) of the radius (to 40 digits), and 2 cos 20 degrees has minimal polynomial x^3 - 3x - 1",
      abs(sp.N(y - 1 / (2 * sp.cos(sp.pi / 9)), 45)) < sp.Float(10) ** -40 and abs(sp.N(y_on_axis(7, 1) - y, 45)) < sp.Float(10) ** -40
      and sp.expand(sp.minimal_polynomial(2 * sp.cos(sp.pi / 9), x) - (x ** 3 - 3 * x - 1)) == 0)
fig = chords_of([1, 4, 2, 8, 5, 7]) + TRI
X = crossings(fig)
self_x = sum(1 for i, j in X if i < 6 and j < 6)
check("Proposition 2.15: 142857's figure has 15 crossings, 3 of the line with itself and 12 with the triangle", len(X) == 15 and self_x == 3)

# ---------------------------------------------------------------- Proposition 2.15
def mirror_chord(c): return frozenset(R(k) for k in c)
sym, dist, twins7 = [], {}, []
for key, L in lines.items():
    if frozenset(mirror_chord(c) for c in key) != key: continue
    ch = chords_of(L) + TRI; Xs = crossings(ch); sym.append(L)
    fixed = sum(1 for i, j in Xs if mirror_chord(ch[i]) == frozenset(ch[j]))
    k = sum(1 for i, j in Xs if i < 6 and j < 6 and mirror_chord(ch[i]) == frozenset(ch[j]))
    dist[k] = dist.get(k, 0) + 1
    cset = {frozenset((frozenset(ch[i]), frozenset(ch[j]))) for i, j in Xs}
    tw = sum(1 for c in cset if frozenset(mirror_chord(e) for e in c) != c) // 2
    if tw == 7: twins7.append("".join(map(str, L)))
check("Proposition 2.15: 16 of the 60 lines are mirror-symmetric drawings, with 0, 1, 2 and 3 crossings of a line chord with its own mirror image for 3, 9, 3 and 1 lines",
      len(sym) == 16 and dist == {0: 3, 1: 9, 2: 3, 3: 1})
ch = fig; Xs = crossings(ch)
cset = {frozenset((frozenset(ch[i]), frozenset(ch[j]))) for i, j in Xs}
tw = sum(1 for c in cset if frozenset(mirror_chord(e) for e in c) != c) // 2
fx = [c for c in cset if frozenset(mirror_chord(e) for e in c) == c]
check("Proposition 2.15: in 142857's figure the mirror pairs 14 crossings into 7 twins and fixes one, the crossing of 2-8 with 7-1",
      tw == 7 and len(fx) == 1 and fx[0] == frozenset((frozenset((2, 8)), frozenset((7, 1)))))
print(f"      lines with 7 twin pairs among the 16: {twins7}")
check("Proposition 2.15: 5 of the 16 mirror-symmetric lines have 7 twin pairs", len(twins7) == 5)
rot = [t for t in range(9) for tgt in ((8, 5, 7), (7, 5, 8)) if all(((a + t - 1) % 9) + 1 == b for a, b in zip((1, 4, 2), tgt))]
check("Proposition 2.15: no rotation of the nine marks carries the path 1-4-2 onto 8-5-7 in either direction", not rot)

# ---------------------------------------------------------------- an auxiliary count
v = [1, 2]
while len(v) < 5: v.append(v[-1] + v[-2])
w = [1, 2]
while len(w) < 5: w.append(min(a + b for a in w for b in w if a + b not in w))
check("auxiliary, not a statement of the paper: the sum of the two latest gives 1, 2, 3, 5, 8 (first four 11, 11 mod 9 = 2, fifth 8 = 2^3); the least new sum gives 1, 2, 3, 4, 5",
      v == [1, 2, 3, 5, 8] and sum(v[:4]) == 11 and 11 % 9 == 2 and v[4] == 2 ** 3 and w == [1, 2, 3, 4, 5])

print(f"\n{sum(OUT)} of {len(OUT)} checks hold")
raise SystemExit(0 if all(OUT) else 1)
