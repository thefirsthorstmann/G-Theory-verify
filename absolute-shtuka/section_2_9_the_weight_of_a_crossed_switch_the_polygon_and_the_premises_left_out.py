"""Checks of the weight of a crossed switch, of the polygon and of the premises left out, written from Definitions 2.1 and 2.2 of version 8 on an engine of its own (no
other program is imported). Exact arithmetic throughout.
 1. the two totals 3 + 12 and 1 + 8 + 9w, and the exact weights w at which the line 1-4-2-8-5-7 with every switch
    open and its two turns are alone least among the drawings in one stroke under U'
 2. the polygon of the six marks: curves under the nine settings, and the stroke from the arc 9-1, every switch crossed
 3. what P5 leaves without the scalar, without the vector, with the turns alone, and with the start named beforehand
 4. the scalar as two triangles in place of one closed line"""
from itertools import permutations, combinations, product
from fractions import Fraction as Q

def chords(line): return [(line[i], line[(i+1) % len(line)]) for i in range(len(line))]
def lines_through(marks):
    a, rest = min(marks), sorted(set(marks)-{min(marks)})
    return [(a,)+p for p in permutations(rest) if p[0] < p[-1]]
def crossed(c, d):
    if set(c) & set(d): return 0
    lo, hi = sorted(c); return int((lo < d[0] < hi) != (lo < d[1] < hi))
def count(ls):
    ch = [c for l in ls for c in chords(l)]; return sum(crossed(c, d) for c, d in combinations(ch, 2))
def polygon(l): return count((l,)) == 0

def strokes(n, ls, sw):
    """list of curves, each a list of (segment, mark reached); a segment is ('arc', i) from i to i+1, or ('ch', a, b)"""
    at = {m: [] for m in range(1, n+1)}                    # (segment, far end, steps forward to the far end)
    for l in ls:
        for a, b in chords(l):
            s = ('ch', a, b); at[a].append(((b-a) % n, s)); at[b].append(((a-b) % n, s))
    mate = {}
    for m in at:
        fa, ba = ('arc', m), ('arc', (m-2) % n+1)
        if not at[m]: pairs = [(fa, ba)]
        else:
            near, far = [s for _, s in sorted(at[m])]
            pairs = {'C': [(fa, ba), (near, far)], 'O': [(fa, near), (far, ba)], 'X': [(fa, far), (near, ba)]}[sw[m]]
        for p, q in pairs: mate[m, p] = q; mate[m, q] = p
    def other(s, m):
        a, b = (s[1], s[1] % n+1) if s[0] == 'arc' else s[1:]
        return b if m == a else a
    segs = [('arc', i) for i in range(1, n+1)]+[('ch', a, b) for l in ls for a, b in chords(l)]
    seen, out = set(), []
    for s in [('arc', n)]+segs:
        if s in seen: continue
        m, cur = s[1] % n+1 if s[0] == 'arc' else s[2], []
        while s not in seen:
            seen.add(s); cur.append((s, m)); s = mate[m, s]; m = other(s, m)
        out.append(cur)
    return out

T, SIX = (3, 6, 9), (1, 2, 4, 5, 7, 8)
def setting(*parts): return {m: s for marks, s in parts for m in marks}
print("1. chord crossings: line with itself, line with triangle")
for l in ((1, 4, 2, 8, 5, 7), (1, 2, 4, 8, 7, 5)):
    print("  ", l, count((l,)), count((T, l))-count((l,)), "sum", count((T, l)))
one = [(count((T, l)), 3*(a == 'X')+6*(b == 'X'), a+b, l) for l in lines_through(SIX) for a in 'OCX' for b in 'OCX'
       if len(strokes(9, (T, l), setting((T, a), (l, b)))) == 1]
print("   drawings in one stroke under U':", len(one), " settings", {s: sum(o[2] == s for o in one) for s in ('OO', 'OX', 'XO', 'XX')})
A = [o for o in one if o[0] == 15 and o[1] == 0]; rivals = [o for o in one if o not in A]
print("   A open:", [o[3] for o in A])
print("   rivals with no crossed switch: chords", sorted({x for x, k, *_ in rivals if k == 0}))
print("   for each number k of crossed switches, the chord crossings of the rivals and the weight above which all exceed 15:")
for k in (3, 6, 9):
    xs = sorted({x for x, j, *_ in rivals if j == k}); print("     k =", k, xs, max(Q(15-min(xs), k), Q(0)))
t = max(Q(15-x, k) for x, k, *_ in rivals if k)
print("   A is alone least exactly for w >", t, "; tied there:", [(s, l, x) for x, k, s, l in rivals if k and Q(15-x, k) == t])
for w in (Q(0), Q(1, 2), Q(2, 3), Q(67, 100), Q(1), Q(5)):
    m = min(x+w*k for x, k, *_ in one); print("     w =", w, "least", m, sorted({(l, s) for x, k, s, l in one if x+w*k == m}))
print("2. the polygon: curves under (vector, scalar)", {a+b: len(strokes(9, (T, SIX), setting((T, a), (SIX, b)))) for a in 'OCX' for b in 'OCX'})
c = strokes(9, (T, SIX), setting((T, 'X'), (SIX, 'X')))
for x in c: print("   stroke of", len(x), "segments, marks reached", [m for _, m in x])
print("   arcs not in the first:", [s for s in (('arc', i) for i in range(1, 10)) if s not in [y for y, _ in c[0]]])

print("3. without the scalar:", {a: (len(strokes(9, (T,), setting((T, a)))), 3*(a == 'X')) for a in 'OCX'}, "(curves, crossings)")
r = [(count((l,))+6*(a == 'X'), l, a) for l in lines_through(SIX) if not polygon(l) for a in 'OCX' if len(strokes(9, (l,), setting((SIX, a)))) == 1]
print("   without the vector, on nine marks, one line through the six: least", min(r)[0], [z[1:] for z in sorted(r) if z[0] == min(r)[0]])
def group(turns, mirrors):
    return [{m: (m+k-1) % 9+1 for m in range(1, 10)} for k in turns]+[{m: (k-m-1) % 9+1 for m in range(1, 10)} for k in mirrors]
def orbits(S, G):
    S, o = set(S), []
    while S: x = {g[min(S)] for g in G}; o.append(tuple(sorted(x))); S -= x
    return o
def left(G, name, polygons):
    kept = [s for k in range(1, 7) for s in combinations(SIX, k) if all({g[m] for m in s} == set(s) for g in G)]
    best = []
    for s in kept:
        if len(s) < 3: continue
        classes = orbits(T, G)+orbits(s, G)
        for l in lines_through(s):
            if polygon(l) and not polygons: continue
            for sw in product('OCX', repeat=len(classes)):
                w = setting(*zip(classes, sw))
                if len(strokes(9, (T, l), w)) == 1: best.append((count((T, l))+sum(v == 'X' for v in w.values()), l, ''.join(sw)))
    m = min(best)[0]
    print("  ", name, "| polygons admitted" if polygons else "| polygons excluded", "| sets kept", kept, "| least", m, [z[1:] for z in sorted(best) if z[0] == m])
six, three, two = group((0, 3, 6), (0, 3, 6)), group((0, 3, 6), ()), group((0,), (0,))
for G, name in ((six, "six maps"), (three, "the turns alone"), (two, "the two maps that keep the start 9")):
    for p in (False, True): left(G, name, p)
print("4. the scalar as two triangles, in one stroke under U':")
r = []
for x in combinations(SIX[1:], 2):
    p = (1,)+x; q = tuple(m for m in SIX if m not in p)
    r += [(count((T, p, q))+3*(a == 'X')+6*(b == 'X'), p, q, a+b) for a in 'OCX' for b in 'OCX' if len(strokes(9, (T, p, q), setting((T, a), (SIX, b)))) == 1]
print("   least", min(r)[0], [z[1:] for z in sorted(r) if z[0] == min(r)[0]], "of", len(r))
