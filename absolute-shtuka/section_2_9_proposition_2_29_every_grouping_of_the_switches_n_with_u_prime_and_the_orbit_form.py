"""Every grouping of the switches on nine marks, N with U′, a second engine on eight marks, and the orbit form of
U′ (24 December 2026; the weaker premise taken).

Builds on section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py (Theorem 2.27 with U′: one switch for the vector's marks and one for the scalar's), section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py
(Drawing, the engine of Definition 2.2), section_2_9_theorem_2_27_with_the_forks_taken_each_premise_needed.py (N read on the line's chords) and section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py (n_fast). section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py's engine is written
again here, since section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py runs on import. The marks are residues; the paper's 9 is 0, and on eight marks its 8 is 0.

A grouping is a partition of the marks into classes whose marks share one switch. U is the grouping with one class,
U′ the grouping {vector's marks, scalar's marks}, and the switch at each mark is free under the grouping into
single marks. A grouping is coarser than another when each of its classes is a union of the other's; a coarser
grouping admits fewer settings, so a grouping under which the premises leave one drawing has the same property for
every coarser grouping.

Checked (stated before the first run):
1. Every grouping of the nine marks (the 21,147 partitions), with S, V, C, P4, P5 (full count) and P6, the switches
   computed by section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py's Drawing, not by section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py's engine: the groupings under which the enneagram with every switch open
   is the only drawing with the fewest crossings; the finest such groupings; whether U′ is one of them; for each of
   the 34 splits of one class of U′ into two, the drawings with the fewest crossings; which of the finest
   groupings the mirror keeps, and which the six maps of the circle that keep the triangle keep.
2. The permutations of the nine marks that carry neighbours to neighbours (all 9! tested): their number, those that
   keep the start, and those that also keep the triangle 3-6-9 and the line 1-4-2-8-5-7.
3. The orbits of the maps of the circle that keep the triangle 3-6-9 are the triangle's three marks and the six others,
   the classes of U′.
4. N, read on the line's chords as in section_2_9_theorem_2_27_with_the_forks_taken_each_premise_needed.py, on the 59 lines, against section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py's n_fast on the lines with no chord inside a gap;
   the drawings meeting S, V, C, U′, P4, N and P6 (N in place of P5), without P3 and with it.
5. On eight marks, every drawing with every mark passed that meets V, C, U′, P4 and P6, recomputed by section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py's
   Drawing and compared with this file's engine; the fewest crossings among them.
6. The orbit form of U′ (marks that a map of the circle keeping the vector carries into one another share one
   switch): with S, V, C, P4, P5 and P6 on nine marks; without C on nine marks; without S on seven, eight and nine
   marks, against section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py's results with U′.
"""
import time
from itertools import combinations, permutations, product

from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import Drawing, closed_lines, line_str, chords_cross, polygon
from section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks import crossing_pairs, n_fast

T0 = time.time()


def out(*a):
    print(*a, flush=True)


def lab(m, n=9):
    return n if m == 0 else m


def chords_of(line):
    k = len(line)
    return [frozenset((line[i], line[(i + 1) % k])) for i in range(k)]


def same_line(a, b):
    return set(chords_of(a)) == set(chords_of(b))


# ------------------------------------------------------------------------------------------- the engine, as in section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py
def drawing_data(n, lines):
    chords = []
    nbr = {m: [] for m in range(n)}
    for l in lines:
        for c in chords_of(l):
            a, b = tuple(c)
            chords.append(c)
            nbr[a].append(b)
            nbr[b].append(a)
    assert len(set(chords)) == len(chords)
    cid = {c: n + j for j, c in enumerate(chords)}
    ends = {}
    for m in range(n):
        assert len(nbr[m]) in (0, 2)
        if nbr[m]:
            x, y = nbr[m]
            near, far = (x, y) if (x - m) % n < (y - m) % n else (y, x)
            ends[m] = (m, cid[frozenset((m, near))], cid[frozenset((m, far))], (m - 1) % n)
        else:
            ends[m] = None
    X = sum(1 for i in range(len(chords)) for j in range(i + 1, len(chords))
            if chords_cross(chords[i], chords[j], n))
    return n + len(chords), ends, X


def curves(n, nseg, ends, sw):
    parent = list(range(nseg))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    comps = nseg
    for m in range(n):
        e = ends[m]
        if e is None:
            prs = ((m, (m - 1) % n),)
        else:
            F, N, R, B = e
            t = sw[m]
            prs = ((F, B), (N, R)) if t == 'C' else ((F, N), (R, B)) if t == 'O' else ((F, R), (N, B))
        for a, b in prs:
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
                comps -= 1
    return comps


def mirror_keeps(line, n):
    ch = set(chords_of(line))
    return {frozenset((-a) % n for a in c) for c in ch} == ch


def keepers(n, vec):
    ch = set(chords_of(vec))
    return [(e, s) for e in (1, -1) for s in range(n)
            if {frozenset((e * a + s) % n for a in c) for c in ch} == ch]


def one_placement(T, keep, n):
    T = frozenset(T)
    return all(frozenset((e * x + s) % n for x in T) == T for e, s in keep)


def orbits(n, keep):
    seen, res = set(), []
    for m in range(n):
        if m in seen:
            continue
        orb = frozenset((e * m + s) % n for e, s in keep)
        seen |= orb
        res.append(orb)
    return res


def classes(rule, n, vec, T, keep):
    if rule == "U'":
        return [sorted(vec), sorted(T)]
    if rule == 'orbits':
        passed = set(vec) | set(T)
        return [sorted(o & passed) for o in orbits(n, keep) if o & passed]
    raise ValueError(rule)


def drawings(n, vectors, C_on, rule, P4_on, P6_on, scalar_sets=None):
    res = []
    for vec in vectors:
        off = [m for m in range(n) if m not in vec]
        keep = keepers(n, vec)
        sets = scalar_sets if scalar_sets is not None else [
            T for size in range(4, len(off) + 1) for T in combinations(off, size)]
        for T in sets:
            if C_on and not one_placement(T, keep, n):
                continue
            cls = classes(rule, n, vec, T, keep)
            pol = polygon(T)
            for line in closed_lines(T):
                if line == pol:
                    continue
                if P6_on and not mirror_keeps(line, n):
                    continue
                nseg, ends, X = drawing_data(n, [vec, line])
                for combo in product('OCX', repeat=len(cls)):
                    sw = [None] * n
                    for c, t in zip(cls, combo):
                        for m in c:
                            sw[m] = t
                    sw = tuple(sw)
                    k = curves(n, nseg, ends, sw)
                    if P4_on and k != 1:
                        continue
                    res.append((vec, line, sw, X + sum(1 for t in sw if t == 'X'), k, X))
    return res


def fewest(ds, key=3):
    if not ds:
        return None, []
    m = min(d[key] for d in ds)
    return m, [d for d in ds if d[key] == m]


def swdesc(sw, n):
    word = {'O': 'open', 'C': 'closed', 'X': 'crossed'}
    parts = []
    for t in 'OCX':
        ms = sorted(lab(m, n) for m in range(n) if sw[m] == t)
        if ms:
            parts.append('%s at %s' % (word[t], ','.join(map(str, ms))))
    return '; '.join(parts)


def show(ds, n, limit=10):
    for vec, line, sw, Xf, k, Xc in ds[:limit]:
        out('    vector %s, scalar %s; %s; %d crossings (%d of chords)' % (
            line_str(vec, n), line_str(line, n), swdesc(sw, n), Xf, Xc))
    if len(ds) > limit:
        out('    ... and %d more' % (len(ds) - limit))


def blocks_str(p, n=9):
    k = max(p) + 1
    bl = [sorted(lab(m, n) for m in range(n) if p[m] == j) for j in range(k)]
    bl.sort(key=lambda b: (-len(b), b))
    return ' | '.join('-'.join(map(str, b)) for b in bl)


vec9 = (0, 3, 6)
off9 = (1, 2, 4, 5, 7, 8)
ennea = (1, 4, 2, 8, 5, 7)
pol9 = polygon(off9)
lines59 = [ln for ln in closed_lines(off9) if ln != pol9]
assert len(lines59) == 59
p6lines = [ln for ln in lines59 if mirror_keeps(ln, 9)]
G6 = keepers(9, vec9)

# ---------------------------------------------------------------------------------------------------------------- 1
out('1. every grouping of the nine marks, with S, V, C, P4, P5 and P6 (switches by section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py)')
out('   the lines kept by the mirror: %d: %s' % (len(p6lines), ', '.join(line_str(l) for l in p6lines)))
POW = [3 ** m for m in range(9)]


def decode(code):
    return tuple('OCX'[(code // POW[m]) % 3] for m in range(9))


bad = {}
target_count = None
draw_cache = {}
for ln in p6lines:
    d = Drawing([vec9, ln], n=9)
    draw_cache[ln] = d
    for code in range(3 ** 9):
        sw = decode(code)
        if d.curves(sw) != 1:
            continue
        cnt = d.crossings(sw)
        if same_line(ln, ennea) and code == 0:
            target_count = cnt
            continue
        if cnt <= 15:
            bad.setdefault(code, []).append((ln, cnt))
out('   the enneagram with every switch open: one stroke, %s crossings' % target_count)
out('   settings that give some other drawing in one stroke with at most 15 crossings: %d' % len(bad))
assert target_count == 15


def rgs(n):
    a = [0] * n

    def rec(i, m):
        if i == n:
            yield tuple(a)
            return
        for t in range(m + 2):
            a[i] = t
            yield from rec(i + 1, max(m, t))
    yield from rec(1, 0)


def canon(p):
    mp, res = {}, []
    for t in p:
        if t not in mp:
            mp[t] = len(mp)
        res.append(mp[t])
    return tuple(res)


def allowed_codes(p):
    k = max(p) + 1
    S = {0}
    for j in range(k):
        w = sum(POW[m] for m in range(9) if p[m] == j)
        S = {s + c * w for s in S for c in (0, 1, 2)}
    return S


allp = list(rgs(9))
out('   groupings: %d' % len(allp))
assert len(allp) == 21147
badset = set(bad)
working = set(p for p in allp if allowed_codes(p).isdisjoint(badset))
out('   groupings under which the enneagram with every switch open is the only drawing with the fewest crossings: %d'
    % len(working))


def splits(p):
    k = max(p) + 1
    for j in range(k):
        B = [m for m in range(9) if p[m] == j]
        if len(B) < 2:
            continue
        rest = B[1:]
        for r in range(0, len(rest)):
            for A_rest in combinations(rest, r):
                A = {B[0]} | set(A_rest)
                q = list(p)
                for m in B:
                    if m not in A:
                        q[m] = k
                yield canon(q)


minimal = sorted(p for p in working if not any(q in working for q in splits(p)))
out('   the finest such groupings: %d' % len(minimal))


def kept_by(p, maps):
    k = max(p) + 1
    bl = [frozenset(m for m in range(9) if p[m] == j) for j in range(k)]
    bs = set(bl)
    return all(frozenset((e * m + s) % 9 for m in b) in bs for e, s in maps for b in bl)


MIRROR = [(1, 0), (-1, 0)]
for p in minimal:
    out('    %s  (classes %d; kept by the mirror: %s; kept by the six maps that keep the triangle: %s)' % (
        blocks_str(p), max(p) + 1, kept_by(p, MIRROR), kept_by(p, G6)))
Uprime = canon(tuple(0 if m in vec9 else 1 for m in range(9)))
U_one = tuple([0] * 9)
out('   U′ works: %s; U′ is one of the finest: %s; U works: %s' % (
    Uprime in working, Uprime in minimal, U_one in working))
sp = sorted(set(splits(Uprime)))
out('   the %d splits of one class of U′ into two, each with its fewest drawings:' % len(sp))
assert len(sp) == 34
n_fail = 0
for q in sp:
    codes = allowed_codes(q)
    ds = []
    for ln in p6lines:
        d = draw_cache[ln]
        for code in codes:
            sw = decode(code)
            if d.curves(sw) == 1:
                ds.append((vec9, ln, sw, d.crossings(sw), 1, d.chord_crossings))
    m, f = fewest(ds)
    alone = len(f) == 1 and same_line(f[0][1], ennea) and set(f[0][2]) == {'O'}
    n_fail += (not alone)
    out('    %s: the fewest %d, on %d drawing%s%s' % (
        blocks_str(q), m, len(f), '' if len(f) == 1 else 's', '' if not alone else ' (the enneagram alone)'))
    for vec, ln, sw, Xf, k, Xc in f[:3]:
        out('      %s; %s; %d (%d of chords)' % (line_str(ln), swdesc(sw, 9), Xf, Xc))
    if len(f) > 3:
        out('      ... and %d more' % (len(f) - 3))
out('   splits under which the enneagram is not the only drawing with the fewest crossings: %d of 34' % n_fail)

# ---------------------------------------------------------------------------------------------------------------- 2
adjacent = lambda x, y: (x - y) % 9 in (1, 8)
nb = [p for p in permutations(range(9)) if all(adjacent(p[i], p[(i + 1) % 9]) for i in range(9))]
nb0 = [p for p in nb if p[0] == 0]
tri, lin = set(chords_of(vec9)), set(chords_of(ennea))
keepfig = [p for p in nb0 if {frozenset(p[a] for a in c) for c in tri} == tri
           and {frozenset(p[a] for a in c) for c in lin} == lin]
out('\n2. permutations of the nine marks carrying neighbours to neighbours: %d; keeping the start: %d %s; keeping also '
    'the triangle and the line 1-4-2-8-5-7: %d %s' % (len(nb), len(nb0), [tuple(lab(x) for x in p) for p in nb0],
                                                     len(keepfig), [tuple(lab(x) for x in p) for p in keepfig]))
assert len(nb) == 18 and len(nb0) == 2 and len(keepfig) == 2

# ---------------------------------------------------------------------------------------------------------------- 3
orb = orbits(9, G6)
out('\n3. the maps of the circle that keep the triangle 3-6-9: %d; their orbits on the marks: %s' % (
    len(G6), [sorted(lab(m) for m in o) for o in orb]))
assert sorted(map(sorted, orb)) == sorted([sorted(vec9), sorted(off9)])

# ---------------------------------------------------------------------------------------------------------------- 4
GAPS = [(1, 2), (4, 5), (7, 8)]


def around(c):
    a, b = sorted(c)
    if a // 3 == b // 3:
        return None
    inside = [v for v in vec9 if a < v < b]
    outside = [v for v in vec9 if not (a < v < b)]
    return inside[0] if len(inside) == 1 else outside[0]


def n_literal(line):
    ch = chords_of(line)
    per_gap = [0, 0, 0]
    for i in range(len(ch)):
        for j in range(i + 1, len(ch)):
            c, e = ch[i], ch[j]
            if not chords_cross(c, e, 9):
                continue
            tc, te = around(c), around(e)
            if tc is not None and tc == te:
                continue
            placed = False
            for g, G in enumerate(GAPS):
                if tc is None or te is None or len(c & set(G)) != 1 or len(e & set(G)) != 1:
                    continue
                vb, va = 3 * g, (3 * g + 3) % 9
                dc = 'after' if tc == va else 'before' if tc == vb else None
                de = 'after' if te == va else 'before' if te == vb else None
                if dc and de and dc != de:
                    per_gap[g] += 1
                    placed = True
            if not placed:
                return False
    return max(per_gap) <= 1


agree = n_lines_out = 0
inside_N = []
for ln in lines59:
    has_inside = any(a // 3 == b // 3 for a, b in (tuple(c) for c in chords_of(ln)))
    if has_inside:
        if n_literal(ln):
            inside_N.append(line_str(ln))
        continue
    n_lines_out += 1
    agree += (n_literal(ln) == n_fast(ln, 3, crossing_pairs(ln)))
out('\n4. N read on the line\'s chords agrees with section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py\'s n_fast on %d of the %d lines with no chord inside a gap' % (
    agree, n_lines_out))
assert agree == n_lines_out
out('   lines with a chord inside a gap on which N holds: %s' % inside_N)
out('   lines without a chord inside a gap on which N holds: %s' % [line_str(l) for l in lines59 if n_literal(l) and
                                                                    not any(a // 3 == b // 3 for a, b in
                                                                            (tuple(c) for c in chords_of(l)))])
base = drawings(9, [vec9], True, "U'", True, True, [off9])
withN = [d for d in base if n_literal(d[1])]
out('   S, V, C, U\', P4, N and P6 (N in place of P5), without P3: %d drawings' % len(withN))
show(sorted(withN, key=lambda d: d[3]), 9)
withN3 = [d for d in withN if 'X' not in d[2]]
out('   with P3 as well (no crossed switch): %d drawing(s)' % len(withN3))
show(withN3, 9)

# ---------------------------------------------------------------------------------------------------------------- 5
out('\n5. eight marks, every mark passed, V, C, U\', P4 and P6, checked on section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py\'s Drawing')
one8 = []
checked = 0
for a, b in combinations(range(1, 8), 2):
    vec = (0, a, b)
    off = tuple(m for m in range(8) if m not in vec)
    keep = keepers(8, vec)
    if not one_placement(off, keep, 8):
        continue
    pol = polygon(off)
    for ln in closed_lines(off):
        if ln == pol or not mirror_keeps(ln, 8):
            continue
        d = Drawing([vec, ln], n=8)
        nseg, ends, X = drawing_data(8, [vec, ln])
        for tv, ts in product('OCX', repeat=2):
            sw = tuple(tv if m in vec else ts for m in range(8))
            k1, k2 = d.curves(sw), curves(8, nseg, ends, sw)
            assert k1 == k2 and d.crossings(sw) == X + sw.count('X')
            checked += 1
            if k1 == 1:
                one8.append((vec, ln, sw, d.crossings(sw), 1, d.chord_crossings))
m8, f8 = fewest(one8)
out('   %d drawings checked, the two engines agree; %d in one stroke; the fewest %d, on:' % (checked, len(one8), m8))
show(f8, 8)
out('   all in one stroke, by crossings: %s' % sorted(d[3] for d in one8))

# ---------------------------------------------------------------------------------------------------------------- 6
out('\n6. the orbit form of U\'')
d9 = drawings(9, [vec9], True, 'orbits', True, True, [off9])
m, f = fewest(d9)
out('   S, V, C, P4, P6 on nine marks: %d drawings (U\': 8); P5 leaves %d with %d:' % (len(d9), len(f), m))
show(f, 9)
d9c = drawings(9, [vec9], False, 'orbits', True, True)
m, f = fewest(d9c)
out('   without C on nine marks: %d drawings (U\': 16); P5 leaves %d with %d:' % (len(d9c), len(f), m))
show(f, 9)
for n in (7, 8, 9):
    vecs = [(0, a, b) for a in range(1, n) for b in range(a + 1, n)]
    ds = drawings(n, vecs, True, 'orbits', True, True)
    m, f = fewest(ds)
    out('   without S, on %d marks: %d drawings meet V, C, the orbit form, P4 and P6; P5 leaves %d with %s:' % (
        n, len(ds), len(f), m))
    show(f, n, 12)
    nontrivial = sorted(set(line_str(v, n) for v in vecs if len(keepers(n, v)) > 1))
    out('    triangles through the start kept by a map other than the identity: %s' % nontrivial)

out('\nruntime %.1f s' % (time.time() - T0))
