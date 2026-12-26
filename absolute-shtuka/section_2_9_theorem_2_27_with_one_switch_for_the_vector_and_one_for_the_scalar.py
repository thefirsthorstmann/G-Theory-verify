"""Theorem 2.27 with U′, one switch for the vector's marks and one for the scalar's (24 December 2026).
The weaker premise is taken: U, "every mark has the same switch", is replaced by
(U') the marks of the vector share one switch, and the marks the scalar passes share one switch.

Builds on section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py (switches and curves, Definition 2.2 of
version 7); on the selection of Theorem 2.27 with P5 and the need for each premise under U, whose engine is
written again here; on the lemma that a chord between neighbouring marks with open switches closes with its arc by
itself (Section 2.9); and on Proposition 2.8. Every figure for this case is computed here by this engine.

P5: no drawing on the circle that meets the other premises has fewer crossings, counted of chords and at
crossed switches ("the full count"). "On chords alone" counts the crossings of chords only. A mark that no line passes
keeps its two arcs joined and has no switch. The marks are residues; the paper's 9 is 0. Lines are written with paper
labels.

Checked (stated before the first run):
1. Over the 59 lines through the six marks off 3-6-9 (not their polygon), with the two switches of U' set
   independently (9 settings a line): the number of drawings in one stroke, by the pair of switches; the fewest
   crossings (full count) and the drawings with them.
2. Under S, V, C, U', P4, P5 and P6 the drawings on nine marks: the enneagram with every switch open, alone.
3. Each premise removed in turn (P5, P6, P4, U', C, S on seven, eight and nine marks), with U' in place of U.
4. P2 and P3: whether a drawing in one stroke under U' has a closed switch; the fewest crossings on the full count and
   on chords alone, with P6 and without, and the drawings with them.
5. The cases of the hand argument, each checked on the 59 lines:
   a. a closed switch on the vector or on the scalar leaves it a closed curve of its own (never one stroke);
   b. with the vector open, crossing both marks of any set of gaps keeps the number of curves of the drawing with
      every switch open (the strand exchange; all 8 sets of gaps on each line);
   c. with the vector crossed and the scalar open, a line in one stroke has no chord inside a gap and at least 16
      crossings;
   d. with every switch crossed, at least 16 crossings.
6. Other groupings of the switches, with P6 and without: the reference mark apart from 3 and 6 (three kinds); the vector
   together and the scalar by the mirror's pairs; the five classes of marks under the mirror; one switch for all.
7. The symmetries of the enneagram: the maps of the circle that keep the triangle and the line, and the maps of the
   marks that keep the start and carry neighbours to neighbours.
8. The engine against section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py on the 60 lines for the three uniform switches.
"""
import time
from itertools import combinations, product

from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import Drawing, closed_lines, line_str, chords_cross, polygon

T0 = time.time()


def out(*a):
    print(*a, flush=True)


def chords_of(line):
    k = len(line)
    return [frozenset((line[i], line[(i + 1) % k])) for i in range(k)]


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


def classes_of(rule, n, vec, T):
    """The classes of marks that share one switch."""
    v, s = sorted(vec), sorted(T)
    if rule == 'U':
        return [v + s]
    if rule == "U'":
        return [v, s]
    if rule == 'per mark':
        return [[m] for m in v + s]
    if rule == 'three kinds':
        return [[0], [m for m in v if m != 0], s]
    if rule == 'scalar by mirror pairs':
        return [v] + mirror_classes(n, s)
    if rule == 'mirror classes':
        return mirror_classes(n, v) + mirror_classes(n, s)
    raise ValueError(rule)


def mirror_classes(n, marks):
    seen, res = set(), []
    for m in marks:
        if m in seen:
            continue
        cls = sorted({m, (-m) % n} & set(marks))
        seen |= set(cls)
        res.append(cls)
    return res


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
            pol = polygon(T)
            for line in closed_lines(T):
                if line == pol:
                    continue
                if P6_on and not mirror_keeps(line, n):
                    continue
                nseg, ends, X = drawing_data(n, [vec, line])
                cls = classes_of(rule, n, vec, T)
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


def swname(sw, vec, T):
    def one(ms):
        ts = sorted(set(sw[m] for m in ms))
        word = {'O': 'open', 'C': 'closed', 'X': 'crossed'}
        if len(ts) == 1:
            return word[ts[0]]
        return '/'.join('%s at %s' % (word[sw[m]], 9 if m == 0 else m) for m in ms)
    return 'vector %s, scalar %s' % (one(sorted(vec)), one(sorted(T)))


def show(ds, n, limit=12):
    for vec, line, sw, Xf, k, Xc in ds[:limit]:
        T = sorted(line)
        out('    vector %s, scalar %s; %s; %d crossings (%d of chords), %d curve%s' % (
            line_str(vec, n), line_str(line, n), swname(sw, vec, T), Xf, Xc, k, '' if k == 1 else 's'))
    if len(ds) > limit:
        out('    ... and %d more' % (len(ds) - limit))


vec9 = (0, 3, 6)
off9 = (1, 2, 4, 5, 7, 8)
full = [off9]

# ---------------------------------------------------------------------------------------------------------------- 8
for ln in closed_lines(off9):
    d = Drawing([vec9, ln], n=9)
    nseg, ends, X = drawing_data(9, [vec9, ln])
    for t in 'OCX':
        sw = (t,) * 9
        assert d.curves(sw) == curves(9, nseg, ends, sw) and d.crossings(sw) == X + (9 if t == 'X' else 0)
    for tv, ts in product('OCX', repeat=2):
        sw = tuple(tv if m in vec9 else ts for m in range(9))
        assert d.curves(sw) == curves(9, nseg, ends, sw)
out('8. the engine agrees with section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py on the 60 lines, for the three uniform switches and the nine settings of U\'')

# ---------------------------------------------------------------------------------------------------------------- 1
allU = drawings(9, [vec9], True, "U'", True, False, full)
by = {}
for d in allU:
    key = (d[2][0], d[2][1])
    by[key] = by.get(key, 0) + 1
out('\n1. over the 59 lines with the two switches of U\' set independently (531 drawings): %d in one stroke' % len(allU))
for tv in 'OCX':
    for ts in 'OCX':
        out('    vector %s, scalar %s: %d' % (tv, ts, by.get((tv, ts), 0)))
m1, f1 = fewest(allU)
out('   the fewest crossings, full count: %d, on:' % m1)
show(f1, 9)
low = sorted(set(d[3] for d in allU))
out('   the crossing counts present (full count): %s' % low)
for X in low[1:4]:
    out('   at %d:' % X)
    show([d for d in allU if d[3] == X], 9, 9)

# ---------------------------------------------------------------------------------------------------------------- 2
base = drawings(9, [vec9], True, "U'", True, True, full)
m2, f2 = fewest(base)
out('\n2. S, V, C, U\', P4, P6 on nine marks: %d drawings; P5 leaves %d with %d crossings:' % (len(base), len(f2), m2))
show(f2, 9)

# ---------------------------------------------------------------------------------------------------------------- 3
out('\n3. each premise removed in turn')
out('   without P5: the %d drawings meeting S, V, C, U\', P4 and P6:' % len(base))
show(sorted(base, key=lambda d: (d[3], line_str(d[1], 9))), 9, 30)
for name, kw in [('without P6', dict(C_on=True, rule="U'", P4_on=True, P6_on=False)),
                 ('without P4', dict(C_on=True, rule="U'", P4_on=False, P6_on=True)),
                 ("without U'", dict(C_on=True, rule='per mark', P4_on=True, P6_on=True)),
                 ('without C', dict(C_on=False, rule="U'", P4_on=True, P6_on=True))]:
    ds = drawings(9, [vec9], scalar_sets=(full if kw['C_on'] else None), **kw)
    m, f = fewest(ds)
    out('   %s: %d drawings meet the rest; P5 leaves %d with %s crossings:' % (name, len(ds), len(f), m))
    if name == "without U'":
        lines_f = sorted(set(line_str(d[1], 9) for d in f))
        ncl = sorted(sum(1 for t in d[2] if t == 'C') for d in f)
        nx = sum(1 for d in f for t in d[2] if t == 'X')
        out('    lines %s; %d settings; closed switches %d to %d; crossed switches in any: %d' % (
            lines_f, len(f), ncl[0], ncl[-1], nx))
    else:
        show(f, 9, 12)
    if name == 'without C':
        nxt = sorted(set(d[3] for d in ds))[:4]
        out('    the crossing counts present: %s (the four lowest)' % nxt)
for n in (7, 8, 9):
    vecs = [(0, a, b) for a in range(1, n) for b in range(a + 1, n)]
    ds = drawings(n, vecs, True, "U'", True, True)
    m, f = fewest(ds)
    out('   without S, on %d marks (any triangle through the start): %d drawings meet V, C, U\', P4 and P6; P5 leaves '
        '%d with %s crossings:' % (n, len(ds), len(f), m))
    show(f, n, 10)

# ---------------------------------------------------------------------------------------------------------------- 4
closed_any = [d for d in allU if 'C' in d[2]]
out('\n4. drawings in one stroke under U\' with a closed switch: %d (P2 follows from U\' and P4)' % len(closed_any))
for label, ds in (('with P6', base), ('without P6', allU)):
    mf, ff = fewest(ds, 3)
    mc, fc = fewest(ds, 5)
    out('   %s, full count: the fewest %d, on %d drawing(s), crossed switches in them: %d' % (
        label, mf, len(ff), sum(1 for d in ff for t in d[2] if t == 'X')))
    out('   %s, chords alone: the fewest %d, on:' % (label, mc))
    show(fc, 9, 6)

# ---------------------------------------------------------------------------------------------------------------- 5
lines59 = [ln for ln in closed_lines(off9) if ln != polygon(off9)]
gaps = [(1, 2), (4, 5), (7, 8)]
a_ok = b_ok = 0
c_lines = []
d_min = None
for ln in lines59:
    nseg, ends, X = drawing_data(9, [vec9, ln])
    for tv, ts in product('OCX', repeat=2):
        sw = tuple(tv if m in vec9 else ts for m in range(9))
        k = curves(9, nseg, ends, sw)
        if 'C' in (tv, ts):
            assert k > 1
            a_ok += 1
        if (tv, ts) == ('X', 'O') and k == 1:
            inside = [c for c in chords_of(ln) if tuple(sorted(c)) in gaps]
            assert not inside and X + 3 >= 16
            c_lines.append((line_str(ln, 9), X + 3))
        if (tv, ts) == ('X', 'X') and k == 1:
            d_min = X + 9 if d_min is None else min(d_min, X + 9)
    k_open = curves(9, nseg, ends, ('O',) * 9)
    for r in range(4):
        for G in combinations(gaps, r):
            crossed = {m for g in G for m in g}
            sw = tuple('X' if m in crossed else 'O' for m in range(9))
            assert curves(9, nseg, ends, sw) == k_open
            b_ok += 1
assert d_min >= 16
out('\n5a. a closed switch on the vector or on the scalar: never one stroke (%d drawings checked)' % a_ok)
out('5b. vector open, both marks of any set of gaps crossed: the number of curves equals that with every switch open '
    '(%d drawings checked)' % b_ok)
out('5c. vector crossed, scalar open, one stroke: %d drawings, none with a chord inside a gap: %s' % (len(c_lines), c_lines))
out('5d. every switch crossed, one stroke: the fewest crossings %d' % d_min)

# ---------------------------------------------------------------------------------------------------------------- 6
out('\n6. other groupings of the switches (full count)')
for rule in ('U', 'three kinds', 'scalar by mirror pairs', 'mirror classes'):
    for P6_on in (True, False):
        ds = drawings(9, [vec9], True, rule, True, P6_on, full)
        m, f = fewest(ds)
        out('   %s, %s: %d drawings in one stroke; the fewest %d, on %d:' % (
            rule, 'with P6' if P6_on else 'without P6', len(ds), m, len(f)))
        show(f, 9, 8)

# ---------------------------------------------------------------------------------------------------------------- 7
ennea = (1, 4, 2, 8, 5, 7)
tri, lin = set(chords_of(vec9)), set(chords_of(ennea))
sym = [(e, s) for e in (1, -1) for s in range(9)
       if {frozenset((e * a + s) % 9 for a in c) for c in tri} == tri
       and {frozenset((e * a + s) % 9 for a in c) for c in lin} == lin]
out('\n7. the maps x -> e x + s of the circle that keep the triangle and the line 1-4-2-8-5-7: %s' % sym)
assert sorted(sym) == [(-1, 0), (1, 0)]
nb = [(e, s) for e in (1, -1) for s in range(9) if (e * 0 + s) % 9 == 0]
out('   the maps of the marks that keep the start and carry neighbours to neighbours: %s (the identity and the mirror)' % nb)
out('   the mirror\'s classes on the scalar\'s marks: %s' % [[9 if m == 0 else m for m in c]
                                                         for c in mirror_classes(9, list(off9))])

out('\nruntime %.1f s' % (time.time() - T0))
