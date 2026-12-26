"""Theorem 2.27′: Theorem 2.27 without P6, with the start read off the drawing, under the weaker premise U′
(24 December 2026).

Builds on section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py and section_2_9_proposition_2_29_every_grouping_of_the_switches_n_with_u_prime_and_the_orbit_form.py (Theorem 2.27 with U′) and section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py, this folder's own engine (closed_lines, line_str,
chords_cross, polygon). No other program is read or used. The marks are residues; the paper's 9 is 0, and
on twenty-five marks its 25 is 0. U′: the marks of the vector share one switch, and the marks the scalar passes
share one switch. P5 counts the crossings of chords and the crossed switches. A mark that no line passes keeps its
two arcs joined and has no switch.

Checked (stated before the first run):
1. Over all 59 lines, without P6, under S, V, C, U′, P4 and P5: the drawings in one stroke with the fewest
   crossings; whether they are exactly the three lines of A with every switch open; the next count and the drawings
   at it.
2. The second engine's fact (a): the six maps of the circle that keep the triangle 3-6-9 permute the three lines of A
   transitively, the rotations by a third carrying 1-4-2-8-5-7 to 1-4-7-5-2-8 and 1-7-4-2-5-8; each line is kept by
   exactly one of the six besides the identity, a mirror whose axis passes through exactly one mark, a mark of the
   vector: 9, 3 and 6 for the three lines. Of the nine mirrors of the circle (one through each mark), exactly one
   keeps each of the three drawings, the same one keeps its line, and the rotation that carries that mark to the top
   carries the line to 1-4-2-8-5-7.
3. The need for each premise, without P6: the drawings that meet the other premises when P5, U′ (each mark its
   own switch), P4, C or S (seven, eight and nine marks, every triangle) is dropped, with the fewest crossings where
   P5 is kept. For V: on twenty-five marks, where S holds, a seeded random search for drawings in one stroke under
   U′ with the pentagon 25-5-10-15-20 or the pentagram 25-10-20-5-15 as the vector and a closed line through
   the other twenty marks (C holds for them), among lines of every kind and among lines the mirror through 25
   carries to itself.
4. The second engine's fact (b): every grouping of the nine marks into classes that share a switch (21,147), over
   all 59 lines without P6, holds when the three lines of A with every switch open are the only drawings with the
   fewest crossings. Reported: how many hold; whether each is among section_2_9_proposition_2_29_every_grouping_of_the_switches_n_with_u_prime_and_the_orbit_form.py's sixteen (recomputed here over the 15 lines
   the mirror keeps); the finest; those that keep the vector and the scalar apart; those that the six maps carry
   into themselves, among all groupings and among those that hold.
5. The second engine's fact (c): the grouping by the five orbits of the identity and the mirror (9 | 3-6 | 1-8 |
   2-7 | 4-5), without P6: the fewest crossings over the 59 lines and over the 15 lines the mirror keeps, and the
   drawings with them.
"""
import random
import time
from collections import Counter
from itertools import combinations, product

from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import closed_lines, line_str, chords_cross, polygon

T0 = time.time()


def out(*a):
    print(*a, flush=True)


def lab(m, n=9):
    return n if m == 0 else m


def chords_of(line):
    k = len(line)
    return [frozenset((line[i], line[(i + 1) % k])) for i in range(k)]


def chordset(line):
    return frozenset(chords_of(line))


def ends_of(n, lines):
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
    return n + len(chords), ends, chords


def xcount(n, chords):
    return sum(1 for i in range(len(chords)) for j in range(i + 1, len(chords))
               if chords_cross(chords[i], chords[j], n))


def drawing_data(n, lines):
    nseg, ends, chords = ends_of(n, lines)
    return nseg, ends, xcount(n, chords)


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


def act(g, line, n=9):
    e, s = g
    return frozenset(frozenset((e * a + s) % n for a in c) for c in chords_of(line))


def drawings(n, vectors, C_on, P4_on, P6_on, scalar_sets=None):
    """Drawings under U′ (one switch for the vector's marks, one for the scalar's)."""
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
                for tv, ts in product('OCX', repeat=2):
                    sw = tuple(tv if m in vec else ts if m in T else None for m in range(n))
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
    for d in ds[:limit]:
        vec, line, sw, Xf, k, Xc = d
        out('    vector %s, scalar %s; %s; %d crossings (%d of chords)%s' % (
            line_str(vec, n), line_str(line, n), swdesc(sw, n), Xf, Xc, '' if k == 1 else ', %d curves' % k))
    if len(ds) > limit:
        out('    ... and %d more' % (len(ds) - limit))


vec9 = (0, 3, 6)
off9 = (1, 2, 4, 5, 7, 8)
A = [(1, 4, 2, 8, 5, 7), (1, 4, 7, 5, 2, 8), (1, 7, 4, 2, 5, 8)]
Aset = [chordset(L) for L in A]
pol9 = polygon(off9)
lines59 = [ln for ln in closed_lines(off9) if ln != pol9]
assert len(lines59) == 59
p6lines = [ln for ln in lines59 if mirror_keeps(ln, 9)]
assert len(p6lines) == 15
G6 = keepers(9, vec9)

# ---------------------------------------------------------------------------------------------------------------- 1
out('1. all 59 lines, without P6: S, V, C, U\', P4 and P5')
allU = drawings(9, [vec9], True, True, False, [off9])
m1, f1 = fewest(allU)
out('   %d drawings in one stroke; the fewest crossings %d, on:' % (len(allU), m1))
show(f1, 9)
exactlyA = sorted(chordset(d[1]) in Aset for d in f1) == [True] * 3 and len(f1) == 3 and \
    all(set(t for t in d[2] if t) == {'O'} for d in f1) and len({chordset(d[1]) for d in f1}) == 3
out('   exactly the three lines of A with every switch open: %s' % exactlyA)
assert exactlyA and m1 == 15
cnts = sorted(set(d[3] for d in allU))
out('   the crossing counts present: %s' % cnts)
nxt = [d for d in allU if d[3] == cnts[1]]
out('   the next count, %d, on %d drawings:' % (cnts[1], len(nxt)))
show(sorted(nxt, key=lambda d: (d[5], line_str(d[1]))), 9)

# ---------------------------------------------------------------------------------------------------------------- 2
out('\n2. fact (a)')
idx = {s: i for i, s in enumerate(Aset)}
perm = {g: tuple(idx[act(g, L)] for L in A) for g in G6}
out('   the six maps keeping the triangle (x -> e x + s), as permutations of the three lines of A: %s' % perm)
assert {perm[g][0] for g in G6} == {0, 1, 2}
assert act((1, 3), A[0]) == Aset[1] and act((1, 6), A[0]) == Aset[2]
out('   the rotations by 3 and by 6 carry 1-4-2-8-5-7 to 1-4-7-5-2-8 and to 1-7-4-2-5-8: True')
starts = {}
for i, L in enumerate(A):
    stab = [g for g in G6 if act(g, L) == Aset[i]]
    other = [g for g in stab if g != (1, 0)]
    assert len(other) == 1 and other[0][0] == -1
    e, s = other[0]
    fixed = [x for x in range(9) if (e * x + s) % 9 == x]
    assert len(fixed) == 1 and fixed[0] in vec9
    starts[i] = fixed[0]
    mirrors_line = [m for m in range(9) if act((-1, 2 * m % 9), L) == Aset[i]]
    mirrors_draw = [m for m in mirrors_line if act((-1, 2 * m % 9), vec9) == chordset(vec9)]
    assert mirrors_line == mirrors_draw == [fixed[0]]
    assert act((1, (-fixed[0]) % 9), L) == Aset[0]
    out('   %s: kept by the identity and x -> %d - x only, among the six; its axis passes through the mark %d alone; '
        'of the nine mirrors of the circle, the one through %s keeps the line and the drawing, and no other; '
        'the rotation carrying %s to the top carries the line to 1-4-2-8-5-7' % (
            line_str(L), s, lab(fixed[0]), [lab(x) for x in mirrors_line], lab(fixed[0])))
assert [starts[i] for i in range(3)] == [0, 3, 6]

# ---------------------------------------------------------------------------------------------------------------- 3
out('\n3. the need for each premise, without P6')
out('   without P5: the %d drawings meeting S, V, C, U\' and P4, by crossings: %s' % (
    len(allU), sorted(Counter(d[3] for d in allU).items())))
by_pair = Counter((d[2][0], d[2][1]) for d in allU)
out('    by (vector, scalar): %s' % sorted(by_pair.items()))
show(sorted([d for d in allU if not (chordset(d[1]) in Aset and set(t for t in d[2] if t) == {'O'})],
            key=lambda d: (d[3], line_str(d[1]))), 9, 6)
d4 = drawings(9, [vec9], True, False, False, [off9])
m, f = fewest(d4)
out('   without P4: %d drawings meet S, V, C and U\'; P5 leaves %d with %d:' % (len(d4), len(f), m))
show(sorted(f, key=lambda d: line_str(d[1])), 9, 12)
dC = drawings(9, [vec9], False, True, False)
m, f = fewest(dC)
out('   without C: %d drawings meet S, V, U\' and P4; P5 leaves %d with %d; the four lowest counts %s:' % (
    len(dC), len(f), m, sorted(set(d[3] for d in dC))[:4]))
show(sorted(f, key=lambda d: line_str(d[1])), 9, 12)
for n in (7, 8, 9):
    vecs = [(0, a, b) for a in range(1, n) for b in range(a + 1, n)]
    ds = drawings(n, vecs, True, True, False)
    m, f = fewest(ds)
    out('   without S, on %d marks (every triangle through the start, so every triangle up to a turn): %d drawings '
        'meet V, C, U\' and P4; P5 leaves %d with %s:' % (n, len(ds), len(f), m))
    show(sorted(f, key=lambda d: (line_str(d[0], n), line_str(d[1], n))), n, 12)

# ---------------------------------------------------------------------------------------------------------------- 4
out('\n4. fact (b), with the need for U\' (each mark its own switch) over all 59 lines')
POW = [3 ** m for m in range(9)]
SETTINGS = [tuple('OCX'[(code // POW[m]) % 3] for m in range(9)) for code in range(3 ** 9)]
bad_all, bad_p6 = set(), set()
per_mark_min, per_mark_at = None, []
for ln in lines59:
    nseg, ends, X = drawing_data(9, [vec9, ln])
    isA = chordset(ln) in Aset
    isE = chordset(ln) == Aset[0]
    p6 = mirror_keeps(ln, 9)
    for code, sw in enumerate(SETTINGS):
        if curves(9, nseg, ends, sw) != 1:
            continue
        cnt = X + sw.count('X')
        if per_mark_min is None or cnt < per_mark_min:
            per_mark_min, per_mark_at = cnt, []
        if cnt == per_mark_min:
            per_mark_at.append((ln, code))
        if cnt <= 15:
            if not (isA and code == 0):
                bad_all.add(code)
            if p6 and not (isE and code == 0):
                bad_p6.add(code)
out('   without U\', over the 59 lines: the fewest %d, on %d settings of the lines %s; closed switches %s; crossed '
    'switches in any: %d' % (
        per_mark_min, len(per_mark_at), sorted(set(line_str(l) for l, c in per_mark_at)),
        sorted(Counter(SETTINGS[c].count('C') for l, c in per_mark_at).items()),
        sum(SETTINGS[c].count('X') for l, c in per_mark_at)))
out('   settings that give a drawing in one stroke with at most 15 crossings other than the three lines of A open: '
    '%d over the 59 lines; over the 15 lines the mirror keeps, other than the enneagram open: %d' % (
        len(bad_all), len(bad_p6)))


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
    S = {0}
    for j in range(max(p) + 1):
        w = sum(POW[m] for m in range(9) if p[m] == j)
        S = {s + c * w for s in S for c in (0, 1, 2)}
    return S


def splits(p):
    k = max(p) + 1
    for j in range(k):
        B = [m for m in range(9) if p[m] == j]
        if len(B) < 2:
            continue
        rest = B[1:]
        for r in range(len(rest)):
            for A_rest in combinations(rest, r):
                Aa = {B[0]} | set(A_rest)
                q = list(p)
                for m in B:
                    if m not in Aa:
                        q[m] = k
                yield canon(q)


def blocks_str(p):
    k = max(p) + 1
    bl = [sorted(lab(m) for m in range(9) if p[m] == j) for j in range(k)]
    bl.sort(key=lambda b: (-len(b), b))
    return ' | '.join('-'.join(map(str, b)) for b in bl)


def kept_by(p, maps):
    k = max(p) + 1
    bl = [frozenset(m for m in range(9) if p[m] == j) for j in range(k)]
    bs = set(bl)
    return all(frozenset((e * m + s) % 9 for m in b) in bs for e, s in maps for b in bl)


def apart(p):
    return not ({p[m] for m in vec9} & {p[m] for m in off9})


allp = list(rgs(9))
assert len(allp) == 21147
work16, hold = set(), set()
for p in allp:
    S = allowed_codes(p)
    if S.isdisjoint(bad_p6):
        work16.add(p)
    if S.isdisjoint(bad_all):
        hold.add(p)
out('   with P6 (the 15 lines the mirror keeps; bad settings %d, section_2_9_proposition_2_29_every_grouping_of_the_switches_n_with_u_prime_and_the_orbit_form.py: 15457): %d groupings leave the enneagram alone '
    '(section_2_9_proposition_2_29_every_grouping_of_the_switches_n_with_u_prime_and_the_orbit_form.py: 16)' % (len(bad_p6), len(work16)))
assert len(work16) == 16
out('   without P6 (all 59 lines): %d groupings hold; each among the %d: %s' % (len(hold), len(work16), hold <= work16))
finest = sorted(p for p in hold if not any(q in hold for q in splits(p)))
out('   the finest that hold: %d' % len(finest))
for p in finest:
    out('    %s  (keeps the vector and the scalar apart: %s; carried into itself by the six maps: %s; by the mirror: %s)'
        % (blocks_str(p), apart(p), kept_by(p, G6), kept_by(p, [(1, 0), (-1, 0)])))
out('   the groupings of the sixteen that do not hold without P6: %s' % [blocks_str(p) for p in sorted(work16 - hold)])
Uprime = canon(tuple(0 if m in vec9 else 1 for m in range(9)))
out('   groupings that hold and keep the vector and the scalar apart: %s' % [blocks_str(p) for p in hold if apart(p)])
inv_all = [p for p in allp if kept_by(p, G6)]
inv_hold = [p for p in hold if kept_by(p, G6)]
out('   groupings that the six maps carry into themselves: %d in all; of those that hold: %s' % (
    len(inv_all), [blocks_str(p) for p in inv_hold]))
assert [p for p in hold if apart(p)] == [Uprime]

# ---------------------------------------------------------------------------------------------------------------- 5
out('\n5. fact (c): the five orbits of the identity and the mirror, 9 | 3-6 | 1-8 | 2-7 | 4-5, without P6')
five = canon(tuple({0: 0, 3: 1, 6: 1, 1: 2, 8: 2, 2: 3, 7: 3, 4: 4, 5: 4}[m] for m in range(9)))
codes5 = sorted(allowed_codes(five))
ds5 = []
for ln in lines59:
    nseg, ends, X = drawing_data(9, [vec9, ln])
    for code in codes5:
        sw = SETTINGS[code]
        if curves(9, nseg, ends, sw) == 1:
            ds5.append((vec9, ln, sw, X + sw.count('X'), 1, X))
m, f = fewest(ds5)
out('   over the 59 lines: %d drawings in one stroke; the fewest %d, on %d drawings, lines %s:' % (
    len(ds5), m, len(f), sorted(set(line_str(d[1]) for d in f))))
show(f, 9)
d5p = [d for d in ds5 if mirror_keeps(d[1], 9)]
m, f = fewest(d5p)
out('   over the 15 lines the mirror keeps: %d drawings; the fewest %d, on %d drawings, lines %s' % (
    len(d5p), m, len(f), sorted(set(line_str(d[1]) for d in f))))

# ---------------------------------------------------------------------------------------------------------------- 3, V
out('\n3 (V). twenty-five marks: S holds (the one proper sub-return through 25 is 25-5-10-15-20); V fails')
off25 = [m for m in range(25) if m % 5]
pol25 = chordset(polygon(off25))
reps = [m for m in off25 if m < 13]
assert len(reps) == 10
rng = random.Random(20261224)
for vname, vec in (('pentagon 25-5-10-15-20', (0, 5, 10, 15, 20)), ('pentagram 25-10-20-5-15', (0, 10, 20, 5, 15))):
    keep = keepers(25, vec)
    assert len(keep) == 10 and one_placement(off25, keep, 25)
    assert any(not (c & d) for c in chords_of(vec) for d in chords_of(vec))
    for mode, trials in (('lines of every kind', 10000), ('lines the mirror carries to itself, reflected', 5000),
                         ('lines the mirror carries to itself, turned half way', 5000)):
        found, closed_seen = [], 0
        for t in range(trials):
            if mode == 'lines of every kind':
                pm = off25[:]
                rng.shuffle(pm)
                line = tuple(pm)
            else:
                pr = reps[:]
                rng.shuffle(pr)
                r = [p if rng.random() < 0.5 else 25 - p for p in pr]
                neg = [(-p) % 25 for p in r]
                line = tuple(r + neg[::-1]) if 'reflected' in mode else tuple(r + neg)
                assert mirror_keeps(line, 25)
            if chordset(line) == pol25:
                continue
            nseg, ends, chords = ends_of(25, [vec, line])
            ones = []
            for tv, ts in product('OCX', repeat=2):
                sw = tuple(tv if m in vec else ts for m in range(25))
                k = curves(25, nseg, ends, sw)
                if 'C' in (tv, ts):
                    assert k > 1
                    closed_seen += 1
                elif k == 1:
                    ones.append((tv, ts, sw))
            if ones:
                X = xcount(25, chords)
                for tv, ts, sw in ones:
                    found.append((line, tv, ts, X + sw.count('X'), X))
        byp = Counter((tv, ts) for _, tv, ts, _, _ in found)
        out('   %s, %s: %d lines tried; %d drawings in one stroke, by (vector, scalar) %s; settings with a closed '
            'switch tried %d, none in one stroke' % (vname, mode, trials, len(found), sorted(byp.items()), closed_seen))
        if found:
            best = min(found, key=lambda x: x[3])
            out('    the fewest crossings found (a sample, not the minimum): %d (%d of chords), vector %s, scalar %s, '
                'the scalar %s' % (best[3], best[4], {'O': 'open', 'X': 'crossed'}[best[1]],
                                   {'O': 'open', 'X': 'crossed'}[best[2]], line_str(best[0], 25)))

out('\nruntime %.1f s' % (time.time() - T0))
