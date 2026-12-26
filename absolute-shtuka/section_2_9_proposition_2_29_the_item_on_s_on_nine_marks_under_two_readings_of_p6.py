"""Proposition 2.29's item on S, on nine marks, under two readings of P6 (24 December 2026). The program enumerates
nine marks without S under both readings of P6: the mirror carries the scalar to itself, or the scalar and the
vector each to itself.

Builds on section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py (its item 3, without S, run with P6) and section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py (the same without P6). This folder's code alone: the
drawings are enumerated as in section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py, and every drawing in one stroke is recounted by a second tracer written here,
which walks the curves end to end in place of joining them, and counts crossings of chords by positions.

Checked (stated before the first run):
1. On seven, eight and nine marks, with S dropped (every triangle through the start), V, C, U′, P4 and P5, under
   three readings of P6: R1, the mirror through the start carries the scalar to itself, as Theorem 2.27 words it;
   R2, it carries the scalar and the vector each to itself; R0, no P6. For each: the drawings that meet the premises
   other than P5, the fewest crossings, and the drawings with them.
2. The second engine on every drawing considered on nine marks under R0 (each line with each of the nine settings):
   the same number of curves and the same crossings as the first.
3. The drawings that Proposition 2.29 gives on nine marks without S: under R1, P5 leaves six drawings with 9
   crossings and every switch open, 9-2-5 with 1-6-3-8, 9-2-6 with 1-4-8-5, 9-2-7 with 1-3-8-6, 9-2-7 with 1-4-8-5,
   9-3-7 with 1-4-8-5 and 9-4-7 with 1-6-3-8; under R2 the two on 9-2-7.
4. Which reading section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py used: its printed drawings without S on nine marks, read from section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py's output file, against R1 and R2.
5. Where else the reading can matter: whether the mirror through the start keeps every vector that the other items
   of Proposition 2.29 and Theorem 2.27 use (the triangle 3-6-9; the pentagon 25-5-10-15-20 and the pentagram
   25-10-20-5-15 on twenty-five marks), and the triangles through the start that the mirror keeps on seven, eight
   and nine marks.
"""
import re
from itertools import combinations, product

from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import closed_lines, line_str, chords_cross, polygon


def out(*a):
    print(*a, flush=True)


def lab(m, n):
    return n if m == 0 else m


def chords_of(line):
    k = len(line)
    return [frozenset((line[i], line[(i + 1) % k])) for i in range(k)]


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


def walk_engine(n, lines, sw):
    """Second engine: segment ends as (segment, side); walk along a segment, then across the pairing at the mark."""
    segs = [('arc', i) for i in range(n)]
    at = {}
    for i in range(n):
        at[(('arc', i), 0)] = i
        at[(('arc', i), 1)] = (i + 1) % n
    chordlist = []
    for l in lines:
        for i in range(len(l)):
            a, b = l[i], l[(i + 1) % len(l)]
            s = ('chord', min(a, b), max(a, b))
            segs.append(s)
            chordlist.append((min(a, b), max(a, b)))
            at[(s, 0)] = s[1]
            at[(s, 1)] = s[2]
    partner = {}
    for m in range(n):
        fwd, bwd = (('arc', m), 0), (('arc', (m - 1) % n), 1)
        mine = [s for s in segs if s[0] == 'chord' and m in (s[1], s[2])]
        if not mine:
            pairs = [(fwd, bwd)]
        else:
            assert len(mine) == 2
            ce = [(s, 0 if s[1] == m else 1) for s in mine]
            other = [s[2] if s[1] == m else s[1] for s in mine]
            dist = [(o - m) % n for o in other]
            near, far = (ce[0], ce[1]) if dist[0] < dist[1] else (ce[1], ce[0])
            t = sw[m]
            if t == 'C':
                pairs = [(fwd, bwd), (near, far)]
            elif t == 'O':
                pairs = [(fwd, near), (far, bwd)]
            else:
                pairs = [(fwd, far), (near, bwd)]
        for x, y in pairs:
            assert x not in partner and y not in partner
            partner[x], partner[y] = y, x
    allends = [(s, k) for s in segs for k in (0, 1)]
    assert set(partner) == set(allends)
    seen, k = set(), 0
    for e in allends:
        if e in seen:
            continue
        k += 1
        x = e
        while x not in seen:
            seen.add(x)
            y = (x[0], 1 - x[1])
            seen.add(y)
            x = partner[y]
    X = 0
    for i in range(len(chordlist)):
        a, b = chordlist[i]
        for j in range(i + 1, len(chordlist)):
            c, d = chordlist[j]
            if len({a, b, c, d}) == 4 and ((a < c < b < d) or (c < a < d < b)):
                X += 1
    return k, X + sum(1 for t in sw if t == 'X')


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


def candidates(n, vectors, p6):
    """Every drawing under U′ meeting C, with P6 read as p6 (None, 'scalar' or 'both'); P4 not applied."""
    for vec in vectors:
        if p6 == 'both' and not mirror_keeps(vec, n):
            continue
        off = [m for m in range(n) if m not in vec]
        keep = keepers(n, vec)
        for size in range(4, len(off) + 1):
            for T in combinations(off, size):
                if not one_placement(T, keep, n):
                    continue
                pol = polygon(T)
                for line in closed_lines(T):
                    if line == pol:
                        continue
                    if p6 in ('scalar', 'both') and not mirror_keeps(line, n):
                        continue
                    nseg, ends, chords = ends_of(n, [vec, line])
                    X = xcount(n, chords)
                    for tv, ts in product('OCX', repeat=2):
                        sw = tuple(tv if m in vec else ts if m in T else None for m in range(n))
                        yield vec, line, sw, curves(n, nseg, ends, sw), X + sum(1 for t in sw if t == 'X'), X


def swd(vec, line, sw):
    word = {'O': 'open', 'C': 'closed', 'X': 'crossed'}
    tv = sw[vec[0]]
    ts = sw[line[0]]
    return 'vector %s, scalar %s' % (word[tv], word[ts])


def name(vec, line, n):
    tri = '-'.join(str(x) for x in sorted(lab(m, n) for m in vec))
    return '%s with %s' % (tri, line_str(line, n))


RESULTS = {}
out('1. without S: every triangle through the start, with V, C, U\', P4 and P5, under three readings of P6')
for n in (7, 8, 9):
    vecs = [(0, a, b) for a in range(1, n) for b in range(a + 1, n)]
    for p6, label in ((None, 'R0, no P6'), ('scalar', 'R1, the mirror keeps the scalar'),
                      ('both', 'R2, the mirror keeps the scalar and the vector')):
        ds = [d for d in candidates(n, vecs, p6) if d[3] == 1]
        m = min(d[4] for d in ds)
        f = sorted([d for d in ds if d[4] == m], key=lambda d: name(d[0], d[1], n))
        RESULTS[(n, p6)] = f
        out('   %d marks, %s: %d drawings meet the premises other than P5; the fewest %d, on %d:' % (
            n, label, len(ds), m, len(f)))
        for vec, line, sw, k, Xf, Xc in f:
            k2, X2 = walk_engine(n, [vec, line], sw)
            assert (k2, X2) == (1, Xf)
            out('    %s; %s; %d crossings (%d of chords); second engine: %d curve, %d crossings' % (
                name(vec, line, n), swd(vec, line, sw), Xf, Xc, k2, X2))

out('\n2. the two engines on every drawing considered on nine marks under R0')
vecs9 = [(0, a, b) for a in range(1, 9) for b in range(a + 1, 9)]
tot = ones = 0
for vec, line, sw, k, Xf, Xc in candidates(9, vecs9, None):
    k2, X2 = walk_engine(9, [vec, line], sw)
    assert (k, Xf) == (k2, X2), (vec, line, sw, k, Xf, k2, X2)
    tot += 1
    ones += (k == 1)
out('   %d drawings (each line with each of the nine settings): curves and crossings agree on all; %d in one stroke'
    % (tot, ones))

out('\n3. the drawings that Proposition 2.29 gives on nine marks without S')
reported = {('2-5-9', '1-6-3-8'), ('2-6-9', '1-4-8-5'), ('2-7-9', '1-3-8-6'), ('2-7-9', '1-4-8-5'),
            ('3-7-9', '1-4-8-5'), ('4-7-9', '1-6-3-8')}
r1 = {tuple(name(d[0], d[1], 9).split(' with ')) for d in RESULTS[(9, 'scalar')]}
r2 = {tuple(name(d[0], d[1], 9).split(' with ')) for d in RESULTS[(9, 'both')]}
all_open = all(set(t for t in d[2] if t) == {'O'} for d in RESULTS[(9, 'scalar')])
out('   R1 on nine marks equals the six reported: %s; every switch open in all six: %s; all at 9: %s' % (
    r1 == reported, all_open, {d[4] for d in RESULTS[(9, 'scalar')]} == {9}))
out('   R2 on nine marks equals the two on 9-2-7: %s (%s)' % (
    r2 == {x for x in reported if x[0] == '2-7-9'}, sorted(r2)))
assert r1 == reported and all_open and r2 == {x for x in reported if x[0] == '2-7-9'}

out('\n4. the reading section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py used')
txt = open('outputs/section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.out.txt', encoding='utf-8').read()
blk = txt.split('without S, on 9 marks')[1].split('\n\n')[0]
u10set = set(re.findall(r'vector (\d-\d-\d), scalar (\d-\d-\d-\d)', blk))
out('   section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py, without S on nine marks, prints %d drawings: %s' % (len(u10set), sorted(u10set)))
out('   equal to R1: %s; equal to R2: %s' % (u10set == r1, u10set == r2))
assert u10set == r1
src = open('section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py', encoding='utf-8').read()
p6tests = re.findall(r'if P6_on and not mirror_keeps\((\w+), n\)', src)
out('   section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py\'s test for P6 is applied to: %s (the scalar\'s variable in its loop is "line")' % p6tests)
for n in (7, 8):
    same = [name(d[0], d[1], n) for d in RESULTS[(n, 'scalar')]] == [name(d[0], d[1], n) for d in RESULTS[(n, 'both')]]
    out('   on %d marks R1 and R2 leave the same drawings: %s' % (n, same))

out('\n5. where else the reading can matter')
for n, vec, what in ((9, (0, 3, 6), 'the triangle 3-6-9, the vector of Theorem 2.27 and of the other items'),
                     (25, (0, 5, 10, 15, 20), 'the pentagon 25-5-10-15-20 (the item on V)'),
                     (25, (0, 10, 20, 5, 15), 'the pentagram 25-10-20-5-15')):
    out('   the mirror through the start keeps %s: %s' % (what, mirror_keeps(vec, n)))
    assert mirror_keeps(vec, n)
for n in (7, 8, 9):
    kept = [v for v in [(0, a, b) for a in range(1, n) for b in range(a + 1, n)] if mirror_keeps(v, n)]
    out('   %d marks: the triangles through the start that the mirror keeps: %s (of %d)' % (
        n, ['-'.join(str(x) for x in sorted(lab(m, n) for m in v)) for v in kept], (n - 1) * (n - 2) // 2))
