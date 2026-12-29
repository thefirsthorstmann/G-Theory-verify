"""Proposition F1 of Section 14.8, checked with an engine of its own (27 December 2026).

Statement under test (26 December 2026): with every switch open (Definition 2.2) the figure, the circle of
nine marks with the triangle 3-6-9 and the line 1-4-2-8-5-7, is one stroke of eighteen segments in which arcs and
chords alternate, so that the nine arcs of the circle are complete only at the seventeenth or eighteenth segment;
of 512 choices of two switches at the nine marks 252 are one stroke, and of the 19,683 choices of the three
switches 8,668 are.

What the program does, in order:
 0. validates the engine against published counts of version 8 (Propositions 2.8 and 2.29, Theorem 2.27);
 1. traces the figure with every switch open;
 2. counts the one-stroke settings over each pair of switch kinds and over all three;
 3. tests the lemma: a closed curve alternates arcs and chords exactly when no switch on it is closed;
 4. tests the timing: over the 36 timed drawings of a stroke (18 starts, 2 directions) the nine arcs are complete
    only at segment 17 or 18 exactly when the stroke alternates;
 5. compares the six lines of A and B (the same statements hold for each: shared, so they select nothing);
 6. tests the alternation as a premise in place of U': S, V, C as on nine marks with 3-6-9, no closed switch at
    any mark, the switches otherwise free, one stroke, and the count of Proposition 2.8 (chords and crossed
    switches); with and without P6;
 7. the settings of U' on the figure's own line, and the completion orders of the three parts.
"""
from collections import Counter
from itertools import product

from section_14_8_library_the_drawings_of_definitions_2_1_and_2_2_on_a_second_engine import (far_ends, curves, chord_crossings, closed_lines, is_polygon, name, chords_of)

N = 9
TRI = (3, 6, 9)
SIX = (1, 2, 4, 5, 7, 8)
ENNEAGRAM = (1, 4, 2, 8, 5, 7)
A = [(1, 4, 2, 8, 5, 7), (1, 4, 7, 5, 2, 8), (1, 7, 4, 2, 5, 8)]
B = [(1, 4, 7, 2, 8, 5), (1, 4, 8, 5, 2, 7), (1, 5, 2, 8, 4, 7)]
MARKS = list(range(1, N + 1))


def canon(line):
    m = len(line)
    i = line.index(min(line))
    f = tuple(line[(i + t) % m] for t in range(m))
    b = tuple(line[(i - t) % m] for t in range(m))
    return min(f, b)


def mirror(line):
    return canon(tuple(9 if k == 9 else 9 - k for k in line))


def say(*a):
    print(*a, flush=True)


def kinds(segs):
    return ['arc' if s[0][0] == 'arc' else 'chord' for s in segs]


def from_top(segs):
    """The stroke written from the top mark, leaving along the arc 9-1."""
    L = len(segs)
    for i, (seg, frm, to) in enumerate(segs):
        if seg == ('arc', 9):
            if (frm, to) == (9, 1):
                return segs[i:] + segs[:i]
            rev = [(sg, t, f) for sg, f, t in reversed(segs)]
            j = [x[0] for x in rev].index(('arc', 9))
            return rev[j:] + rev[:j]
    raise AssertionError


def alternates(segs):
    k = kinds(segs)
    L = len(k)
    return all(k[i] != k[(i + 1) % L] for i in range(L))


def circle_completion_range(segs):
    """Least and greatest position, over every start and both directions, of the last arc of the stroke."""
    k = kinds(segs)
    L = len(k)
    pos = []
    for r in range(L):
        for seq in (k[r:] + k[:r], (k[r:] + k[:r])[::-1]):
            pos.append(max(i + 1 for i, x in enumerate(seq) if x == 'arc'))
    return min(pos), max(pos)


lines60 = closed_lines(SIX)
lines59 = [l for l in lines60 if not is_polygon(l)]
assert len(lines60) == 60 and len(lines59) == 59
FE = {l: far_ends(N, [TRI, l]) for l in lines60}
XCH = {l: chord_crossings(N, [TRI, l]) for l in lines60}
allO = {k: 'O' for k in MARKS}

# ---------------------------------------------------------------- 0. the engine against the published counts
one_open = [l for l in lines59 if len(curves(N, FE[l], allO)) == 1]
say('0a. lines of the 59 drawn in one stroke with every switch open:', len(one_open),
    '| they are A and B:', sorted(one_open) == sorted(canon(l) for l in A + B),
    '| crossings on A:', sorted({XCH[canon(l)] for l in A}), 'on B:', sorted({XCH[canon(l)] for l in B}))
uprime = Counter()
best = Counter()
for l in lines59:
    for sv, ss in product('COX', repeat=2):
        sw = {k: (sv if k in TRI else ss) for k in MARKS}
        if len(curves(N, FE[l], sw)) == 1:
            uprime[(sv, ss)] += 1
            best[XCH[l] + sum(1 for k in MARKS if sw[k] == 'X')] += 1
say('0b. under U\' (one switch on 3-6-9, one on the six marks), drawings in one stroke of the 531:',
    sum(uprime.values()), '| by (vector, scalar):', dict(sorted(uprime.items())),
    '| crossings present:', sorted(best), '| at 15:', best[15])

# ---------------------------------------------------------------- 1. the figure with every switch open
fe = FE[canon(ENNEAGRAM)]
cs = curves(N, fe, allO)
say('1a. the figure with every switch open: closed curves, by segments:', sorted(len(c) for c in cs))
stroke = cs[0]
st = from_top(stroke)
walk = [st[0][1]] + [x[2] for x in st]
assert all(st[i][2] == st[(i + 1) % 18][1] for i in range(18))
say('1b. the stroke from the top:', '-'.join(map(str, walk)),
    '| equal to the earlier count, 9-1-7-8-5-4-1-2-8-9-6-7-5-6-3-4-2-3-9:',
    '-'.join(map(str, walk)) == '9-1-7-8-5-4-1-2-8-9-6-7-5-6-3-4-2-3-9')
say('1c. arcs and chords alternate along it:', alternates(stroke),
    '| the nine arcs complete, over the 36 timed drawings, at segment (least, greatest):', circle_completion_range(stroke))
say('1d. every switch closed: curves by segments:', sorted(len(c) for c in curves(N, fe, {k: 'C' for k in MARKS})),
    '| every switch crossed:', sorted(len(c) for c in curves(N, fe, {k: 'X' for k in MARKS})))

# ---------------------------------------------------------------- 2. the counts over the switches
for kindset in ('OX', 'OC', 'CX', 'COX'):
    c = Counter()
    for choice in product(kindset, repeat=N):
        c[len(curves(N, fe, dict(zip(MARKS, choice))))] += 1
    say('2. the figure\'s line, switches drawn from', kindset, ':', len(kindset) ** N, 'settings; closed curves -> settings:',
        dict(sorted(c.items())))

# ---------------------------------------------------------------- 3 and 4. the lemma and the timing
tot = Counter()
for choice in product('COX', repeat=N):
    sw = dict(zip(MARKS, choice))
    cv = curves(N, fe, sw)
    noclosed = 'C' not in choice
    allalt = all(alternates(c) for c in cv)
    tot[('no closed switch', noclosed, 'every curve alternates', allalt)] += 1
    if len(cv) == 1:
        lo, hi = circle_completion_range(cv[0])
        tot[('one stroke', 'alternates', allalt, 'arcs complete only at 17 or 18', lo >= 17)] += 1
for key in sorted(tot, key=str):
    say('3-4.', key, '->', tot[key])

# ---------------------------------------------------------------- 5. the six lines of A and B
for nm_, group in (('A', A), ('B', B)):
    for l in group:
        c = curves(N, FE[canon(l)], allO)
        s = from_top(c[0])
        ty = ''.join('o' if x[0][0] == 'arc' else ('T' if x[0][1] in TRI else 'L') for x in s)
        res = Counter()
        for r in range(18):
            for seq in (ty[r:] + ty[:r], (ty[r:] + ty[:r])[::-1]):
                done = tuple(max(i + 1 for i, x in enumerate(seq) if x == t) for t in 'LTo')
                res[done] += 1
        first_latest = max(min(k) for k in res)
        orders = Counter()
        for k, v in res.items():
            orders[''.join(nm2 for _, nm2 in sorted(zip(k, ('line', 'triangle', 'circle'))))] += v
        say('5.', nm_, name(l), '| one stroke:', len(c) == 1, '| alternates:', alternates(c[0]),
            '| arcs complete at (least, greatest):', circle_completion_range(c[0]),
            '| segment types from the top (o arc, L line chord, T triangle side):', ty,
            '| latest first completion:', first_latest, '| orders of completion:', dict(sorted(orders.items())))

# ---------------------------------------------------------------- 6. the alternation in place of U'
rows = []
for l in lines59:
    for choice in product('OX', repeat=N):
        sw = dict(zip(MARKS, choice))
        if len(curves(N, FE[l], sw)) == 1:
            rows.append((XCH[l] + choice.count('X'), l, ''.join(choice)))
rows.sort()
fewest = rows[0][0]
say('6a. no closed switch at any mark, switches otherwise free, one stroke: drawings', len(rows),
    '| fewest crossings (chords and crossed switches):', fewest,
    '| drawings there:', [(name(l), s) for x, l, s in rows if x == fewest])
rows6 = [r for r in rows if mirror(r[1]) == r[1]]
f6 = rows6[0][0]
say('6b. the same with P6 (the mirror keeps the line):', len(rows6), '| fewest:', f6,
    '| drawings there:', [(name(l), s) for x, l, s in rows6 if x == f6])
say('6c. the enneagram with every switch open has 15; so the alternation in place of U\' leaves',
    'the enneagram' if fewest == 15 and all(l == canon(ENNEAGRAM) for x, l, s in rows6 if x == f6) else 'other drawings')
rows3 = []
for l in lines59:
    for choice in product('COX', repeat=N):
        sw = dict(zip(MARKS, choice))
        if len(curves(N, FE[l], sw)) == 1:
            rows3.append((XCH[l] + choice.count('X'), l, ''.join(choice)))
rows3.sort()
f3 = rows3[0][0]
at = [(l, s) for x, l, s in rows3 if x == f3]
say('6d. validation against Proposition 2.29 and Theorem 2.27\' (no U\'): one-stroke drawings over the 59 lines and all 19,683 settings:',
    len(rows3), '| fewest:', f3, '| lines there:', sorted({name(l) for l, s in at}), '| settings per line:',
    dict(Counter(name(l) for l, s in at)), '| closed switches per setting:', sorted({s.count('C') for l, s in at}),
    '| crossed:', sorted({s.count('X') for l, s in at}))

# ---------------------------------------------------------------- 7. U' on the figure's own line
for sv, ss in product('COX', repeat=2):
    sw = {k: (sv if k in TRI else ss) for k in MARKS}
    c = curves(N, fe, sw)
    say('7. the figure\'s line, vector', sv, 'scalar', ss, ': curves by segments', sorted(len(x) for x in c),
        '| crossings', XCH[canon(ENNEAGRAM)] + sum(1 for k in MARKS if sw[k] == 'X'))
