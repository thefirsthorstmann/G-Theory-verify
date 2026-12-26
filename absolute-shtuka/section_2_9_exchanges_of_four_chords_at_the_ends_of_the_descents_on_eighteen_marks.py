"""Exchanges of at most four chords at the ends of the descents on eighteen marks (24 December 2026).
A further check, made after the runs of section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks.py and section_2_9_the_exchange_description_on_eighteen_marks.py, and not among the runs fixed in advance for Definition 2.30.

On 9, 12 and 15 marks section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks.py found that the lines with no exchange of at most four chords that keeps one stroke and lowers
the crossings are exactly the lines with the fewest crossings (E_4 = P5). On 18 marks section_2_9_the_exchange_description_on_eighteen_marks.py's 2,000 descents by exchanges
of at most three chords (seed 20261225) ended at 21 crossings 1,972 times and at 26 or 29 crossings 28 times; section_2_9_the_exchange_description_on_eighteen_marks.py did not
print the end lines. This program replays those descents exactly (the same seed and the same sequence of calls) and
asks of every end line with more than 21 crossings whether an exchange of at most four chords keeps one stroke and
lowers the crossings.

Builds on section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py (the setting, admissibility, X, the random admissible lines) and section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks.py (the exchanges of at most three chords
and the descent).

Exchanges of at most four chords are enumerated by removing every set of four chords of the line, which leaves four
paths, and joining the paths in every cyclic order and orientation; every line that shares at least m - 4 chords with
the line arises so, each exchange of two or three chords included, and the candidates are compared by chord sets.

Checked:
1. On twelve marks, for 300 random admissible lines (seed 20261231), the lines found within four chords equal the lines
   sharing at least m - 4 chords among all 20,160 lines, and those within three chords equal section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks.py's exchanges.
2. The six lines on fifteen marks that section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks.py printed with d = 4 have no lowering exchange of at most three chords that
   keeps one stroke, and have one of four chords.
3. The replay reproduces section_2_9_the_exchange_description_on_eighteen_marks.py's distribution of the ends: 21: 1972, 26: 27, 29: 1.
4. For each distinct end line with more than 21 crossings: the lowest crossings reachable by one exchange of at most
   four chords that keeps one stroke, and the number of such lowering exchanges.
"""
import itertools
import random
import time
from collections import Counter

import numpy as np

from section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks import (
    marks_off, admissible, X_of, random_admissible, nm, dist)
from section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks import chordset, exchanges, descend3

T0 = time.time()


def out(*a):
    print(*a, flush=True)


def stamp():
    return '%.1f s' % (time.time() - T0)


def within4(line):
    """Every line sharing at least m - 4 chords with the line and differing from it, each once, with the number of
    chords exchanged."""
    line = tuple(line)
    m = len(line)
    base = chordset(line)
    seen = {}
    for i1, i2, i3, i4 in itertools.combinations(range(m), 4):
        S1 = line[i1 + 1:i2 + 1]
        S2 = line[i2 + 1:i3 + 1]
        S3 = line[i3 + 1:i4 + 1]
        S4 = line[i4 + 1:] + line[:i1 + 1]
        for P in itertools.permutations((S2, S3, S4)):
            for o in itertools.product((False, True), repeat=3):
                c = S1 + tuple(x for seg, r in zip(P, o) for x in (seg[::-1] if r else seg))
                cs = chordset(c)
                if cs != base and cs not in seen:
                    seen[cs] = c
    res = []
    for cs, c in seen.items():
        e = m - len(base & cs)
        assert 2 <= e <= 4
        res.append((c, e))
    return res


def lowering4(line, K):
    X = X_of(line, K)
    low = []
    for c, e in within4(line):
        if admissible(c, K):
            Xc = X_of(c, K)
            if Xc < X:
                low.append((c, e, Xc))
    return X, low


# ---------------------------------------------------------------------------------------------------------------- 1
K = 4
M = marks_off(K)
m = len(M)
lines = [(M[0],) + p for p in itertools.permutations(M[1:]) if p[0] < p[-1]]
pairs = list(itertools.combinations(M, 2))
bit = {p: 1 << t for t, p in enumerate(pairs)}


def mask(l):
    v = 0
    for p in chordset(l):
        v |= bit[p]
    return v


masks = np.array([mask(l) for l in lines], dtype=np.uint64)
index = {l: t for t, l in enumerate(lines)}
adm = [t for t, l in enumerate(lines) if admissible(l, K)]
rng = random.Random(20261231)
picks = rng.sample(adm, 300)
from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import canon_line
for t in picks:
    ov = np.bitwise_count(masks & masks[t])
    near4 = {lines[u] for u in np.nonzero(ov >= m - 4)[0] if u != t}
    near3 = {lines[u] for u in np.nonzero(ov >= m - 3)[0] if u != t}
    w = within4(lines[t])
    got4 = {canon_line(c) for c, e in w}
    got3 = {canon_line(c) for c, e in w if e <= 3}
    assert got4 == near4 and got3 == near3
    assert got3 == {canon_line(c) for c, e in exchanges(lines[t])}
out('1. twelve marks, 300 random admissible lines (seed 20261231): within four chords and within three chords, the '
    'enumeration equals the lines found by shared chords among all %d lines [%s]' % (len(lines), stamp()))

# ---------------------------------------------------------------------------------------------------------------- 2
d4_15 = ['1-3-14-12-9-7-4-2-6-8-11-13', '1-3-6-8-11-13-9-7-4-2-14-12', '1-3-6-8-4-2-14-12-9-7-11-13',
         '1-3-14-11-13-4-2-6-8-12-9-7', '1-3-14-12-8-11-13-4-2-6-9-7', '1-3-7-4-2-11-13-9-6-8-14-12']
for s in d4_15:
    line = tuple(int(x) for x in s.split('-'))
    X, low = lowering4(line, 5)
    by = Counter(e for _, e, _ in low)
    assert admissible(line, 5) and by[2] == 0 and by[3] == 0 and by[4] > 0
    out('2. fifteen marks, %s (X = %d): lowering exchanges that keep one stroke: two chords 0, three chords 0, four '
        'chords %d, to X = %s' % (s, X, by[4], sorted(set(x for _, _, x in low))))
out('   [%s]' % stamp())

# ---------------------------------------------------------------------------------------------------------------- 3
K = 6
rng = random.Random(20261225)
stats = Counter()
ends = Counter()
end_lines = {}
for t in range(2000):
    s = random_admissible(K, rng, stats)
    e, st = descend3(s, K, rng)
    Xe = X_of(e, K)
    ends[Xe] += 1
    end_lines.setdefault(nm(e), [e, Xe, 0])[2] += 1
    if (t + 1) % 500 == 0:
        out('   replayed descents: %d [%s]' % (t + 1, stamp()))
out('3. the replay of section_2_9_the_exchange_description_on_eighteen_marks.py\'s 2,000 descents on eighteen marks: X at the end: %s; distinct end lines: %d' % (
    dist(ends), len(end_lines)))
assert dict(ends) == {21: 1972, 26: 27, 29: 1}

# ---------------------------------------------------------------------------------------------------------------- 4
high = sorted((v for v in end_lines.values() if v[1] > 21), key=lambda v: (v[1], nm(v[0])))
out('4. the %d distinct end lines with more than 21 crossings, each tested by every exchange of at most four chords:' %
    len(high))
none4 = 0
for e, Xe, cnt in high:
    X, low = lowering4(e, K)
    assert X == Xe
    by = Counter(x for _, x, _ in low)
    best = min((x for _, _, x in low), default=None)
    if not low:
        none4 += 1
    out('   %s X = %d (reached by %d descents): lowering exchanges that keep one stroke: two chords %d, three chords %d, '
        'four chords %d; the lowest X reached %s [%s]' % (nm(e), Xe, cnt, by[2], by[3], by[4], best, stamp()))
out('   end lines with no lowering exchange of at most four chords: %d of %d' % (none4, len(high)))
low21 = sorted(v[2] for v in end_lines.values() if v[1] == 21)
out('   end lines with 21 crossings: %d, reached by %s descents' % (len(low21), low21))
out('runtime %s' % stamp())
