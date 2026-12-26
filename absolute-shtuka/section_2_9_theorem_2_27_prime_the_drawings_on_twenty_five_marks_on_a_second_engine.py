"""The drawings on twenty-five marks of section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py
(the need for V), recomputed on the Drawing of section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py
(24 December 2026).

section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py found drawings in one stroke under U′ on twenty-five marks, with the pentagon 25-5-10-15-20 or the pentagram
25-10-20-5-15 as the vector and a closed line through the other twenty marks, using section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py's own curve count. This file
recomputes them with the Drawing class of section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py, this folder's first engine, written from Definitions 2.1 and
2.2 without reading section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py.

Checked (stated before the first run):
1. The four lines section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py printed as the fewest found in its sample: on Drawing, the same number of curves (one) under the
   same switches, the same crossings, and, for the two of the half-turn kind, the mirror through 25 carrying the
   scalar to itself.
2. A fresh seeded sample of 300 closed lines through the twenty marks for each vector (100 of every kind, 100 of each
   of the two mirror kinds): section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py's count of curves (written again here) against Drawing's under all nine settings of
   U′, and the crossings.
"""
import random
from itertools import product

from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import Drawing, chords_cross, line_str

N = 25


def chords_of(line):
    k = len(line)
    return [frozenset((line[i], line[(i + 1) % k])) for i in range(k)]


def mirror_keeps(line, n):
    ch = set(chords_of(line))
    return {frozenset((-a) % n for a in c) for c in ch} == ch


def ends_of(n, lines):
    chords = []
    nbr = {m: [] for m in range(n)}
    for l in lines:
        for c in chords_of(l):
            a, b = tuple(c)
            chords.append(c)
            nbr[a].append(b)
            nbr[b].append(a)
    cid = {c: n + j for j, c in enumerate(chords)}
    ends = {}
    for m in range(n):
        x, y = nbr[m]
        near, far = (x, y) if (x - m) % n < (y - m) % n else (y, x)
        ends[m] = (m, cid[frozenset((m, near))], cid[frozenset((m, far))], (m - 1) % n)
    return n + len(chords), ends, chords


def curves(n, nseg, ends, sw):
    parent = list(range(nseg))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    comps = nseg
    for m in range(n):
        F, Nn, R, B = ends[m]
        t = sw[m]
        prs = ((F, B), (Nn, R)) if t == 'C' else ((F, Nn), (R, B)) if t == 'O' else ((F, R), (Nn, B))
        for a, b in prs:
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
                comps -= 1
    return comps


def parse(s):
    return tuple(0 if int(x) == 25 else int(x) for x in s.split('-'))


PENT, STAR = (0, 5, 10, 15, 20), (0, 10, 20, 5, 15)
printed = [
    (PENT, '1-7-18-2-17-14-11-13-16-12-9-22-24-21-19-4-6-8-3-23', 'O', 'O', 60, False),
    (PENT, '1-3-8-6-11-9-7-4-12-2-24-22-17-19-14-16-18-21-13-23', 'O', 'O', 45, True),
    (STAR, '1-3-19-17-13-11-7-12-6-9-14-24-8-4-2-22-18-16-21-23', 'O', 'O', 72, False),
    (STAR, '1-4-3-8-7-6-9-12-14-2-24-21-22-17-18-19-16-13-11-23', 'O', 'X', 60, True),
]
print('1. the four lines section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py printed, on Drawing')
for vec, s, tv, ts, want, sym in printed:
    line = parse(s)
    assert sorted(line) == [m for m in range(N) if m % 5]
    d = Drawing([vec, line], n=N)
    sw = tuple(tv if m in vec else ts for m in range(N))
    k, x = d.curves(sw), d.crossings(sw)
    ok = (k == 1 and x == want and (mirror_keeps(line, N) if sym else True))
    print('   vector %s, scalar %s, vector %s, scalar %s: curves %d, crossings %d (section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py: one stroke, %d); mirror keeps '
          'the scalar: %s; agrees: %s' % (line_str(vec, N), s, tv, ts, k, x, want, mirror_keeps(line, N), ok))
    assert ok

print('2. a fresh sample, both engines, all nine settings')
rng = random.Random(20261225)
off = [m for m in range(N) if m % 5]
reps = [m for m in off if m < 13]
checked = ones = 0
for vec in (PENT, STAR):
    for mode in ('every kind', 'reflected', 'half turn'):
        for t in range(100):
            if mode == 'every kind':
                pm = off[:]
                rng.shuffle(pm)
                line = tuple(pm)
            else:
                pr = reps[:]
                rng.shuffle(pr)
                r = [p if rng.random() < 0.5 else N - p for p in pr]
                neg = [(-p) % N for p in r]
                line = tuple(r + neg[::-1]) if mode == 'reflected' else tuple(r + neg)
            d = Drawing([vec, line], n=N)
            nseg, ends, chords = ends_of(N, [vec, line])
            X = sum(1 for i in range(len(chords)) for j in range(i + 1, len(chords))
                    if chords_cross(chords[i], chords[j], N))
            assert X == d.chord_crossings
            for tv, ts in product('OCX', repeat=2):
                sw = tuple(tv if m in vec else ts for m in range(N))
                k1, k2 = d.curves(sw), curves(N, nseg, ends, sw)
                assert k1 == k2
                checked += 1
                ones += (k1 == 1)
print('   %d drawings checked; the two engines agree on every count of curves and of crossings; %d in one stroke' % (
    checked, ones))
