"""Does "the graph has one reading" go with the fewest crossings beyond nine marks? (27 December 2026)

Stated before the run. On nine marks the graph of a line of class A divides in exactly one way into a closed line
through all the marks, a triangle on every third mark of that line and one closed line through the other marks,
and the graph of a line of class B in nine ways (section_14_8_the_parts_read_from_the_graph_a_torus_premise_and_one_segment_removed, T6). The test: on twelve marks, with the triangle on
every fourth mark, the same count for every admissible line of Definition 2.30 (one stroke with every switch open,
not the polygon; 2,083 lines, the fewest crossings 19 on three, Proposition 2.31). A positive answer would be: the
admissible lines with one reading are the lines with the fewest crossings. On fifteen and eighteen marks only the
lines with E_3 are read (from data/section_14_8_the_lines_on_fifteen_marks_from_mark_1.raw.out.txt and
data/section_14_8_the_lines_on_eighteen_marks_by_parts/),
which include every line with the fewest crossings; there the test can only fail.

A reading: a closed line H through all n marks made of segments of the graph, three marks at every (n/3)-th place
of H joined in pairs by segments, and the segments left forming one closed line through the other n - 3 marks.
The graphs of admissible lines have no two segments on one pair of marks (Lemma 2.23), which is checked.
Marks are 0..n-1 with the triangle 0, n/3, 2n/3. Exact: integers only.
"""
import glob
import time
from collections import Counter

from section_14_8_library_the_drawings_of_definitions_2_1_and_2_2_on_a_second_engine import far_ends, curves, chord_crossings, closed_lines, is_polygon

T0 = time.time()


def say(*a):
    print(*a, flush=True)


def graph(n, line):
    K = n // 3
    E = set()
    def add(a, b):
        e = (min(a, b), max(a, b))
        assert e not in E, 'two segments on one pair of marks'
        E.add(e)
    for i in range(n):
        add(i, (i + 1) % n)
    add(0, K); add(K, 2 * K); add(0, 2 * K)
    for i in range(len(line)):
        add(line[i], line[(i + 1) % len(line)])
    return E


def readings(n, E):
    K = n // 3
    adj = {v: set() for v in range(n)}
    for a, b in E:
        adj[a].add(b); adj[b].add(a)
    count = 0
    hams = 0
    path = [0]
    on = [False] * n
    on[0] = True

    def close():
        nonlocal count, hams
        if path[1] > path[-1]:
            return                      # each closed line once, not once in each direction
        hams += 1
        H = {(min(path[i], path[(i + 1) % n]), max(path[i], path[(i + 1) % n])) for i in range(n)}
        rest = E - H
        for i in range(K):
            t = (path[i], path[i + K], path[i + 2 * K])
            sides = {(min(t[0], t[1]), max(t[0], t[1])), (min(t[1], t[2]), max(t[1], t[2])), (min(t[0], t[2]), max(t[0], t[2]))}
            if not sides <= rest:
                continue
            L = rest - sides
            nb = {}
            for a, b in L:
                nb.setdefault(a, []).append(b); nb.setdefault(b, []).append(a)
            if len(nb) != n - 3 or any(len(x) != 2 for x in nb.values()) or any(v in nb for v in t):
                continue
            s = next(iter(nb)); prev, cur, steps = None, s, 0
            while True:
                x, y = nb[cur]
                nxt = x if x != prev else y
                prev, cur = cur, nxt
                steps += 1
                if cur == s:
                    break
            if steps == n - 3:
                count += 1

    def rec():
        v = path[-1]
        if len(path) == n:
            if 0 in adj[v]:
                close()
            return
        for w in adj[v]:
            if not on[w]:
                on[w] = True; path.append(w)
                rec()
                path.pop(); on[w] = False

    rec()
    return count, hams


def paper_names(n, line):
    return '-'.join(str(n if k == 0 else k) for k in line)


# nine marks: the check against c2b
say('NINE MARKS: the six admissible lines')
n = 9
six = [k for k in range(1, 9) if k % 3]
for line in closed_lines(tuple(six)):
    if is_polygon(line):
        continue
    lines = [(3, 6, 9), line]
    if len(curves(n, far_ends(n, lines), {k: 'O' for k in range(1, 10)})) != 1:
        continue
    r, h = readings(n, graph(n, [k % 9 for k in line]))
    say('   %s crossings %d: readings %d (closed lines through nine marks in the graph: %d)' % ('-'.join(map(str, line)), chord_crossings(n, lines), r, h))

# twelve marks: every admissible line
say()
say('TWELVE MARKS: every admissible line')
n = 12
marks = tuple(k for k in range(1, 13) if k % 4)
tri = (4, 8, 12)
allopen = {k: 'O' for k in range(1, 13)}
rows = []
nlines = 0
for line in closed_lines(marks):
    nlines += 1
    if is_polygon(line):
        continue
    lines = [tri, line]
    if len(curves(n, far_ends(n, lines), allopen)) != 1:
        continue
    X = chord_crossings(n, lines)
    r, h = readings(n, graph(n, [k % 12 for k in line]))
    rows.append((X, r, h, line))
say('   closed lines through the nine marks: %d | admissible: %d | crossings from %d to %d' % (nlines, len(rows), min(x[0] for x in rows), max(x[0] for x in rows)))
say('   readings -> admissible lines:', dict(sorted(Counter(x[1] for x in rows).items())))
one = [x for x in rows if x[1] == 1]
say('   admissible lines with one reading: %d | their crossings -> lines: %s' % (len(one), dict(sorted(Counter(x[0] for x in one).items()))))
fewest = min(x[0] for x in rows)
say('   the lines with the fewest crossings, %d: %s' % (fewest, [(paper_names(n, [k % 12 for k in x[3]]), 'readings %d' % x[1]) for x in rows if x[0] == fewest]))
say('   readings of the lines with at most 21 crossings, (crossings, readings) -> lines:', dict(sorted(Counter((x[0], x[1]) for x in rows if x[0] <= 21).items())))
say('   the fewest crossings among the lines with one reading: %d | the most: %d' % (min(x[0] for x in one), max(x[0] for x in one)))
say('   seconds so far: %.1f' % (time.time() - T0))

# fifteen and eighteen marks: the lines with E_3
for n, files in ((15, ['data/section_14_8_the_lines_on_fifteen_marks_from_mark_1.raw.out.txt']), (18, sorted(glob.glob('data/section_14_8_the_lines_on_eighteen_marks_by_parts/chunk_*.out.txt')))):
    say()
    say('%d MARKS: the lines with E_3 (E4: also E_4), read from %d output file(s)' % (n, len(files)))
    seen = {}
    for f in files:
        for ln in open(f):
            w = ln.split()
            if len(w) >= 3 and w[0] in ('E3', 'E4') and '-' in w[2]:
                seen[w[2]] = (int(w[1]), w[0])
    for txt, (X, kind) in sorted(seen.items(), key=lambda kv: (kv[1][0], kv[0])):
        line = [int(k) for k in txt.split('-')]
        t1 = time.time()
        r, h = readings(n, graph(n, line))
        say('   %s %d crossings %s: readings %d (closed lines through all marks in the graph: %d) %.1f s' % (kind, X, txt, r, h, time.time() - t1))
say('seconds: %.1f' % (time.time() - T0))
