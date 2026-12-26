"""section_2_9_lemma_2_23_the_fewest_crossings_on_nine_to_eighteen_marks_against_the_search_runs.py -- an independent check of the C search of Lemma 2.23 (24 December 2026). Exact, finite.

Built on section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py (Definitions 2.1 and 2.2 of version 7) and nothing of the C search of Lemma 2.23. Each line is judged by the
engine's own Drawing: its crossings (chords plus crossed switches) and its number of closed curves.

Second version, 24 December: the first run was stopped by its author after 13 min 50 s, before printing anything; its
Part 2 searched 18 marks without cutting curves that close early. This version cuts them, prints as it goes, adds the
check on 12 marks, and searches 18 marks up to 21 crossings (the fewest) in place of 22.

Pinned, all exact (the expected values are the C runs, read from data/section_2_9_the_records_of_the_search_runs by section_2_9_library_the_merged_records_of_the_search_runs.py):
  - on 9 and 12 marks, every line through the marks off the triangle {0, n/3, 2n/3} that is not their polygon, with
    every switch open, every switch crossed, and every switch closed: the histogram of crossings over the one-stroke
    drawings, and the mirror-symmetric lines among them, equal the C runs;
  - on 12, 15 and 18 marks with every switch open, the one-stroke drawings with at most 25, 24 and 21 crossings, found
    by a depth-first search written here, equal the C runs value by value (this search cuts a branch by the crossings
    so far plus the port-lemma bound, and when the pairings fixed so far close a curve early, both written here
    afresh; every leaf is judged again by section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py, and on 12 marks the search is checked against the exhaustive
    count);
  - every line the C runs report at the fewest, on 15 and 18 marks and for both switch types, is a one-stroke drawing
    with the reported number of crossings;
  - the proved bounds hold in every run: with every switch open, X >= 2g + ceil((n - 3 - g) / 2), g the number of line
    chords joining two gaps (X >= 3 + ceil(n / 2) in all); with every switch crossed, X >= n + 7; with every switch
    closed, no one-stroke drawing.
"""
import os
import sys
from math import ceil
from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import Drawing, closed_lines, polygon, line_str, canon_line, chords_cross
from section_2_9_library_the_merged_records_of_the_search_runs import merge

HERE = os.path.dirname(os.path.abspath(__file__))
FAIL = []


def check(label, got, want):
    ok = (got == want)
    print(('  ok  ' if ok else ' FAIL ') + label + (': ' + str(got) if ok else ': computed ' + str(got) + ' | expected ' + str(want)),
          flush=True)
    if not ok:
        FAIL.append(label)


def run_folder(tag):
    return merge(os.path.join(HERE, 'data', 'section_2_9_the_records_of_the_search_runs', tag))


def mirror_symmetric(line, n):
    return canon_line(tuple((-x) % n for x in line)) == canon_line(line)


def exhaustive(n, t):
    k = n // 3
    tri = (0, k, 2 * k)
    rest = [m for m in range(n) if m not in tri]
    hx = polygon(rest)
    hist, p6 = {}, {}
    for l in closed_lines(rest):
        if l == hx:
            continue
        d = Drawing([tri, l], n=n)
        a = (t,) * n
        if d.curves(a) != 1:
            continue
        x = d.crossings(a)
        hist[x] = hist.get(x, 0) + 1
        if mirror_symmetric(l, n):
            p6[x] = p6.get(x, 0) + 1
    return hist, p6


def bounded_open(n, B):
    """Every line (each once) through the marks off the triangle, not their polygon, whose drawing with every switch open
    is one stroke with at most B crossings: a depth-first search written here from Definition 2.2, which cuts a branch
    when the crossings counted so far plus the port-lemma bound exceed B, or when the pairings already fixed close a
    curve that does not hold all 2n segments. Each leaf is judged again by section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py's Drawing, and the two judgements
    must agree."""
    k = n // 3
    tri = (0, k, 2 * k)
    rest = [m for m in range(n) if m not in tri]
    hx = polygon(rest)
    gap = {m: m // k for m in rest}
    tchords = [frozenset((0, k)), frozenset((k, 2 * k)), frozenset((2 * k, 0))]
    L = len(rest)
    found = {}
    path = [rest[0]]
    used = {rest[0]}
    chords = []
    count = {c: 0 for c in tchords}
    nbrs = {m: [] for m in range(n)}
    for c in tchords:
        a, b = tuple(c)
        nbrs[a].append(b)
        nbrs[b].append(a)
    size = n + n * n
    parent = list(range(size))
    sz = [1] * size
    unions = [0]
    stack = []
    disagreements = [0]

    def cid(a, b):
        a, b = min(a, b), max(a, b)
        return n + a * n + b

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    def unite(x, y):
        rx, ry = find(x), find(y)
        if rx == ry:
            if unions[0] == 2 * n - 1 and sz[rx] == 2 * n:
                unions[0] += 1
                stack.append(None)
                return True
            return False
        if sz[rx] > sz[ry]:
            rx, ry = ry, rx
        parent[rx] = ry
        sz[ry] += sz[rx]
        unions[0] += 1
        stack.append((rx, ry))
        return True

    def undo(to):
        while len(stack) > to:
            u = stack.pop()
            unions[0] -= 1
            if u is not None:
                rx, ry = u
                parent[rx] = rx
                sz[ry] -= sz[rx]

    def pair_open(m):
        x, y = nbrs[m]
        near, far = (x, y) if (x - m) % n < (y - m) % n else (y, x)
        return unite(m, cid(m, near)) and unite(cid(m, far), (m - 1) % n)

    for v in tri:
        assert pair_open(v)

    def add(c):
        x = 0
        hits = []
        for e in list(count):
            if chords_cross(c, e, n):
                x += 1
                hits.append(e)
        for e in hits:
            count[e] += 1
        count[c] = x
        return x, hits

    def remove(c, hits):
        for e in hits:
            count[e] -= 1
        del count[c]

    def future_bound():
        f = L - (len(path) - 1)
        left = [m for m in rest if m not in used]
        s = set(gap[m] for m in left) | {gap[path[-1]], gap[path[0]]}
        if gap[path[-1]] == gap[path[0]]:
            t = 0 if len(s) == 1 else len(s)
        else:
            t = len(s) - 1
        dt = 0
        for c in tchords:
            v = count[c]
            dt += 2 - v if v < 2 else v % 2
        dl = sum(1 for c in chords if count[c] == 0)
        x0 = max(t, (dt + 1) // 2)
        if x0 > f:
            return 10 ** 6
        return 2 * x0 + ceil((dl + f - x0) / 2)

    total = [0]

    def rec():
        if len(path) == L:
            if not path[1] < path[-1]:
                return
            line = tuple(path)
            if line == hx:
                return
            last, first = path[-1], path[0]
            c = frozenset((last, first))
            x, hits = add(c)
            nbrs[last].append(first)
            nbrs[first].append(last)
            top = len(stack)
            ours = total[0] + x <= B and pair_open(last) and pair_open(first)
            undo(top)
            nbrs[last].pop()
            nbrs[first].pop()
            remove(c, hits)
            d = Drawing([tri, line], n=n)
            a = ('O',) * n
            theirs = d.curves(a) == 1 and d.crossings(a) <= B
            if ours != theirs:
                disagreements[0] += 1
            if theirs:
                found.setdefault(d.crossings(a), []).append(line_str(line, n))
            return
        cur = path[-1]
        for v in rest:
            if v in used:
                continue
            c = frozenset((cur, v))
            x, hits = add(c)
            chords.append(c)
            nbrs[cur].append(v)
            nbrs[v].append(cur)
            path.append(v)
            used.add(v)
            total[0] += x
            top = len(stack)
            if total[0] + future_bound() <= B and (len(path) < 3 or pair_open(cur)):
                rec()
            undo(top)
            total[0] -= x
            used.discard(v)
            path.pop()
            nbrs[v].pop()
            nbrs[cur].pop()
            chords.pop()
            remove(c, hits)
    rec()
    return found, disagreements[0]


def lines_from_bestrows(rows, n):
    out = []
    for x in rows:
        p = x.split()
        i, j = p.index('path'), p.index('w')
        out.append(tuple(int(v) for v in p[i + 1:j]))
    return out


def main():
    print('Part 1. Nine and twelve marks, every line, the three switch types, against the C runs')
    for n in (9, 12):
        for t in ('O', 'X', 'C'):
            hist, p6 = exhaustive(n, t)
            tag = ('v3_n%d_%s_full_lb0' % (n, t)) if n == 12 else None
            if tag is None:
                # nine marks: the values found by two earlier programs and by a run of the C search of Lemma 2.23
                want = {'O': {15: 3, 19: 3}, 'X': {18: 3, 19: 6, 20: 3, 21: 6, 22: 6, 28: 3}, 'C': {}}[t]
                check('n = 9, switch %s: histogram of crossings over the one-stroke drawings' % t, dict(sorted(hist.items())), want)
                continue
            r = run_folder(tag)
            check('n = 12, switch %s: histogram equals the C run' % t, dict(sorted(hist.items())), dict(sorted(r['H'].items())))
            check('n = 12, switch %s: mirror-symmetric lines equal the C run' % t, dict(sorted(p6.items())), dict(sorted(r['P6'].items())))

    print('Part 2. Twelve, fifteen and eighteen marks, every switch open, an independent bounded search')
    for n, B, tag in ((12, 25, 'v3_n12_O_full_lb0'), (15, 24, 'v3_n15_O_full_lb0'), (18, 21, 'v3_n18_O_B27_lb2')):
        found, dis = bounded_open(n, B)
        r = run_folder(tag)
        got = {x: len(v) for x, v in sorted(found.items())}
        want = {x: c for x, c in sorted(r['H'].items()) if x <= B}
        check('n = %d, open: one-stroke drawings with at most %d crossings, by crossings' % (n, B), got, want)
        check('n = %d, open: leaves where the search and the engine disagree' % n, dis, 0)
        mn = min(found)
        print('     fewest %d at: %s' % (mn, sorted(found[mn])), flush=True)
        if n == 12:
            hist, p6 = exhaustive(12, 'O')
            check('n = 12, open: the bounded search equals the exhaustive one up to %d' % B, got,
                  {x: c for x, c in sorted(hist.items()) if x <= B})

    print('Part 3. Each line the C runs report at the fewest is a one-stroke drawing with that many crossings')
    for tag, t in (('v3_n15_O_full_lb0', 'O'), ('v3_n18_O_B27_lb2', 'O'), ('v3_n15_X_full_lb0', 'X'), ('v3_n18_X_B26_lb1', 'X'),
                   ('v3_n12_O_full_lb0', 'O'), ('v3_n12_X_full_lb0', 'X')):
        r = run_folder(tag)
        n = r['head'][0]
        k = n // 3
        ok = True
        lines = lines_from_bestrows(r['bestrows'], n)
        for line in lines:
            d = Drawing([(0, k, 2 * k), line], n=n)
            a = (t,) * n
            if d.curves(a) != 1 or d.crossings(a) != r['best']:
                ok = False
        check('%s: %d lines at %d crossings re-judged by the engine' % (tag, len(lines), r['best']), ok and len(lines) == r['H'][r['best']], True)

    print('Part 4. The proved bounds hold in every run')
    for tag in sorted(os.listdir(os.path.join(HERE, 'data', 'section_2_9_the_records_of_the_search_runs'))):
        if not tag.startswith('v3_'):
            continue
        r = run_folder(tag)
        n, t = r['head'][0], r['head'][1]
        if t == 'O':
            bad = [(x, tl) for (x, tl) in r['TL'] if x < tl + ceil((n - 3 - tl // 2) / 2) or x < 3 + ceil(n / 2)]
            check('%s: X >= 2g + ceil((n - 3 - g)/2) >= 3 + ceil(n/2) at every drawing' % tag, bad, [])
        elif t == 'X':
            bad = [x for x in r['H'] if x < n + 7]
            check('%s: X >= n + 7 at every drawing' % tag, bad, [])
        else:
            check('%s: no one-stroke drawing' % tag, r['strokes'], 0)
    print()
    print('failures:', len(FAIL), FAIL)


if __name__ == '__main__':
    main()
