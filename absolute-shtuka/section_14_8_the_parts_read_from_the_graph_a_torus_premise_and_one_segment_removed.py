"""Further tests of the three results of 26 December as premises (27 December 2026).

Every test is stated here before the run, with what would count as a positive answer.

 T6. The parts read from the graph with the form of Definition 2.3. Among the splits of a drawing's graph into a
     closed line through nine marks, a triangle and a closed line through the six other marks (T5 of section_14_8_tests_of_the_three_results_as_premises_of_theorem_2_27),
     which have the triangle on every third mark of the closed line through nine? Each such split is a drawing of
     the setting of Proposition 2.8, and its class is found. If the figure's graph has exactly one, the circle, the
     triangle and the line are given by the graph together with clause (P-b).
 T7. A torus premise in place of P5. For each of the 42 drawings in one stroke under U' and each torus system on
     which its own pairing crosses at no mark: which of the circle, the line and the triangle wind. If one type
     occurred on class A with every switch open and on no other of the 42, it would be a candidate for a premise in
     place of P5. With seven types that can occur, some type separating one drawing from the rest is not unlikely
     by chance, so the result is a comparison found after the fact.
 T8. One segment removed. For each of the 59 lines: does the graph stay not planar with any one segment removed?
     (the C program section_14_8_the_most_faces_with_one_segment_removed.c, run over the 60 closed lines; a second count in numpy
     for three segments of the figure; the count of triangles for the figure.)
 T9. The second engine (numpy, copied unchanged from section_14_8_the_genus_and_the_torus_drawings_of_the_figure_and_of_the_seventy_drawings_with_the_triangle) on one line of each class of T3 that was not
     counted twice before.

Reads data/section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.raw.out.txt and
data/section_14_8_the_most_faces_with_one_segment_removed.raw.out.txt. Exact: integers only.

Second version, 27 December, after the first run.
The first version counted the splits of T6 by segments, so that a
chord joining two neighbouring marks and the arc between them, exchanged, gave two splits of one and the same
figure. T6 now prints both counts: by segments, and by marks (the closed line through nine as a set of pairs of
marks, with the triangle), in which such an exchange is one reading. Nothing else is changed.
"""
import itertools
import sys
import time
from collections import Counter

import numpy as np

from section_14_8_library_the_drawings_of_definitions_2_1_and_2_2_on_a_second_engine import far_ends, curves, chord_crossings, closed_lines, is_polygon, name
from section_14_8_library_the_rotation_systems_the_faces_the_classes_and_the_flat_torus_coordinates import PERM, alpha_of, faces_of, crossing_pairings, cocycles, class_of, v_of, k_of

T0 = time.time()
N = 9
TRI = (3, 6, 9)
SIX = (1, 2, 4, 5, 7, 8)
A = [(1, 4, 2, 8, 5, 7), (1, 4, 7, 5, 2, 8), (1, 7, 4, 2, 5, 8)]
B = [(1, 4, 7, 2, 8, 5), (1, 4, 8, 5, 2, 7), (1, 5, 2, 8, 4, 7)]
MARKS = list(range(1, 10))
SW = {'C': 'closed', 'O': 'open', 'X': 'crossed'}


def say(*a):
    print(*a, flush=True)


def canon(line):
    m = len(line)
    i = line.index(min(line))
    f = tuple(line[(i + t) % m] for t in range(m))
    b = tuple(line[(i - t) % m] for t in range(m))
    return min(f, b)


def images(line):
    out = set()
    for r in (0, 3, 6):
        for mir in (False, True):
            def f(k):
                k2 = (9 - k) % 9 if mir else k % 9
                k2 = (k2 + r) % 9
                return 9 if k2 == 0 else k2
            out.add(canon(tuple(f(k) for k in line)))
    return out


SYS, FACES = {}, {}
cur = None
for ln in open('data/section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.raw.out.txt'):
    w = ln.split()
    if w[0] == 'DRAWING':
        cur = w[1]
        SYS[cur] = []
    elif w[0] == 'SYSTEM':
        SYS[cur].append((int(w[1]), tuple(int(c) for c in w[2])))
    elif w[0] == 'FACES':
        FACES[cur] = {int(x.split(':')[0]): int(x.split(':')[1]) for x in w[1:] if not x.startswith('total')}

lines60 = closed_lines(SIX)
lines59 = [l for l in lines60 if not is_polygon(l)]
polygon = [l for l in lines60 if is_polygon(l)][0]
ALPHA = {name(l): alpha_of([TRI, l]) for l in lines60}
CLASS_OF = {}
reps = []
for l in lines59:
    orb = images(l)
    rep = min(orb)
    CLASS_OF[canon(l)] = name(rep)
    if rep not in reps:
        reps.append(rep)
reps.sort(key=lambda l: (chord_crossings(N, [TRI, l]), l))
assert len(reps) == 18
TAG = {name(min(images(A[0]))): 'A', name(min(images(B[0]))): 'B'}


def graph_of(alpha):
    segs = [(e // 4, alpha[e] // 4) for e in range(36) if e < alpha[e]]
    assert len(segs) == 18
    return segs


def splits(segs):
    """As in section_14_8_tests_of_the_three_results_as_premises_of_theorem_2_27: (triangle marks, the nine segments of the closed line through nine marks)."""
    at = {v: [] for v in range(9)}
    for i, (u, w) in enumerate(segs):
        at[u].append(i)
        at[w].append(i)
    out = set()
    for tri in itertools.combinations(range(18), 3):
        ms = Counter()
        for i in tri:
            ms[segs[i][0]] += 1
            ms[segs[i][1]] += 1
        if len(ms) != 3 or any(c != 2 for c in ms.values()):
            continue
        tm = set(ms)
        rest = set(range(18)) - set(tri)
        found = set()

        def rec(v, used, visited):
            if len(visited) == 9:
                for i in at[v]:
                    if i in rest and i not in used and 0 in segs[i] and v in segs[i] and v != 0:
                        found.add(frozenset(used | {i}))
                return
            for i in at[v]:
                if i not in rest or i in used:
                    continue
                w = segs[i][1] if segs[i][0] == v else segs[i][0]
                if w in visited:
                    continue
                rec(w, used | {i}, visited | {w})

        rec(0, frozenset(), frozenset({0}))
        for H in found:
            L = [i for i in rest if i not in H]
            deg = Counter()
            for i in L:
                deg[segs[i][0]] += 1
                deg[segs[i][1]] += 1
            if len(L) != 6 or set(deg) != set(range(9)) - tm or any(c != 2 for c in deg.values()):
                continue
            comp = {v: v for v in deg}

            def find(x):
                while comp[x] != x:
                    x = comp[x]
                return x

            for i in L:
                a, b = find(segs[i][0]), find(segs[i][1])
                if a != b:
                    comp[a] = b
            if len({find(v) for v in deg}) == 1:
                out.add((frozenset(tm), H, frozenset(L)))
    return out


def walk(segidx, segs, start):
    """The marks of a closed line given by its segments, in order from start."""
    adj = {}
    for i in segidx:
        u, w = segs[i]
        adj.setdefault(u, []).append(w)
        adj.setdefault(w, []).append(u)
    assert all(len(x) == 2 for x in adj.values())
    order = [start]
    prev, cur_ = None, start
    while True:
        a, b = adj[cur_]
        nxt = a if a != prev else b
        if prev is None:
            nxt = a
        if nxt == start:
            break
        order.append(nxt)
        prev, cur_ = cur_, nxt
    assert len(order) == len(adj), (order, adj)
    return order


# ------------------------------------------------------------------------------------------------------- T6
say('T6. SPLITS WITH THE TRIANGLE ON EVERY THIRD MARK OF THE CLOSED LINE THROUGH NINE: one line of each class')
say('    columns: line | crossings | splits | of these with the triangle on every third mark | the class of each such')
say('    split read as a drawing of Proposition 2.8 (P: the line of the split is the polygon of its marks)')
t6 = {}
for rep in reps:
    lab = name(rep)
    segs = graph_of(ALPHA[lab])
    sp = splits(segs)
    even = []
    bymarks = set()
    for tm, H, L in sp:
        order = walk(H, segs, 0)
        pos = {v: i for i, v in enumerate(order)}
        ps = sorted(pos[v] for v in tm)
        if not (ps[0] % 3 == ps[1] % 3 == ps[2] % 3):
            continue
        new = {v: ((pos[v] - ps[0]) % 9) or 9 for v in range(9)}       # the triangle goes to 3, 6, 9
        assert sorted(new[v] for v in tm) == [3, 6, 9]
        lorder = walk(L, segs, min(set(range(9)) - set(tm)))
        line = canon(tuple(new[v] for v in lorder))
        assert sorted(line) == list(SIX)
        even.append('P' if is_polygon(line) else CLASS_OF[line] + (' ' + TAG[CLASS_OF[line]] if CLASS_OF[line] in TAG else ''))
        bymarks.add((tm, frozenset(frozenset(segs[i]) for i in H), 'P' if is_polygon(line) else CLASS_OF[line]))
    double = 18 - len({frozenset(x) for x in segs})
    t6[lab] = (len(sp), sorted(even), len(bymarks), double)
    say('    %-12s %-2s | %2d | %2d | %d | %s' % (lab, TAG.get(lab, ''), chord_crossings(N, [TRI, rep]), len(sp), len(even), dict(Counter(even))))
    say('    %-12s    pairs of marks joined twice: %d | readings counted by marks: %d, by class %s' % ('', double, len(bymarks), dict(Counter(x[2] for x in bymarks))))
say('    classes whose graph has exactly one split with the triangle on every third mark:',
    [lab + (' ' + TAG[lab] if lab in TAG else '') for lab in t6 if len(t6[lab][1]) == 1], '| of 18')
say('    classes whose graph has exactly one reading counted by marks:', [lab + (' ' + TAG[lab] if lab in TAG else '') for lab in t6 if t6[lab][2] == 1])
say('    classes with no pair of marks joined twice:', [lab + (' ' + TAG[lab] if lab in TAG else '') + ': readings %d' % t6[lab][2] for lab in t6 if t6[lab][3] == 0])
say('    classes whose graph is also a drawing of another class:', [lab for lab in t6 if any(c not in ('P', lab, lab + ' A', lab + ' B') for c in t6[lab][1])])


# ------------------------------------------------------------------------------------------------------- T7
def dart_chord(alpha, k, j):
    v = v_of(k)
    for jj in (1, 2):
        if alpha[4 * v + jj] // 4 == v_of(j):
            return 4 * v + jj
    raise AssertionError((k, j))


def setting(vs, ss):
    return {k: (vs if k in TRI else ss) for k in MARKS}


say()
say('T7. THE 42 DRAWINGS IN ONE STROKE UNDER U-PRIME: on the torus systems on which the drawing\'s own pairing crosses')
say('    at no mark, which parts wind (C or c the circle winds or not, L or l the line, T or t the triangle)')
rows = []
for l in lines59:
    lab = name(l)
    alpha = ALPHA[lab]
    fe = far_ends(N, [TRI, l])
    X = chord_crossings(N, [TRI, l])
    tor = [code for f, code in SYS[lab] if f == 9]
    cyc = {'circle': [4 * v for v in [1, 2, 3, 4, 5, 6, 7, 8, 0]],
           'line': [dart_chord(alpha, l[i], l[(i + 1) % 6]) for i in range(6)],
           'triangle': [dart_chord(alpha, TRI[i], TRI[(i + 1) % 3]) for i in range(3)]}
    for vs in 'COX':
        for ss in 'COX':
            st = setting(vs, ss)
            if len(curves(N, fe, st)) != 1:
                continue
            types = Counter()
            for code in tor:
                cp = crossing_pairings(code)
                if any(cp[v_of(k)] == SW[st[k]] for k in MARKS):
                    continue
                tau, faces = cocycles(alpha, code)
                types[''.join((ch.upper() if class_of(cyc[n_], tau) != (0, 0) else ch) for ch, n_ in (('c', 'circle'), ('l', 'line'), ('t', 'triangle')))] += 1
            rows.append((CLASS_OF[canon(l)], SW[vs], SW[ss], X + (3 if vs == 'X' else 0) + (6 if ss == 'X' else 0), dict(sorted(types.items()))))
assert len(rows) == 42
agg = Counter()
for cl, vs, ss, X, types in rows:
    agg[(X, cl, vs, ss, tuple(sorted(types.items())))] += 1
for (X, cl, vs, ss, types), n_ in sorted(agg.items()):
    say('    class of %-12s %-2s vector %-7s scalar %-7s crossings %2d: %d drawings, each %s' % (cl, TAG.get(cl, ''), vs, ss, X, n_, dict(types)))
alltypes = sorted({t for r in rows for t in r[4]})
say('    types that occur:', alltypes)
for t in alltypes:
    have = sorted({(cl + (' ' + TAG[cl] if cl in TAG else ''), vs, ss) for cl, vs, ss, X, types in rows if t in types})
    say('    type %s occurs on %d of the 42 drawings, in %d kinds (class, vector, scalar): %s' % (t, sum(1 for r in rows if t in r[4]), len(have), have))
say('    drawings with a system on which the circle does not wind:', sum(1 for r in rows if any(t[0] == 'c' for t in r[4])),
    '| on which the line does not wind:', sum(1 for r in rows if any(t[1] == 'l' for t in r[4])),
    '| on which the triangle does not wind:', sum(1 for r in rows if any(t[2] == 't' for t in r[4])))

# ------------------------------------------------------------------------------------------------------- T8
say()
say('T8. ONE SEGMENT REMOVED: the most faces of a rotation system (10 faces: planar; 8: least genus 1; 6: least genus 2)')
RM = {}
cur = None
for ln in open('data/section_14_8_the_most_faces_with_one_segment_removed.raw.out.txt'):
    w = ln.split()
    if w[0] == 'DRAWING':
        cur = w[1]
        RM[cur] = {'whole': None, 'without': []}
    elif w[0] == 'WHOLE':
        RM[cur]['whole'] = (int(w[2]), int(w[4]))
    elif w[0] == 'WITHOUT':
        RM[cur]['without'].append((int(w[1]), int(w[2]), int(w[4]), int(w[6]), int(w[8])))
assert len(RM) == 60 and all(len(RM[x]['without']) == 18 for x in RM)
ok = True
for lab in RM:
    fm = max(FACES[lab])
    ok &= RM[lab]['whole'] == (fm, FACES[lab][fm])
say('    the whole drawings: the most faces and the number of systems that reach them equal the first enumeration, all 60:', ok)
hist = Counter()
for l in lines59:
    lab = name(l)
    hist[tuple(sorted(Counter(x[3] for x in RM[lab]['without']).items()))] += 1
say('    over the 59 lines, (most faces with a segment removed: number of segments) -> lines:')
for k_, v in sorted(hist.items()):
    say('       %s -> %d lines' % (dict(k_), v))
planar_after = [name(l) for l in lines59 if any(x[3] == 10 for x in RM[name(l)]['without'])]
say('    lines among the 59 that become planar when some one segment is removed: %d' % len(planar_after), planar_after[:12])
for rep in reps:
    lab = name(rep)
    c = Counter(x[3] for x in RM[lab]['without'])
    say('    %-12s %-2s crossings %2d: segments whose removal leaves a planar graph: %d of 18' % (lab, TAG.get(lab, ''), chord_crossings(N, [TRI, rep]), c.get(10, 0)))
say('    the polygon 1-2-4-5-7-8:', dict(Counter(x[3] for x in RM[name(polygon)]['without'])))

fig = name(A[0])
segs = graph_of(ALPHA[fig])
pairs = sorted(tuple(sorted(s)) for s in segs)
assert len(set(pairs)) == 18
adjs = {v: set() for v in range(9)}
for u, w in segs:
    adjs[u].add(w)
    adjs[w].add(u)
tri3 = [t for t in itertools.combinations(range(9), 3) if t[1] in adjs[t[0]] and t[2] in adjs[t[0]] and t[2] in adjs[t[1]]]
say('    the figure: a simple graph with the triangles', [tuple(k_of(v) for v in t) for t in tri3])
bound = []
for u, w in segs:
    t = sum(1 for tr in tri3 if not (u in tr and w in tr))
    bound.append(2 * 17 >= 3 * t + 4 * (10 - t))
say('    the figure with one segment removed: a plane drawing would have 10 faces, at most t of three sides (t the triangles left)')
say('    and the others of four or more, so 34 >= 40 - t would hold; it holds for', sum(bound), 'of the 18 segments')


def numpy_hist(alpha, gone=None):
    """The second engine of section_14_8_the_genus_and_the_torus_drawings_of_the_figure_and_of_the_seventy_drawings_with_the_triangle (the permutation e -> next(alpha[e]) built for 6^6 systems at a time, its
    cycles counted by repeated squaring of the map 'least label seen'), with one addition: the two ends of a removed
    segment are left out of the cyclic orders and count as two cycles of their own, which are subtracted."""
    g = set() if gone is None else {gone, alpha[gone]}
    tabs = []
    for v in range(9):
        tv = []
        for r in range(6):
            o = [4 * v + j for j in (0,) + PERM[r] if 4 * v + j not in g]
            tv.append({o[i]: o[(i + 1) % len(o)] for i in range(len(o))})
        tabs.append(tv)
    inner = list(range(3, 9))
    idx = np.array(list(itertools.product(range(6), repeat=6)), dtype=np.int64)
    base = np.zeros((len(idx), 36), dtype=np.int64)
    for e in g:
        base[:, e] = e
    for jx, v in enumerate(inner):
        for e in range(36):
            if e not in g and alpha[e] // 4 == v:
                col = np.array([tabs[v][r][alpha[e]] for r in range(6)], dtype=np.int64)
                base[:, e] = col[idx[:, jx]]
    hist = Counter()
    ar = np.arange(36)
    for ro in itertools.product(range(6), repeat=3):
        P = base.copy()
        for v, r in zip(range(3), ro):
            for e in range(36):
                if e not in g and alpha[e] // 4 == v:
                    P[:, e] = tabs[v][r][alpha[e]]
        lab_ = np.broadcast_to(ar, P.shape).copy()
        Q = P.copy()
        for _ in range(6):
            lab_ = np.minimum(lab_, np.take_along_axis(lab_, Q, axis=1))
            Q = np.take_along_axis(Q, Q, axis=1)
        fc = (lab_ == ar).sum(axis=1) - len(g)
        for k_, n_ in zip(*np.unique(fc, return_counts=True)):
            hist[int(k_)] += int(n_)
    return dict(sorted(hist.items()))


if '--numpy' in sys.argv:
    al = ALPHA[fig]
    for gone in (0, 1, 5):          # the arc 9-1, the side 9-3 of the triangle, the chord 1-4 of the line
        t1 = time.time()
        h = numpy_hist(al, gone)
        fm = max(h)
        cw = [x for x in RM[fig]['without'] if x[2] == gone][0]
        say('    second engine, the figure without the segment %d-%d: most faces %d on %d systems (each counted nine times) | the C program: %d on %d | equal: %s | %.1f s'
            % (k_of(gone // 4), k_of(al[gone] // 4), fm, h[fm], cw[3], cw[4], (fm, h[fm]) == (cw[3], 9 * cw[4]), time.time() - t1))
    say()
    say('T9. THE SECOND ENGINE ON ONE LINE OF EACH CLASS NOT COUNTED TWICE BEFORE')
    before = {'1-4-2-8-5-7', '1-4-7-2-8-5', '1-2-4-5-8-7', '1-2-4-7-5-8'}
    allok = True
    for rep in reps:
        lab = name(rep)
        if lab in before:
            continue
        t1 = time.time()
        h = numpy_hist(ALPHA[lab])
        allok &= h == FACES[lab]
        say('    %-12s %s | equal to the C count: %s | %.1f s' % (lab, h, h == FACES[lab], time.time() - t1))
    say('    all equal:', allok)
say('seconds: %.1f' % (time.time() - T0))
