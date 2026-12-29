"""Tests of the three results of 26 December as premises: does any of them make a premise of Theorem 2.27 follow
from the others or from a weaker one? (27 December 2026)

Every test is stated here before the run, with what would count as a positive answer.

 T1. The polygon under U'. Definition 2.3 excludes the polygon of the six marks. With the polygon admitted, do the
     nine settings of U' give a drawing in one stroke? If one did, with fewer than 15 crossings, the exclusion would
     carry weight in Theorem 2.27; if none does, P4 already excludes the polygon.
 T2. Planarity. Among the 60 closed lines through the six marks off 3-6-9, for which is the drawing planar?
     (From the C enumeration: a planar drawing has a rotation system with 11 faces.)
 T3. The classes of the 59 lines under the six maps of the circle that keep the triangle (the turns by three marks
     and the three mirrors). For each class: its size, the curves with every switch open, the crossings, the least
     genus, the torus systems, those on which the open pairing crosses at no mark, and among these the ones in
     which the circle, the line, the triangle wind. A property that separates the class of the enneagram from every
     other class would be a candidate premise; a shared property selects nothing.
 T4. U' and P4 on a torus. For each of the 42 drawings in one stroke under U' (Theorem 2.27, Step 2): the torus
     systems on which its own pairing crosses at no mark. If only the drawings with every switch open had one, P3
     would follow from U', P4 and the torus without the count of crossings.
 T5. Whether the parts can be read from the graph alone. For each of the 59 drawings: the maps of the nine marks that
     keep the graph, and the ways of splitting its eighteen segments into a closed line through all nine marks, a
     triangle, and a closed line through the six other marks. If the enneagram's graph had one split only and no
     other line's had, the parts of the figure would be given by its graph.

Reads data/section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.raw.out.txt (written by section_14_8_the_genus_and_the_torus_drawings_of_the_figure_and_of_the_seventy_drawings_with_the_triangle from the C enumeration; every system used is traced
again here). Exact: integers only.
"""
import itertools
import time
from collections import Counter

from section_14_8_library_the_drawings_of_definitions_2_1_and_2_2_on_a_second_engine import far_ends, curves, chord_crossings, closed_lines, is_polygon, name
from section_14_8_library_the_rotation_systems_the_faces_the_classes_and_the_flat_torus_coordinates import alpha_of, faces_of, crossing_pairings, cocycles, class_of, v_of, k_of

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


SYS = {}
cur = None
for ln in open('data/section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.raw.out.txt'):
    w = ln.split()
    if w[0] == 'DRAWING':
        cur = w[1]
        SYS[cur] = []
    elif w[0] == 'SYSTEM':
        SYS[cur].append((int(w[1]), tuple(int(c) for c in w[2])))

lines60 = closed_lines(SIX)
lines59 = [l for l in lines60 if not is_polygon(l)]
polygon = [l for l in lines60 if is_polygon(l)][0]
assert len(lines59) == 59
ALPHA = {name(l): alpha_of([TRI, l]) for l in lines60}
for lab in ALPHA:
    for f, code in SYS[lab]:
        assert len(faces_of(ALPHA[lab], code)) == f
say('every system read is traced again with the number of faces recorded: True')


def setting(vs, ss):
    return {k: (vs if k in TRI else ss) for k in MARKS}


# ------------------------------------------------------------------------------------------------------- T1
say()
say('T1. THE POLYGON 1-2-4-5-7-8 UNDER U-PRIME: curves and crossings (chords, plus one for each crossed switch)')
fe = far_ends(N, [TRI, polygon])
Xp = chord_crossings(N, [TRI, polygon])
one = []
for vs in 'COX':
    for ss in 'COX':
        cs = curves(N, fe, setting(vs, ss))
        tot = Xp + (3 if vs == 'X' else 0) + (6 if ss == 'X' else 0)
        say('   vector %s, scalar %s: curves of %s segments, crossings %d' % (SW[vs], SW[ss], sorted(len(c) for c in cs), tot))
        if len(cs) == 1:
            one.append((SW[vs], SW[ss], tot))
say('   settings in one stroke:', one)

# ------------------------------------------------------------------------------------------------------- T2
say()
planar = [name(l) for l in lines60 if any(f == 11 for f, _ in SYS[name(l)])]
say('T2. PLANAR among the 60 closed lines with the circle and 3-6-9:', planar, '| the polygon only:', planar == [name(polygon)])


# ------------------------------------------------------------------------------------------------------- T3
def images(line):
    """The images of a line under the six maps of the circle that keep the triangle 3-6-9."""
    out = set()
    for r in (0, 3, 6):
        for mir in (False, True):
            def f(k):
                k2 = (9 - k) % 9 if mir else k % 9
                k2 = (k2 + r) % 9
                return 9 if k2 == 0 else k2
            out.add(canon(tuple(f(k) for k in line)))
    return out


def dart_chord(alpha, k, j):
    v = v_of(k)
    for jj in (1, 2):
        if alpha[4 * v + jj] // 4 == v_of(j):
            return 4 * v + jj
    raise AssertionError((k, j))


def winding_types(line):
    """Over the torus systems on which the open pairing crosses at no mark: (circle winds, line winds, triangle
    winds) -> number of systems."""
    lab = name(line)
    alpha = ALPHA[lab]
    cyc = {'circle': [4 * v for v in [1, 2, 3, 4, 5, 6, 7, 8, 0]],
           'line': [dart_chord(alpha, line[i], line[(i + 1) % 6]) for i in range(6)],
           'triangle': [dart_chord(alpha, TRI[i], TRI[(i + 1) % 3]) for i in range(3)]}
    out = Counter()
    for f, code in SYS[lab]:
        if f != 9 or 'open' in crossing_pairings(code):
            continue
        tau, faces = cocycles(alpha, code)
        out[tuple(class_of(cyc[n_], tau) != (0, 0) for n_ in ('circle', 'line', 'triangle'))] += 1
    return out


def wt_text(c):
    if not c:
        return '-'
    return ' '.join('%s%s%s:%d' % ('C' if k[0] else 'c', 'L' if k[1] else 'l', 'T' if k[2] else 't', v) for k, v in sorted(c.items()))


say()
say('T3. THE CLASSES OF THE 59 LINES UNDER THE SIX MAPS THAT KEEP THE TRIANGLE')
say('    columns: a line of the class | lines in the class | curves with every switch open | crossings | least genus |')
say('    torus systems | torus systems on which the open pairing crosses at no mark | of these, by winding:')
say('    C or c the circle winds or not, L or l the line, T or t the triangle')
seen = set()
classes = []
allO = {k: 'O' for k in MARKS}
for l in lines59:
    c = canon(l)
    if c in seen:
        continue
    orb = images(l)
    seen |= orb
    rep = min(orb)
    lab = name(rep)
    fe = far_ends(N, [TRI, rep])
    ncur = len(curves(N, fe, allO))
    X = chord_crossings(N, [TRI, rep])
    fmax = max(f for f, _ in SYS[lab])
    tor = [code for f, code in SYS[lab] if f == 9]
    openfree = sum(1 for code in tor if 'open' not in crossing_pairings(code))
    wt = winding_types(rep)
    for l2 in orb:          # the same numbers on every line of the class
        lab2 = name(l2)
        tor2 = [code for f, code in SYS[lab2] if f == 9]
        assert len(tor2) == len(tor) and sum(1 for code in tor2 if 'open' not in crossing_pairings(code)) == openfree
        assert chord_crossings(N, [TRI, l2]) == X and len(curves(N, far_ends(N, [TRI, l2]), allO)) == ncur
        assert winding_types(l2) == wt
    cls = 'A' if rep in [canon(x) for x in A] else 'B' if rep in [canon(x) for x in B] else ''
    classes.append((X, lab, len(orb), ncur, (11 - fmax) // 2, len(tor), openfree, wt, cls))
assert sum(c[2] for c in classes) == 59
for X, lab, size, ncur, g, ntor, openfree, wt, cls in sorted(classes):
    say('    %-12s | %d | %d | %2d | %d | %4d | %3d | %-30s %s' % (lab, size, ncur, X, g, ntor, openfree, wt_text(wt), cls))
say('    classes:', len(classes), '| classes in one stroke with every switch open:', sum(1 for c in classes if c[3] == 1))
q = [(c[1], c[8]) for c in classes if any(not k[0] for k in c[7])]
say('    classes with a torus system on which the open pairing crosses at no mark and the circle does not wind:', len(q), q)
q1 = [(c[1], c[8]) for c in classes if c[3] == 1 and any(not k[0] for k in c[7])]
say('    of these, in one stroke with every switch open:', q1)
q2 = [(c[1], c[8]) for c in classes if any(k[1] for k in c[7])]
say('    classes with such a system on which the line winds:', len(q2), q2)
q3 = [(c[1], c[8]) for c in classes if c[3] == 1 and any(k[1] for k in c[7])]
say('    of these, in one stroke with every switch open:', q3)
say('    the fewest torus systems:', min(c[5] for c in classes), 'on', [c[1] for c in classes if c[5] == min(x[5] for x in classes)],
    '| the most:', max(c[5] for c in classes), 'on', [c[1] for c in classes if c[5] == max(x[5] for x in classes)])
say('    classes with no torus system on which the open pairing crosses at no mark:', [(c[1], c[0], c[3]) for c in classes if c[6] == 0])

# ------------------------------------------------------------------------------------------------------- T4
say()
say('T4. THE 42 DRAWINGS IN ONE STROKE UNDER U-PRIME: torus systems on which the drawing\'s own pairing crosses at no mark')
rows = []
for l in lines59:
    lab = name(l)
    fe = far_ends(N, [TRI, l])
    X = chord_crossings(N, [TRI, l])
    tor = [code for f, code in SYS[lab] if f == 9]
    for vs in 'COX':
        for ss in 'COX':
            st = setting(vs, ss)
            if len(curves(N, fe, st)) != 1:
                continue
            free = 0
            for code in tor:
                cp = crossing_pairings(code)
                if all(cp[v_of(k)] != SW[st[k]] for k in MARKS):
                    free += 1
            rows.append((vs, ss, lab, X + (3 if vs == 'X' else 0) + (6 if ss == 'X' else 0), len(tor), free))
assert len(rows) == 42
tab = Counter()
for vs, ss, lab, X, ntor, free in rows:
    tab[(SW[vs], SW[ss], free > 0)] += 1
say('    (vector switch, scalar switch, has such a torus system) -> drawings:', dict(sorted(tab.items())))
for vs, ss, lab, X, ntor, free in sorted(rows, key=lambda r: (r[3], r[2])):
    say('    %s, vector %s, scalar %s: crossings %d, torus systems %d, own pairing crossing nowhere on %d' % (lab, SW[vs], SW[ss], X, ntor, free))
say('    drawings in one stroke under U-prime with such a system:', sum(1 for r in rows if r[5]), 'of 42 | with every switch open:',
    sum(1 for r in rows if r[5] and r[0] == 'O' and r[1] == 'O'), 'of', sum(1 for r in rows if r[0] == 'O' and r[1] == 'O'))
lab = name((1, 4, 2, 8, 5, 7))
tor = [code for f, code in SYS[lab] if f == 9]
fe = far_ends(N, [TRI, (1, 4, 2, 8, 5, 7)])
say('    the figure\'s line under the nine settings: (vector, scalar): curves, torus systems on which the pairing crosses at no mark')
for vs in 'COX':
    for ss in 'COX':
        st = setting(vs, ss)
        free = sum(1 for code in tor if all(crossing_pairings(code)[v_of(k)] != SW[st[k]] for k in MARKS))
        say('       (%s, %s): %d curves, %d' % (SW[vs], SW[ss], len(curves(N, fe, st)), free))


# ------------------------------------------------------------------------------------------------------- T5
def graph_of(alpha):
    segs = [(e // 4, alpha[e] // 4) for e in range(36) if e < alpha[e]]
    assert len(segs) == 18
    return segs


def automorphism_count(segs):
    mult = Counter()
    for u, w in segs:
        mult[(min(u, w), max(u, w))] += 1
    cnt = [0]

    def m(a, b):
        return mult.get((min(a, b), max(a, b)), 0)

    def rec(img):
        v = len(img)
        if v == 9:
            cnt[0] += 1
            return
        for w in range(9):
            if w in img:
                continue
            if all(m(u, v) == m(img[u], w) for u in range(v)):
                rec(img + [w])

    rec([])
    return cnt[0]


def splits(segs):
    """Every way of splitting the eighteen segments into a closed line through all nine marks, a triangle and a
    closed line through the six other marks; each as (triangle marks, the nine segments of the long line)."""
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
                out.add((frozenset(tm), H))
    return out


say()
say('T5. THE PARTS READ FROM THE GRAPH: maps of the marks that keep the graph, and splits into a closed line through nine')
say('    marks, a triangle and a closed line through the six other marks; one line of each class of T3')
t5 = []
for X, lab, size, ncur, g, ntor, openfree, wt, cls in sorted(classes):
    segs = graph_of(ALPHA[lab])
    na = automorphism_count(segs)
    sp = splits(segs)
    t5.append((lab, cls, X, ncur, na, len(sp)))
    say('    %-12s %-2s crossings %2d, curves with every switch open %d: maps keeping the graph %3d | splits %3d' % (lab, cls, X, ncur, na, len(sp)))
say('    classes whose graph has one split only:', [(lab, cls) for lab, cls, X, ncur, na, ns in t5 if ns == 1])
say('    splits -> classes:', dict(sorted(Counter(ns for lab, cls, X, ncur, na, ns in t5).items())))
say('    maps keeping the graph -> classes:', dict(sorted(Counter(na for lab, cls, X, ncur, na, ns in t5).items())))
figsegs = graph_of(ALPHA[name((1, 4, 2, 8, 5, 7))])
for tm, H in sorted(splits(figsegs), key=lambda x: sorted(x[0])):
    say('    a split of the figure\'s graph: triangle', sorted(k_of(v) for v in tm), '| the line through nine marks uses',
        sorted(tuple(sorted((k_of(figsegs[i][0]), k_of(figsegs[i][1])))) for i in H))
say('seconds: %.1f' % (time.time() - T0))
