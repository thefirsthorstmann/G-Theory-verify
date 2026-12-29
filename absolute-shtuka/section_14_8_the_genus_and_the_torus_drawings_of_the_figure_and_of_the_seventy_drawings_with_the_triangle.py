"""Propositions F2 and F3(a) of Section 14.8, called B2 and B3 below, checked with programs of its own, and the comparison objects
(27 December 2026).

Statements under test (26 December 2026):
 B2  the graph of the figure (nine marks, eighteen segments) is not planar, and stays so with any one segment
     removed; it has 68 drawings on a torus up to turning the surface over, and 16 of the 136 keep the mirror;
 B3  the stroke with every switch open runs with no crossing at any mark on 2 of those 68 torus drawings.

Method. section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.c enumerates all 6^9 = 10,077,696 rotation systems of a
drawing and prints those with nine faces or more. A rotation system with f faces lies on the orientable surface of
genus (11 - f)/2 (Euler: 9 - 18 + f = 2 - 2g). Every system the C program prints is traced again here in Python.
A pairing of the four ends at a mark (closed, open or crossed, Definition 2.2) crosses at the mark in a rotation
system exactly when it joins ends that are opposite in the cyclic order there.

The comparison objects: the 70 drawings of Definition 2.2 that contain the triangle 3-6-9, that is the 60 closed
lines through the six other marks (the 59 lines of Proposition 2.8 and their polygon) and the ten pairs of
triangles. Among them the three drawings of Theorem 2.27' (class A) and the three of class B.

Second engine, for the completeness of the C lists: a count by numpy over all rotation systems, on the figure and on
four other drawings (run with --numpy; about half a minute each).
"""
import subprocess
import sys
import time
from collections import Counter
from itertools import combinations

from section_14_8_library_the_drawings_of_definitions_2_1_and_2_2_on_a_second_engine import far_ends, curves, chord_crossings, closed_lines, is_polygon, name
from section_14_8_library_the_rotation_systems_the_faces_the_classes_and_the_flat_torus_coordinates import (alpha_of, faces_of, crossing_pairings, reverse_code, image_code, cocycles, class_of,
                            v_of, k_of, PERM, J)

T0 = time.time()
N = 9
TRI = (3, 6, 9)
SIX = (1, 2, 4, 5, 7, 8)
A = [(1, 4, 2, 8, 5, 7), (1, 4, 7, 5, 2, 8), (1, 7, 4, 2, 5, 8)]
B = [(1, 4, 7, 2, 8, 5), (1, 4, 8, 5, 2, 7), (1, 5, 2, 8, 4, 7)]
MARKS = list(range(1, 10))
allO = {k: 'O' for k in MARKS}


def say(*a):
    print(*a, flush=True)


def canon(line):
    m = len(line)
    i = line.index(min(line))
    f = tuple(line[(i + t) % m] for t in range(m))
    b = tuple(line[(i - t) % m] for t in range(m))
    return min(f, b)


# ------------------------------------------------------------------------------------- the seventy drawings
drawings = []          # (label, lines)
for l in closed_lines(SIX):
    drawings.append((name(l), [TRI, l]))
for t in combinations(SIX, 3):
    u = tuple(x for x in SIX if x not in t)
    if t < u:
        drawings.append((name(t) + '+' + name(u), [TRI, t, u]))
assert len(drawings) == 70
ALPHA = {lab: alpha_of(lines) for lab, lines in drawings}

inp = ''.join('%s %s\n' % (lab, ' '.join(map(str, ALPHA[lab]))) for lab, _ in drawings)
t1 = time.time()
res = subprocess.run(['./section_14_8_every_rotation_system_of_a_drawing_on_nine_marks'], input=inp, capture_output=True, text=True, check=True)
say('the C enumeration of 70 x 6^9 rotation systems: %.1f s' % (time.time() - t1))
with open('data/section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.raw.out.txt', 'w') as fh:
    fh.write(res.stdout)
SYS = {}
HIST = {}
cur = None
for ln in res.stdout.splitlines():
    w = ln.split()
    if w[0] == 'DRAWING':
        cur = w[1]
        SYS[cur] = []
    elif w[0] == 'SYSTEM':
        SYS[cur].append((int(w[1]), tuple(int(c) for c in w[2])))
    elif w[0] == 'FACES':
        HIST[cur] = {int(x.split(':')[0]): int(x.split(':')[1]) for x in w[1:] if not x.startswith('total')}
        assert sum(HIST[cur].values()) == 6 ** 9
# every printed system traced again in Python
for lab in SYS:
    for f, code in SYS[lab]:
        assert len(faces_of(ALPHA[lab], code)) == f, (lab, code)
say('every system printed by the C program has, traced again in Python, the number of faces printed:', True,
    '| systems printed:', sum(len(v) for v in SYS.values()))

# ------------------------------------------------------------------------------------- B2: the figure
FIG = name(canon(A[0]))
al = ALPHA[FIG]
say()
say('B2. the figure', FIG, '+ 3-6-9: rotation systems by number of faces:', dict(sorted(HIST[FIG].items())))
say('    the earlier count printed {1: 2141964, 3: 6536546, 5: 1358674, 7: 40376, 9: 136}: equal:',
    HIST[FIG] == {1: 2141964, 3: 6536546, 5: 1358674, 7: 40376, 9: 136})
tor = [c for f, c in SYS[FIG] if f == 9]
sph = [c for f, c in SYS[FIG] if f == 11]
say('    on the sphere (11 faces):', len(sph), '| on the torus (9 faces):', len(tor), '=', len({min(c, reverse_code(c)) for c in tor}),
    'up to turning the surface over')
# the mirror k -> 9 - k: marks v -> (9 - v) % 9, ends F <-> B and N <-> R
VM = {v: (9 - v) % 9 for v in range(9)}
JM = {0: 3, 1: 2, 2: 1, 3: 0}
assert all(al[4 * VM[e // 4] + JM[e % 4]] == 4 * VM[al[e] // 4] + JM[al[e] % 4] for e in range(36)), 'the mirror keeps the drawing'
same = [c for c in tor if image_code(c, VM, JM) == c]
over = [c for c in tor if image_code(c, VM, JM) == reverse_code(c)]
say('    kept by the mirror: the same way round', len(same), '| turned over', len(over), '| in all', len(same) + len(over))
# the segments, and the Euler count by hand
tri3 = []
adj = {v: set(al[4 * v + j] // 4 for j in range(4)) for v in range(9)}
for a, b, c in combinations(range(9), 3):
    if b in adj[a] and c in adj[a] and c in adj[b]:
        tri3.append(tuple(sorted(k_of(x) for x in (a, b, c))))
simple = all(len(adj[v]) == 4 for v in range(9))
say('    the graph is simple (no two segments join the same two marks):', simple, '| its triangles:', sorted(tri3))
t = len(tri3)
say('    Euler count: on a sphere 11 faces, and the face lengths sum to 36 >= 3t + 4(11 - t) = %d with t = %d triangles: %s'
    % (3 * t + 4 * (11 - t), t, 'possible' if 36 >= 3 * t + 4 * (11 - t) else 'impossible'))
say('    with one segment removed: 10 faces, 34 >= 3t + 4(10 - t) = %d: %s' % (3 * t + 4 * (10 - t), 'possible' if 34 >= 3 * t + 4 * (10 - t) else 'impossible'))

# ------------------------------------------------------------------------------------- B3: the open stroke
def tally(lab, codes):
    c = Counter()
    for code in codes:
        cp = crossing_pairings(code)
        c['open pairing crosses nowhere'] += ('open' not in cp)
        c['closed pairing crosses nowhere'] += ('closed' not in cp)
        c['crossed pairing crosses nowhere'] += ('crossed' not in cp)
        c['flat order at every mark'] += all(x == 'crossed' for x in cp)
    return c


c = tally(FIG, tor)
say()
say('B3. on the', len(tor), 'torus systems of the figure: the open pairing crosses at no mark on',
    c['open pairing crosses nowhere'], '=', len({min(x, reverse_code(x)) for x in tor if 'open' not in crossing_pairings(x)}),
    'up to turning over | the closed pairing at no mark on', c['closed pairing crosses nowhere'],
    '| the crossed pairing at no mark on', c['crossed pairing crosses nowhere'], '| flat order at every mark on', c['flat order at every mark'])
dist = Counter(sum(1 for x in crossing_pairings(code) if x != 'open') for code in tor)
say('    marks at which the open pairing does not cross, over the 136:', dict(sorted(dist.items())),
    '| the earlier count printed {4: 4, 5: 18, 6: 40, 7: 40, 8: 30, 9: 4}: equal:', dict(sorted(dist.items())) == {4: 4, 5: 18, 6: 40, 7: 40, 8: 30, 9: 4})
flat = tuple(0 for _ in range(9))
say('    the rotation system of the flat drawing itself (the order F, N, R, B at every mark): faces',
    len(faces_of(al, flat)), '-> genus', (11 - len(faces_of(al, flat))) // 2)

# which closed lines wind, over the 136 (validation of the homology code against an earlier count)
def dart(k, j):
    """The end at the paper's mark k of its segment to the paper's mark j (for a simple graph)."""
    v = v_of(k)
    for jj in range(4):
        if al[4 * v + jj] // 4 == v_of(j):
            return 4 * v + jj
    raise AssertionError((k, j))


CYC = {'circle': [1, 2, 3, 4, 5, 6, 7, 8, 9], 'line': [1, 4, 2, 8, 5, 7], 'triangle': [3, 6, 9]}
CYCD = {nm_: [dart(c[i], c[(i + 1) % len(c)]) for i in range(len(c))] for nm_, c in CYC.items()}
wt = Counter()
wsym = Counter()
for code in tor:
    tau, faces = cocycles(al, code)
    key = tuple(class_of(CYCD[nm_], tau) != (0, 0) for nm_ in ('circle', 'line', 'triangle'))
    wt[key] += 1
    if image_code(code, VM, JM) in (code, reverse_code(code)):
        wsym[key] += 1
say('    (circle winds, line winds, triangle winds) over the 136:', dict(wt), '| among those the mirror keeps:', dict(wsym))
say('    the earlier count printed {TFT: 14, FTF: 8, TTF: 82, TTT: 12, TFF: 20} and {TFT: 10, FTF: 4, TTF: 2}: equal:',
    dict(wt) == {(True, False, True): 14, (False, True, False): 8, (True, True, False): 82, (True, True, True): 12, (True, False, False): 20}
    and dict(wsym) == {(True, False, True): 10, (False, True, False): 4, (True, True, False): 2})

# ------------------------------------------------------------------------------------- the comparison objects
say()
say('THE SEVENTY DRAWINGS WITH THE TRIANGLE 3-6-9. Columns: drawing | curves with every switch open | crossings of chords |')
say('least genus | systems on the sphere | on the torus | torus systems on which the open pairing crosses at no mark |')
say('systems of least genus on which the open pairing crosses at no mark | the same for the closed pairing | class')
rows = []
for lab, lines in drawings:
    fe = far_ends(N, lines)
    ncurves = len(curves(N, fe, allO))
    X = chord_crossings(N, lines)
    h = HIST[lab]
    fmax = max(h)
    g = (11 - fmax) // 2
    tor_ = [c_ for f, c_ in SYS[lab] if f == 9]
    sph_ = [c_ for f, c_ in SYS[lab] if f == 11]
    least = sph_ if g == 0 else tor_ if g == 1 else None
    open_t = sum(1 for c_ in tor_ if 'open' not in crossing_pairings(c_))
    open_l = None if least is None else sum(1 for c_ in least if 'open' not in crossing_pairings(c_))
    closed_l = None if least is None else sum(1 for c_ in least if 'closed' not in crossing_pairings(c_))
    cls = ''
    if len(lines) == 2:
        l = lines[1]
        cls = 'A' if canon(l) in [canon(x) for x in A] else 'B' if canon(l) in [canon(x) for x in B] else 'polygon' if is_polygon(l) else ''
    else:
        cls = 'two triangles'
    rows.append((lab, ncurves, X, g, len(sph_), len(tor_), open_t, open_l, closed_l, cls))
    say('  %-13s | %d | %2d | %d | %5d | %6d | %4d | %s | %s | %s' % (lab, ncurves, X, g, len(sph_), len(tor_), open_t, open_l, closed_l, cls))

say()
say('SUMMARY over the 59 lines of Proposition 2.8 (the polygon and the pairs of triangles left out):')
r59 = [r for r in rows if r[9] in ('', 'A', 'B')]
assert len(r59) == 59
say('  least genus -> lines:', dict(sorted(Counter(r[3] for r in r59).items())))
say('  (least genus, torus systems) -> lines:', dict(sorted(Counter((r[3], r[5]) for r in r59).items())))
say('  lines with a torus system on which the open pairing crosses at no mark:', sum(1 for r in r59 if r[6] > 0), 'of 59 | their classes:',
    dict(Counter(r[9] or 'other' for r in r59 if r[6] > 0)))
say('  lines of least genus 1 with such a system:', sum(1 for r in r59 if r[3] == 1 and r[6] > 0),
    '| of least genus 1 and one stroke with every switch open with such a system:', [r[0] for r in r59 if r[3] == 1 and r[6] > 0 and r[1] == 1])
say('  the six lines in one stroke with every switch open:')
for r in r59:
    if r[1] == 1:
        say('    %s class %s: crossings %d, least genus %d, torus systems %d (%d up to turning over), open pairing crossing nowhere on %d (%d up to turning over)'
            % (r[0], r[9], r[2], r[3], r[5], r[5] // 2, r[6], r[6] // 2))
say('  one stroke with every switch open among the 70:', [r[0] for r in rows if r[1] == 1])
say('  planar drawings among the 70:', [r[0] for r in rows if r[3] == 0])
say('  drawings of least genus 2 among the 70:', [r[0] for r in rows if r[3] == 2])
say('  (one stroke with every switch open, not planar) over the 70:', dict(Counter((r[1] == 1, r[3] > 0) for r in rows)))
say('seconds: %.1f' % (time.time() - T0))

# ------------------------------------------------------------------------------------- the second engine
if '--numpy' in sys.argv:
    import itertools
    import numpy as np

    def numpy_hist(alpha):
        """Faces of every rotation system, by a method that shares no code with the C program: the permutation
        e -> next(alpha[e]) is built for 6^6 systems at a time and its cycles are counted by repeated squaring of
        the map 'least label seen'."""
        tabs = []
        for v in range(9):
            tv = []
            for r in range(6):
                o = (0,) + PERM[r]
                tv.append({4 * v + o[i]: 4 * v + o[(i + 1) % 4] for i in range(4)})
            tabs.append(tv)
        inner = list(range(3, 9))
        idx = np.array(list(itertools.product(range(6), repeat=6)), dtype=np.int64)
        base = np.zeros((len(idx), 36), dtype=np.int64)
        for jx, v in enumerate(inner):
            for e in range(36):
                if alpha[e] // 4 == v:
                    col = np.array([tabs[v][r][alpha[e]] for r in range(6)], dtype=np.int64)
                    base[:, e] = col[idx[:, jx]]
        hist = Counter()
        nine = 0
        ar = np.arange(36)
        for ro in itertools.product(range(6), repeat=3):
            P = base.copy()
            for v, r in zip(range(3), ro):
                for e in range(36):
                    if alpha[e] // 4 == v:
                        P[:, e] = tabs[v][r][alpha[e]]
            lab = np.broadcast_to(ar, P.shape).copy()
            Q = P.copy()
            for _ in range(6):
                lab = np.minimum(lab, np.take_along_axis(lab, Q, axis=1))
                Q = np.take_along_axis(Q, Q, axis=1)
            fc = (lab == ar).sum(axis=1)
            for k_, n_ in zip(*np.unique(fc, return_counts=True)):
                hist[int(k_)] += int(n_)
        return dict(sorted(hist.items()))

    say()
    for lab in [FIG, name(canon(B[0])), '1-2-4-5-7-8', '1-2-4-5-8-7', '1-2-4-7-5-8']:
        t1 = time.time()
        h = numpy_hist(ALPHA[lab])
        say('second engine (numpy),', lab, ':', h, '| equal to the C count:', h == dict(sorted(HIST[lab].items())), '| %.1f s' % (time.time() - t1))
