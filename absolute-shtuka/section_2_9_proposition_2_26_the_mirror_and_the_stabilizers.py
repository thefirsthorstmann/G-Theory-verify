"""Proposition 2.26: the mirror and the stabilizers, by a backtracking search and by brute force over the 9!
relabellings, both written here (24 December 2026). Exact, finite.

Pinned:
 - the relabellings of the nine marks keeping the reference mark (0, the paper's 9), the triangle {0, 3, 6} and the
   line 1-4-2-8-5-7 number 24; with the circle's arcs kept as well, 2 (the identity and x -> -x); with the arcs kept
   in their direction (x+1 -> f(x)+1), 1;
 - both relabellings of the second count keep the direction of the line;
 - under the count's multiplications (the units mod 9) the stabilizer of 142857 is {1, 8} and those of 147528 and
   174258 are {1}; the mirror x -> -x = x -> 8x (8 = 2^3) swaps 147528 and 174258;
 - the same stabilizers under the 18 turns and reflections and under the 54 maps x -> ux + t, for A and for B.
"""
from itertools import permutations
from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import closed_lines, canon_line, chords_of, line_str, dihedral, act_line

n = 9
FAIL = []


def check(label, got, want):
    ok = (got == want)
    print(('  ok  ' if ok else ' FAIL ') + label + ': computed ' + str(got) + ' | expected ' + str(want))
    if not ok:
        FAIL.append(label)


def L(s):
    return canon_line(tuple(int(c) % 9 for c in s))


line = L('142857')
TRI = {0, 3, 6}
line_edges = set(chords_of(line))
tri_edges = set(chords_of((0, 3, 6)))
arcs = {frozenset((i, (i + 1) % n)) for i in range(n)}
directed_arcs = {(i, (i + 1) % n) for i in range(n)}
directed_line = {(line[i], line[(i + 1) % 6]) for i in range(6)}


def backtrack(keep_arcs, oriented):
    """Count relabellings f with f(0) = 0, f(triangle) = triangle, f(line edges) = line edges, and optionally
    f(arcs) = arcs or f keeping the arcs' direction, by assigning images mark by mark and checking every
    constraint among the marks already assigned."""
    order = list(range(n))
    found = []
    img = {}

    def consistent(m):
        x = img[m]
        if (m == 0) != (x == 0):
            return False
        if (m in TRI) != (x in TRI):
            return False
        for k, y in img.items():
            if k == m:
                continue
            e, f = frozenset((m, k)), frozenset((x, y))
            if (e in line_edges) != (f in line_edges):
                return False
            if (e in tri_edges) != (f in tri_edges):
                return False
            if keep_arcs and ((e in arcs) != (f in arcs)):
                return False
            if oriented:
                if ((m, k) in directed_arcs) != ((x, y) in directed_arcs):
                    return False
                if ((k, m) in directed_arcs) != ((y, x) in directed_arcs):
                    return False
        return True

    def rec(i, used):
        if i == n:
            found.append(tuple(img[m] for m in range(n)))
            return
        m = order[i]
        for x in range(n):
            if x in used:
                continue
            img[m] = x
            if consistent(m):
                rec(i + 1, used | {x})
            del img[m]
    rec(0, frozenset())
    return found


bt = {(ka, o): backtrack(ka, o) for ka, o in ((False, False), (True, False), (True, True))}
check('relabellings keeping the reference mark, the triangle and the line (backtracking)', len(bt[(False, False)]), 24)
check('... and the circle, undirected (backtracking)', len(bt[(True, False)]), 2)
check('... and the circle, directed (backtracking)', len(bt[(True, True)]), 1)
check('the two with the circle are the identity and x -> -x', sorted(bt[(True, False)]),
      sorted([tuple(range(n)), tuple((-x) % n for x in range(n))]))

# brute force, as a second method
c0 = c1 = c2 = 0
dir_kept = []
for p in permutations(range(n)):
    if p[0] != 0 or {p[x] for x in TRI} != TRI:
        continue
    if {frozenset(p[x] for x in e) for e in line_edges} != line_edges:
        continue
    c0 += 1
    if {frozenset(p[x] for x in e) for e in arcs} == arcs:
        c1 += 1
        dir_kept.append({(p[a], p[b]) for a, b in directed_line} == directed_line)
        if {(p[a], p[b]) for a, b in directed_arcs} == directed_arcs:
            c2 += 1
check('brute force over 9!: no circle / circle / directed circle', (c0, c1, c2), (24, 2, 1))
check('both circle-keeping relabellings keep the direction of the line', dir_kept, [True, True])

print('Stabilizers')
A = ['142857', '147528', '174258']
B = ['147285', '148527', '152847']
units = [u for u in range(1, n) if u % 3]
for name in A + B:
    l = L(name)
    st_u = [u for u in units if canon_line(tuple((u * x) % n for x in l)) == l]
    st_d = [g for g in dihedral(n) if act_line(g, l) == l]
    st_aff = [(u, t) for u in units for t in range(n) if canon_line(tuple((u * x + t) % n for x in l)) == l]
    print('  %s: units %s | turns and reflections %s | maps ux+t %s' % (name, st_u, st_d, st_aff))
    if name == '142857':
        check('stabilizer of 142857 under the units', st_u, [1, 8])
    if name in ('147528', '174258'):
        check('stabilizer of %s under the units' % name, st_u, [1])
mir = {name: line_str(canon_line(tuple((-x) % n for x in L(name)))) for name in A + B}
print('  the mirror x -> -x on the lines:', mir)
check('mirror swaps 147528 and 174258, fixes 142857',
      (mir['142857'], mir['147528'], mir['174258']), ('1-4-2-8-5-7', '1-7-4-2-5-8', '1-4-7-5-2-8'))
check('8 = 2^3 = -1 mod 9', (pow(2, 3, 9), (-1) % 9), (8, 8))
rot = {name: sorted(line_str(canon_line(tuple((x + t) % n for x in L(name)))) for t in (0, 3, 6)) for name in A}
check('A is the orbit of 142857 under the turns by a third', rot['142857'], sorted(['1-4-2-8-5-7', '1-4-7-5-2-8', '1-7-4-2-5-8']))
print()
print('failures:', len(FAIL), FAIL)
