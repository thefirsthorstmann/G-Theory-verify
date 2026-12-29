"""The torus drawings of the figure on which the stroke with every switch open crosses at no mark: their faces,
symmetry, winding and exact coordinates (27 December 2026; second version of the same day).

Corrected 27 December: the first version of this program printed the positions reduced modulo 1 beside lattice
vectors that belonged to the positions before reduction, so the two could not be read together. This version
reduces the positions to the unit square, moves the lattice vectors with them, and tests the reduced data again.
Nothing computed changed.

Reads data/section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.raw.out.txt, written by the program
section_14_8_the_genus_and_the_torus_drawings_of_the_figure_and_of_the_seventy_drawings_with_the_triangle from the C enumeration, and traces every
system it uses again. For comparison the same data are printed for the line 1-5-2-8-4-7 of class B, the one line of
B that the mirror keeps.

For each such rotation system:
 - the pairing that crosses at each mark (closed, open or crossed);
 - the nine faces, by their marks;
 - the symmetries: every map of the nine marks that keeps the graph is found by search, and for each its action
   on the drawing (itself the same way round, itself turned over, or another drawing);
 - the classes, in the first homology of the torus, of the circle, the line, the triangle and the stroke; a class
   other than (0, 0) winds; a closed curve through each of its marks once that does not wind bounds a disc, and
   the faces and segments inside the disc are listed;
 - positions of the nine marks on the flat torus R^2 / Z^2, exact rationals, every mark the mean of its four
   neighbours, in the basis of the lattice in which the mirror is a symmetry of the square and the sum of the
   squared lengths of the eighteen segments is least, with the exact test that no two straight segments cross or
   touch. The mark 9 is put at the centre (1/2, 1/2).
"""
import itertools
import json
from fractions import Fraction as Fr

from section_14_8_library_the_drawings_of_definitions_2_1_and_2_2_on_a_second_engine import name
from section_14_8_library_the_rotation_systems_the_faces_the_classes_and_the_flat_torus_coordinates import (alpha_of, faces_of, crossing_pairings, reverse_code, cocycles, class_of,
                            harmonic_positions, defects_of_straight_drawing, v_of, k_of, order_at, PERM)

TRI = (3, 6, 9)
OPEN = {0: 1, 1: 0, 2: 3, 3: 2}          # F with N, R with B
JN = 'FNRB'
ORTHOGONAL = [(1, 0, 0, 1), (-1, 0, 0, -1), (1, 0, 0, -1), (-1, 0, 0, 1), (0, 1, 1, 0), (0, -1, -1, 0), (0, 1, -1, 0), (0, -1, 1, 0)]


def say(*a):
    print(*a, flush=True)


def systems(label):
    out = []
    cur = None
    for ln in open('data/section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.raw.out.txt'):
        w = ln.split()
        if w[0] == 'DRAWING':
            cur = w[1]
        elif w[0] == 'SYSTEM' and cur == label and w[1] == '9':
            out.append(tuple(int(c) for c in w[2]))
    return out


def stroke_ends(alpha):
    """The stroke with every switch open, as the ends along which it leaves each mark, from the top along 9-1."""
    out = []
    e = 0
    while True:
        out.append(e)
        a = alpha[e]
        e = 4 * (a // 4) + OPEN[a % 4]
        if e == 0:
            return out


def automorphisms(alpha):
    """Every map of the nine marks that keeps the graph (two marks joined by a segment go to two marks joined by a
    segment). The graph of each drawing treated here is simple, which is asserted."""
    adj = {v: set(alpha[4 * v + j] // 4 for j in range(4)) for v in range(9)}
    assert all(len(adj[v]) == 4 for v in range(9))
    out = []

    def rec(img):
        v = len(img)
        if v == 9:
            out.append(tuple(img))
            return
        for w in range(9):
            if w in img:
                continue
            if all((u in adj[v]) == (img[u] in adj[w]) for u in range(v)):
                rec(img + [w])

    rec([])
    return out


def end_map(alpha, vm):
    """The map of the 36 ends induced by a map of the marks of a simple graph."""
    em = {}
    for e in range(36):
        v, w = e // 4, alpha[e] // 4
        for j in range(4):
            if alpha[4 * vm[v] + j] // 4 == vm[w]:
                em[e] = 4 * vm[v] + j
    assert len(em) == 36
    return em


def image_code_by_ends(code, vm, em):
    out = [None] * 9
    for v in range(9):
        o = [em[4 * v + j] % 4 for j in order_at(code[v])]
        i = o.index(0)
        o = tuple(o[i:] + o[:i])
        out[vm[v]] = PERM.index(o[1:])
    return tuple(out)


def displacement(pos, tau, alpha, e):
    w = alpha[e] // 4
    return (pos[w][0] + tau[e][0] - pos[e // 4][0], pos[w][1] + tau[e][1] - pos[e // 4][1])


def action_matrix(pos, tau, alpha, em):
    """The matrix M with displacement(image of e) = displacement(e) M for every end e, or None."""
    ds = [(displacement(pos, tau, alpha, e), displacement(pos, tau, alpha, em[e])) for e in range(36)]
    M = None
    for (d1, i1), (d2, i2) in itertools.combinations(ds, 2):
        det = d1[0] * d2[1] - d1[1] * d2[0]
        if det != 0:
            inv = [[d2[1] / det, -d1[1] / det], [-d2[0] / det, d1[0] / det]]
            M = [[inv[0][0] * i1[c] + inv[0][1] * i2[c] for c in range(2)], [inv[1][0] * i1[c] + inv[1][1] * i2[c] for c in range(2)]]
            break
    for d, i in ds:
        if (d[0] * M[0][0] + d[1] * M[1][0], d[0] * M[0][1] + d[1] * M[1][1]) != i:
            return None
    return (M[0][0], M[0][1], M[1][0], M[1][1])


def change_basis(pos, tau, A):
    a, b, c, d = A
    return ({v: (x * a + y * c, x * b + y * d) for v, (x, y) in pos.items()}, [(x * a + y * c, x * b + y * d) for (x, y) in tau])


def conj(M, A):
    """A^-1 M A for 2 x 2 matrices given as (a, b, c, d), rows first."""
    a, b, c, d = A
    det = a * d - b * c
    Ai = (Fr(d, det), Fr(-b, det), Fr(-c, det), Fr(a, det))

    def mul(P, Q):
        return (P[0] * Q[0] + P[1] * Q[2], P[0] * Q[1] + P[1] * Q[3], P[2] * Q[0] + P[3] * Q[2], P[2] * Q[1] + P[3] * Q[3])

    return mul(mul(Ai, M), A)


def best_basis(pos, tau, alpha, Ms):
    """The integer change of basis (entries from -3 to 3) after which every matrix of Ms is a symmetry of the square
    and the sum of the squared lengths of the eighteen segments is least; ties by the matrix."""
    ev = [displacement(pos, tau, alpha, e) for e in range(36) if e < alpha[e]]
    best = None
    for A in itertools.product(range(-3, 4), repeat=4):
        a, b, c, d = A
        if a * d - b * c not in (1, -1):
            continue
        if any(tuple(conj(M, A)) not in ORTHOGONAL for M in Ms):
            continue
        key = (sum((x * a + y * c) ** 2 + (x * b + y * d) ** 2 for x, y in ev), A)
        if best is None or key < best:
            best = key
    return best


def reduce_to_square(pos, tau, alpha, centre):
    """Translate so that the mark 9 sits at the given point, and reduce every position to the unit square."""
    sh = {}
    newpos = {}
    for v in range(9):
        x = pos[v][0] - pos[0][0] + centre[0]
        y = pos[v][1] - pos[0][1] + centre[1]
        fx, fy = x.numerator // x.denominator, y.numerator // y.denominator
        sh[v] = (fx, fy)
        newpos[v] = (x - fx, y - fy)
    newtau = []
    for e in range(36):
        v, w = e // 4, alpha[e] // 4
        newtau.append((tau[e][0] + sh[w][0] - sh[v][0], tau[e][1] + sh[w][1] - sh[v][1]))
    return newpos, newtau


def sides_of(alpha, faces, cyc_ends):
    """The two sides of a closed curve given by its ends: the faces on each, joined across segments off the curve."""
    on = set(cyc_ends) | {alpha[e] for e in cyc_ends}
    fof = {e: i for i, f in enumerate(faces) for e in f}
    comp = list(range(len(faces)))

    def find(x):
        while comp[x] != x:
            x = comp[x]
        return x

    for e in range(36):
        if e not in on:
            a, b = find(fof[e]), find(fof[alpha[e]])
            if a != b:
                comp[a] = b
    groups = {}
    for i in range(len(faces)):
        groups.setdefault(find(i), []).append(i)
    out = []
    for g in groups.values():
        ends = [e for i in g for e in faces[i]]
        marks = {e // 4 for e in ends}
        segs = {min(e, alpha[e]) for e in ends}
        inner = sorted(s for s in segs if s not in on and alpha[s] not in on)
        out.append({'faces': g, 'euler': len(marks) - len(segs) + len(g), 'inner': inner})
    return out


def describe(line, record):
    lab = name(line)
    alpha = alpha_of([TRI, line])
    tor = systems(lab)
    special = [c for c in tor if 'open' not in crossing_pairings(c)]
    auts = automorphisms(alpha)
    say('=' * 110)
    say('THE LINE', lab, '| torus systems:', len(tor), '| the open pairing crosses at no mark on:', len(special))
    say('maps of the nine marks that keep the graph:', len(auts), '|',
        ['(' + ' '.join('%d>%d' % (k_of(v), k_of(a[v])) for v in [1, 2, 3, 4, 5, 6, 7, 8, 0]) + ')' for a in auts])
    st = stroke_ends(alpha)
    assert len(st) == 18
    say('the stroke from the top:', '-'.join(str(k_of(e // 4)) for e in st) + '-9')

    def dart(k, j):
        v = v_of(k)
        for jj in range(4):
            if alpha[4 * v + jj] // 4 == v_of(j):
                return 4 * v + jj
        raise AssertionError

    def segname(e):
        a, b = k_of(e // 4), k_of(alpha[e] // 4)
        kind = 'arc' if e % 4 in (0, 3) else ('side' if a in TRI else 'chord')
        return '%s %d-%d' % (kind, a, b)

    cyc = {'circle': [1, 2, 3, 4, 5, 6, 7, 8, 9], 'line': list(line), 'triangle': [3, 6, 9]}
    cycd = {n_: [dart(c[i], c[(i + 1) % len(c)]) for i in range(len(c))] for n_, c in cyc.items()}
    classes = sorted({min(c, reverse_code(c)) for c in special})
    say('up to turning the surface over:', len(classes), 'drawings')
    moving = [a for a in auts if any(a[v] != v for v in range(9))]
    for num, code in enumerate(classes, 1):
        assert len(faces_of(alpha, code)) == 9
        say('-' * 110)
        say('DRAWING', num, 'of', lab, '| rotation code at the marks 9, 1, ..., 8:', ''.join(map(str, code)))
        say('  order of the ends round each mark (F forward arc, N nearer chord, R farther chord, B backward arc):')
        cp = crossing_pairings(code)
        for v in [1, 2, 3, 4, 5, 6, 7, 8, 0]:
            o = order_at(code[v])
            say('    mark %d: %s | crossing pairing: %s' % (k_of(v), ', '.join('%s to %d' % (JN[j], k_of(alpha[4 * v + j] // 4)) for j in o), cp[v]))
        say('  marks in the flat order (the crossed pairing crosses):', sorted(k_of(v) for v in range(9) if cp[v] == 'crossed'),
            '| marks where the closed pairing crosses:', sorted(k_of(v) for v in range(9) if cp[v] == 'closed'))
        tau, faces = cocycles(alpha, code)
        pos = harmonic_positions(alpha, tau)
        Ms = []
        what = []
        for a in moving:
            vm = {v: a[v] for v in range(9)}
            em = end_map(alpha, vm)
            img = image_code_by_ends(code, vm, em)
            if img == code or img == reverse_code(code):
                M = action_matrix(pos, tau, alpha, em)
                assert M is not None
                Ms.append(M)
                what.append('itself, the same way round' if img == code else 'itself, turned over')
            else:
                what.append(None)
        bb = best_basis(pos, tau, alpha, Ms)
        pos, tau = change_basis(pos, tau, bb[1])
        pos, tau = reduce_to_square(pos, tau, alpha, (Fr(1, 2), Fr(1, 2)))
        bad = defects_of_straight_drawing(alpha, tau, pos)
        for a, wh in zip(moving, what):
            vm = {v: a[v] for v in range(9)}
            pairs = [(k_of(v), k_of(vm[v])) for v in [1, 2, 3, 4, 5, 6, 7, 8, 0] if k_of(v) < k_of(vm[v])]
            if wh is None:
                say('  the map exchanging', pairs, 'carries the drawing to another rotation system')
                continue
            em = end_map(alpha, vm)
            M2 = action_matrix(pos, tau, alpha, em)
            t = (pos[vm[0]][0] - (pos[0][0] * M2[0] + pos[0][1] * M2[2]), pos[vm[0]][1] - (pos[0][0] * M2[1] + pos[0][1] * M2[3]))
            okk = all(((pos[v][0] * M2[0] + pos[v][1] * M2[2] + t[0] - pos[vm[v]][0]) % 1,
                       (pos[v][0] * M2[1] + pos[v][1] * M2[3] + t[1] - pos[vm[v]][1]) % 1) == (0, 0) for v in range(9))
            det = M2[0] * M2[3] - M2[1] * M2[2]
            say('  the map exchanging', pairs, 'carries the drawing to', wh,
                '| on the flat torus it is (x, y) -> (x, y) M + t with M = (%s, %s; %s, %s)' % tuple(str(x) for x in M2),
                ', determinant', det, ', t = (%s, %s)' % tuple(str(x % 1) for x in t), '| every mark goes to its image:', okk)
        fl = sorted((len(f) for f in faces), reverse=True)
        say('  faces, by the marks round each:', sorted(['-'.join(str(k_of(e // 4)) for e in f) for f in faces], key=lambda s: (len(s), s)))
        say('  face lengths:', fl, '| sum', sum(fl))
        cl = {n_: class_of(cycd[n_], tau) for n_ in cycd}
        cl['stroke'] = class_of(st, tau)
        say('  classes in the first homology (basis: the two sides of the square):', cl)
        say('  winds:', {n_: c != (0, 0) for n_, c in cl.items()})
        det = {(a, b): cl[a][0] * cl[b][1] - cl[a][1] * cl[b][0] for a, b in itertools.combinations(['circle', 'line', 'triangle', 'stroke'], 2)}
        say('  intersection numbers (determinants of pairs of classes):', det)
        for n_ in ('circle', 'line', 'triangle'):
            if cl[n_] == (0, 0):
                for sd in sides_of(alpha, faces, cycd[n_]):
                    say('  the %s does not wind; a side of it with Euler number %d: faces %s | segments inside: %s'
                        % (n_, sd['euler'], ['-'.join(str(k_of(e // 4)) for e in faces[i]) for i in sd['faces']], [segname(s) for s in sd['inner']]))
        say('  straight drawing on the flat torus: pairs of segments that cross or touch:', bad, '| change of basis:', bb[1],
            '| sum of squared lengths:', bb[0])
        say('  positions (x, y) in the unit square, exact:')
        for v in [1, 2, 3, 4, 5, 6, 7, 8, 0]:
            say('    mark %d: (%s, %s)' % (k_of(v), pos[v][0], pos[v][1]))
        say('  segments, with the lattice vector to be added at the second mark:')
        segs = []
        for e in range(36):
            if e < alpha[e]:
                a, b = k_of(e // 4), k_of(alpha[e] // 4)
                kind = 'arc' if e % 4 in (0, 3) else ('triangle' if a in TRI else 'line')
                segs.append((kind, a, b, tau[e]))
        for kind in ('arc', 'line', 'triangle'):
            say('    %-8s' % kind, ' '.join('%d-%d%s' % (a, b, '' if t == (0, 0) else '(%+d,%+d)' % t) for k_, a, b, t in segs if k_ == kind))
        record.append({'line': lab, 'drawing': num, 'code': ''.join(map(str, code)),
                       'pos': {str(k_of(v)): [str(pos[v][0]), str(pos[v][1])] for v in range(9)},
                       'segments': [[kind, a, b, int(t[0]), int(t[1])] for kind, a, b, t in segs],
                       'order': {str(k_of(v)): [[JN[j], k_of(alpha[4 * v + j] // 4)] for j in order_at(code[v])] for v in range(9)},
                       'faces': [[k_of(e // 4) for e in f] for f in faces],
                       'classes': {n_: list(c) for n_, c in cl.items()},
                       'stroke': [k_of(e // 4) for e in st]})


record = []
describe((1, 4, 2, 8, 5, 7), record)
describe((1, 5, 2, 8, 4, 7), record)
with open('data/section_14_8_the_torus_drawings.json', 'w') as fh:
    json.dump(record, fh, indent=1)
say('written: data/section_14_8_the_torus_drawings.json')
