"""Rotation systems, faces, homology classes and flat-torus coordinates for a drawing on nine marks (27 December 2026). Exact: integers and fractions only. No code of another program is imported.

Numbering shared with section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.c: mark v = 0..8, v = 0 being the paper's
mark 9 (the top) and v = 1..8 the paper's marks 1..8; the end 4v + j of mark v with j = 0 the forward arc F, 1 the
nearer chord N, 2 the farther chord R, 3 the backward arc B. A rotation code r = 0..5 at a mark is the cyclic order
(F, x, y, z) with (x, y, z) = PERM[r].
"""
from fractions import Fraction as Fr

from section_14_8_library_the_drawings_of_definitions_2_1_and_2_2_on_a_second_engine import far_ends, role

PERM = [(1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)]
REVERSED = {0: 5, 5: 0, 1: 3, 3: 1, 2: 4, 4: 2}
J = {'F': 0, 'N': 1, 'R': 2, 'B': 3}
# the pairing that crosses at a mark is the one that joins F to the end opposite it, PERM[r][1]
CROSSING_PAIRING = {1: 'open', 2: 'crossed', 3: 'closed'}


def v_of(k):
    """Paper's mark k (1..9) -> index 0..8."""
    return k % 9


def k_of(v):
    return 9 if v == 0 else v


def alpha_of(lines, n=9):
    """The other end of the segment at each end, for the drawing of the circle with the given closed lines."""
    fe = far_ends(n, lines)
    al = [None] * (4 * n)
    for k in range(1, n + 1):
        v = v_of(k)
        al[4 * v + 0] = 4 * v_of(k % n + 1) + 3
        al[4 * v + 3] = 4 * v_of((k - 2) % n + 1) + 0
        for r, j in (('N', fe[k][0]), ('R', fe[k][1])):
            al[4 * v + J[r]] = 4 * v_of(j) + J[role(n, fe, j, k)]
    assert all(al[al[e]] == e and al[e] != e for e in range(4 * n))
    return al


def order_at(code_v):
    return (0,) + PERM[code_v]


def faces_of(alpha, code):
    """The faces of the rotation system: each a list of ends e, the face passing along the segment from the mark
    of e to the mark of alpha[e]."""
    nxt = {}
    for v in range(9):
        o = order_at(code[v])
        for i in range(4):
            nxt[4 * v + o[i]] = 4 * v + o[(i + 1) % 4]
    seen = set()
    out = []
    for e in range(36):
        if e in seen:
            continue
        f = []
        x = e
        while x not in seen:
            seen.add(x)
            f.append(x)
            x = nxt[alpha[x]]
        out.append(f)
    return out


def crossing_pairings(code):
    """At each mark, the pairing of its four ends that crosses in this rotation system."""
    return [CROSSING_PAIRING[PERM[code[v]][1]] for v in range(9)]


def reverse_code(code):
    return tuple(REVERSED[r] for r in code)


def image_code(code, vmap, jmap):
    """The rotation system carried by a map of the drawing: mark v -> vmap[v], local end j -> jmap[j]."""
    out = [None] * 9
    for v in range(9):
        o = [jmap[j] for j in order_at(code[v])]
        i = o.index(0)
        o = tuple(o[i:] + o[:i])
        out[vmap[v]] = PERM.index(o[1:])
    return tuple(out)


def cocycles(alpha, code):
    """Two closed integer forms tau[e] = (t1, t2) on the ends, a basis of the first cohomology of the torus on
    which the rotation system with nine faces lies: tau[alpha[e]] = -tau[e], and tau sums to zero round each face."""
    faces = faces_of(alpha, code)
    assert len(faces) == 9
    fof = {e: i for i, f in enumerate(faces) for e in f}
    # spanning tree of the graph, grown from mark 0
    intree = set()
    seen = {0}
    queue = [0]
    while queue:
        v = queue.pop(0)
        for j in range(4):
            e = 4 * v + j
            w = alpha[e] // 4
            if w not in seen:
                seen.add(w)
                intree.add(e)
                intree.add(alpha[e])
                queue.append(w)
    assert len(seen) == 9 and len(intree) == 16
    cot = [e for e in range(36) if e not in intree and e < alpha[e]]
    # spanning tree of the faces through segments off the first tree
    parent = {0: None}
    queue = [0]
    used = set()
    while queue:
        f = queue.pop(0)
        for e in cot:
            for a, b in ((e, alpha[e]), (alpha[e], e)):
                if fof[a] == f and fof[b] not in parent:
                    parent[fof[b]] = (f, a)      # reached from f across the segment, leaving f at the end a
                    used.add(e)
                    queue.append(fof[b])
    assert len(parent) == 9
    gens = [e for e in cot if e not in used]
    assert len(gens) == 2, gens

    def path_to_root(f):
        out = []
        while parent[f] is not None:
            g, a = parent[f]
            out.append(a)       # a lies in g, alpha[a] lies in f: crossing from g to f
            f = g
        return out

    forms = []
    for g in gens:
        om = [0] * 36
        # the closed curve through the faces: from the root to face(g), across g to face(alpha[g]), back to the root
        for a in path_to_root(fof[g]):
            om[a] += 1
            om[alpha[a]] -= 1
        om[g] += 1
        om[alpha[g]] -= 1
        for a in path_to_root(fof[alpha[g]]):
            om[a] -= 1
            om[alpha[a]] += 1
        assert all(sum(om[e] for e in f) == 0 for f in faces)
        assert all(om[alpha[e]] == -om[e] for e in range(36))
        forms.append(om)
    return [(forms[0][e], forms[1][e]) for e in range(36)], faces


def solve(Am, Bm):
    """Gauss-Jordan elimination over the rationals: X with Am X = Bm (Bm with several columns)."""
    n = len(Am)
    M = [[Fr(x) for x in Am[i]] + [Fr(x) for x in Bm[i]] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0)
        M[c], M[p] = M[p], M[c]
        d = M[c][c]
        M[c] = [x / d for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                fct = M[i][c]
                M[i] = [x - fct * y for x, y in zip(M[i], M[c])]
    return [row[n:] for row in M]


def harmonic_positions(alpha, tau):
    """Positions of the nine marks in the plane, mark 0 at the origin, such that every mark is the mean of its four
    neighbours, the neighbour across the end e being placed at pos[mark of alpha[e]] + tau[e]. Exact rationals."""
    un = list(range(1, 9))
    ix = {v: i for i, v in enumerate(un)}
    Am = [[0] * 8 for _ in range(8)]
    Bm = [[0, 0] for _ in range(8)]
    for v in un:
        Am[ix[v]][ix[v]] = 4
        for j in range(4):
            e = 4 * v + j
            w = alpha[e] // 4
            if w != 0:
                Am[ix[v]][ix[w]] -= 1
            Bm[ix[v]][0] += tau[e][0]
            Bm[ix[v]][1] += tau[e][1]
    X = solve(Am, Bm)
    pos = {0: (Fr(0), Fr(0))}
    for v in un:
        pos[v] = (X[ix[v]][0], X[ix[v]][1])
    return pos


def orient(p, q, r):
    v = (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    return (v > 0) - (v < 0)


def on_open(p, a, b):
    if orient(a, b, p) != 0:
        return False
    dot = (p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])
    return 0 < dot < (b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2


def defects_of_straight_drawing(alpha, tau, pos):
    """Every pair of straight segments of the drawing on the flat torus R^2 / Z^2 that cross or touch away from a
    common end, and every pair of marks at one point. Empty when the straight drawing is an embedding."""
    segs = {}
    for e in range(36):
        if e < alpha[e]:
            a = pos[e // 4]
            w = alpha[e] // 4
            b = (pos[w][0] + tau[e][0], pos[w][1] + tau[e][1])
            segs[e] = (a, b)
    R = int(max(max(abs(s[1][0] - s[0][0]), abs(s[1][1] - s[0][1])) for s in segs.values())) + 2
    shifts = [(i, j) for i in range(-R, R + 1) for j in range(-R, R + 1)]
    bad = []
    es = sorted(segs)
    for i1, e1 in enumerate(es):
        A1, B1 = segs[e1]
        for e2 in es[i1:]:
            for (i, j) in shifts:
                if e1 == e2 and (i, j) == (0, 0):
                    continue
                A2 = (segs[e2][0][0] + i, segs[e2][0][1] + j)
                B2 = (segs[e2][1][0] + i, segs[e2][1][1] + j)
                o1, o2, o3, o4 = orient(A1, B1, A2), orient(A1, B1, B2), orient(A2, B2, A1), orient(A2, B2, B1)
                if o1 * o2 < 0 and o3 * o4 < 0:
                    bad.append(('cross', e1, e2, (i, j)))
                elif on_open(A2, A1, B1) or on_open(B2, A1, B1) or on_open(A1, A2, B2) or on_open(B1, A2, B2):
                    bad.append(('touch', e1, e2, (i, j)))
                elif o1 == o2 == o3 == o4 == 0 and (A1, B1) != (A2, B2) and (A1, B1) != (B2, A2):
                    # collinear: overlap when the projections share more than a point
                    d = (B1[0] - A1[0], B1[1] - A1[1])
                    t = sorted([0, d[0] * d[0] + d[1] * d[1]])
                    u = sorted([(A2[0] - A1[0]) * d[0] + (A2[1] - A1[1]) * d[1], (B2[0] - A1[0]) * d[0] + (B2[1] - A1[1]) * d[1]])
                    if max(t[0], u[0]) < min(t[1], u[1]):
                        bad.append(('overlap', e1, e2, (i, j)))
    pts = {}
    for v in range(9):
        key = (pos[v][0] % 1, pos[v][1] % 1)
        if key in pts:
            bad.append(('two marks at one point', pts[key], v))
        pts[key] = v
    return bad


def class_of(walk_ends, tau):
    """The class in the first homology of the torus of the closed curve that passes along the given ends."""
    return (sum(tau[e][0] for e in walk_ends), sum(tau[e][1] for e in walk_ends))
