"""A small engine for the setting (3k, 3) with every switch open (24 December 2026), for the programs that test
properties stated on one drawing against P5 on every circle carrying the evenly spaced triangle (n = 3k).

It is written independently of section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py and of the programs
of Proposition 2.24 and Corollary 2.25, so that it checks them.

Marks are the residues mod n = 3k. The vertices are V_0 = 0, V_1 = k, V_2 = 2k (the evenly spaced triangle of P1);
the gap G_i holds the marks i*k + 1, ..., i*k + k - 1, between V_i and V_{i+1}, and a mark x of G_i has the
position x - i*k in 1..k-1 (m = k - 1 marks to a gap). A line is a cyclic sequence of the 3(k-1) gap marks.

Two ways of counting the closed curves with every switch open are given:
- curves_traced: segments (the n arcs and all chords) are followed end to end through the switches of Definition
  2.2 (forward arc with the nearer chord, farther chord with the backward arc);
- curves_by_arcs: with every switch open every curve alternates arc and chord, since each switch pairs an arc with
  a chord. So the curves are the cycles of the graph whose nodes are the n arcs and whose edges are the chords, a
  chord joining, at each of its ends x, the forward arc of x when it is the nearer chord there and the backward arc
  when it is the farther one. Each arc receives exactly two chords (the nearer chord at its start and the farther
  chord at its end), so the graph is 2-regular and its cycles are its components.
The two counts agree on every closed line on 9 and 12 marks (60 and 20,160 lines).
"""
from collections import defaultdict, Counter


def setting(k):
    n = 3 * k
    V = [0, k, 2 * k]
    gaps = [list(range(i * k + 1, i * k + k)) for i in range(3)]
    return n, V, gaps


def gap_of(x, k):
    return x // k


def pos_of(x, k):
    return x % k


def line_chords(cyc):
    L = len(cyc)
    return [tuple(sorted((cyc[i], cyc[(i + 1) % L]))) for i in range(L)]


def triangle_chords(k):
    return [(0, k), (k, 2 * k), (0, 2 * k)]


def crosses(c, d):
    a, b = c
    x, y = d
    if len({a, b, x, y}) < 4:
        return False
    return (a < x < b) != (a < y < b)


def crossings(chords):
    return sum(1 for i in range(len(chords)) for j in range(i + 1, len(chords)) if crosses(chords[i], chords[j]))


def near_far(chords, n):
    """For each mark: (index of the nearer chord, index of the farther chord), by the far end met first forward."""
    at = defaultdict(list)
    for idx, (a, b) in enumerate(chords):
        at[a].append((idx, b))
        at[b].append((idx, a))
    nf = {}
    for x, lst in at.items():
        assert len(lst) == 2, (x, lst)
        lst = sorted(lst, key=lambda t: (t[1] - x) % n)
        nf[x] = (lst[0][0], lst[1][0])
    return nf


def curves_by_arcs(chords, n):
    """Number of closed curves with every switch open, by the arc graph (see the module docstring)."""
    nf = near_far(chords, n)
    parent = list(range(n))

    def find(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u

    attach = defaultdict(list)
    for x, (iN, iR) in nf.items():
        attach[iN].append(x % n)          # nearer chord at x joins the forward arc a_x
        attach[iR].append((x - 1) % n)    # farther chord at x joins the backward arc a_{x-1}
    for idx, arcs in attach.items():
        u, v = arcs
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[ru] = rv
    return len({find(u) for u in range(n)})


def curves_traced(chords, n):
    """Number of closed curves with every switch open, by following segments through the switches."""
    nf = near_far(chords, n)
    # segment ids: ('a', x) the arc from x to x+1; ('c', idx) a chord
    def label(seg, x):
        if seg[0] == 'a':
            return 'F' if seg[1] == x else 'B'
        iN, iR = nf[x]
        return 'N' if seg[1] == iN else 'R'

    def seg_of(x, lab):
        if lab == 'F':
            return ('a', x)
        if lab == 'B':
            return ('a', (x - 1) % n)
        iN, iR = nf[x]
        return ('c', iN if lab == 'N' else iR)

    def other_end(seg, x):
        if seg[0] == 'a':
            a = seg[1]
            return (a + 1) % n if x == a else a
        a, b = chords[seg[1]]
        return b if x == a else a

    partner = {'F': 'N', 'N': 'F', 'R': 'B', 'B': 'R'}
    segs = [('a', x) for x in range(n)] + [('c', i) for i in range(len(chords))]
    seen = set()
    count = 0
    for s0 in segs:
        if s0 in seen:
            continue
        count += 1
        # start at one end of s0
        x0 = s0[1] if s0[0] == 'a' else chords[s0[1]][0]
        seg, x = s0, x0
        while True:
            seen.add(seg)
            y = other_end(seg, x)
            lab = label(seg, y)
            nxt = seg_of(y, partner[lab])
            seg, x = nxt, y
            if seg == s0 and x == x0:
                break
            if seg in seen and not (seg == s0):
                raise AssertionError('a segment met twice on one curve')
    return count


def drawing(cyc, k):
    n, V, gaps = setting(k)
    return triangle_chords(k) + line_chords(cyc), n


def is_one_stroke(cyc, k):
    ch, n = drawing(cyc, k)
    return curves_by_arcs(ch, n) == 1


def X_of(cyc, k):
    ch, n = drawing(cyc, k)
    return crossings(ch)


def chord_gaps(c, k):
    return {gap_of(c[0], k), gap_of(c[1], k)}


def vertex_around(c, k):
    """The vertex index j a chord between two gaps goes around: gaps {j-1, j} (mod 3)."""
    gs = chord_gaps(c, k)
    assert len(gs) == 2
    for j in range(3):
        if gs == {(j - 1) % 3, j}:
            return j
    raise AssertionError


def site_terms(cyc, k):
    """X = 2g + sum over gaps of x_G + sum over vertices of x_V, every crossing of two line chords being placed at the
    one gap the two share, or at the vertex both go around when they share two gaps."""
    lines = line_chords(cyc)
    g = sum(1 for c in lines if len(chord_gaps(c, k)) == 2)
    xG = [0, 0, 0]
    xV = [0, 0, 0]
    for i in range(len(lines)):
        for j in range(i + 1, len(lines)):
            c, d = lines[i], lines[j]
            if not crosses(c, d):
                continue
            sc, sd = chord_gaps(c, k), chord_gaps(d, k)
            common = sc & sd
            assert common, (c, d)
            if len(common) == 2:
                xV[vertex_around(c, k)] += 1
            else:
                (G,) = tuple(common)
                xG[G] += 1
    return g, xG, xV


def small_gap_config(cyc, k, i):
    """Inside chords of G_i (as position pairs) and, at each position, (ends toward V_i, ends toward V_{i+1})."""
    lines = line_chords(cyc)
    m = k - 1
    inside = []
    ba = [[0, 0] for _ in range(m)]
    for c in lines:
        gs = [gap_of(c[0], k), gap_of(c[1], k)]
        for end, other in ((c[0], c[1]), (c[1], c[0])):
            if gap_of(end, k) != i:
                continue
            go = gap_of(other, k)
            p = pos_of(end, k) - 1
            if go == i:
                continue
            if go == (i - 1) % 3:
                ba[p][0] += 1
            else:
                ba[p][1] += 1
        if gs[0] == gs[1] == i:
            inside.append(tuple(sorted((pos_of(c[0], k), pos_of(c[1], k)))))
    return (tuple(sorted(inside)), tuple(tuple(t) for t in ba))


def vertex_config(cyc, k, j):
    """Chords around V_j, as (position in G_{j-1}, position in G_j)."""
    lines = line_chords(cyc)
    out = []
    for c in lines:
        gs = chord_gaps(c, k)
        if gs == {(j - 1) % 3, j}:
            a, b = c
            if gap_of(a, k) == (j - 1) % 3:
                out.append((pos_of(a, k), pos_of(b, k)))
            else:
                out.append((pos_of(b, k), pos_of(a, k)))
    return tuple(sorted(out))


def large_gap_config(cyc, k, i):
    return (vertex_config(cyc, k, i), small_gap_config(cyc, k, i)[0], vertex_config(cyc, k, (i + 1) % 3))


def runs_per_gap(cyc, k):
    """Number of maximal runs of the line inside each gap (e_i / 2)."""
    L = len(cyc)
    runs = [0, 0, 0]
    for t in range(L):
        a, b = cyc[t], cyc[(t + 1) % L]
        if gap_of(a, k) != gap_of(b, k):
            runs[gap_of(b, k)] += 1
    return runs


def assemble(k, insides, vconfs):
    """Chords from inside position pairs of each gap and position pairs around each vertex; None unless they form a
    single closed line through all 3(k-1) gap marks with no chord twice. Returns the cyclic sequence from mark 1."""
    chords = []
    for i in range(3):
        for (p, q) in insides[i]:
            chords.append(tuple(sorted((i * k + p, i * k + q))))
    for j in range(3):
        gb, ga = (j - 1) % 3, j
        for (p, q) in vconfs[j]:
            chords.append(tuple(sorted((gb * k + p, ga * k + q))))
    if len(set(chords)) != len(chords):
        return None
    adj = defaultdict(list)
    for a, b in chords:
        adj[a].append(b)
        adj[b].append(a)
    n, V, gaps = setting(k)
    marks = [x for g in gaps for x in g]
    if any(len(adj[x]) != 2 for x in marks) or set(adj) != set(marks):
        return None
    cyc = [marks[0]]
    prev = None
    cur = marks[0]
    while True:
        nb = adj[cur]
        nxt = nb[0] if nb[0] != prev else nb[1]
        if nxt == marks[0]:
            break
        cyc.append(nxt)
        prev, cur = cur, nxt
        if len(cyc) > len(marks):
            return None
    if len(cyc) != len(marks):
        return None
    return tuple(cyc)


def canon(cyc):
    """Canonical form of a closed line: start at its least mark, the smaller of the two directions."""
    L = len(cyc)
    i = cyc.index(min(cyc))
    f = tuple(cyc[(i + t) % L] for t in range(L))
    r = tuple(cyc[(i - t) % L] for t in range(L))
    return min(f, r)


def name(cyc):
    return '-'.join(str(x) for x in canon(cyc))


def is_polygon(cyc, k):
    c = canon(cyc)
    return list(c) == sorted(c)
