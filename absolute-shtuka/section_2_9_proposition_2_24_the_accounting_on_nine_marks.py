"""Proposition 2.24: the steps of the accounting on nine marks, checked one by one against the traced strokes
(24 December 2026).

Builds on section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py and section_2_9_proposition_2_24_the_one_drawing_at_nine_and_eight_marks.py. Nine marks, triangle 0-3-6, gaps
G1 = (1, 2), G2 = (4, 5), G3 = (7, 8), each written (p, q) in the forward order; every switch open. A line is clean
when no chord joins the two marks of a gap. A line chord at a gap mark is a before-chord (B) when the vertex it goes
around is the vertex before the gap, an after-chord (A) when it is the vertex after. At a mark, N is the chord whose
far end comes first going forward and R the other. The boundary order of the four chord ends at a gap is
(p, R), (p, N), (q, R), (q, N): along the circle, and at one mark in the order the chords leave it.

The steps of the proof of Proposition 2.24, each checked here on every clean line:
- S1, the passage rule: on every curve, a line chord that arrives at the gap mark x as N(x) is followed, after arcs
  and sides only, by the chord R(x') at the other mark x' of the gap, and one that arrives as R(x) by N(x').
- S2, the gap pairs (p, N) with (q, R) and (p, R) with (q, N); each pair joins a before-end to an after-end, and in
  the boundary order it joins the first before-end to the second after-end.
- S3, the two chords around a vertex keep the boundary order of their ends exactly when they cross.
- S4, the parity of the lap: the drawing is one stroke exactly when the number of vertices whose two chords cross is
  odd; for a single closed line it is then one.
- S5, the cover: beside every vertex at least one gap is inverted (t >= 1), on every clean line.
- S6, the circuits of chords: among all sets of chords through the six marks with two at each mark, none inside a
  gap and none doubled, those with t = (1, 1, 1) form one closed line exactly when the number of vertices whose two
  chords cross is even; with all three crossing they are two triangles.
- S7, the inverted gap of B: exchanging the two marks of B's gap with t = 2 carries each line of B to a line of A.
- S8, the facts of an independent check: A and B are orbits under the rotation +3, each with one member kept by the mirror
  d -> -d; on 1-4-2-8-5-7 and 1-5-2-8-4-7 the mark three steps along the line from d is -d (Midy), and on the
  other four lines it is not.
- S9, eight marks: at a gap of one mark the passage goes from one line chord at the mark to the other, so the
  stroke follows the line and every line is one stroke.
"""
from itertools import combinations
from collections import Counter
from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import Drawing, closed_lines, line_str, chords_cross, act_line, canon_line
from section_2_9_proposition_2_24_the_one_drawing_at_nine_and_eight_marks import vertices_around

N9 = 9
TRI = (0, 3, 6)
GAPS = [(1, 2), (4, 5), (7, 8)]
GAP_OF = {m: i for i, g in enumerate(GAPS) for m in g}
V_BEFORE = {0: 0, 1: 3, 2: 6}
V_AFTER = {0: 3, 1: 6, 2: 0}


def clean(line):
    return all(GAP_OF[line[i]] != GAP_OF[line[(i + 1) % len(line)]] for i in range(len(line)))


def chord_seg(d, a, b):
    return d.chord_id[frozenset((a, b))]


def kind_at(c, x):
    """'B' or 'A' for the line chord c at the gap mark x."""
    g = GAP_OF[x]
    v = vertices_around(c, TRI, N9)
    assert len(v) == 1
    return 'B' if v[0] == V_BEFORE[g] else 'A'


def nr_at(d, x):
    """The chords N(x) and R(x) at the mark x, as frozensets."""
    F, Ns, Rs, Bs = d.ends[x]
    inv = {v: c for c, v in d.chord_id.items()}
    return inv[Ns], inv[Rs]


def check_line(line):
    d = Drawing([TRI, line], n=N9)
    allopen = ('O',) * N9
    curves = d.trace(allopen)
    lchords = set(c for c in d.chords if not set(c) <= set(TRI))
    inv = {v: c for c, v in d.chord_id.items()}
    report = {}
    # S1: the passage rule along every curve
    s1 = True
    for cur in curves:
        seq = [(s, a, b) for s, a, b in cur if s >= N9 and inv[s] in lchords]
        for i, (s, a, b) in enumerate(seq):
            s2, a2, b2 = seq[(i + 1) % len(seq)]
            g = GAPS[GAP_OF[b]]
            x2 = g[0] if b == g[1] else g[1]
            Nb, Rb = nr_at(d, b)
            Nx, Rx = nr_at(d, x2)
            want = Rx if inv[s] == Nb else Nx
            if a2 != x2 or inv[s2] != want:
                s1 = False
    report['S1'] = s1
    # S2: the gap pairing in the boundary order
    s2ok = True
    rank = {}   # (chord, gap) -> (kind, rank among the ends of that kind at the gap, in boundary order)
    for gi, (p, q) in enumerate(GAPS):
        Np, Rp = nr_at(d, p)
        Nq, Rq = nr_at(d, q)
        order = [(Rp, p), (Np, p), (Rq, q), (Nq, q)]
        kinds = [kind_at(c, x) for c, x in order]
        bpos = [i for i, kk in enumerate(kinds) if kk == 'B']
        apos = [i for i, kk in enumerate(kinds) if kk == 'A']
        if len(bpos) != 2 or len(apos) != 2:
            s2ok = False
            continue
        for r, i in enumerate(bpos):
            rank[(order[i][0], gi)] = ('B', r)
        for r, i in enumerate(apos):
            rank[(order[i][0], gi)] = ('A', r)
        # sigma pairs boundary positions 1-2 and 0-3 (0-based: (p,N)-(q,R) is 1-2, (p,R)-(q,N) is 0-3)
        for i, j in ((1, 2), (0, 3)):
            ki, kj = kinds[i], kinds[j]
            if {ki, kj} != {'A', 'B'}:
                s2ok = False
            bi = i if ki == 'B' else j
            ai = j if ki == 'B' else i
            if bpos.index(bi) + apos.index(ai) != 1:
                s2ok = False
    report['S2'] = s2ok
    # S3: around each vertex, order kept exactly when the two chords cross
    s3ok = True
    par = {}
    for v, (gb, ga) in ((3, (0, 1)), (6, (1, 2)), (0, (2, 0))):
        around = [c for c in lchords if vertices_around(c, TRI, N9) == (v,)]
        assert len(around) == 2
        c1, c2 = around
        cross = chords_cross(c1, c2, N9)
        par[v] = int(cross)
        r1b = rank[(c1, gb)][1]
        r1a = rank[(c1, ga)][1]
        assert rank[(c1, gb)][0] == 'A' and rank[(c1, ga)][0] == 'B'
        kept = (r1b == r1a)
        if kept != cross:
            s3ok = False
    report['S3'] = s3ok
    report['par'] = par
    report['curves'] = len(curves)
    report['S4'] = (len(curves) == 1) == (sum(par.values()) % 2 == 1)
    # t and the cover
    t = []
    for gi, (p, q) in enumerate(GAPS):
        t.append(sum(1 for c in lchords if p in c and kind_at(c, p) == 'A'))
    report['t'] = t
    report['S5'] = all(t[gb] >= 1 or t[ga] >= 1 for gb, ga in ((0, 1), (1, 2), (2, 0)))
    return report


def two_regular_clean():
    """Every set of six chords on the marks 1, 2, 4, 5, 7, 8 with two at each mark, none inside a gap, none doubled."""
    marks = [1, 2, 4, 5, 7, 8]
    allowed = [frozenset(e) for e in combinations(marks, 2) if GAP_OF[e[0]] != GAP_OF[e[1]]]
    out = []
    for es in combinations(allowed, 6):
        deg = {m: 0 for m in marks}
        for e in es:
            for m in e:
                deg[m] += 1
        if all(v == 2 for v in deg.values()):
            out.append(es)
    return out


def components(es):
    adj = {}
    for e in es:
        a, b = tuple(e)
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    seen, comps = set(), 0
    for m in adj:
        if m in seen:
            continue
        comps += 1
        stack = [m]
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            stack.extend(adj[x])
    return comps


def main():
    lines = [l for l in closed_lines([1, 2, 4, 5, 7, 8]) if clean(l)]
    print("Nine marks: %d clean lines (no chord inside a gap)." % len(lines))
    allok = {k: True for k in ('S1', 'S2', 'S3', 'S4', 'S5')}
    for l in lines:
        r = check_line(l)
        for k in allok:
            allok[k] &= r[k]
        print("  %-12s curves %d  t %s  crossing pairs at vertices 0, 3, 6: %d %d %d  S1-S5 %s" % (
            line_str(l), r['curves'], r['t'], r['par'][0], r['par'][3], r['par'][6],
            ''.join('1' if r[k] else '0' for k in ('S1', 'S2', 'S3', 'S4', 'S5'))))
    for k, v in allok.items():
        print("  %s holds on every clean line: %s" % (k, v))
        assert v
    one = [l for l in lines if check_line(l)['curves'] == 1]
    assert all(sum(check_line(l)['par'].values()) == 1 for l in one)
    print("  every one-stroke clean line has exactly one vertex whose two chords cross:", True)

    print("\nS6: sets of six chords, two at each mark, none inside a gap, none doubled.")
    sets = two_regular_clean()
    print("  sets: %d" % len(sets))
    table = {}
    for es in sets:
        lch = list(es)
        t = []
        for gi, (p, q) in enumerate(GAPS):
            t.append(sum(1 for c in lch if p in c and
                         vertices_around(c, TRI, N9)[0] == V_AFTER[gi]))
        par = 0
        okv = True
        for v in TRI:
            around = [c for c in lch if vertices_around(c, TRI, N9) == (v,)]
            if len(around) != 2:
                okv = False
                break
            par += chords_cross(around[0], around[1], N9)
        comps = components(es)
        key = (tuple(t), par if okv else None)
        table.setdefault(key, Counter())[comps] += 1
    for key in sorted(table, key=lambda k: (k[0], -1 if k[1] is None else k[1])):
        print("    t %s, vertices with crossing chords %s: number of closed lines -> sets %s" % (
            key[0], key[1], dict(table[key])))
    s6 = True
    for (t, par), cnt in table.items():
        if t == (1, 1, 1):
            for comps, c in cnt.items():
                if (comps == 1) != (par % 2 == 0):
                    s6 = False
    print("  S6, with t = (1, 1, 1) one closed line exactly when that number is even:", s6)
    assert s6
    assert dict(table[((1, 1, 1), 3)]) == {2: 1}

    print("\nS7: the gap of B with t = 2, its two marks exchanged.")
    A = {canon_line(act_line((1, 3 * j), (1, 4, 2, 8, 5, 7), 9)) for j in range(3)}
    B = {canon_line(act_line((1, 3 * j), (1, 5, 2, 8, 4, 7), 9)) for j in range(3)}
    s7 = True
    for b in sorted(B):
        r = check_line(b)
        gi = r['t'].index(2)
        p, q = GAPS[gi]
        swapped = canon_line(tuple(q if m == p else p if m == q else m for m in b))
        print("    %s: inverted gap %s, exchanged -> %s, in A: %s" % (line_str(b), (p, q), line_str(swapped), swapped in A))
        s7 &= swapped in A
    assert s7

    print("\nS8: orbits, the mirror, and Midy's property.")
    mir = lambda l: canon_line(act_line((-1, 0), l, 9)) == canon_line(l)
    for name, cls in (('A', A), ('B', B)):
        print("    class %s = %s; kept by the mirror: %s" % (name, sorted(line_str(l) for l in cls),
                                                         [line_str(l) for l in sorted(cls) if mir(l)]))
    def midy(l):
        k = len(l)
        return all((l[(i + k // 2) % k] + l[i]) % 9 == 0 for i in range(k))
    for l in sorted(A | B):
        print("    %s: the mark three steps on is -d at every mark: %s" % (line_str(l), midy(l)))
    assert [line_str(l) for l in sorted(A | B) if midy(l)] == ['1-4-2-8-5-7', '1-5-2-8-4-7']

    print("\nS9: eight marks, square 0-2-4-6, the passage at a gap of one mark.")
    for l in closed_lines([1, 3, 5, 7]):
        d = Drawing([(0, 2, 4, 6), l], n=8)
        curves = d.trace(('O',) * 8)
        inv = {v: c for c, v in d.chord_id.items()}
        lch = set(c for c in d.chords if not set(c) <= {0, 2, 4, 6})
        ok = True
        for cur in curves:
            seq = [(s, a, b) for s, a, b in cur if s >= 8 and inv[s] in lch]
            for i, (s, a, b) in enumerate(seq):
                s2, a2, b2 = seq[(i + 1) % len(seq)]
                if a2 != b or inv[s2] == inv[s]:
                    ok = False
        print("    %s: curves %d, each line chord is followed by the other chord at the mark it reaches: %s" % (
            line_str(l, 8), len(curves), ok))
        assert ok and len(curves) == 1


if __name__ == '__main__':
    main()
