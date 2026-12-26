"""Proposition 2.24: what one drawing carries, on nine marks (the triangle 0-3-6) and on eight marks (the square
0-2-4-6) (24 December 2026). The program reads, inside one drawing and with no comparison with another, the
quantities from which Proposition 2.24 counts the crossings on nine marks, and the same quantities on the
eight-mark branch.

Builds on section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py (switches, strokes and crossings from Definitions 2.1 and 2.2 of version 7). Marks are
residues; 0 is the paper's 9 on nine marks.

For every closed line through the marks off the vector (60 on nine marks, their polygon included; 3 on eight
marks), with every switch open, the program prints: one stroke or not; the crossings X, split into line-vector
crossings TL and line-line crossings LL; the span of each line chord (marks along the shorter arc); the load of
each chord (the number of chords crossing it); the class under the vector's rotation; the mirror d -> -d; the
stroke's direction on each arc; and on nine marks the inversion t of each gap and the crossing indicator of the
two chords around each vertex (definitions in the functions below).

Checked by assertion (each stated before the first run):
- nine marks: exactly six lines are one stroke with every switch open, three with 15 crossings (class A, the orbit
  of 1-4-2-8-5-7 under +3) and three with 19 (class B, the orbit of 1-5-2-8-4-7);
- nine marks, every line with no chord inside a gap: X = 12 + (sum of t squared over the gaps) + (number of
  vertices whose two chords cross), and X = (total span of the line) - N - Fan/2 (N nested pairs, Fan ordered
  pairs sharing a mark whose other end lies inside the short arc);
- eight marks: the three lines have 8, 9 and 9 crossings, 8 for the polygon 1-3-5-7, all one stroke with every
  switch open (an earlier count, reproduced by an independent check).
"""
from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import Drawing, closed_lines, canon_line, line_str, chords_cross, polygon, act_line

OPEN = 'O'


def setting(n, k):
    step = n // k
    vec = tuple(range(0, n, step))
    rest = [m for m in range(n) if m % step != 0]
    return vec, rest, step


def span(c, n):
    a, b = tuple(c)
    d = (b - a) % n
    return min(d, n - d)


def short_arc(c, n):
    """The marks strictly inside the shorter arc of the chord (n odd, so the shorter arc is unique)."""
    a, b = sorted(c)
    inside_ab = [x for x in range(a + 1, b)]
    inside_ba = [x % n for x in range(b + 1, a + n)]
    return set(inside_ab) if len(inside_ab) < len(inside_ba) else set(inside_ba)


def vertices_around(c, vec, n):
    """The vertices of the vector on the side of the chord holding fewer of them (both sides if tied)."""
    a, b = sorted(c)
    side1 = [v for v in vec if a < v < b]
    side2 = [v for v in vec if v < a or v > b]
    if len(side1) < len(side2):
        return tuple(side1)
    if len(side2) < len(side1):
        return tuple(side2)
    return ('tie', tuple(side1), tuple(side2))


def features(n, k, line):
    vec, rest, step = setting(n, k)
    d = Drawing([vec, line], n=n)
    allopen = (OPEN,) * n
    curves = d.curves(allopen)
    X = d.crossings(allopen)
    vchords = [c for c in d.chords if set(c) <= set(vec)]
    lchords = [c for c in d.chords if not set(c) <= set(vec)]
    TL = sum(1 for c in lchords for v in vchords if chords_cross(c, v, n))
    LL = sum(1 for i in range(len(lchords)) for j in range(i + 1, len(lchords)) if chords_cross(lchords[i], lchords[j], n))
    load = {c: sum(1 for e in d.chords if e != c and chords_cross(c, e, n)) for c in d.chords}
    spans = [span(c, n) for c in lchords]
    f = dict(n=n, k=k, line=line, name=line_str(line, n), curves=curves, X=X, TL=TL, LL=LL,
             spans=spans, maxspan=max(spans), totspan=sum(spans),
             lineload=[load[c] for c in lchords], sideload=[load[c] for c in vchords],
             lchords=lchords, vchords=vchords, step=step)
    # class under the vector's rotation, and the mirror
    rots = [act_line((1, step * j), line, n) for j in range(k)]
    f['cls'] = min(rots)
    f['mirror'] = act_line((-1, 0), line, n) == canon_line(line)
    # the stroke's direction on each arc (only when one stroke)
    if curves == 1:
        cur = d.trace(allopen)[0]
        fw = sum(1 for s, a, b in cur if s < n and b == (a + 1) % n)
        f['arcs_forward'] = fw
        f['arcs_backward'] = n - fw
    # around which vertices each line chord goes
    f['around'] = [vertices_around(c, vec, n) for c in lchords]
    return f, d


def nine_mark_accounting(f, d):
    """Nine marks, gaps G = {p, q} with p = v + 1 after the vertex v and q = v + 2 before the vertex v + 3.
    A line chord at a gap mark goes 'left' when the vertex it goes around is the one before the gap, 'right' when it
    is the one after. t(G) = number of chords at p that go right. par(v) = 1 when the two line chords around the
    vertex v cross. Returns None when a line chord has both ends in one gap."""
    n = 9
    gaps = [(1, 2), (4, 5), (7, 8)]
    gap_of = {m: i for i, g in enumerate(gaps) for m in g}
    lch = f['lchords']
    if any(gap_of[a] == gap_of[b] for a, b in (tuple(c) for c in lch)):
        return None
    t = []
    tq = []
    for i, (p, q) in enumerate(gaps):
        v_after = (q + 1) % n
        v_before = p - 1
        def goes(m):
            out = []
            for c in lch:
                if m in c:
                    ar = vertices_around(c, (0, 3, 6), n)
                    assert len(ar) == 1, ar
                    out.append('R' if ar[0] == v_after else 'L')
            return out
        t.append(goes(p).count('R'))
        tq.append(goes(q).count('L'))
    par = {}
    for v in (0, 3, 6):
        around_v = [c for c in lch if vertices_around(c, (0, 3, 6), n) == (v,)]
        assert len(around_v) == 2, (f['name'], v, around_v)
        par[v] = 1 if chords_cross(around_v[0], around_v[1], n) else 0
    # N and Fan for the span identity
    allc = d.chords
    N = 0
    Fan = 0
    for c in allc:
        sa = short_arc(c, n)
        for e in allc:
            if e == c:
                continue
            common = set(c) & set(e)
            if not common and set(e) <= sa:
                N += 1
            if len(common) == 1:
                other = (set(e) - common).pop()
                if other in sa:
                    Fan += 1
    return dict(t=t, tq=tq, par=par, N=N, Fan=Fan)


def main():
    print("Part 1. Nine marks, triangle 0-3-6, every closed line through 1, 2, 4, 5, 7, 8 (polygon included).")
    lines9 = closed_lines([1, 2, 4, 5, 7, 8])
    print("  lines:", len(lines9))
    rows = []
    for line in lines9:
        f, d = features(9, 3, line)
        acc = nine_mark_accounting(f, d)
        rows.append((f, acc))
    one = [(f, a) for f, a in rows if f['curves'] == 1]
    print("  one stroke with every switch open:", len(one))
    for f, a in sorted(one, key=lambda r: (r[0]['X'], r[0]['name'])):
        print("    %s  X=%d (TL %d, LL %d)  spans %s (total %d)  line loads %s  side loads %s  mirror %s  class %s  "
              "arcs forward/backward %d/%d" % (
                  f['name'], f['X'], f['TL'], f['LL'], f['spans'], f['totspan'], f['lineload'], f['sideload'],
                  f['mirror'], line_str(f['cls'], 9), f['arcs_forward'], f['arcs_backward']))
        if a:
            print("        t by gap %s (check from q: %s), par by vertex %s, N %d, Fan %d" % (a['t'], a['tq'], a['par'], a['N'], a['Fan']))
    A = [f for f, a in one if f['X'] == 15]
    B = [f for f, a in one if f['X'] == 19]
    assert len(one) == 6 and len(A) == 3 and len(B) == 3, (len(one), len(A), len(B))
    assert {f['cls'] for f in A} == {min(act_line((1, 3 * j), (1, 4, 2, 8, 5, 7), 9) for j in range(3))}
    assert {f['cls'] for f in B} == {min(act_line((1, 3 * j), (1, 5, 2, 8, 4, 7), 9) for j in range(3))}
    print("  class A =", sorted(f['name'] for f in A), "; class B =", sorted(f['name'] for f in B))

    print("\nPart 2. Nine marks: the accounting identity on every line with no chord inside a gap.")
    clean = [(f, a) for f, a in rows if a is not None]
    print("  lines with no chord inside a gap:", len(clean), "of", len(rows))
    bad = 0
    for f, a in clean:
        assert a['t'] == a['tq'], (f['name'], a)
        if f['TL'] != 12:
            bad += 1
        if f['X'] != 12 + sum(x * x for x in a['t']) + sum(a['par'].values()):
            bad += 1
        if 2 * f['X'] + 2 * a['N'] + a['Fan'] != 2 * (f['totspan'] + 9) - 2 * 9:
            bad += 1
    print("  TL = 12, X = 12 + sum t^2 + sum par, and 2X + 2N + Fan = 2(total span of all chords - 9): failures", bad)
    assert bad == 0
    # the table of (sorted t, sum par) against X and one stroke
    table = {}
    for f, a in clean:
        key = (tuple(sorted(a['t'])), sum(a['par'].values()))
        e = table.setdefault(key, [0, 0, set(), []])
        e[0] += 1
        e[1] += f['curves'] == 1
        e[2].add(f['X'])
        if len(e[3]) < 4:
            e[3].append(f['name'])
    print("  (t sorted, number of crossing vertex pairs): lines, of which one stroke, X, examples")
    for key in sorted(table):
        e = table[key]
        print("    %s: %d lines, %d one stroke, X %s, e.g. %s" % (key, e[0], e[1], sorted(e[2]), e[3]))
    tmin = min(sum(x * x for x in a['t']) for f, a in clean)
    print("  least sum t^2 over all", len(clean), "lines:", tmin)
    lines_with_chord_in_gap = [f for f, a in rows if a is None]
    print("  lines with a chord inside a gap: %d, one stroke among them: %d" % (
        len(lines_with_chord_in_gap), sum(1 for f in lines_with_chord_in_gap if f['curves'] == 1)))
    print("  fewest crossings among all 60 lines regardless of the stroke:", min(f['X'] for f, a in rows),
          [f['name'] for f, a in rows if f['X'] == min(g['X'] for g, b in rows)])

    print("\nPart 3. Eight marks, square 0-2-4-6, every closed line through 1, 3, 5, 7.")
    lines8 = closed_lines([1, 3, 5, 7])
    out8 = []
    for line in lines8:
        f, d = features(8, 4, line)
        out8.append(f)
        print("    %s  curves %d  X=%d (TL %d, LL %d)  spans %s  line loads %s  side loads %s  mirror %s  class %s  around %s%s" % (
            f['name'], f['curves'], f['X'], f['TL'], f['LL'], f['spans'], f['lineload'], f['sideload'], f['mirror'],
            line_str(f['cls'], 8), f['around'],
            ("  arcs forward/backward %d/%d" % (f['arcs_forward'], f['arcs_backward'])) if f['curves'] == 1 else ''))
    xs = sorted(f['X'] for f in out8)
    assert xs == [8, 9, 9] and all(f['curves'] == 1 for f in out8)
    assert [f['X'] for f in out8 if canon_line(f['line']) == polygon([1, 3, 5, 7])] == [8]
    print("  the counts 8, 9, 9 (8 for the polygon), all one stroke with every switch open: reproduced")


if __name__ == '__main__':
    main()
