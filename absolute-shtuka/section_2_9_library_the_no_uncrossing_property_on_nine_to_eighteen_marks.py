"""The no-uncrossing property on nine, twelve, fifteen and eighteen marks (24 December 2026).

The program tests whether "every crossing is required", stated in advance as a test inside the one drawing and
without reference to nine marks, gives N. The word "required" is then avoided, since it implies a "before" and an
"outside", and there is none of that here; the property is named the no-uncrossing property.

Builds on:
- the definition of admissibility R and its alternative R0, the runs, the wording and the predictions, all fixed
  before the first run;
- section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open.py (the arc graph, the crossing count, the canonical form) and section_2_9_corollary_2_25_the_necessity_form_on_the_family.py (section_2_9_corollary_2_25_the_necessity_form_on_the_family.py's rule N).

The property. On n = 3K marks with the evenly spaced triangle 0, K, 2K, a line passes once through each of the
3(K - 1) marks off the triangle. It is admissible (R) when the drawing (circle, triangle, line) is one stroke with
every switch open and the line is not the polygon of its marks. One closed line, the triangle drawn and carried, and
one pass through each mark hold by construction. It is admissible0 (R0) when it is not the polygon. A line has the
no-uncrossing property when it is admissible and no uncrossing of two of its crossing chords gives an admissible
line. Of the two uncrossings of a crossing, one keeps one closed line (the segment between the two chords reversed),
and the other leaves two closed lines. This is checked here on every crossing on 9 and 12 marks.

Runs, fixed in advance:
- 9 and 12 marks: every line;
- 15 marks: every line with no chord between neighbouring marks;
- 18 marks: the 8 lines with the fewest crossings (Lemma 2.23), the line 3-7-4-8-5-9-13-10-14-11-15-1-16-2-17 with N, 20,000 random admissible
  lines (seed 20261224) and 2,000 descents (seed 20261225);
- 12 marks: 2,000 descents (seed 20261226), each of which must end in the enumerated set.

Checks added with the program:
- the fast count of curves against section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open.py on every line on 9 and 12 marks and on 20,000 random lines on each of 15
  and 18 marks (seeds 20261227 and 20261228);
- the fast form of N against section_2_9_corollary_2_25_the_necessity_form_on_the_family.py's rule;
- the crossing count X = 2g + (crossings of two line chords) against section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open.py;
- every uncrossing lowers X (a prediction fixed in advance), on every crossing on 9 and 12 marks and on every step of every
  descent;
- on 15 marks, the property by chord sets against the direct test on 2,000 random admissible lines, and 500 descents
  (seed 20261229) ending in the enumerated set.
"""
import itertools
import random
import time
from collections import Counter

import section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open as U
from section_2_9_corollary_2_25_the_necessity_form_on_the_family import necessity as p5_necessity

T0 = time.time()


def out(*a):
    print(*a, flush=True)


def stamp():
    return '%.1f s' % (time.time() - T0)


# ------------------------------------------------------------------------------------------------ the setting
def marks_off(K):
    return [x for x in range(3 * K) if x % K]


def chords_of(line):
    L = len(line)
    return [(line[t], line[(t + 1) % L]) for t in range(L)]


def cross(a, b, c, d):
    """Chords ab and cd cross: four distinct ends that alternate around the circle."""
    if a == c or a == d or b == c or b == d:
        return False
    if a > b:
        a, b = b, a
    return (a < c < b) != (a < d < b)


def curves_fast(line, K):
    """Closed curves with every switch open, by section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open.py's arc graph written for speed (checked against it)."""
    n = 3 * K
    L = len(line)
    parent = list(range(n))

    def find(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u

    def union(u, v):
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[ru] = rv

    union(0, K - 1)          # the triangle's chord 0-K: nearer at 0, farther at K
    union(K, 2 * K - 1)      # K-2K: nearer at K, farther at 2K
    union(2 * K, n - 1)      # 2K-0: nearer at 2K, farther at 0
    for t in range(L):
        a = line[t]
        b = line[(t + 1) % L]
        pa = line[t - 1]
        nb = line[(t + 2) % L]
        arc_a = a if (b - a) % n < (pa - a) % n else (a - 1) % n
        arc_b = b if (a - b) % n < (nb - b) % n else (b - 1) % n
        union(arc_a, arc_b)
    return len({find(u) for u in range(n)})


def is_polygon(line):
    c = U.canon(tuple(line))
    return list(c) == sorted(c)


def admissible(line, K):
    """R: one stroke with every switch open, and not the polygon."""
    return curves_fast(line, K) == 1 and not is_polygon(line)


def admissible0(line, K):
    """R0: not the polygon."""
    return not is_polygon(line)


def crossing_pairs(line):
    """Positions (i, j), i < j, of crossing chords (p_i, p_i+1) and (p_j, p_j+1)."""
    L = len(line)
    res = []
    for i in range(L - 2):
        a, b = line[i], line[i + 1]
        for j in range(i + 2, L):
            if i == 0 and j == L - 1:
                continue
            if cross(a, b, line[j], line[(j + 1) % L]):
                res.append((i, j))
    return res


def X_from(line, K, pairs):
    g = sum(1 for a, b in chords_of(line) if a // K != b // K)
    return 2 * g + len(pairs)


def X_of(line, K):
    return X_from(line, K, crossing_pairs(line))


def uncross_one(line, i, j):
    """The uncrossing that keeps one closed line: chords (p_i, p_j) and (p_i+1, p_j+1); the segment reversed."""
    line = tuple(line)
    return line[:i + 1] + line[i + 1:j + 1][::-1] + line[j + 1:]


def uncross_two_components(line, i, j):
    """The other uncrossing, chords (p_i, p_j+1) and (p_i+1, p_j): the number of closed lines it leaves."""
    ch = chords_of(line)
    a, b = ch[i]
    c, d = ch[j]
    new = [e for t, e in enumerate(ch) if t != i and t != j] + [(a, d), (b, c)]
    deg = Counter()
    for x, y in new:
        deg[x] += 1
        deg[y] += 1
    assert all(deg[x] == 2 for x in line)
    parent = {x: x for x in line}

    def find(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u

    for x, y in new:
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry
    return len({find(x) for x in line})


def vertex_around(a, b, K):
    s = {a // K, b // K}
    for j in range(3):
        if s == {(j - 1) % 3, j}:
            return j
    raise AssertionError((a, b))


def n_fast(line, K, pairs):
    """N on an admissible line: no chord inside a gap, and at most one crossing placed at each gap. A crossing of two
    chords around different vertices is placed at the one gap they share."""
    ch = chords_of(line)
    if any(a // K == b // K for a, b in ch):
        return False
    per_gap = [0, 0, 0]
    for i, j in pairs:
        a, b = ch[i]
        c, d = ch[j]
        if vertex_around(a, b, K) == vertex_around(c, d, K):
            continue
        common = {a // K, b // K} & {c // K, d // K}
        assert len(common) == 1
        per_gap[common.pop()] += 1
    return max(per_gap) <= 1


def admissible_uncrossings(line, K, pairs=None):
    if pairs is None:
        pairs = crossing_pairs(line)
    return [u for u in (uncross_one(line, i, j) for i, j in pairs) if admissible(u, K)]


def has_property(line, K, pairs=None):
    """The no-uncrossing property under R, tested directly."""
    if not admissible(line, K):
        return False
    if pairs is None:
        pairs = crossing_pairs(line)
    for i, j in pairs:
        if admissible(uncross_one(line, i, j), K):
            return False
    return True


def adjacent_pairs(K):
    M = set(marks_off(K))
    return {(x, x + 1) for x in M if x + 1 in M}


def has_adjacent_chord(line, adj):
    return any((min(a, b), max(a, b)) in adj for a, b in chords_of(line))


def random_admissible(K, rng, stats):
    """A uniformly random admissible line: random lines with no chord between neighbouring marks, kept when
    admissible."""
    M = marks_off(K)
    adj = adjacent_pairs(K)
    while True:
        perm = M[:]
        rng.shuffle(perm)
        stats['draws'] += 1
        line = tuple(perm)
        if has_adjacent_chord(line, adj):
            continue
        stats['no adjacent chord'] += 1
        if admissible(line, K):
            return line


def descend(line, K, rng):
    """Apply uniformly random admissible uncrossings until none is left; X falls at every step (checked)."""
    steps = 0
    X = X_of(line, K)
    while True:
        ups = admissible_uncrossings(line, K)
        if not ups:
            return line, steps
        nxt = rng.choice(ups)
        Xn = X_of(nxt, K)
        assert Xn < X, (line, nxt)
        line, X = nxt, Xn
        steps += 1
        assert steps <= 10000


def polygon_neighbours(K):
    """The lines one uncrossing away from the polygon: the polygon with one segment reversed."""
    P = tuple(marks_off(K))
    L = len(P)
    res = set()
    for i in range(L - 2):
        for j in range(i + 2, L):
            if i == 0 and j == L - 1:
                continue
            res.add(U.canon(uncross_one(P, i, j)))
    assert len(res) == L * (L - 3) // 2
    return res


def nm(line):
    return U.name(tuple(line))


def dist(counter):
    return ', '.join('%d: %d' % (x, counter[x]) for x in sorted(counter))


A9 = {'1-4-2-8-5-7', '1-4-7-5-2-8', '1-7-4-2-5-8'}
B9 = {'1-5-2-8-4-7', '1-4-8-5-2-7', '1-4-7-2-8-5'}


# ------------------------------------------------------------------------------------ nine and twelve marks
def exhaustive(K, n_desc, seed, detail):
    n = 3 * K
    M = marks_off(K)
    adj = adjacent_pairs(K)
    first, rest = M[0], M[1:]
    rows = {}
    two_line_checked = 0
    for perm in itertools.permutations(rest):
        if perm[0] > perm[-1]:
            continue
        line = (first,) + perm
        assert U.canon(line) == line
        cf = curves_fast(line, K)
        assert cf == U.curves_by_arcs(*U.drawing(list(line), K)), line
        pairs = crossing_pairs(line)
        X = X_from(line, K, pairs)
        assert X == U.X_of(list(line), K), line
        poly = is_polygon(line)
        uncs = []
        for i, j in pairs:
            u = uncross_one(line, i, j)
            assert sorted(u) == sorted(line)
            assert uncross_two_components(line, i, j) == 2
            two_line_checked += 1
            Xu = X_of(u, K)
            assert Xu < X, (line, u)
            uncs.append((U.canon(u), curves_fast(u, K), is_polygon(u), Xu, (chords_of(line)[i], chords_of(line)[j])))
        adm = (cf == 1) and not poly
        rows[line] = dict(X=X, cf=cf, poly=poly, adm=adm, adm0=not poly, pairs=pairs, uncs=uncs,
                          adjchord=has_adjacent_chord(line, adj))
    total = len(rows)
    adm_lines = [l for l, r in rows.items() if r['adm']]
    for l in adm_lines:
        assert not rows[l]['adjchord']           # no admissible line has a chord between neighbours (Section 2.9)
    propR = [l for l in adm_lines if all(not (cu == 1 and not pu) for (_, cu, pu, _, _) in rows[l]['uncs'])]
    for l in adm_lines:
        assert (l in propR) == has_property(l, K)
    propR0 = [l for l, r in rows.items() if r['adm0'] and all(pu for (_, _, pu, _, _) in r['uncs'])]
    # N: fast form against section_2_9_corollary_2_25_the_necessity_form_on_the_family.py's rule on every admissible line, and section_2_9_corollary_2_25_the_necessity_form_on_the_family.py gives None off them (on 9 marks every
    # line, on 12 marks every admissible line and 500 others)
    Nl = []
    others = [l for l in rows if not rows[l]['adm']]
    rng_o = random.Random(seed + 100)
    check_none = others if K == 3 else rng_o.sample(others, 500)
    for l in check_none:
        if rows[l]['cf'] != 1:
            assert p5_necessity(n, 3, l) is None
    for l in adm_lines:
        nf = n_fast(l, K, rows[l]['pairs'])
        r5 = p5_necessity(n, 3, l)
        assert r5 is not None and r5[0] == nf and r5[1] == rows[l]['X'], (l, r5, nf)
        if nf:
            Nl.append(l)
    out('== %d marks: every line (%d lines; %d crossings checked: each has one uncrossing that keeps one closed line and '
        'one that leaves two, and each uncrossing lowers X) [%s]' % (n, total, two_line_checked, stamp()))
    out('  admissible lines (R): %d; X: %s' % (len(adm_lines), dist(Counter(rows[l]['X'] for l in adm_lines))))
    xmin = min(rows[l]['X'] for l in adm_lines)
    p5 = sorted(l for l in adm_lines if rows[l]['X'] == xmin)
    out('  P5, the fewest X among admissible lines: X = %d on %d lines: %s' % (xmin, len(p5), [nm(l) for l in p5]))
    out('  with the no-uncrossing property (R): %d lines; X: %s' % (len(propR), dist(Counter(rows[l]['X'] for l in propR))))
    out('    P5 lines with the property: %d of %d (addendum, prediction 1)' % (sum(1 for l in p5 if l in propR), len(p5)))
    out('    lines with the property and more than the fewest X: %d' % sum(1 for l in propR if rows[l]['X'] > xmin))
    out('  N (fast form = section_2_9_corollary_2_25_the_necessity_form_on_the_family.py rule on every admissible line): %d lines: %s; X: %s' % (
        len(Nl), [nm(l) for l in Nl][:12], dist(Counter(rows[l]['X'] for l in Nl))))
    out('    N lines with the property: %d of %d' % (sum(1 for l in Nl if l in propR), len(Nl)))
    nonpoly = [l for l, r in rows.items() if not r['poly']]
    rmin = min(rows[l]['X'] for l in nonpoly)
    raw = sorted(l for l in nonpoly if rows[l]['X'] == rmin)
    out('  fewest X among all closed lines that are not the polygon (no stroke asked): X = %d on %d lines, '
        'one stroke on %d: %s' % (rmin, len(raw), sum(1 for l in raw if rows[l]['adm']), [nm(l) for l in raw][:9]))
    poly = [l for l, r in rows.items() if r['poly']]
    out('  the polygon %s: X = %d, curves %d' % (nm(poly[0]), rows[poly[0]]['X'], rows[poly[0]]['cf']))
    neigh = polygon_neighbours(K)
    out('  R0: lines with the property: %d; equal to the %d lines one uncrossing from the polygon: %s; one stroke '
        'among them: %d; X: %s' % (len(propR0), len(neigh), set(propR0) == neigh,
                                  sum(1 for l in propR0 if rows[l]['adm']), dist(Counter(rows[l]['X'] for l in propR0))))
    out('    the fewest X among non-polygon lines is reached among them: %s' % (set(raw) <= neigh))
    if detail:
        out('  the admissible lines, each crossing of two of its chords, and the uncrossing that keeps one closed line:')
        for l in sorted(adm_lines, key=lambda t: (rows[t]['X'], nm(t))):
            r = rows[l]
            cls = 'A' if nm(l) in A9 else 'B' if nm(l) in B9 else '?'
            out('    %s (%s), X = %d, N %s, property %s' % (nm(l), cls, r['X'], l in Nl, l in propR))
            for (u, cu, pu, Xu, (c1, c2)) in r['uncs']:
                why = 'polygon' if pu else '%d curves' % cu
                out('      %d-%d x %d-%d -> %s, X = %d, %s' % (c1[0], c1[1], c2[0], c2[1], nm(u), Xu,
                                                         'admissible' if (cu == 1 and not pu) else why))
        sets = {nm(l): set(frozenset(c) for c in chords_of(l)) for l in adm_lines}
        names = sorted(sets)
        shared = {(p, q): len(sets[p] & sets[q]) for p, q in itertools.combinations(names, 2)}
        out('  chords shared by two admissible lines (a one-line uncrossing keeps four): largest %d; %s' % (
            max(shared.values()), ', '.join('%s|%s %d' % (p, q, s) for (p, q), s in sorted(shared.items()))))
        out('  R0, the lines with the property: %s' % sorted(nm(l) for l in propR0))
    # descents
    if n_desc:
        rng = random.Random(seed)
        stats = Counter()
        ends = Counter()
        steps_c = Counter()
        pset = set(propR)
        for _ in range(n_desc):
            s = random_admissible(K, rng, stats)
            e, st = descend(s, K, rng)
            assert U.canon(e) in pset
            ends[rows[U.canon(e)]['X']] += 1
            steps_c[st] += 1
        out('  %d descents (seed %d): every one ends on a line of the enumerated property set; X at the end: %s; '
            'steps: %s; draws %d, of them with no chord between neighbours %d' % (
                n_desc, seed, dist(ends), dist(steps_c), stats['draws'], stats['no adjacent chord']))
    return dict(n=n, total=total, adm=len(adm_lines), prop=len(propR), xmin=xmin, p5=len(p5),
                p5prop=sum(1 for l in p5 if l in propR), N=len(Nl), Nprop=sum(1 for l in Nl if l in propR),
                raw=(rmin, len(raw)), propnames=sorted(nm(l) for l in propR), Nnames=sorted(nm(l) for l in Nl),
                propR0=len(propR0))


# ----------------------------------------------------------------------------------------------- fifteen marks
F15 = ['1-3-13-11-8-6-4-2-7-9-12-14', '1-3-13-11-9-7-4-2-6-8-12-14', '1-3-14-12-8-6-4-2-7-9-11-13',
       '1-3-6-8-13-11-9-7-4-2-12-14', '1-3-6-8-4-2-13-11-9-7-12-14', '1-3-7-4-2-13-11-9-6-8-12-14',
       '1-3-7-9-11-13-2-14-12-8-6-4', '1-3-7-9-11-13-8-6-4-2-14-12', '1-3-7-9-11-14-12-8-6-4-2-13',
       '1-3-7-9-12-8-6-4-2-13-11-14', '1-3-7-9-13-11-8-6-4-2-12-14', '1-3-7-9-6-4-2-13-11-8-12-14',
       '1-3-8-6-4-2-13-11-7-9-12-14', '1-3-8-6-4-2-14-12-7-9-11-13', '1-4-2-13-11-9-7-3-6-8-12-14']


def fifteen():
    K = 5
    n = 15
    M = marks_off(K)
    L = len(M)
    adj = adjacent_pairs(K)
    bad = set(adj) | {(b, a) for a, b in adj}
    nbrs = {x: [y for y in M if y != x and (x, y) not in bad] for x in M}
    first = M[0]
    close_ok = {x: (x, first) not in bad for x in M}
    BIT = [[0] * n for _ in range(n)]
    idx = 0
    for p in range(L):
        for q in range(p + 1, L):
            BIT[M[p]][M[q]] = BIT[M[q]][M[p]] = 1 << idx
            idx += 1

    def mask(line):
        m = 0
        for t in range(L):
            m |= BIT[line[t]][line[(t + 1) % L]]
        return m

    adm_masks = set()
    store = bytearray()
    cnt = Counter()
    path = [first] * L
    used = {x: False for x in M}
    used[first] = True

    def leaf(line):
        cnt['lines'] += 1
        if curves_fast(line, K) == 1:
            adm_masks.add(mask(line))
            store.extend(line)
            cnt['admissible'] += 1

    def rec(depth, last):
        if depth == L:
            if path[1] < last and close_ok[last]:
                leaf(tuple(path))
            return
        for y in nbrs[last]:
            if not used[y]:
                used[y] = True
                path[depth] = y
                rec(depth + 1, y)
                used[y] = False

    rec(1, first)
    nadm = cnt['admissible']
    assert len(adm_masks) == nadm and len(store) == nadm * L
    out('== 15 marks: lines with no chord between neighbouring marks, each once up to direction: %d; admissible: %d '
        '(the search of Lemma 2.23 counted 1530168) [%s]' % (cnt['lines'], nadm, stamp()))
    Xa = Counter()
    Xp = Counter()
    XN = Counter()
    XNp = Counter()
    prop_masks = set()
    fewest = []
    for r in range(nadm):
        line = tuple(store[r * L:(r + 1) * L])
        ch = chords_of(line)
        pairs = crossing_pairs(line)
        X = X_from(line, K, pairs)
        m = mask(line)
        has = True
        for i, j in pairs:
            a, b = ch[i]
            c, d = ch[j]
            mu = ((m ^ BIT[a][b]) ^ BIT[c][d]) | BIT[a][c] | BIT[b][d]
            if mu in adm_masks:
                has = False
                break
        Xa[X] += 1
        if has:
            Xp[X] += 1
            prop_masks.add(m)
        if n_fast(line, K, pairs):
            XN[X] += 1
            if has:
                XNp[X] += 1
        if X == 23:
            fewest.append((nm(line), has))
    out('  admissible lines, X: %s [%s]' % (dist(Xa), stamp()))
    out('  with the no-uncrossing property (R): %d; X: %s' % (sum(Xp.values()), dist(Xp)))
    xmin = min(Xa)
    out('  P5, the fewest X among admissible lines: X = %d on %d lines; with the property: %d; the same 15 lines as '
        'the search of Lemma 2.23: %s' % (xmin, Xa[xmin], sum(1 for _, h in fewest if h), sorted(f for f, _ in fewest) == sorted(F15)))
    out('    lines with the property and more than the fewest X: %d' % sum(v for x, v in Xp.items() if x > xmin))
    out('  N (fast form): %d lines; X: %s; with the property: %d; X of those: %s' % (
        sum(XN.values()), dist(XN), sum(XNp.values()), dist(XNp)))
    neigh = polygon_neighbours(K)
    nx = Counter(X_of(l, K) for l in neigh)
    rmin = min(nx)
    out('  fewest X among closed lines that are not the polygon (reached among the %d lines one uncrossing from the '
        'polygon, addendum prediction 3): X = %d on %d lines, one stroke on %d' % (
            len(neigh), rmin, nx[rmin], sum(1 for l in neigh if X_of(l, K) == rmin and admissible(l, K))))
    # checks
    rng = random.Random(20261227)
    for _ in range(20000):
        perm = M[:]
        rng.shuffle(perm)
        line = tuple(perm)
        assert curves_fast(line, K) == U.curves_by_arcs(*U.drawing(list(line), K))
    rng = random.Random(20261230)
    picks = [rng.randrange(nadm) for _ in range(2000)]
    for t, r in enumerate(picks):
        line = tuple(store[r * L:(r + 1) * L])
        pairs = crossing_pairs(line)
        assert has_property(line, K, pairs) == (mask(line) in prop_masks)
        assert X_from(line, K, pairs) == U.X_of(list(line), K)
        if t < 500:
            r5 = p5_necessity(n, 3, line)
            assert r5 is not None and r5[0] == n_fast(line, K, pairs) and r5[1] == X_from(line, K, pairs)
    rng = random.Random(20261229)
    stats = Counter()
    ends = Counter()
    for _ in range(500):
        s = random_admissible(K, rng, stats)
        e, st = descend(s, K, rng)
        assert mask(e) in prop_masks
        ends[X_of(e, K)] += 1
    out('  checks: fast curves = section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open.py on 20000 random lines; property by chord sets = direct test, and X = section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open.py '
        'on 2000 random admissible lines; fast N = section_2_9_corollary_2_25_the_necessity_form_on_the_family.py on 500 of them; 500 descents end in the property set, X at the '
        'end: %s [%s]' % (dist(ends), stamp()))
    return dict(n=n, total=cnt['lines'], adm=nadm, prop=sum(Xp.values()), xmin=xmin, p5=Xa[xmin],
                p5prop=sum(1 for _, h in fewest if h), N=sum(XN.values()), Nprop=sum(XNp.values()), raw=(rmin, nx[rmin]))


# ---------------------------------------------------------------------------------------------- eighteen marks
F18 = ['1-3-5-2-4-7-9-11-8-10-13-15-17-14-16', '1-3-5-2-4-7-9-11-8-10-14-16-13-15-17',
       '1-3-5-2-4-8-10-7-9-11-13-15-17-14-16', '1-3-5-2-4-8-10-7-9-11-14-16-13-15-17',
       '1-3-5-7-9-11-8-10-13-15-17-14-16-2-4', '1-3-5-7-9-11-8-10-14-16-13-15-17-2-4',
       '1-3-5-8-10-7-9-11-13-15-17-14-16-2-4', '1-3-5-8-10-7-9-11-14-16-13-15-17-2-4']
NLINE18 = '3-7-4-8-5-9-13-10-14-11-15-1-16-2-17'


def describe18(s, K):
    line = tuple(int(x) for x in s.split('-'))
    assert curves_fast(line, K) == U.curves_by_arcs(*U.drawing(list(line), K))
    pairs = crossing_pairs(line)
    X = X_from(line, K, pairs)
    assert X == U.X_of(list(line), K)
    adm = admissible(line, K)
    nf = n_fast(line, K, pairs) if adm else None
    r5 = p5_necessity(18, 3, line)
    assert (r5 is None) == (not adm) and (r5 is None or (r5[0] == nf and r5[1] == X))
    ups = admissible_uncrossings(line, K, pairs) if adm else []
    return line, X, adm, nf, ups


def eighteen():
    K = 6
    out('== 18 marks [%s]' % stamp())
    for s in F18:
        line, X, adm, nf, ups = describe18(s, K)
        out('  fewest: %s X = %d, admissible %s, N %s, admissible uncrossings %d, property %s' % (
            s, X, adm, nf, len(ups), adm and not ups))
    line, X, adm, nf, ups = describe18(NLINE18, K)
    out('  N line: %s X = %d, admissible %s, N %s, admissible uncrossings %d, property %s' % (
        nm(line), X, adm, nf, len(ups), adm and not ups))
    if ups:
        Xu = sorted(X_of(u, K) for u in ups)
        out('    its admissible uncrossings have X: %s; N on them: %d of %d' % (
            Xu, sum(1 for u in ups if n_fast(u, K, crossing_pairs(u))), len(ups)))
    rng = random.Random(20261228)
    M = marks_off(K)
    for _ in range(20000):
        perm = M[:]
        rng.shuffle(perm)
        line = tuple(perm)
        assert curves_fast(line, K) == U.curves_by_arcs(*U.drawing(list(line), K))
    out('  check: fast curves = section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open.py on 20000 random lines [%s]' % stamp())
    rng = random.Random(20261224)
    stats = Counter()
    Xa = Counter()
    Xp = Counter()
    XN = Counter()
    XNp = Counter()
    for t in range(20000):
        line = random_admissible(K, rng, stats)
        pairs = crossing_pairs(line)
        X = X_from(line, K, pairs)
        has = has_property(line, K, pairs)
        nf = n_fast(line, K, pairs)
        if t < 300:
            assert X == U.X_of(list(line), K)
            r5 = p5_necessity(18, 3, line)
            assert r5 is not None and r5[0] == nf and r5[1] == X
        Xa[X] += 1
        if has:
            Xp[X] += 1
        if nf:
            XN[X] += 1
            if has:
                XNp[X] += 1
    out('  20000 random admissible lines (seed 20261224; draws %d, with no chord between neighbours %d) [%s]' % (
        stats['draws'], stats['no adjacent chord'], stamp()))
    out('    X: %s' % dist(Xa))
    out('    with the property: %d; X: %s' % (sum(Xp.values()), dist(Xp)))
    out('    N: %d; X: %s; with the property: %d' % (sum(XN.values()), dist(XN), sum(XNp.values())))
    rng = random.Random(20261225)
    stats = Counter()
    ends = Counter()
    endsN = Counter()
    steps_c = Counter()
    end_lines = Counter()
    for _ in range(2000):
        s = random_admissible(K, rng, stats)
        e, st = descend(s, K, rng)
        assert has_property(e, K)
        Xe = X_of(e, K)
        ends[Xe] += 1
        steps_c[st] += 1
        end_lines[nm(e)] += 1
        if n_fast(e, K, crossing_pairs(e)):
            endsN[Xe] += 1
    hit21 = sum(c for l, c in end_lines.items() if l in set(F18))
    out('  2000 descents (seed 20261225): X at the end: %s; ending on N lines: %d (X: %s); ending on one of the 8 '
        'fewest: %d; distinct end lines: %d; steps: %s [%s]' % (
            dist(ends), sum(endsN.values()), dist(endsN), hit21, len(end_lines), dist(steps_c), stamp()))
    neigh = polygon_neighbours(K)
    nx = Counter(X_of(l, K) for l in neigh)
    rmin = min(nx)
    out('  fewest X among closed lines that are not the polygon (reached among the %d lines one uncrossing from the '
        'polygon): X = %d on %d lines, one stroke on %d' % (
            len(neigh), rmin, nx[rmin], sum(1 for l in neigh if X_of(l, K) == rmin and admissible(l, K))))
    return dict(sample_prop=sum(Xp.values()), sample=20000, ends=ends)


if __name__ == '__main__':
    r9 = exhaustive(3, 0, 0, True)
    out()
    out('NINE MARKS. The lines with the no-uncrossing property (R): %s' % r9['propnames'])
    out('  exactly class A: %s; exactly A and B: %s; N lines: %s; N follows from the property: %s; lines with the '
        'property on which N fails: %s' % (
            set(r9['propnames']) == A9, set(r9['propnames']) == A9 | B9, r9['Nnames'],
            set(r9['propnames']) <= set(r9['Nnames']), sorted(set(r9['propnames']) - set(r9['Nnames']))))
    out()
    r12 = exhaustive(4, 2000, 20261226, False)
    out()
    r15 = fifteen()
    out()
    r18 = eighteen()
    out()
    out('SUMMARY (R): n | lines | admissible | with the property | fewest X (P5), lines, of them with the property | '
        'N lines, of them with the property | fewest X with no stroke asked, lines')
    for r in (r9, r12, r15):
        out('  %2d | %d | %d | %d | %d, %d, %d | %d, %d | %d, %d' % (
            r['n'], r['total'], r['adm'], r['prop'], r['xmin'], r['p5'], r['p5prop'], r['N'], r['Nprop'],
            r['raw'][0], r['raw'][1]))
    out('  18 | sample of %d admissible | with the property %d | the 8 fewest and the descents above' % (
        r18['sample'], r18['sample_prop']))
    out('done [%s]' % stamp())
