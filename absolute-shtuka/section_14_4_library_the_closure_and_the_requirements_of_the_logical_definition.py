#!/usr/bin/env python3
"""T_C, the return, and whether the logical definition's requirements follow from it (24 December 2026).

The program states T_C, Dedekind's alpha and beta with gamma negated, in the paper's terms, and asks what follows
from it with least action as the one rule of inference: (a) 0 != 1, (b) requirement (3), the complete figure of
Definition 2.3, and (c) requirement (4), fewest marks; it tests whether minimality can be stated without a family,
and restates the reference-mark claim with its setting. Requirement (4) across circles is the subject of Lemma
2.23; the cross-circle counts below are an independent check of it.

Builds on: version 7 of the paper (Section 2: Definitions 2.1-2.3, Lemma 2.4, Proposition 2.5, Definition 2.6,
Theorem 2.7, Proposition 2.8; Proposition 11.3). No code of the programs of Section 2.9 is reused; this program
shares no file with them.

Pinned, all exact (integers and finite enumeration; each range is in its test):
- The pointed theory T_C (alpha, beta, gamma negated) has exactly the cycles as models: on every map of a set
  of 1 to 6 places and every base place, a model exists exactly when the map is one cycle through all places;
  the map is then one-to-one (delta follows). With the base place fixed there are 154 = 1+1+2+6+24+120 models.
- Unpointed form, the paper's own wording (lines 90 and 92): a step that carries no proper non-empty part of a
  non-empty system into itself is exactly a single cycle, and every place is then the start of a model of T_C
  (all parts of all maps on 1 to 6 places; (n-1)! such maps for each n). The empty system meets the condition
  vacuously, so non-emptiness is a separate condition there.
- Line 92's first premise (one repetition beyond N returns the map to itself) follows from its second (no
  proper non-empty part carried into itself), with N the number of marks and no smaller N.
- Nondegeneracy has four equivalent forms on the cycles (the start moves; the step is not the identity; the
  monoid of repetitions has no absorbing element; 0 != 1 modulo N), each holding exactly when N >= 2 (N <= 40).
- Least action by fewest places, as a rule of inference, selects C_1 from T_C, C_2 from T_C with
  nondegeneracy, C_3 when the return must be drawn as a closed line, and nine marks under requirement (3). It
  is non-monotonic: T_C yields "the step fixes the start", and T_C with nondegeneracy does not. The least
  models have intrinsic forms: the step fixes the start (C_1); the step is its own inverse and not the
  identity (C_2); every two chords of the closed line share a mark (C_3) (N < 400).
- Lemma 2.4 for 3 to 8 marks; Proposition 2.5 on the cycles to N = 30, with P-c counted by enumeration to 12
  marks (0, 0, 59, 20,159 lines that are not the polygon at 3, 6, 9, 12).
- G, "the marks that do not generate the return are the marks of a triangle": N - phi(N) = 3 only at N = 9 to
  N = 20,000 (for every N by version 7, Proposition 11.3(a)); T_C with G has the one
  model C_9; there the non-generators are 0, 3, 6 and the generators carry 59 closed lines that are not their
  polygon.
- Non-generators evenly spaced through the start exactly at the prime powers (to 2,000); a closed polygon at
  the prime powers p^k with p^(k-1) >= 3; the least such circle is 8 (a square), the least such polygon 3.
- Within requirement (3), "every mark off the triangle generates" holds exactly at N = 9 (to 3,000): an
  intrinsic property equivalent to fewest marks.
- Exactly three orbit sizes of the runs, the middle one 3: only N = 9 (to 20,000), a property of the evenly
  spaced triangle through the reference mark.
- Local moves: removing one mark never leaves a complete figure (3 does not divide N - 1); removing one mark
  from each gap of the triangle leaves none at N = 9, and from N = 12 (all 20,159 lines, exhaustive) and N = 15
  (4,000 lines, sampled) always can.
- The figure's symmetries: over all 9! relabellings, those keeping the arcs, the triangle 3-6-9 and the line
  1-4-2-8-5-7 are the identity and k -> -k (72 keep the triangle and the line without the circle); the bare
  circle's 18 maps are transitive on the marks; with the triangle, 6 maps, transitive on its three marks; each
  line of class A is fixed by the mirror through exactly one mark of the triangle (142857 -> 9, 147528 -> 3,
  174258 -> 6); the nine placements of the figure correspond one to one, equivariantly, to the nine marks.
- No map of the count's runs and scalings, x -> ux + t modulo 9, has a line of class A as a cycle, and no run
  has the six units as an orbit; the doubling's cycle through 1 is the line 1-2-4-8-7-5, not the polygon.
- Definition 2.2, written afresh: a chord joining two neighbouring marks closes with the arc between them into a
  curve of its own when every switch is open (the proof is by hand; every such line at 9 and 12 marks has two
  curves or more). At 9 marks with the triangle and every point open, 6 of the 59 lines are drawn in one
  stroke, A with 15 crossings and B with 19 (Proposition 2.8).
- Independent check of Lemma 2.23: with the evenly spaced triangle through the top, every
  point open and one stroke, the fewest crossings are 19 at 12 marks (exhaustive, three lines, and the pruned
  search agrees there up to 21 crossings, 37 lines), 23 at 15 marks (pruned search, 15 lines), and no figure
  on 18 marks has 15 or fewer. Without every point open and one stroke, the fewest crossings are 7 at 9 and at
  12 marks (exhaustive): crossings alone then select no circle.
- Vector first or circle first: with any evenly spaced polygon as the vector, the complete circles from 3 to
  60 are the composite numbers from 8 on; the least circle is 8, the least vector is 3 at 9.

Slips caught by the battery (first run, 24 December 2026):
- The figure test took, for each placement of the figure, the maps carrying the first placement to it (a coset)
  and asked which marks they all fix; it must ask that of the maps carrying the placement to itself (its
  stabilizer). The statement was right and the test was wrong; it now computes each stabilizer directly.
- The first version of the test expected that the fewest crossings taken across circles would not select nine marks, on the
  ground that 7 crossings are possible on every circle. That holds only without every point open and one
  stroke; with them the run gave 19 at twelve marks against 15 at nine. The expectation is withdrawn and the
  test now pins what the run found.

READING, open (may or may not be physics in terms of our current understanding): the author's, that the return is the
one primitive and that the figure precedes the count. Section 14.4 states what the
checks establish for that reading and what remains open.
"""
import itertools
import math
import random
import sys
import time


# ---------- helpers: systems with a step ----------

def all_maps(n):
    return itertools.product(range(n), repeat=n)


def forward_closure(phi, a):
    """The chain of a: a and every place the step reaches from it."""
    seen, x = set(), a
    while x not in seen:
        seen.add(x)
        x = phi[x]
    return seen


def is_single_cycle(phi):
    n = len(phi)
    return n > 0 and sorted(phi) == list(range(n)) and len(forward_closure(phi, 0)) == n


def has_proper_invariant_part(phi):
    """Brute force over every part: is some proper non-empty part carried into itself?"""
    n = len(phi)
    full = (1 << n) - 1
    img = [1 << phi[i] for i in range(n)]
    for mask in range(1, full):
        m, mm, i = 0, mask, 0
        while mm:
            if mm & 1:
                m |= img[i]
            mm >>= 1
            i += 1
        if m & ~mask == 0:
            return True
    return False


def compose(f, g):
    return tuple(f[g[x]] for x in range(len(g)))


def rotation(N, k):
    return tuple((x + k) % N for x in range(N))


def totients(M):
    ph = list(range(M + 1))
    for p in range(2, M + 1):
        if ph[p] == p:
            for m in range(p, M + 1, p):
                ph[m] -= ph[m] // p
    return ph


# ---------- helpers: marks, chords, closed lines ----------

def closed_lines(marks):
    """Every closed line through the marks, once each up to turning and reversal (k >= 3)."""
    marks = sorted(marks)
    k = len(marks)
    if k < 3:
        return
    first, rest = marks[0], marks[1:]
    for perm in itertools.permutations(rest):
        if perm[0] < perm[-1]:
            yield (first,) + perm


def canonical(seq):
    seq = list(seq)
    i = seq.index(min(seq))
    seq = seq[i:] + seq[:i]
    if len(seq) >= 3 and seq[1] > seq[-1]:
        seq = [seq[0]] + seq[1:][::-1]
    return tuple(seq)


def is_polygon(seq):
    """The closed line visits its marks in the circle's order (up to turning and reversal)."""
    return canonical(seq) == tuple(sorted(seq))


def chords_of(seq):
    k = len(seq)
    return {frozenset((seq[i], seq[(i + 1) % k])) for i in range(k)}


def cross(c1, c2):
    a, b = sorted(c1)
    c, d = sorted(c2)
    if {a, b} & {c, d}:
        return False
    return (a < c < b) != (a < d < b)


def chord_crossings(chords):
    cl = list(chords)
    return sum(1 for i in range(len(cl)) for j in range(i + 1, len(cl)) if cross(cl[i], cl[j]))


# ---------- Definition 2.2: switches and strokes, written afresh ----------

def count_curves(N, chord_list, switch='open'):
    """Number of closed curves of the drawing: the circle's N arcs and the chords, with one switch at every mark.

    Half-edges: ('a', x, 0) is arc x->x+1 at x, ('a', x, 1) at x+1; ('c', j, 0/1) are the two ends of chord j.
    At mark x the four ends in order: forward arc, nearer chord, farther chord, backward arc; the nearer chord is
    the one whose far end comes first going forward (smaller (far - x) mod N).
    """
    at = {x: [] for x in range(N)}
    for j, (a, b) in enumerate(chord_list):
        at[a].append((('c', j, 0), b))
        at[b].append((('c', j, 1), a))
    partner = {}
    for x in range(N):
        assert len(at[x]) == 2, (x, at[x])
        (h1, f1), (h2, f2) = at[x]
        if (f1 - x) % N > (f2 - x) % N:
            (h1, f1), (h2, f2) = (h2, f2), (h1, f1)
        fwd, near, far, bwd = ('a', x, 0), h1, h2, ('a', (x - 1) % N, 1)
        if switch == 'open':
            pairs = [(fwd, near), (far, bwd)]
        elif switch == 'closed':
            pairs = [(fwd, bwd), (near, far)]
        else:
            pairs = [(fwd, far), (near, bwd)]
        for p, q in pairs:
            partner[p] = q
            partner[q] = p

    def other_end(h):
        return (h[0], h[1], 1 - h[2])
    seen, curves = set(), 0
    for h in partner:
        if h in seen:
            continue
        curves += 1
        cur = h
        while cur not in seen:
            seen.add(cur)
            o = other_end(cur)
            seen.add(o)
            cur = partner[o]
    return curves


def strokes_and_crossings(N, line):
    t = N // 3
    tri = [(0, t), (t, 2 * t), (2 * t, 0)]
    k = len(line)
    ch = tri + [(line[i], line[(i + 1) % k]) for i in range(k)]
    return count_curves(N, ch, 'open'), chord_crossings({frozenset(c) for c in ch})


def one_stroke_lines_with_at_most(N, T):
    """Every line of the setting on N marks (evenly spaced triangle through the top) drawn in one stroke with every
    point open and at most T crossings, by a search that drops two kinds of partial line: those using a chord
    between neighbouring marks (such a chord closes with its arc into a curve of its own under open switches), and
    those whose crossings so far, plus two for each change of gap the rest of the line still needs, exceed T.
    """
    t = N // 3
    off = [x for x in range(N) if x % t]
    gap = {x: x // t for x in off}
    cand = [(a, b) for a in off for b in off if a < b and (b - a) % N not in (1, N - 1)]
    cid = {}
    for i, (a, b) in enumerate(cand):
        cid[(a, b)] = i
        cid[(b, a)] = i
    base = [2 * (gap[a] != gap[b]) for (a, b) in cand]
    fz = [frozenset(c) for c in cand]
    crosses = [[j for j in range(len(cand)) if cross(fz[i], fz[j])] for i in range(len(cand))]
    nbrs = {x: [(y, cid[(x, y)]) for y in off if (x, y) in cid] for x in off}
    cnt = [0] * len(cand)
    first = off[0]
    g0 = gap[first]
    left = {g: sum(1 for x in off if gap[x] == g) for g in range(3)}
    used = {x: False for x in off}
    used[first] = True
    left[g0] -= 1
    seq = [first]
    found = []
    k = len(off)
    tri = [(0, t), (t, 2 * t), (2 * t, 0)]

    def lower_bound(g):
        S = {h for h in range(3) if left[h] > 0} | {g, g0}
        changes = (0 if len(S) == 1 else len(S)) if g == g0 else len(S) - 1
        return 2 * changes

    def rec(total):
        last = seq[-1]
        if len(seq) == k:
            c = cid.get((last, first))
            if c is None:
                return
            tot = total + cnt[c] + base[c]
            if tot > T or seq[1] > seq[-1]:
                return
            ch = tri + [(seq[i], seq[(i + 1) % k]) for i in range(k)]
            if count_curves(N, ch, 'open') == 1:
                found.append((tot, tuple(seq)))
            return
        for y, c in nbrs[last]:
            if used[y]:
                continue
            add = cnt[c] + base[c]
            gy = gap[y]
            used[y] = True
            left[gy] -= 1
            if total + add + lower_bound(gy) <= T:
                for j in crosses[c]:
                    cnt[j] += 1
                seq.append(y)
                rec(total + add)
                seq.pop()
                for j in crosses[c]:
                    cnt[j] -= 1
            used[y] = False
            left[gy] += 1

    rec(0)
    return sorted(found)


# ---------- the tests ----------

def test_the_models_of_t_c_are_the_cycles():
    """alpha, beta and gamma negated: a model exactly when the step is one cycle through all places; delta follows."""
    with_base_0 = 0
    for n in range(1, 7):
        for phi in all_maps(n):
            single = is_single_cycle(phi)
            for a in range(n):
                model = len(forward_closure(phi, a)) == n and a in set(phi)
                assert model == single, (n, phi, a)
                if model:
                    assert len(set(phi)) == n
                    if a == 0:
                        with_base_0 += 1
    assert with_base_0 == 154
    return with_base_0


def test_no_proper_part_carried_into_itself_is_the_return_without_a_start():
    """The paper's wording of the tick, with no place distinguished, gives exactly the cycles, and the return."""
    assert not has_proper_invariant_part(())
    counts = {}
    for n in range(1, 7):
        c = 0
        for phi in all_maps(n):
            minimal = not has_proper_invariant_part(phi)
            single = is_single_cycle(phi)
            every_place_is_a_start = all(len(forward_closure(phi, a)) == n for a in range(n))
            assert minimal == single == every_place_is_a_start, (n, phi)
            if minimal:
                assert all(a in forward_closure(phi, phi[a]) for a in range(n))
                c += 1
        assert c == math.factorial(n - 1)
        counts[n] = c
    return counts


def test_line_92s_first_premise_follows_from_its_second():
    for n in range(1, 7):
        ident = tuple(range(n))
        for phi in all_maps(n):
            if has_proper_invariant_part(phi):
                continue
            power = phi
            for k in range(1, n):
                assert power != ident, (phi, k)
                power = compose(phi, power)
            assert power == ident
            assert compose(phi, power) == phi
    return True


def test_nondegeneracy_has_four_equivalent_forms():
    for N in range(1, 41):
        phi = rotation(N, 1)
        ident = tuple(range(N))
        monoid = [phi]
        while True:
            nxt = compose(phi, monoid[-1])
            if nxt in monoid:
                break
            monoid.append(nxt)
        has_zero = any(all(compose(z, x) == z and compose(x, z) == z for x in monoid) for z in monoid)
        forms = (phi[0] != 0, phi != ident, not has_zero, (0 % N) != (1 % N))
        assert all(f == (N >= 2) for f in forms), (N, forms)
    return True


def complete_on(N):
    """Definition 2.3 on the circle of N marks: P-b's triangle through the top and P-c's line through the rest."""
    if N < 3 or N % 3:
        return False
    k = N - 3
    if k < 3:
        return False
    return math.factorial(k - 1) // 2 - 1 >= 1


def test_lemma_2_4_and_proposition_2_5():
    for k in range(3, 9):
        lines = list(closed_lines(range(k)))
        assert len(lines) == math.factorial(k - 1) // 2
        uncrossed = [s for s in lines if chord_crossings(chords_of(s)) == 0]
        assert uncrossed == [tuple(range(k))]
    by_enumeration = {}
    for N in range(3, 13, 3):
        off = [x for x in range(N) if x % (N // 3)]
        n_non_polygon = sum(1 for s in closed_lines(off) if not is_polygon(s))
        by_enumeration[N] = n_non_polygon
        assert (n_non_polygon >= 1) == complete_on(N)
    assert by_enumeration == {3: 0, 6: 0, 9: 59, 12: 20159}
    assert [N for N in range(1, 31) if complete_on(N)] == [9, 12, 15, 18, 21, 24, 27, 30]
    return by_enumeration


def drawn_as_a_closed_line(N):
    proper = {frozenset((x, (x + 1) % N)) for x in range(N) if (x + 1) % N != x}
    return len(proper) == N


def least(Ns, pred):
    sel = [N for N in Ns if pred(N)]
    return min(sel) if sel else None


def test_least_action_selections_and_non_monotonicity():
    Ns = range(1, 400)
    sel = {
        'T_C': least(Ns, lambda N: True),
        'T_C + nondegeneracy': least(Ns, lambda N: N >= 2),
        'T_C drawn as a closed line': least(Ns, drawn_as_a_closed_line),
        'T_C + requirement (3)': least(Ns, complete_on),
    }
    assert sel == {'T_C': 1, 'T_C + nondegeneracy': 2, 'T_C drawn as a closed line': 3, 'T_C + requirement (3)': 9}
    assert rotation(sel['T_C'], 1)[0] == 0
    assert rotation(sel['T_C + nondegeneracy'], 1)[0] != 0
    for N in range(1, 400):
        phi, ident = rotation(N, 1), tuple(range(N))
        assert (phi[0] == 0) == (N == 1)
        assert (compose(phi, phi) == ident and phi != ident) == (N == 2)
        if N >= 3:
            ch = list(chords_of(list(range(N))))
            every_two_meet = all(ch[i] & ch[j] for i in range(len(ch)) for j in range(i + 1, len(ch)))
            assert every_two_meet == (N == 3)
    return sel


def generates(N, x):
    """The rotation carrying the start to x carries no proper non-empty part of the marks into itself."""
    return len(forward_closure(rotation(N, x), 0)) == N


def test_g_the_non_generators_form_a_triangle_only_at_nine():
    for N in range(1, 13):
        for x in range(N):
            assert generates(N, x) == (not has_proper_invariant_part(rotation(N, x)))
    for N in range(1, 61):
        assert [x for x in range(N) if not generates(N, x)] == [x for x in range(N) if math.gcd(x, N) > 1]
    M = 20000
    ph = totients(M)
    hits = [N for N in range(1, M + 1) if N - ph[N] == 3]
    assert hits == [9]
    ng9 = [x for x in range(9) if not generates(9, x)]
    g9 = [x for x in range(9) if generates(9, x)]
    assert ng9 == [0, 3, 6] and g9 == [1, 2, 4, 5, 7, 8]
    assert sum(1 for s in closed_lines(g9) if not is_polygon(s)) == 59

    def prime_power(N):
        p = next(q for q in range(2, N + 1) if N % q == 0)
        while N % p == 0:
            N //= p
        return N == 1
    polygon_ns = []
    for N in range(2, 2001):
        ng = [x for x in range(N) if math.gcd(x, N) > 1]
        d = ng[1] if len(ng) > 1 else N
        is_even = (N % d == 0) and ng == list(range(0, N, d))
        assert is_even == prime_power(N), N
        if is_even and len(ng) >= 3:
            polygon_ns.append(N)
    assert polygon_ns[:9] == [8, 9, 16, 25, 27, 32, 49, 64, 81]
    assert min(polygon_ns) == 8
    assert min(polygon_ns, key=lambda N: (N - ph[N], N)) == 9
    return hits, polygon_ns[:9]


def test_every_mark_off_the_triangle_generates_only_at_nine():
    good = []
    for N in range(9, 3001, 3):
        tri = {0, N // 3, 2 * N // 3}
        if all(math.gcd(x, N) == 1 for x in range(N) if x not in tri):
            good.append(N)
    assert good == [9]
    return good


def test_three_orbit_sizes_with_triangles_in_the_middle_only_at_nine():
    direct = []
    for N in range(1, 2001):
        sizes = sorted({N // math.gcd(x, N) for x in range(N)})
        if len(sizes) == 3 and sizes[1] == 3:
            direct.append(N)
    M = 20000
    divisors = [[] for _ in range(M + 1)]
    for d in range(1, M + 1):
        for m in range(d, M + 1, d):
            divisors[m].append(d)
    for N in range(1, 2001):
        assert sorted({N // math.gcd(x, N) for x in range(N)}) == divisors[N]
    by_divisors = [N for N in range(1, M + 1) if len(divisors[N]) == 3 and divisors[N][1] == 3]
    assert direct == [9] and by_divisors == [9]
    return by_divisors


def gaps_of(N):
    t = N // 3
    return [list(range(1, t)), list(range(t + 1, 2 * t)), list(range(2 * t + 1, N))]


def gap_move_keeps_a_complete_figure(seq, N):
    for removal in itertools.product(*gaps_of(N)):
        r = set(removal)
        rest = [x for x in seq if x not in r]
        if len(rest) >= 4 and not is_polygon(rest):
            return True
    return False


def test_local_minimality_under_two_moves():
    assert all((N - 1) % 3 for N in range(9, 3001, 3))
    off9 = [1, 2, 4, 5, 7, 8]
    assert not any(gap_move_keeps_a_complete_figure(s, 9) for s in closed_lines(off9) if not is_polygon(s))
    off12 = [x for x in range(12) if x % 4]
    lines12 = [s for s in closed_lines(off12) if not is_polygon(s)]
    assert len(lines12) == 20159
    assert all(gap_move_keeps_a_complete_figure(s, 12) for s in lines12)
    rng = random.Random(20261224)
    off15 = [x for x in range(15) if x % 5]
    sampled = 0
    while sampled < 4000:
        perm = off15[:]
        rng.shuffle(perm)
        if is_polygon(perm):
            continue
        assert gap_move_keeps_a_complete_figure(perm, 15)
        sampled += 1
    return len(lines12), sampled


A_LINES = {'142857': (1, 4, 2, 8, 5, 7), '147528': (1, 4, 7, 5, 2, 8), '174258': (1, 7, 4, 2, 5, 8)}


def test_the_figure_fixes_the_top_mark_and_the_bare_circle_fixes_none():
    N = 9
    arcs = {frozenset((x, (x + 1) % N)) for x in range(N)}
    L0 = chords_of(A_LINES['142857'])
    full, no_circle = [], 0
    T0 = {0, 3, 6}
    for p in itertools.permutations(range(N)):
        if {p[0], p[3], p[6]} != T0:
            continue
        img = lambda E: {frozenset(p[x] for x in e) for e in E}
        if img(L0) != L0:
            continue
        no_circle += 1
        if img(arcs) == arcs:
            full.append(p)
    assert no_circle == 72
    assert full == [tuple(range(9)), (0, 8, 7, 6, 5, 4, 3, 2, 1)]
    D9 = [(u, t) for u in (1, N - 1) for t in range(N)]
    act = lambda g, x: (g[0] * x + g[1]) % N
    assert {act(g, 0) for g in D9} == set(range(N))
    stab_T = [g for g in D9 if {act(g, x) for x in T0} == T0]
    assert len(stab_T) == 6 and {act(g, 0) for g in stab_T} == T0
    A_sets = {frozenset(chords_of(s)) for s in A_LINES.values()}
    stab_A = [g for g in D9 if {frozenset(frozenset(act(g, x) for x in c) for c in S) for S in A_sets} == A_sets]
    assert sorted(stab_A) == sorted(stab_T)
    fixed_of_line = {}
    for name, s in A_LINES.items():
        C = chords_of(s)
        st = [g for g in D9 if {frozenset(act(g, x) for x in c) for c in C} == C]
        assert len(st) == 2
        fixed = [x for x in range(N) if all(act(g, x) == x for g in st)]
        assert len(fixed) == 1
        fixed_of_line[name] = fixed[0]
    assert fixed_of_line == {'142857': 0, '147528': 3, '174258': 6}

    def image(g, F):
        return (frozenset(act(g, x) for x in F[0]), frozenset(frozenset(act(g, x) for x in c) for c in F[1]))
    F0 = (frozenset(T0), frozenset(L0))
    placements = {image(g, F0) for g in D9}
    assert len(placements) == 9
    assert {image((1, t), F0) for t in range(N)} == placements
    mark_of = {}
    for F in placements:
        st = [h for h in D9 if image(h, F) == F]
        assert len(st) == 2
        fx = [x for x in range(N) if all(act(h, x) == x for h in st)]
        assert len(fx) == 1
        mark_of[F] = fx[0]
    assert sorted(mark_of.values()) == list(range(N))
    for g in D9:
        for F, m in mark_of.items():
            assert mark_of[image(g, F)] == act(g, m)
    return no_circle, full, fixed_of_line


def test_no_run_or_scaling_draws_a_line_of_class_a():
    N = 9
    A_chords = [chords_of(s) for s in A_LINES.values()]
    found = []
    for u in (1, 2, 4, 5, 7, 8):
        for t in range(N):
            f = [(u * x + t) % N for x in range(N)]
            seen = set()
            for s in range(N):
                if s in seen:
                    continue
                cyc, x = [], s
                while x not in cyc:
                    cyc.append(x)
                    x = f[x]
                seen |= set(cyc)
                if len(cyc) >= 3 and chords_of(cyc) in A_chords:
                    found.append((u, t, cyc))
    assert found == []
    for k in range(N):
        orbits = {frozenset(forward_closure(rotation(N, k), s)) for s in range(N)}
        assert frozenset((1, 2, 4, 5, 7, 8)) not in orbits
    orbit = [1]
    while (2 * orbit[-1]) % N != 1:
        orbit.append((2 * orbit[-1]) % N)
    assert orbit == [1, 2, 4, 8, 7, 5] and not is_polygon(orbit)
    return orbit


def test_a_chord_between_neighbouring_marks_closes_with_its_arc():
    checked = 0
    for N in (9, 12):
        off = [x for x in range(N) if x % (N // 3)]
        for s in closed_lines(off):
            if is_polygon(s):
                continue
            k = len(s)
            if any((s[i] - s[(i + 1) % k]) % N in (1, N - 1) for i in range(k)):
                curves, _ = strokes_and_crossings(N, s)
                assert curves >= 2, (N, s)
                checked += 1
    return checked


def test_definition_2_2_reproduces_proposition_2_8():
    off9 = [1, 2, 4, 5, 7, 8]
    one_stroke = {}
    for s in closed_lines(off9):
        if is_polygon(s):
            continue
        curves, x = strokes_and_crossings(9, s)
        if curves == 1:
            one_stroke[''.join(str(9 if m == 0 else m) for m in s)] = x
    assert one_stroke == {'142857': 15, '147528': 15, '174258': 15, '147285': 19, '148527': 19, '152847': 19}
    return one_stroke


def test_fewest_crossings_across_circles_an_independent_check_for_f8():
    off12 = [x for x in range(12) if x % 4]
    one, best = [], None
    fewest_without = None
    for s in closed_lines(off12):
        if is_polygon(s):
            continue
        curves, x = strokes_and_crossings(12, s)
        fewest_without = x if fewest_without is None else min(fewest_without, x)
        if curves == 1:
            one.append((x, s))
    best = min(x for x, _ in one)
    best_lines = sorted(s for x, s in one if x == best)
    assert best == 19 and len(best_lines) == 3
    assert fewest_without == 7
    fewest_without_9 = min(strokes_and_crossings(9, s)[1] for s in closed_lines([1, 2, 4, 5, 7, 8]) if not is_polygon(s))
    assert fewest_without_9 == 7
    assert one_stroke_lines_with_at_most(9, 15) == sorted((15, s) for s in A_LINES.values())
    searched12 = one_stroke_lines_with_at_most(12, 21)
    assert searched12 == sorted((x, s) for x, s in one if x <= 21) and len(searched12) == 37
    assert one_stroke_lines_with_at_most(12, 18) == []
    at15 = one_stroke_lines_with_at_most(15, 23)
    assert at15 and min(x for x, _ in at15) == 23 and len(at15) == 15
    assert one_stroke_lines_with_at_most(18, 15) == []
    return best, best_lines, len(at15), at15[:2]


def test_vector_first_or_circle_first():
    def complete_any(N):
        return any(N % k == 0 and 3 <= k < N and N - k >= 4 for k in range(3, N))
    comp = [N for N in range(3, 61) if complete_any(N)]
    composites = [N for N in range(8, 61) if any(N % d == 0 for d in range(2, N))]
    assert comp == composites
    circle_first = min(comp)
    vector_first = min(((min(k for k in range(3, N) if N % k == 0 and N - k >= 4), N) for N in comp))
    assert circle_first == 8 and vector_first == (3, 9)
    return circle_first, vector_first


TESTS = [
    test_the_models_of_t_c_are_the_cycles,
    test_no_proper_part_carried_into_itself_is_the_return_without_a_start,
    test_line_92s_first_premise_follows_from_its_second,
    test_nondegeneracy_has_four_equivalent_forms,
    test_lemma_2_4_and_proposition_2_5,
    test_least_action_selections_and_non_monotonicity,
    test_g_the_non_generators_form_a_triangle_only_at_nine,
    test_every_mark_off_the_triangle_generates_only_at_nine,
    test_three_orbit_sizes_with_triangles_in_the_middle_only_at_nine,
    test_local_minimality_under_two_moves,
    test_the_figure_fixes_the_top_mark_and_the_bare_circle_fixes_none,
    test_no_run_or_scaling_draws_a_line_of_class_a,
    test_a_chord_between_neighbouring_marks_closes_with_its_arc,
    test_definition_2_2_reproduces_proposition_2_8,
    test_fewest_crossings_across_circles_an_independent_check_for_f8,
    test_vector_first_or_circle_first,
]

if __name__ == '__main__':
    passed = 0
    t_all = time.time()
    for t in TESTS:
        t0 = time.time()
        try:
            out = t()
            passed += 1
            print(f'ok    {t.__name__}  ({time.time() - t0:.1f} s)')
            print(f'      -> {out!r}'[:1500])
        except AssertionError as e:
            print(f'FAIL  {t.__name__}: {e!r}')
    print(f'{passed} of {len(TESTS)} passed in {time.time() - t_all:.1f} s')
    sys.exit(0 if passed == len(TESTS) else 1)
