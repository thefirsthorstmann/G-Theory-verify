"""Theorem 2.27: every premise stated with the order of the passage alone, with no measure and no
chosen direction, and the selection re-derived by a second engine written that way (24 December 2026).
Exact, finite. This program imports nothing from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py except in check V1, where it compares its switches with
the paper's oriented ones.

The data of the second engine:
  - nine marks with arbitrary names (shuffled strings), one of them named as the reference mark;
  - the circle given only as its set of arcs, unordered pairs of neighbouring marks: no numbers, no direction;
  - from the arcs alone, the separation relation: {a, b} separates c from d when every path from c to d along the
    arcs passes through a or b.
Restated definitions (order and one-to-one matching only):
  - two chords cross when they share no end and each separates the ends of the other;
  - at a mark m with neighbours p and q on the circle and chords to x and y: the chord to x lies next to the arc
    to p when x is p, or when y is not p and {m, y} does not separate x from p (going from m through p, x comes
    before y); open joins each arc to the chord next to it, crossed joins each arc to the other chord, closed joins
    the two arcs and the two chords;
  - the polygon on a set of marks is the closed line each of whose chords leaves no mark of the set on one side;
  - P1: the three gaps of the triangle (the marks strictly between consecutive marks of the triangle) are matched
    one to one, by pairing off one mark of each gap at a time until all three are empty together;
  - P5: "fewer crossings" is a one-to-one matching of the crossings of one drawing with part of those of another,
    decided by pairing them off;
  - P6: the mirror is the symmetry of the arcs, other than the identity, that fixes the reference mark.
Checks:
  V1 at every mark of every one of the 30,016 drawings, the restated switches pair the same ends as Definition 2.2
     with "forward" either way round (so the definition does not depend on the direction);
  V2 the counts and selections of Proposition 2.8 by the second engine: 59 lines, 6 in one stroke, 15 and 19
     crossings, A; 216 and 11 without P1; 30,016, 70, 10 drawings; 1,445 and the star {9/2} with 9;
  V3 P6 on A by the restated mirror: 1-4-2-8-5-7 alone;
  V4 the same selections under three random renamings of the marks and under the reversed naming.
"""
import random
from itertools import permutations, combinations

FAIL = []


def check(label, got, want):
    ok = (got == want)
    print(('  ok  ' if ok else ' FAIL ') + label + ': computed ' + str(got) + ' | expected ' + str(want))
    if not ok:
        FAIL.append(label)


class Circle:
    """A circle known only by its arcs (unordered neighbouring pairs)."""

    def __init__(self, marks, arcs):
        self.marks = list(marks)
        self.arcs = [frozenset(a) for a in arcs]
        self.nb = {m: [] for m in self.marks}
        for a in self.arcs:
            u, v = tuple(a)
            self.nb[u].append(v)
            self.nb[v].append(u)
        self._sep = {}

    def separates(self, a, b, c, d):
        """{a, b} separates c from d (all four distinct): no path from c to d along the arcs avoids a and b."""
        key = (frozenset((a, b)), c, d)
        if key in self._sep:
            return self._sep[key]
        seen, stack = {c}, [c]
        while stack:
            u = stack.pop()
            for v in self.nb[u]:
                if v in (a, b) or v in seen:
                    continue
                seen.add(v)
                stack.append(v)
        r = d not in seen
        self._sep[key] = r
        return r

    def cross(self, c1, c2):
        a, b = tuple(c1)
        c, d = tuple(c2)
        if len({a, b, c, d}) < 4:
            return False
        return self.separates(a, b, c, d)

    def adjacent(self, a, b):
        return frozenset((a, b)) in set(self.arcs)


def closed_lines_by_search(marks):
    """All closed lines through the marks, built by extending paths and kept once by their set of chords."""
    marks = list(marks)
    start = marks[0]
    found = set()
    out = []

    def rec(path, rest):
        if not rest:
            edges = frozenset(frozenset((path[i], path[(i + 1) % len(path)])) for i in range(len(path)))
            if edges not in found:
                found.add(edges)
                out.append(tuple(path))
            return
        for x in list(rest):
            rec(path + [x], rest - {x})
    rec([start], frozenset(marks[1:]))
    return out


def chords(line):
    return [frozenset((line[i], line[(i + 1) % len(line)])) for i in range(len(line))]


def is_polygon(C, line):
    S = set(line)
    for ch in chords(line):
        a, b = tuple(ch)
        others = [x for x in S if x not in (a, b)]
        # one side of {a, b} holds no mark of S: all the others lie on one side
        sides_split = any(C.separates(a, b, others[0], x) for x in others[1:]) if len(others) > 1 else False
        if sides_split:
            return False
    return True


class Fig:
    def __init__(self, C, lines):
        self.C = C
        self.lines = lines
        self.ch = [c for l in lines for c in chords(l)]
        self.seg = [('arc', a) for a in C.arcs] + [('chord', c) for c in self.ch]
        self.sid = {s: i for i, s in enumerate(self.seg)}
        self.chords_at = {m: [] for m in C.marks}
        for c in self.ch:
            for m in c:
                other = [x for x in c if x != m][0]
                self.chords_at[m].append(other)
        self.crossings_of_chords = [(i, j) for i in range(len(self.ch)) for j in range(i + 1, len(self.ch))
                                    if C.cross(self.ch[i], self.ch[j])]

    def next_chord(self, m, p):
        x, y = self.chords_at[m]
        if x == p:
            return x
        if y == p:
            return y
        return x if not self.C.separates(m, y, x, p) else y

    def pairs(self, m, kind):
        p, q = self.C.nb[m]
        ap, aq = self.sid[('arc', frozenset((m, p)))], self.sid[('arc', frozenset((m, q)))]
        x, y = self.chords_at[m]
        cx, cy = self.sid[('chord', frozenset((m, x)))], self.sid[('chord', frozenset((m, y)))]
        if kind == 'closed':
            return {frozenset((ap, aq)), frozenset((cx, cy))}
        np_ = self.next_chord(m, p)
        nq = self.next_chord(m, q)
        assert np_ != nq
        cnp = self.sid[('chord', frozenset((m, np_)))]
        cnq = self.sid[('chord', frozenset((m, nq)))]
        if kind == 'open':
            return {frozenset((ap, cnp)), frozenset((aq, cnq))}
        if kind == 'crossed':
            return {frozenset((ap, cnq)), frozenset((aq, cnp))}

    def curves(self, kinds):
        parent = list(range(len(self.seg)))

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a
        comps = len(self.seg)
        for m in self.C.marks:
            for pr in self.pairs(m, kinds[m]):
                a, b = tuple(pr)
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[ra] = rb
                    comps -= 1
        return comps

    def crossing_list(self, kinds):
        return list(self.crossings_of_chords) + [('at', m) for m in self.C.marks if kinds[m] == 'crossed']


def fewer(xs, ys):
    """xs has fewer members than ys: pair them off one at a time; xs runs out while ys still has some."""
    xs, ys = list(xs), list(ys)
    while xs and ys:
        xs.pop()
        ys.pop()
    return (not xs) and bool(ys)


def fewest(items, members):
    """The items whose member list no other item's member list is fewer than, decided by pairing off."""
    out = []
    for i, it in enumerate(items):
        if not any(fewer(members(other), members(it)) for other in items):
            out.append(it)
    return out


def gaps_matched(C, tri):
    """The three gaps of the triangle, paired off one mark at a time, empty together."""
    t = set(tri)
    rest = [m for m in C.marks if m not in t]
    comps = []
    seen = set()
    for m in rest:
        if m in seen:
            continue
        comp, stack = {m}, [m]
        while stack:
            u = stack.pop()
            for v in C.nb[u]:
                if v not in t and v not in comp:
                    comp.add(v)
                    stack.append(v)
        seen |= comp
        comps.append(list(comp))
    if len(comps) != 3:
        return False
    while all(comps):
        for c in comps:
            c.pop()
    return all(not c for c in comps)


def mirror_maps(C, ref):
    """The symmetries of the arcs fixing the reference mark, found by walking out from it."""
    out = []
    p, q = C.nb[ref]
    for first in (p, q):
        f = {ref: ref, p: first, q: (q if first == p else p)}
        prev_a, cur_a = ref, p
        prev_b, cur_b = ref, f[p]
        ok = True
        while True:
            nxt_a = [v for v in C.nb[cur_a] if v != prev_a][0]
            nxt_b = [v for v in C.nb[cur_b] if v != prev_b][0]
            if nxt_a == ref:
                break
            if nxt_a in f and f[nxt_a] != nxt_b:
                ok = False
                break
            f[nxt_a] = nxt_b
            prev_a, cur_a, prev_b, cur_b = cur_a, nxt_a, cur_b, nxt_b
        if ok and len(f) == len(C.marks) and all(C.adjacent(f[u], f[v]) for u, v in (tuple(a) for a in C.arcs)):
            out.append(f)
    return out


def build(names_in_circle_order, ref_name):
    m = names_in_circle_order
    arcs = [(m[i], m[(i + 1) % len(m)]) for i in range(len(m))]
    # the circle is handed over as a shuffled set of unordered arcs
    rnd = random.Random(7)
    arcs = [tuple(rnd.sample(a, 2)) for a in arcs]
    rnd.shuffle(arcs)
    marks = list(m)
    rnd.shuffle(marks)
    return Circle(marks, arcs)


def run_all(order_names, ref_name, label_of, verbose):
    """Every selection of check V2 by the second engine, on a circle built from the given names."""
    C = build(order_names, ref_name)
    marks = C.marks
    res = {}
    KIND = ['closed', 'open', 'crossed']
    all_open = {m: 'open' for m in marks}
    # the triangle on every third mark through the reference mark: the triangles through it whose gaps match
    tris = [t for t in combinations(marks, 3) if ref_name in t and gaps_matched(C, t)]
    res['P1 triangles through the reference mark'] = len(tris)
    tri = tris[0]
    others = [m for m in marks if m not in tri]
    lines = [l for l in closed_lines_by_search(others) if not is_polygon(C, l)]
    res['lines (not the polygon)'] = len(lines)
    tri_line = closed_lines_by_search(list(tri))[0]
    figs = [(l, Fig(C, [tri_line, l])) for l in lines]
    one = [(l, F) for l, F in figs if F.curves(all_open) == 1]
    res['one stroke, every switch open'] = len(one)
    win = fewest(one, lambda it: it[1].crossing_list(all_open))
    res['fewest crossings'] = sorted(set(len(F.crossing_list(all_open)) for l, F in win))
    res['crossings of the six'] = sorted(len(F.crossing_list(all_open)) for l, F in one)
    res['selected lines (P1 to P5)'] = sorted(label_of(l) for l, F in win)
    mir = [f for f in mirror_maps(C, ref_name) if any(f[x] != x for x in marks)]
    res['mirrors'] = len(mir)
    f = mir[0]
    p6 = [l for l, F in win if set(frozenset(f[x] for x in c) for c in chords(l)) == set(chords(l))]
    res['selected by P6'] = sorted(label_of(l) for l in p6)
    # without P1: every triangle, every line through the other six that is not their polygon
    count, one_open = 0, []
    for t in combinations(marks, 3):
        rest = [m for m in marks if m not in t]
        tl = closed_lines_by_search(list(t))[0]
        for l in closed_lines_by_search(rest):
            if is_polygon(C, l):
                continue
            count += 1
            F = Fig(C, [tl, l])
            if F.curves(all_open) == 1:
                one_open.append(((tl, l), F))
    res['setting figures'] = count
    res['without P1: one stroke, open'] = len(one_open)
    w1 = fewest(one_open, lambda it: it[1].crossing_list(all_open))
    res['without P1: fewest, number at the fewest'] = (len(w1[0][1].crossing_list(all_open)), len(w1))
    # all drawings: partitions of the marks into closed lines of three or more marks
    drawings = []

    def parts(rest):
        if not rest:
            yield []
            return
        first = rest[0]
        for k in range(2, len(rest)):
            for comb in combinations(rest[1:], k):
                block = [first] + list(comb)
                remaining = [x for x in rest[1:] if x not in comb]
                if 0 < len(remaining) < 3:
                    continue
                for p in parts(remaining):
                    yield [block] + p
    for p in parts(marks):
        options = [closed_lines_by_search(b) for b in p]

        def prod(i, acc):
            if i == len(options):
                drawings.append(list(acc))
                return
            for l in options[i]:
                prod(i + 1, acc + [l])
        prod(0, [])
    res['drawings'] = len(drawings)
    tri_set = set(tri)
    with_tri = [d for d in drawings if any(set(l) == tri_set and len(l) == 3 for l in d)]
    res['containing the triangle'] = len(with_tri)
    ot = [(d, Fig(C, d)) for d in with_tri]
    ot = [(d, F) for d, F in ot if F.curves(all_open) == 1]
    res['of these one stroke, open'] = len(ot)
    w2 = fewest(ot, lambda it: it[1].crossing_list(all_open))
    res['their fewest and the lines'] = (len(w2[0][1].crossing_list(all_open)),
                                         sorted(label_of([l for l in d if len(l) == 6][0]) for d, F in w2))
    oa = []
    for d in drawings:
        F = Fig(C, d)
        if F.curves(all_open) == 1:
            oa.append((d, F))
    res['all drawings, one stroke, open'] = len(oa)
    w3 = fewest(oa, lambda it: it[1].crossing_list(all_open))
    res['their fewest and the selection'] = (len(w3[0][1].crossing_list(all_open)),
                                             sorted(label_of(d[0]) for d, F in w3 if len(d) == 1))
    return res, C


# ----- V1: the restated switches against Definition 2.2, with forward taken either way -----
from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import Drawing, all_drawings
print('V1: the restated switches pair the same ends as Definition 2.2, with "forward" either way round')
n = 9
names = ['m%d' % i for i in range(n)]
C = Circle(names, [(names[i], names[(i + 1) % n]) for i in range(n)])
bad = 0
total = 0
ALLD = all_drawings(n)
for dl in ALLD:
    E = Drawing(dl)
    lines_named = [tuple(names[x] for x in l) for l in dl]
    F = Fig(C, lines_named)

    def eng_to_fig(seg_id):
        if seg_id < n:
            return F.sid[('arc', frozenset((names[seg_id], names[(seg_id + 1) % n])))]
        a, b = E.segment_ends[seg_id]
        return F.sid[('chord', frozenset((names[a], names[b])))]
    for m in range(n):
        for t, kind in (('C', 'closed'), ('O', 'open'), ('X', 'crossed')):
            mine = F.pairs(names[m], kind)
            theirs = {frozenset((eng_to_fig(a), eng_to_fig(b))) for a, b in E.pairs(m, t)}
            total += 1
            if mine != theirs:
                bad += 1
# forward the other way: rename x -> -x, so that the engine's forward is the old backward
bad_rev = 0
for dl in ALLD[::5]:
    rev = [tuple((-x) % n for x in l) for l in dl]
    E = Drawing(rev)
    lines_named = [tuple(names[x] for x in l) for l in dl]
    F = Fig(C, lines_named)
    for m in range(n):
        for t, kind in (('C', 'closed'), ('O', 'open'), ('X', 'crossed')):
            mine = F.pairs(names[m], kind)

            def e2f(seg_id):
                if seg_id < n:
                    a, b = seg_id, (seg_id + 1) % n
                else:
                    a, b = E.segment_ends[seg_id]
                a, b = (-a) % n, (-b) % n
                key = ('arc', frozenset((names[a], names[b]))) if seg_id < n else ('chord', frozenset((names[a], names[b])))
                return F.sid[key]
            theirs = {frozenset((e2f(a), e2f(b))) for a, b in E.pairs((-m) % n, t)}
            if mine != theirs:
                bad_rev += 1
check('V1 marks and switches compared, disagreements (forward as the paper)', (total, bad), (30016 * 9 * 3, 0))
check('V1 with forward reversed (every fifth drawing), disagreements', bad_rev, 0)

# ----- V2 and V3: the selections by the second engine -----
print('V2, V3: the selections of Proposition 2.8 and P6 by the second engine')


def make_label(name_of_residue):
    inv = {v: k for k, v in name_of_residue.items()}

    def label_of(line):
        labs = [9 if inv[x] == 0 else inv[x] for x in line]
        i = labs.index(min(labs))
        r = labs[i:] + labs[:i]
        if r[1] > r[-1]:
            r = [r[0]] + list(reversed(r[1:]))
        return '-'.join(str(v) for v in r)
    return label_of


EXPECT = {'P1 triangles through the reference mark': 1, 'lines (not the polygon)': 59,
          'one stroke, every switch open': 6, 'fewest crossings': [15], 'crossings of the six': [15, 15, 15, 19, 19, 19],
          'selected lines (P1 to P5)': ['1-4-2-8-5-7', '1-4-7-5-2-8', '1-7-4-2-5-8'], 'mirrors': 1,
          'selected by P6': ['1-4-2-8-5-7'], 'setting figures': 4956, 'without P1: one stroke, open': 216,
          'without P1: fewest, number at the fewest': (11, 9), 'drawings': 30016, 'containing the triangle': 70,
          'of these one stroke, open': 10, 'their fewest and the lines': (15, ['1-4-2-8-5-7', '1-4-7-5-2-8', '1-7-4-2-5-8']),
          'all drawings, one stroke, open': 1445, 'their fewest and the selection': (9, ['1-3-5-7-9-2-4-6-8'])}

rng = random.Random(24122026)
trials = [('the paper\'s naming', {r: 'm%d' % r for r in range(n)})]
for k in range(3):
    perm = rng.sample(range(1000, 9999), n)
    trials.append(('random names %d' % (k + 1), {r: 'z%d' % perm[r] for r in range(n)}))
for name, nr in trials:
    order = [nr[r] for r in range(n)]
    res, Cx = run_all(order, nr[0], make_label(nr), True)
    print('  %s:' % name)
    for k, v in EXPECT.items():
        check('    ' + k, res[k], v)
# reversed naming: the circle's order read the other way (the label of residue r is now -r)
nr_rev = {r: 'w%d' % ((-r) % n) for r in range(n)}
order = [nr_rev[r] for r in range(n)]
res, Cx = run_all(order, nr_rev[0], make_label({r: 'w%d' % r for r in range(n)}), True)
print('  reversed naming (labels read counterclockwise):')
for k in ('one stroke, every switch open', 'fewest crossings', 'selected lines (P1 to P5)', 'selected by P6',
          'without P1: fewest, number at the fewest', 'their fewest and the selection'):
    check('    ' + k, res[k], EXPECT[k])
print()
print('failures:', len(FAIL), FAIL)
