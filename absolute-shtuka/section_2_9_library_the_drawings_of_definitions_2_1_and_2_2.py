"""The enumeration engine of the programs of Section 2.9 (24 December 2026). Exact, finite, written from the
definitions of version 7 (Definitions 2.1 and 2.2) without reading any program of the archive or of the independent checks.

Conventions.
- The marks of the circle of n marks are the residues 0, ..., n-1; the residue 0 is the top mark, which the paper
  names n (so on nine marks the paper's 9 is 0 here). The paper names the marks clockwise, which is the direction of
  increasing residue here ("forward").
- A closed line through k >= 3 marks is stored once, up to rotation and reversal, as a tuple starting at its least
  residue with its second entry less than its last.
- A drawing (Definition 2.2) is the circle with closed lines through disjoint sets of marks covering all marks.
- Segments: the arc i joins i and i+1 (ids 0..n-1); the chords of the lines get ids n..2n-1.
- At the mark m the four ends are F (the arc to m+1), N (the nearer chord: its far end comes first going forward
  from m), R (the farther chord) and B (the arc to m-1). A switch pairs them:
      closed  'C' : F-B and N-R
      open    'O' : F-N and R-B
      crossed 'X' : F-R and N-B
  Only 'X' makes a crossing at the mark.
- Two chords cross when they share no end and their ends alternate around the circle.
- The number of closed curves of a drawing with a switch at every mark is the number of components of the graph
  on the 2n segments in which each switch joins the two segments of each of its pairs (each segment has one end at
  each of two marks, so the graph is 2-regular and its components are the curves).
"""
from itertools import permutations, combinations, product

TYPES = ('C', 'O', 'X')


def paper_label(m, n=9):
    return n if m % n == 0 else m % n


def line_str(line, n=9):
    """A closed line written from its least paper label, in the direction whose second label is the smaller
    of the two neighbours: the paper's way of writing 142857, 147528, ..."""
    labs = [paper_label(m, n) for m in line]
    k = len(labs)
    i = labs.index(min(labs))
    r = labs[i:] + labs[:i]
    if r[1] > r[-1]:
        r = [r[0]] + list(reversed(r[1:]))
    return '-'.join(str(x) for x in r)


def canon_line(seq):
    seq = tuple(seq)
    i = seq.index(min(seq))
    r = seq[i:] + seq[:i]
    if r[1] > r[-1]:
        r = (r[0],) + tuple(reversed(r[1:]))
    return r


def closed_lines(marks):
    """All closed lines through the given marks, each once: (k-1)!/2 of them."""
    ms = sorted(marks)
    f, rest = ms[0], ms[1:]
    return [(f,) + p for p in permutations(rest) if p[0] < p[-1]]


def polygon(marks):
    return canon_line(tuple(sorted(marks)))


def chords_of(line):
    k = len(line)
    return [frozenset((line[i], line[(i + 1) % k])) for i in range(k)]


def strictly_between(a, x, b, n):
    """x lies on the open arc that runs forward from a to b."""
    return 0 < (x - a) % n < (b - a) % n


def chords_cross(c1, c2, n):
    a, b = tuple(c1)
    c, d = tuple(c2)
    if len({a, b, c, d}) < 4:
        return False
    return strictly_between(a, c, b, n) != strictly_between(a, d, b, n)


def set_partitions_min3(elements):
    """All partitions of the list of elements into blocks of size at least 3."""
    elements = list(elements)
    if not elements:
        yield []
        return
    first, rest = elements[0], elements[1:]
    for k in range(2, len(rest) + 1):
        for others in combinations(rest, k):
            block = (first,) + others
            remaining = [x for x in rest if x not in others]
            for p in set_partitions_min3(remaining):
                yield [block] + p


def all_drawings(n=9):
    """Every drawing of Definition 2.2 on n marks, as a tuple of canonical closed lines (sorted)."""
    out = []
    for part in set_partitions_min3(range(n)):
        for combo in product(*[closed_lines(b) for b in part]):
            out.append(tuple(sorted(combo)))
    return out


class Drawing:
    def __init__(self, lines, n=9):
        self.n = n
        self.lines = tuple(sorted(canon_line(l) for l in lines))
        allm = sorted(m for l in self.lines for m in l)
        assert allm == list(range(n)), (lines, allm)
        self.chords = [c for l in self.lines for c in chords_of(l)]
        assert len(set(self.chords)) == len(self.chords) == n
        self.chord_id = {c: n + j for j, c in enumerate(self.chords)}
        self.segment_ends = {}
        for i in range(n):
            self.segment_ends[i] = (i, (i + 1) % n)
        for c, j in self.chord_id.items():
            a, b = sorted(c)
            self.segment_ends[j] = (a, b)
        nbr = {m: [] for m in range(n)}
        for c in self.chords:
            a, b = tuple(c)
            nbr[a].append(b)
            nbr[b].append(a)
        self.nbr = nbr
        self.ends = {}
        for m in range(n):
            x, y = nbr[m]
            near, far = (x, y) if (x - m) % n < (y - m) % n else (y, x)
            self.ends[m] = (m, self.chord_id[frozenset((m, near))], self.chord_id[frozenset((m, far))], (m - 1) % n)
        self.chord_crossing_pairs = [(self.chords[i], self.chords[j])
                                     for i in range(n) for j in range(i + 1, n)
                                     if chords_cross(self.chords[i], self.chords[j], n)]
        self.chord_crossings = len(self.chord_crossing_pairs)

    def pairs(self, m, t):
        F, N, R, B = self.ends[m]
        if t == 'C':
            return ((F, B), (N, R))
        if t == 'O':
            return ((F, N), (R, B))
        if t == 'X':
            return ((F, R), (N, B))
        raise ValueError(t)

    def curves(self, assignment):
        n2 = 2 * self.n
        parent = list(range(n2))

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a
        comps = n2
        for m in range(self.n):
            for a, b in self.pairs(m, assignment[m]):
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[ra] = rb
                    comps -= 1
        return comps

    def crossings(self, assignment):
        return self.chord_crossings + sum(1 for t in assignment if t == 'X')

    def trace(self, assignment):
        """The closed curves as lists of (segment id, mark left, mark reached)."""
        partner = {}
        for m in range(self.n):
            for a, b in self.pairs(m, assignment[m]):
                partner[(a, m)] = b
                partner[(b, m)] = a
        unused = set(range(2 * self.n))
        curves = []
        while unused:
            s0 = min(unused)
            a, b = self.segment_ends[s0]
            m_from = a
            s = s0
            curve = []
            while True:
                x, y = self.segment_ends[s]
                m_to = y if m_from == x else x
                curve.append((s, m_from, m_to))
                unused.discard(s)
                s_next = partner[(s, m_to)]
                m_from = m_to
                s = s_next
                if s == s0 and m_from == a:
                    break
            curves.append(curve)
        return curves

    def is_arc(self, s):
        return s < self.n

    def one_stroke_assignments(self, allowed=TYPES):
        """Every assignment in allowed^n under which the drawing is one closed curve, by a depth-first search over
        the marks with a union-find that is rolled back; a branch is cut as soon as a curve closes before it holds
        all 2n segments."""
        n = self.n
        n2 = 2 * n
        parent = list(range(n2))
        size = [1] * n2
        out = []
        assign = [None] * n

        def find(a):
            while parent[a] != a:
                a = parent[a]
            return a

        def rec(m, merged):
            if m == n:
                out.append(tuple(assign))
                return
            for t in allowed:
                undo = []
                ok = True
                for a, b in self.pairs(m, t):
                    ra, rb = find(a), find(b)
                    if ra == rb:
                        # a curve closes here: it is one stroke only if this is the last join of all
                        if size[ra] != n2 or m != n - 1:
                            ok = False
                            break
                        undo.append(None)
                    else:
                        if size[ra] > size[rb]:
                            ra, rb = rb, ra
                        parent[ra] = rb
                        size[rb] += size[ra]
                        undo.append((ra, rb))
                if ok:
                    assign[m] = t
                    rec(m + 1, merged)
                for u in reversed(undo):
                    if u is not None:
                        ra, rb = u
                        parent[ra] = ra
                        size[rb] -= size[ra]
            assign[m] = None
        rec(0, 0)
        return out


# ----- symmetries of the circle of n marks (the dihedral group) acting on drawings and assignments -----

def dihedral(n=9):
    """The 2n symmetries x -> e*x + t of the circle, as (e, t) with e = +1 or -1."""
    return [(e, t) for e in (1, -1) for t in range(n)]


def act_mark(g, x, n=9):
    e, t = g
    return (e * x + t) % n


def act_line(g, line, n=9):
    return canon_line(tuple(act_mark(g, x, n) for x in line))


def act_drawing(g, lines, n=9):
    return tuple(sorted(act_line(g, l, n) for l in lines))


def act_assignment(g, assignment, n=9):
    """Switch types are kept by every symmetry (the mirror exchanges F with B and N with R at the image mark,
    which carries each of the three pairings to itself); the mark m goes to g(m)."""
    out = [None] * n
    for m in range(n):
        out[act_mark(g, m, n)] = assignment[m]
    return tuple(out)


def canonical_drawing(lines, n=9):
    return min(act_drawing(g, lines, n) for g in dihedral(n))


def orbits(drawings, n=9, group=None):
    group = group or dihedral(n)
    seen = {}
    for d in drawings:
        c = min(act_drawing(g, d, n) for g in group)
        seen.setdefault(c, []).append(d)
    return seen


def drawing_str(lines, n=9):
    return ' + '.join(line_str(l, n) for l in sorted(lines, key=len))
