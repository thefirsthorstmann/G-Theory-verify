"""The drawings of Definitions 2.1 and 2.2 of version 8, written for these programs from the text of the definitions
(27 December 2026). No code of another program is imported.

Marks are named 1, ..., n clockwise with n at the top; forward is clockwise. A drawing is the circle (the n arcs
k to k + 1) and closed lines by chords through disjoint sets of marks that together cover all the marks. Every mark
has four ends: F, the arc forward; B, the arc backward; N, the nearer chord, whose far end comes first going
forward from the mark; R, the farther chord. Around the mark they lie in the order F, N, R, B.

A switch pairs the four ends: closed 'C' = {F, B} and {N, R}; open 'O' = {F, N} and {R, B}; crossed 'X' = {F, R}
and {N, B}.
"""
from itertools import combinations, permutations

PAIRING = {'C': {'F': 'B', 'B': 'F', 'N': 'R', 'R': 'N'},
           'O': {'F': 'N', 'N': 'F', 'R': 'B', 'B': 'R'},
           'X': {'F': 'R', 'R': 'F', 'N': 'B', 'B': 'N'}}


def chords_of(line):
    m = len(line)
    return [(line[t], line[(t + 1) % m]) for t in range(m)]


def cross(e, f, n):
    """Two chords cross when they share no end and their ends alternate around the circle (Definition 2.1)."""
    a, b = e
    c, d = f
    if len({a, b, c, d}) < 4:
        return False
    a, b = min(a, b), max(a, b)
    return (a < c < b) != (a < d < b)


def far_ends(n, lines):
    """For every mark k the far ends (nearer, farther) of its two chords."""
    nb = {k: [] for k in range(1, n + 1)}
    for line in lines:
        for a, b in chords_of(line):
            nb[a].append(b)
            nb[b].append(a)
    out = {}
    for k in range(1, n + 1):
        assert len(nb[k]) == 2 and nb[k][0] != nb[k][1], (k, nb[k])
        x, y = sorted(nb[k], key=lambda j: (j - k) % n)
        out[k] = (x, y)
    return out


def role(n, fe, k, j):
    """The role, N or R, at the mark k of its chord to the mark j."""
    return 'N' if fe[k][0] == j else 'R'


def segment_partner(n, fe, end):
    """The other end of the segment that has the given end (role, mark)."""
    r, k = end
    if r == 'F':
        return ('B', k % n + 1)
    if r == 'B':
        return ('F', (k - 2) % n + 1)
    j = fe[k][0] if r == 'N' else fe[k][1]
    return (role(n, fe, j, k), j)


def curves(n, fe, switch):
    """The closed curves of the drawing with the given switch at every mark. Each curve is the list of its
    segments in order, each as (segment, from, to): the segment is ('arc', k) for the arc k to k + 1, or
    ('chord', a, b) with a < b, and from and to are the marks at which the curve enters and leaves it."""
    seen = set()
    out = []
    for k0 in range(1, n + 1):
        for r0 in 'FNRB':
            if (r0, k0) in seen:
                continue
            cur = (r0, k0)
            segs = []
            while cur not in seen:
                # leave the mark along the segment that has this end
                seen.add(cur)
                other = segment_partner(n, fe, cur)
                seen.add(other)
                r, k = cur
                r2, k2 = other
                if r == 'F':
                    segs.append((('arc', k), k, k2))
                elif r == 'B':
                    segs.append((('arc', (k - 2) % n + 1), k, k2))
                else:
                    segs.append((('chord', min(k, k2), max(k, k2)), k, k2))
                cur = (PAIRING[switch[k2]][r2], k2)
            out.append(segs)
    return out


def chord_crossings(n, lines):
    ch = [c for line in lines for c in chords_of(line)]
    return sum(1 for e, f in combinations(ch, 2) if cross(e, f, n))


def closed_lines(marks):
    """Every closed line through the given marks, once, written from the least mark."""
    marks = sorted(marks)
    first, rest = marks[0], marks[1:]
    return [(first,) + p for p in permutations(rest) if p[0] < p[-1]]


def is_polygon(line):
    """The polygon of the circle on the marks of the line: it visits them in the circle's order."""
    m = len(line)
    s = sorted(line)
    i = line.index(s[0])
    fwd = tuple(line[(i + t) % m] for t in range(m))
    bwd = tuple(line[(i - t) % m] for t in range(m))
    return fwd == tuple(s) or bwd == tuple(s)


def name(line):
    return '-'.join(str(x) for x in line)
