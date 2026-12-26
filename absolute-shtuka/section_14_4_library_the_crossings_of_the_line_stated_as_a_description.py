#!/usr/bin/env python3
"""The crossings of the line stated as our description, with no before and no outside said of the origin
(foundations, phase 8, 24 December 2026).

The word "required" implies a "before" and an "outside", and there is none of that here. So L28's wording
"every crossing is required" is withdrawn as wording, the computation stands, and the row is written as a statement
about our description of the drawn line: no uncrossing keeps one closed line with its one vector and one scalar.

Builds on: theorem-u's P5-INSIDE-ONE-DRAWING.md, Result P5.5 (the words of N, read at source);
theorem-u's NO-UNCROSSING-PROPERTY-ADDENDUM-FIXED-BEFORE-THE-RUN-2026-12-24.md (the property and prediction 4, fixed
before theorem-u's run); the nine-mark section of theorem-u's u5 output, read at 14:55 UTC while that run was live
(its thirty uncrossings are copied below as data and compared entry for entry); the_ledger_check.py in this folder,
whose curve count is imported by path, its hash checked against SHA256.txt, and nothing in it changed;
PREMISE-LEDGER-FROM-THE-CLOSURE-TO-THE-LINE.md and the draft text, whose wording this program reads; both are in
data/section_14_4_the_notes_that_the_twelfth_test_reads/. (24 December 2026: the read of
THE-LAST-OPEN-ROWS-AND-THE-REQUIREMENTS-AT-THE-ORIGIN.md, a note that is not in this archive, was dropped with the
two assertions on its wording that used it; nothing printed depends on it.)

The test that can fail is theorem-u's, fixed before its run. This program pins the sentences of this folder's notes.
The no-uncrossing check on nine marks was first run here as a scratch exploration at about 14:45 UTC, before this
program was written; that order is recorded in T-C-AND-THE-REQUIREMENTS.md.

Pinned, all exact (nine marks, the triangle 0-3-6, the six marks 1, 2, 4, 5, 7, 8 off it):
- Of the 60 closed lines through the six marks, counted without direction, one is their polygon, and of the other 59
  exactly six are drawn in one stroke with every switch open. A second implementation of Definition 2.2 (union-find
  on the ends of arcs and chords) agrees with the_ledger_check's count on all 60 lines and all three switch types.
- Every chord of the six lines joins two different gaps and crosses exactly the two sides of the triangle that bound
  them, so each line crosses the triangle 12 times.
- Class A, 1-4-2-8-5-7, 1-4-7-5-2-8 and 1-7-4-2-5-8, has 15 crossings, 3 between its own chords; class B,
  1-4-7-2-8-5, 1-4-8-5-2-7 and 1-5-2-8-4-7, has 19, 7 between its own chords.
- In theorem-u's words, every crossing of two line chords of the six lies at exactly one vertex or gap. Class A carries
  one crossing at a vertex and gap loads 0, 1, 1; class B one at a vertex and gap loads 1, 1, 4. Among all 60 lines,
  those drawn in one stroke on which every crossing of two line chords lies at a vertex or a gap and no gap carries more
  than one are exactly the three lines of class A.
- At each of the 30 crossings of two chords of the six lines, one uncrossing leaves two closed lines and the other one
  closed line whose drawing with every switch open has 2 curves (27 crossings) or 3 (3 crossings); every uncrossing
  lowers the crossing count. So all six lines have the no-uncrossing property. The six share at most three chords
  pairwise, and a one-line uncrossing keeps four. The thirty one-line uncrossings, their crossing counts and their
  curves equal theorem-u's entry for entry.
- The mirror x -> -x keeps 1-4-2-8-5-7 and 1-5-2-8-4-7 of the six and exchanges the other two of each class.
- The ledger keeps L28's old wording visible with its dated withdrawal and the status "decided by a principle"; the
  count of phase 8 stands; the draft text states N and the no-uncrossing property, says "until the line closes", and
  carries none of the withdrawn phrases after its opening comment.

READING, open (may or may not be physics in terms of our current understanding): the author's "the one thing", that every
account is contingent on the fact that the universe exists and is made from inside and afterwards; the readings stay
the author's, open.
"""
import hashlib
import importlib.util
import itertools
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
LEDGER = os.path.join(HERE, 'data', 'section_14_4_the_notes_that_the_twelfth_test_reads', 'PREMISE-LEDGER-FROM-THE-CLOSURE-TO-THE-LINE.md')
SUMMIT = os.path.join(HERE, 'data', 'section_14_4_the_notes_that_the_twelfth_test_reads', 'THE-CHAIN-FROM-THE-CLOSURE-TO-THE-LINE-SUMMIT-TEXT-2026-12-24.md')
SHAS = os.path.join(HERE, 'data', 'section_14_4_the_recorded_hashes_of_the_modules_imported_by_path.txt')
DEP = 'section_14_4_library_the_premise_ledger_and_its_count.py'

N = 9
VERTICES = (0, 3, 6)
TRI = [(0, 3), (3, 6), (6, 0)]
OFF = (1, 2, 4, 5, 7, 8)
POLYGON = '1-2-4-5-7-8'
CLASS_A = ['1-4-2-8-5-7', '1-4-7-5-2-8', '1-7-4-2-5-8']
CLASS_B = ['1-4-7-2-8-5', '1-4-8-5-2-7', '1-5-2-8-4-7']
WORD_RULE_HEAD = '## Addendum: the wording at the origin, and the crossings stated as our description'
P8_HEAD = '## Addendum: the vector and its one placement derived from what the object is for'

# theorem-u, u5_the_no_uncrossing_property_on_nine_to_eighteen_marks.out.txt, nine-mark section, read at 14:55 UTC:
# for each admissible line, each crossing of two of its chords, the uncrossing that keeps one closed line, its X and
# the curves of its drawing with every switch open.
THEOREM_U_UNCROSSINGS = {
    '1-4-2-8-5-7': [('1-4', '2-8', '1-2-4-8-5-7', 12, 2), ('2-8', '7-1', '1-4-2-7-5-8', 14, 2),
                    ('8-5', '7-1', '1-4-2-8-7-5', 12, 2)],
    '1-4-7-5-2-8': [('1-4', '5-2', '1-5-7-4-2-8', 14, 2), ('1-4', '2-8', '1-2-5-7-4-8', 12, 2),
                    ('4-7', '5-2', '1-4-5-7-2-8', 12, 2)],
    '1-7-4-2-5-8': [('1-7', '5-8', '1-5-2-4-7-8', 12, 2), ('7-4', '2-5', '1-7-2-4-5-8', 12, 2),
                    ('7-4', '5-8', '1-7-5-2-4-8', 14, 2)],
    '1-4-7-2-8-5': [('1-4', '7-2', '1-5-8-2-4-7', 17, 2), ('1-4', '2-8', '1-2-7-4-8-5', 16, 2),
                    ('4-7', '8-5', '1-4-8-2-7-5', 18, 2), ('4-7', '5-1', '1-4-5-8-2-7', 15, 2),
                    ('7-2', '8-5', '1-4-7-8-2-5', 15, 2), ('7-2', '5-1', '1-2-8-5-7-4', 12, 3),
                    ('2-8', '5-1', '1-4-7-2-5-8', 17, 2)],
    '1-4-8-5-2-7': [('1-4', '5-2', '1-5-8-4-2-7', 18, 2), ('1-4', '2-7', '1-2-5-8-4-7', 15, 2),
                    ('4-8', '5-2', '1-4-5-8-2-7', 15, 2), ('4-8', '2-7', '1-4-2-5-8-7', 12, 3),
                    ('4-8', '7-1', '1-4-7-2-5-8', 17, 2), ('8-5', '2-7', '1-4-8-2-5-7', 17, 2),
                    ('8-5', '7-1', '1-4-8-7-2-5', 16, 2)],
    '1-5-2-8-4-7': [('1-5', '2-8', '1-2-5-8-4-7', 15, 2), ('1-5', '8-4', '1-7-4-5-2-8', 12, 3),
                    ('1-5', '4-7', '1-4-8-2-5-7', 17, 2), ('5-2', '8-4', '1-5-8-2-4-7', 17, 2),
                    ('5-2', '4-7', '1-5-4-8-2-7', 16, 2), ('2-8', '7-1', '1-5-2-7-4-8', 18, 2),
                    ('8-4', '7-1', '1-4-7-8-2-5', 15, 2)],
}


def _load_dependency():
    path = os.path.join(HERE, DEP)
    digest = hashlib.sha256(open(path, 'rb').read()).hexdigest()
    recorded = [ln.split()[0] for ln in open(SHAS, encoding='utf-8') if ln.strip().endswith('  ' + DEP)
                or re.search(r'\s' + re.escape(DEP) + r'(\s|$)', ln)]
    assert recorded and recorded[-1] == digest, ('the_ledger_check.py differs from its recorded hash', digest)
    spec = importlib.util.spec_from_file_location('lc', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod, digest


LC, LC_DIGEST = _load_dependency()


# ------------------------------------------------------------------------------------------------ lines and chords

def name(line):
    return '-'.join(map(str, line))


def canonical(line):
    """Start at the smallest mark, then take the direction whose second mark is smaller than its last."""
    i = line.index(min(line))
    rot = line[i:] + line[:i]
    if rot[1] > rot[-1]:
        rot = (rot[0],) + tuple(reversed(rot[1:]))
    return tuple(rot)


def all_lines():
    out = []
    for perm in itertools.permutations(OFF[1:]):
        line = (OFF[0],) + perm
        if line[1] < line[-1]:
            out.append(line)
    return out


def chords(line):
    return [(line[i], line[(i + 1) % len(line)]) for i in range(len(line))]


def cross(c1, c2):
    a, b = c1
    c, d = c2
    if {a, b} & {c, d}:
        return False

    def inside(x):
        return 0 < (x - a) % N < (b - a) % N
    return inside(c) != inside(d)


def crossing_count(line_chords):
    every = TRI + list(line_chords)
    return sum(1 for c1, c2 in itertools.combinations(every, 2) if cross(c1, c2))


def own_crossings(line_chords):
    return [(i, j) for i, j in itertools.combinations(range(len(line_chords)), 2)
            if cross(line_chords[i], line_chords[j])]


def closed_lines(line_chords):
    """The number of closed lines that the chords form on the six marks (each mark must carry two chord ends)."""
    parent = {x: x for x in OFF}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    degree = {x: 0 for x in OFF}
    for a, b in line_chords:
        degree[a] += 1
        degree[b] += 1
        parent[find(a)] = find(b)
    assert all(v == 2 for v in degree.values())
    return len({find(x) for x in OFF})


def line_of(line_chords):
    """The closed line through the chords, as a tuple of marks in canonical form."""
    adj = {x: [] for x in OFF}
    for a, b in line_chords:
        adj[a].append(b)
        adj[b].append(a)
    seq, prev, cur = [OFF[0]], None, OFF[0]
    while True:
        nxt = adj[cur][0] if adj[cur][0] != prev else adj[cur][1]
        if nxt == OFF[0]:
            break
        seq.append(nxt)
        prev, cur = cur, nxt
    assert len(seq) == 6
    return canonical(tuple(seq))


# ------------------------------------------------------------------------- the drawing: a second implementation

def curves_union_find(n, chord_list, switch):
    """Closed curves of the circle's n arcs and the chords, from the words of Definition 2.2: at a mark carrying two
    chord ends the order is forward arc, nearer chord, farther chord, backward arc; the open switch joins the forward
    arc with the nearer chord and the farther chord with the backward arc, the closed switch joins the two arcs and the
    two chords, and the crossed switch joins the forward arc with the farther chord and the nearer chord with the
    backward arc. A mark with no chord end joins its two arcs. Every arc and every chord joins its own two ends."""
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def join(p, q):
        parent[find(p)] = find(q)
    for i in range(n):
        join(('arc', i, 'from'), ('arc', i, 'to'))
    ends_at = {x: [] for x in range(n)}
    for j, (a, b) in enumerate(chord_list):
        join(('chord', j, a), ('chord', j, b))
        ends_at[a].append((('chord', j, a), b))
        ends_at[b].append((('chord', j, b), a))
    for x in range(n):
        forward, backward = ('arc', x, 'from'), ('arc', (x - 1) % n, 'to')
        if not ends_at[x]:
            join(forward, backward)
            continue
        (e1, o1), (e2, o2) = sorted(ends_at[x], key=lambda e: (e[1] - x) % n)
        near, far = e1, e2
        if switch == 'open':
            join(forward, near)
            join(far, backward)
        elif switch == 'closed':
            join(forward, backward)
            join(near, far)
        else:
            join(forward, far)
            join(near, backward)
    return len({find(x) for x in list(parent)})


def curves(line_chords, switch='open'):
    every = TRI + list(line_chords)
    first = LC.count_curves_any(N, every, switch)
    second = curves_union_find(N, every, switch)
    assert first == second, (line_chords, switch, first, second)
    return first


def admissible(line_chords):
    """Theorem-u's R on nine marks: one closed line through the six marks, not their polygon, and the drawing of the
    circle, the triangle and the line is one stroke with every switch open."""
    if closed_lines(line_chords) != 1:
        return False
    if name(line_of(line_chords)) == POLYGON:
        return False
    return curves(line_chords) == 1


# ------------------------------------------------------------------------------- where a crossing lies (P5.5)

def gap(x):
    return x // 3


def vertices_alone(c):
    """The vertices that a chord has alone on one of its sides."""
    a, b = c
    side = [v for v in VERTICES if 0 < (v - a) % N < (b - a) % N]
    other = [v for v in VERTICES if v not in side]
    return {s[0] for s in (side, other) if len(s) == 1}


def vertex_after(g):
    return (3 * (g + 1)) % N


def vertex_before(g):
    return 3 * g


def placements(c1, c2):
    """Theorem-u, Result P5.5: a crossing lies at a vertex v when both chords have v alone on one side, and at a gap G
    when both chords have one end in G and one goes toward the vertex after G, the other toward the vertex before it."""
    found = []
    for v in VERTICES:
        if v in vertices_alone(c1) and v in vertices_alone(c2):
            found.append(('vertex', v))
    for g in range(3):
        if any(gap(x) == g for x in c1) and any(gap(x) == g for x in c2):
            toward = [vertices_alone(c) for c in (c1, c2)]
            if ({vertex_after(g)} <= toward[0] and {vertex_before(g)} <= toward[1]) or \
               ({vertex_before(g)} <= toward[0] and {vertex_after(g)} <= toward[1]):
                found.append(('gap', g))
    return found


def loads(line_chords):
    """Crossings of two line chords at the vertices and at the gaps; None if some crossing lies at neither."""
    at_vertex, at_gap = 0, [0, 0, 0]
    for i, j in own_crossings(line_chords):
        where = placements(line_chords[i], line_chords[j])
        if len(where) != 1:
            return None
        kind, which = where[0]
        if kind == 'vertex':
            at_vertex += 1
        else:
            at_gap[which] += 1
    return at_vertex, at_gap


def n_holds(line_chords):
    found = loads(line_chords)
    return found is not None and max(found[1]) <= 1


def uncrossings(line_chords, i, j):
    (a, b), (c, d) = line_chords[i], line_chords[j]
    rest = [ch for k, ch in enumerate(line_chords) if k not in (i, j)]
    return [rest + [(a, c), (b, d)], rest + [(a, d), (b, c)]]


def mirror(line):
    return canonical(tuple((-x) % N for x in line))


ADMISSIBLE = None


def admissible_lines():
    global ADMISSIBLE
    if ADMISSIBLE is None:
        ADMISSIBLE = [line for line in all_lines() if admissible(chords(line))]
    return ADMISSIBLE


# ----------------------------------------------------------------------------------------------------- the tests

def test_of_the_fifty_nine_lines_that_are_not_their_polygon_six_are_one_stroke_with_every_switch_open():
    lines = all_lines()
    assert len(lines) == 60 and len(set(lines)) == 60
    assert [name(l) for l in lines if name(l) == POLYGON] == [POLYGON]
    for line in lines:
        for switch in ('open', 'closed', 'crossed'):
            curves(chords(line), switch)
    ok = [name(l) for l in admissible_lines()]
    assert sorted(ok) == sorted(CLASS_A + CLASS_B)
    assert curves(chords(tuple(int(x) for x in POLYGON.split('-')))) != 1
    return '60 lines, 1 polygon, 6 one-stroke among the other 59; two curve counts agree on 180 drawings'


def test_every_chord_of_the_six_joins_two_gaps_and_each_line_crosses_the_triangle_twelve_times():
    for line in admissible_lines():
        ch = chords(line)
        for c in ch:
            assert gap(c[0]) != gap(c[1])
            sides = [t for t in TRI if cross(c, t)]
            bounding = {t for t in TRI if t[0] in (vertex_before(gap(c[0])), vertex_before(gap(c[1])))
                        and (t[1] - t[0]) % N == 3}
            assert set(sides) == bounding and len(sides) == 2
        assert sum(1 for c in ch for t in TRI if cross(c, t)) == 12
    return 'every chord crosses the two sides bounding its gaps; 12 crossings with the triangle per line'


def test_class_a_has_fifteen_crossings_three_of_its_own_and_class_b_nineteen_seven_of_its_own():
    table = {}
    for line in admissible_lines():
        ch = chords(line)
        table[name(line)] = (crossing_count(ch), len(own_crossings(ch)))
    assert {k: v for k, v in table.items() if k in CLASS_A} == {k: (15, 3) for k in CLASS_A}
    assert {k: v for k, v in table.items() if k in CLASS_B} == {k: (19, 7) for k in CLASS_B}
    return table


def test_each_crossing_of_two_line_chords_lies_at_one_vertex_or_gap_and_n_holds_exactly_on_class_a():
    found = {}
    for line in admissible_lines():
        ch = chords(line)
        for i, j in own_crossings(ch):
            assert len(placements(ch[i], ch[j])) == 1, (name(line), ch[i], ch[j])
        at_vertex, at_gap = loads(ch)
        found[name(line)] = (at_vertex, sorted(at_gap))
    assert all(found[k] == (1, [0, 1, 1]) for k in CLASS_A)
    assert all(found[k] == (1, [1, 1, 4]) for k in CLASS_B)
    with_n = [name(l) for l in all_lines() if admissible(chords(l)) and n_holds(chords(l))]
    assert sorted(with_n) == sorted(CLASS_A)
    clean = [l for l in all_lines() if all(gap(a) != gap(b) for a, b in chords(l))]
    assert len(clean) == 16 and set(admissible_lines()) <= set(clean)
    return found


def test_no_uncrossing_of_any_of_the_six_keeps_one_closed_line_drawn_in_one_stroke():
    tally = {2: 0, 3: 0}
    ours = {}
    for line in admissible_lines():
        ch = chords(line)
        x_line = crossing_count(ch)
        entries = []
        for i, j in own_crossings(ch):
            first, second = uncrossings(ch, i, j)
            lines_formed = sorted([closed_lines(first), closed_lines(second)])
            assert lines_formed == [1, 2]
            one = first if closed_lines(first) == 1 else second
            for u in (first, second):
                assert crossing_count(u) < x_line
                if closed_lines(u) == 1:
                    assert not admissible(u)
            k = curves(one)
            assert k in (2, 3)
            tally[k] += 1
            entries.append(('%d-%d' % ch[i], '%d-%d' % ch[j], name(line_of(one)), crossing_count(one), k))
        ours[name(line)] = sorted(entries)
    assert tally == {2: 27, 3: 3}
    assert ours == {k: sorted(v) for k, v in THEOREM_U_UNCROSSINGS.items()}
    shared = [len({frozenset(c) for c in chords(p)} & {frozenset(c) for c in chords(q)})
              for p, q in itertools.combinations(admissible_lines(), 2)]
    assert max(shared) == 3 and len(shared) == 15
    return {'one-line uncrossings by curves': tally, 'largest number of shared chords': max(shared),
            'agrees with theorem-u entry for entry': True}


def test_the_mirror_keeps_two_of_the_six_and_one_of_class_a():
    six = [name(l) for l in admissible_lines()]
    kept = sorted(n for n in six if name(mirror(tuple(int(x) for x in n.split('-')))) == n)
    assert kept == ['1-4-2-8-5-7', '1-5-2-8-4-7']
    for cls in (CLASS_A, CLASS_B):
        moved = [n for n in cls if n not in kept]
        images = sorted(name(mirror(tuple(int(x) for x in n.split('-')))) for n in moved)
        assert images == sorted(moved) and len(moved) == 2
    assert {frozenset(c) for c in chords((1, 4, 2, 8, 5, 7))} == \
        {frozenset(((-a) % N, (-b) % N)) for a, b in chords((1, 4, 2, 8, 5, 7))}
    return kept


def _phase_section(text, head):
    return text.split(head)[1].split('\n## Addendum')[0]


def test_the_ledger_withdraws_the_wording_of_l28_in_place_and_keeps_its_status_and_the_count():
    text = open(LEDGER, encoding='utf-8').read()
    p7 = _phase_section(text, '## Addendum: the three forks taken')
    row = [ln for ln in p7.split('\n') if ln.startswith('| L28 |')]
    assert len(row) == 1
    cells = [c.strip() for c in row[0].split('|')]
    assert ('every crossing of the line is one that the covering, the single stroke and the single closed line '
            "require (theorem-u's property N).") in cells[2]
    assert '*(Wording withdrawn 24 December, phase 8' in cells[2]
    assert 'every crossing of two line chords lies at a vertex or at a gap, and no gap carries more than one' in cells[2]
    assert cells[5] == 'decided by a principle'
    p8 = _phase_section(text, P8_HEAD)
    assert ('1 primitive, 15 derived, 14 decided by a principle, 1 placed under R2, 0 definition of the object and '
            '0 open') in p8
    assert text.count(WORD_RULE_HEAD) == 1
    word = _phase_section(text, WORD_RULE_HEAD)
    assert 'no uncrossing keeps one closed line with its one vector and one scalar' in word
    assert not re.search(r'^\| L\d+ \|', word, flags=re.M)
    return 'L28: old wording visible, withdrawn in place, status unchanged; count of phase 8 stands'


WITHDRAWN = ['every crossing is required', 'required by the figure', 'required at every place', 'do not require',
             'requires a closed line', 'the selected line', 'mirror selects', 'selects by five principles',
             'before the closure', 'needs no named start', 'is forced by the closure', 'must invert',
             'before the scalar is drawn', 'before any line is drawn', 'contains the counts',
             'before they are counted', "before they're counted"]


def test_the_summit_text_states_the_crossings_as_our_description_with_no_withdrawn_phrase():
    text = open(SUMMIT, encoding='utf-8').read()
    body = text.split('-->', 1)[1]
    lower = body.lower()
    present = [w for w in WITHDRAWN if w in lower]
    assert present == [], present
    assert ('every crossing of two of their chords lies at a vertex of the triangle or at a gap, and no gap carries '
            'more than one') in body
    assert 'So no uncrossing keeps one closed line with its one vector and one scalar.' in body
    assert 'until the line closes' in lower and 'the counts are produced by the closure' in lower
    assert 'no ratio' in lower
    assert not any(mark in text for mark in '◆◇○✗')
    row = [ln for ln in body.split('\n') if ln.startswith('| L28 |')]
    assert len(row) == 1 and 'at a vertex or at a gap' in row[0]
    return 'N and the no-uncrossing property stated; no withdrawn phrase in the body'


TESTS = [
    test_of_the_fifty_nine_lines_that_are_not_their_polygon_six_are_one_stroke_with_every_switch_open,
    test_every_chord_of_the_six_joins_two_gaps_and_each_line_crosses_the_triangle_twelve_times,
    test_class_a_has_fifteen_crossings_three_of_its_own_and_class_b_nineteen_seven_of_its_own,
    test_each_crossing_of_two_line_chords_lies_at_one_vertex_or_gap_and_n_holds_exactly_on_class_a,
    test_no_uncrossing_of_any_of_the_six_keeps_one_closed_line_drawn_in_one_stroke,
    test_the_mirror_keeps_two_of_the_six_and_one_of_class_a,
    test_the_ledger_withdraws_the_wording_of_l28_in_place_and_keeps_its_status_and_the_count,
    test_the_summit_text_states_the_crossings_as_our_description_with_no_withdrawn_phrase,
]

if __name__ == '__main__':
    t0 = time.time()
    print('the_ledger_check.py sha256 %s (equal to its recorded hash)' % LC_DIGEST)
    passed = 0
    for test in TESTS:
        try:
            result = test()
            passed += 1
            print('PASS %s: %s' % (test.__name__, result))
        except AssertionError as exc:
            print('FAIL %s: %r' % (test.__name__, exc))
    print('%d of %d passed in %.1f s' % (passed, len(TESTS), time.time() - t0))
    sys.exit(0 if passed == len(TESTS) else 1)
