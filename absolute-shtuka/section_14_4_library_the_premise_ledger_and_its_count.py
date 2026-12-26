#!/usr/bin/env python3
"""The premise ledger's own checks: the scalar clause is needed, the passage's polygon may stand for the circle, and
the ledger's count is the count of its table (foundations, phase 4, 24 December 2026).

The requirement of 24 December: the figure is drawn by a single line that closes.

Builds on: PREMISE-LEDGER-FROM-THE-CLOSURE-TO-THE-LINE.md (in data/section_14_4_the_notes_that_the_twelfth_test_reads/),
whose table this program reads; the
helpers of t_c_and_the_requirements_check.py, imported by path and not changed; Definition 2.2 of version 7
(read in a stripped copy of the paper). The drawings below were first enumerated by an exploratory script whose
output was read before this program was written.

Pinned, all exact:
- With the triangle 3-6-9 and any closed lines through disjoint sets of the six other marks, covering them or not,
  there are 208 drawings, 70 of which cover every mark. A mark on no chord is passed along the circle. With one
  switch type at every mark that carries chords, one stroke and the fewest crossings (a crossed switch counting
  one): open switches give 48 one-stroke drawings, the fewest 6; closed switches give none; crossed switches give
  113, and the fewest, 3, belong to the circle with the triangle alone. So without the covering clause (ledger
  row L19) the selection is the triangle alone. With it, among the 70: open switches give 10 one-stroke drawings,
  and the fewest crossings, 15, belong exactly to class A, the line 1-4-2-8-5-7 and its two rotations by a third;
  closed switches give none; crossed switches give 34, the fewest 17 (8 chord crossings and 9 crossed switches).
- A chord between neighbouring marks crosses no chord (every circle to 30 marks), and at every mark the chord to
  the next mark comes first going forward and the chord to the previous mark last. The passage's polygon
  therefore keeps the order of the four ends at every mark.
- The ledger's table has 26 rows: 1 primitive, 11 derived, 11 decided by a principle, 1 placed under R2 and 2
  premises (L12 and L19), and the lists in its section on the count are exactly these.
  (The first run failed this test: it read past the first sentence of the line "Decided by a principle" and took
  the rows named in that line's remark. The counts matched; the test now reads the first sentence only. After the
  second run the rows were reordered so that no derived row cites a row that depends on it; the vector's premise,
  L11 at the second run, is now L12. The fourth version adds the selection among the 70 to the first test. The
  fifth version, at phase 5, reads only the ledger as handed on at phase 4, the note up to its first addendum; the
  ledger at phase 5 is pinned in the_definition_check.py.)

READING, open (may or may not be physics in terms of our current understanding): the two premises left are the two
clauses of requirement (3) that define the object; the readings stay the author's, open.
"""
import importlib.util
import itertools
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('tcr', os.path.join(HERE, 'section_14_4_library_the_closure_and_the_requirements_of_the_logical_definition.py'))
TCR = importlib.util.module_from_spec(spec)
spec.loader.exec_module(TCR)

LEDGER = os.path.join(HERE, 'data', 'section_14_4_the_notes_that_the_twelfth_test_reads', 'PREMISE-LEDGER-FROM-THE-CLOSURE-TO-THE-LINE.md')
N = 9
TRI = [(0, 3), (3, 6), (6, 0)]
OFF = [1, 2, 4, 5, 7, 8]


def count_curves_any(n, chord_list, switch):
    """Closed curves of the circle's n arcs and the chords, with one switch type at every mark that carries two chord
    ends (Definition 2.2's order: forward arc, nearer chord, farther chord, backward arc) and the arcs passing
    straight through every mark that carries none."""
    at = {x: [] for x in range(n)}
    for j, (a, b) in enumerate(chord_list):
        at[a].append((('c', j, 0), b))
        at[b].append((('c', j, 1), a))
    partner = {}

    def link(p, q):
        partner[p] = q
        partner[q] = p
    for x in range(n):
        fwd, bwd = ('a', x, 0), ('a', (x - 1) % n, 1)
        if not at[x]:
            link(fwd, bwd)
            continue
        assert len(at[x]) == 2, (x, at[x])
        (h1, f1), (h2, f2) = at[x]
        if (f1 - x) % n > (f2 - x) % n:
            (h1, f1), (h2, f2) = (h2, f2), (h1, f1)
        near, far = h1, h2
        if switch == 'open':
            link(fwd, near)
            link(far, bwd)
        elif switch == 'closed':
            link(fwd, bwd)
            link(near, far)
        else:
            link(fwd, far)
            link(near, bwd)

    def other(h):
        return (h[0], h[1], 1 - h[2])
    seen, curves = set(), 0
    for h in partner:
        if h in seen:
            continue
        curves += 1
        cur = h
        while cur not in seen:
            seen.add(cur)
            o = other(cur)
            seen.add(o)
            cur = partner[o]
    return curves


def sets_of_lines(marks):
    """Every set of closed lines through disjoint sets of the marks, each of three marks or more, covering the marks
    or not, once each."""
    marks = sorted(marks)
    out, seen = [], set()

    def rec(remaining, current):
        key = frozenset(frozenset(TCR.chords_of(l)) for l in current)
        if key not in seen:
            seen.add(key)
            out.append(list(current))
        for i, first in enumerate(remaining):
            rest_after = remaining[i + 1:]
            for size in range(2, len(rest_after) + 1):
                for comb in itertools.combinations(rest_after, size):
                    S = (first,) + comb
                    left = [m for m in rest_after if m not in comb]
                    for line in TCR.closed_lines(S):
                        rec(left, current + [line])
    rec(marks, [])
    return out


def test_without_the_scalar_clause_the_selection_is_the_triangle_alone():
    drawings = sets_of_lines(OFF)
    covering = [d for d in drawings if sum(len(l) for l in d) == 6]
    assert len(drawings) == 208 and len(covering) == 70
    found = {}
    for switch in ('open', 'closed', 'crossed'):
        one = []
        for lines in drawings:
            ch = TRI + [(l[i], l[(i + 1) % len(l)]) for l in lines for i in range(len(l))]
            if count_curves_any(N, ch, switch) == 1:
                switches = 3 + sum(len(l) for l in lines)
                x = TCR.chord_crossings({frozenset(e) for e in ch}) + (switches if switch == 'crossed' else 0)
                one.append((x, lines))
        found[switch] = sorted(one, key=lambda t: t[0])
    assert len(found['open']) == 48 and found['open'][0][0] == 6
    assert found['closed'] == []
    assert len(found['crossed']) == 113 and found['crossed'][0] == (3, []) and found['crossed'][1][0] == 10
    line = (1, 4, 2, 8, 5, 7)
    class_a = {frozenset(frozenset(c) for c in TCR.chords_of(tuple((x + s) % N for x in line))) for s in (0, 3, 6)}
    assert len(class_a) == 3
    full = {sw: [(x, l) for x, l in found[sw] if sum(len(m) for m in l) == 6] for sw in found}
    assert len(full['open']) == 10 and full['open'][0][0] == 15 and full['open'][3][0] > 15
    best = {frozenset(frozenset(c) for c in TCR.chords_of(l[0])) for x, l in full['open'] if x == 15 and len(l) == 1}
    assert best == class_a and len([1 for x, _ in full['open'] if x == 15]) == 3
    assert full['closed'] == []
    assert len(full['crossed']) == 34 and full['crossed'][0][0] == 17
    return len(found['open']), len(found['crossed']), found['crossed'][0], (len(full['open']), 15, len(full['crossed']), 17)


def test_the_passages_polygon_keeps_the_order_of_the_four_ends_and_crosses_no_chord():
    for n in range(4, 31):
        chords = [frozenset((a, b)) for a in range(n) for b in range(a + 1, n)]
        for x in range(n):
            side = frozenset((x, (x + 1) % n))
            assert not any(TCR.cross(side, c) for c in chords)
            dist = {y: (y - x) % n for y in range(n) if y != x}
            assert min(dist, key=dist.get) == (x + 1) % n and max(dist, key=dist.get) == (x - 1) % n
    return True


def phase_4_text():
    """The ledger as handed on at phase 4: the note up to its first addendum."""
    return open(LEDGER, encoding='utf-8').read().split('\n## Addendum')[0]


def ledger_rows():
    rows = []
    for line in phase_4_text().split('\n'):
        m = re.match(r'^\| (L\d+) \|', line)
        if m:
            cells = [c.strip() for c in line.strip().strip('|').split('|')]
            rows.append((cells[0], cells[4]))
    return rows


def test_the_ledgers_count_is_the_count_of_its_table():
    rows = ledger_rows()
    assert [r for r, _ in rows] == [f'L{i}' for i in range(1, 27)]
    by_status = {}
    for r, s in rows:
        by_status.setdefault(s, []).append(r)
    assert sorted(by_status) == ['decided by a principle', 'derived', 'placed under R2', 'premise', 'primitive']
    counts = {s: len(v) for s, v in by_status.items()}
    assert counts == {'primitive': 1, 'derived': 11, 'decided by a principle': 11, 'placed under R2': 1, 'premise': 2}
    assert by_status['premise'] == ['L12', 'L19']
    text = phase_4_text()
    section = text.split('## The count')[1].split('## ')[0]
    stated = {}
    for label, key in (('Primitive', 'primitive'), ('Derived', 'derived'),
                       ('Decided by a principle of CC\'s', 'decided by a principle'),
                       ('Placed under R2', 'placed under R2'), ('Premises that no principle decides', 'premise')):
        m = re.search(r'\*\*' + re.escape(label) + r': (\d+)\.\*\*([^\n]*)', section)
        assert m, label
        first_sentence = m.group(2).split('. ')[0]
        listed = re.findall(r'L\d+', first_sentence)
        stated[key] = (int(m.group(1)), listed)
    for key, (n, listed) in stated.items():
        assert n == counts[key], (key, n)
        assert sorted(listed, key=lambda r: int(r[1:])) == by_status[key], (key, listed)
    return counts


TESTS = [
    test_without_the_scalar_clause_the_selection_is_the_triangle_alone,
    test_the_passages_polygon_keeps_the_order_of_the_four_ends_and_crosses_no_chord,
    test_the_ledgers_count_is_the_count_of_its_table,
]


if __name__ == '__main__':
    t0 = time.time()
    failures = 0
    for t in TESTS:
        t1 = time.time()
        try:
            r = t()
            print(f"PASS {t.__name__} ({time.time() - t1:.1f} s): {r}")
        except AssertionError as e:
            failures += 1
            print(f"FAIL {t.__name__}: {e!r}")
    print(f"{len(TESTS) - failures} of {len(TESTS)} passed in {time.time() - t0:.1f} s; FAILURES: {failures}")
    sys.exit(1 if failures else 0)
