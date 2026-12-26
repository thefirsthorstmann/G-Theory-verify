"""section_2_9_v_is_needed_the_bound_for_the_scalar_through_the_twenty_marks_off_the_pentagon.py -- 24 December 2026.

A computational check of one step of a hand bound (at least 26 crossings for a scalar through all
twenty marks off the pentagon on 25 marks), read by hand independently: with the scalar's switch open, no chord joins
neighbours, so a line with exactly five chords between gaps traverses each gap's four marks as the path 3-1-4-2 or its
reverse (the only paths through four consecutive marks that avoid neighbours), and every such line has at least 35
crossings of chords. Also checked: a chord between neighbouring marks with open switches closes with its arc by itself.
Uses the crossing count and curve counter of section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py (read only).
"""
import importlib.util, itertools, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
BAT = os.path.join(HERE, "section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py")
spec = importlib.util.spec_from_file_location("foundations_battery", BAT); fb = importlib.util.module_from_spec(spec)
sys.path.insert(0, os.path.dirname(BAT)); spec.loader.exec_module(fb)
N, PENT = 25, [(0, 5), (5, 10), (10, 15), (15, 20), (20, 0)]
# the paths through four consecutive marks a+1..a+4 that avoid neighbours
paths = [p for p in itertools.permutations((1, 2, 3, 4)) if all(abs(p[i] - p[i + 1]) != 1 for i in range(3))]
print("paths through four consecutive marks avoiding neighbours:", paths)
assert sorted(paths) == [(2, 4, 1, 3), (3, 1, 4, 2)]
counts = []
for order in itertools.permutations(range(1, 5)):
    for dirs in itertools.product((0, 1), repeat=5):
        line = []
        for k, d in zip((0,) + order, dirs):
            block = [5 * k + x for x in paths[d]]
            line += block
        counts.append(fb.crossing_number(N, PENT + fb.line_chords(tuple(line))))
print("lines with exactly five chords between gaps: %d sequences; crossings of chords from %d to %d" % (len(counts), min(counts), max(counts)))
assert len(counts) == 768 and min(counts) >= 35
# a neighbour chord with open switches closes by itself with its arc
line = (1, 2) + tuple(x for x in range(3, 25) if x % 5)
sw = {m: "open" for m in range(N)}
print("a line through the twenty marks with the neighbour chord 1-2, every switch open: %d curves" % fb.curves(N, PENT + fb.line_chords(line), sw))
assert fb.curves(N, PENT + fb.line_chords(line), sw) >= 2
# a closed switch closes the vector's line, or the scalar's, by itself
for tv, ts in (("closed", "open"), ("open", "closed"), ("closed", "closed")):
    sw = {m: tv for m in (0, 5, 10, 15, 20)}; sw.update({m: ts for m in range(N) if m % 5})
    c = fb.curves(N, PENT + fb.line_chords(line), sw)
    assert c >= 2
print("closed switches on the vector, on the scalar, or both: never one stroke on this line (checked)")
print("all checks passed")
# the 768 sequences fix the start in gap 0 and run both ways round, so each closed line is counted twice
distinct = set()
for order in itertools.permutations(range(1, 5)):
    for dirs in itertools.product((0, 1), repeat=5):
        line = [5 * k + x for k, d in zip((0,) + order, dirs) for x in paths[d]]
        distinct.add(frozenset(frozenset(c) for c in fb.line_chords(tuple(line))))
print("distinct closed lines among the 768 sequences: %d" % len(distinct))
assert len(distinct) == 384
