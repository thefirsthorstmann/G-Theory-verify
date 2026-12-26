"""section_14_4_the_turns_alone_and_the_lines_that_all_six_maps_keep.py -- 24 December 2026.

A second engine for the paragraph of Section 14.4 that no choice, read with the maps of the circle that keep the
vector, gives premises C and U' of Theorem 2.27. It imports the battery
section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py (read only; its tests run
only under __main__) for its curve count and crossing count, and checks:
  - the three turns alone have the orbits 3-6-9, 1-4-7, 2-5-8, and the sets of the six marks they keep are the empty
    set, 1-4-7, 2-5-8 and all six, so a scalar through 1-4-7 alone is admitted (C does not follow) and the two triples
    may carry different switches (U' does not follow);
  - with one switch on each orbit of the turns and scalars through those sets, the drawings in one stroke and their
    fewest crossings (518, and 6);
  - the lines through the six marks kept by all six maps (Section 14.4: the hexagon, 1-2-7-8-4-5, 1-5-7-2-4-8) and their
    27 drawings under U' (Section 14.4: none in one stroke; 2 to 7 curves).
Marks are 0..8 with 0 the mark 9, as in the battery.
"""
import importlib.util, itertools, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
BAT = os.path.join(HERE, "section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py")
spec = importlib.util.spec_from_file_location("foundations_battery", BAT)
fb = importlib.util.module_from_spec(spec)
sys.path.insert(0, os.path.dirname(BAT))
spec.loader.exec_module(fb)

TURNS = [lambda x, a=a: (x + a) % 9 for a in (0, 3, 6)]
MIRRORS = [lambda x, a=a: (a - x) % 9 for a in (0, 3, 6)]
SIX = TURNS + MIRRORS
HEX = fb.HEX


def orbits(maps):
    out, seen = [], set()
    for x in range(9):
        if x not in seen:
            o = tuple(sorted({f(x) for f in maps})); seen |= set(o); out.append(o)
    return out


turn_orbits = orbits(TURNS)
print("orbits of the three turns:", turn_orbits)
assert turn_orbits == [(0, 3, 6), (1, 4, 7), (2, 5, 8)]
kept_sets = [S for k in range(7) for S in itertools.combinations(HEX, k) if all({f(x) for x in S} == set(S) for f in TURNS)]
print("sets of the six marks kept by the turns:", kept_sets)
assert kept_sets == [(), (1, 4, 7), (2, 5, 8), HEX]

# one switch on each orbit of the turns; scalars through 1-4-7, 2-5-8 or all six
classes = ((0, 3, 6), (1, 4, 7), (2, 5, 8))
records = []
for marks in ((1, 4, 7), (2, 5, 8), HEX):
    for line in fb.closed_lines(marks):
        ch = fb.TRI9 + fb.line_chords(line)
        for types in itertools.product(fb.TYPES, repeat=3):
            sw = fb.by_classes(classes, types)
            if fb.curves(9, ch, sw) == 1:
                records.append((fb.with_crossed(ch, sw), len(marks), line, types))
records.sort()
six = [r for r in records if r[1] == 6]
print("turns alone: drawings in one stroke %d; fewest crossings %d, on %s"
      % (len(records), records[0][0], sorted({(r[2], r[3]) for r in records if r[0] == records[0][0]})))
print("turns alone, scalar through six marks: fewest %d; counts %s" % (six[0][0], sorted({r[0] for r in six})))

# the lines through the six marks that all six maps keep, and their drawings under U'
def chords_of(line):
    return frozenset(frozenset(c) for c in fb.line_chords(line))

sym = [line for line in fb.closed_lines(HEX) if all(chords_of(tuple(f(x) for x in line)) == chords_of(line) for f in SIX)]
print("lines through the six marks kept by all six maps:", ["-".join(str(x) for x in l) for l in sym])
counts = []
for line in sym:
    ch = fb.TRI9 + fb.line_chords(line)
    for tv in fb.TYPES:
        for ts in fb.TYPES:
            counts.append(fb.curves(9, ch, fb.by_classes((fb.VECTOR9, HEX), (tv, ts))))
print("their drawings under U': %d; curves %s; in one stroke: %d" % (len(counts), sorted(set(counts)), counts.count(1)))
assert len(sym) == 3 and len(counts) == 27 and counts.count(1) == 0
print("all checks passed")

# This program counts 530 settings drawn in one stroke, where 518 distinct drawings are stated. The switch on a
# triple the scalar does not pass changes no curve, so identifying those settings gives the count of distinct drawings.
distinct = {(r[2], tuple(t for c, t in zip(classes, r[3]) if set(c) <= set(r[2]) or c == (0, 3, 6))) for r in records}
print("turns alone: distinct drawings in one stroke, the switch on an unpassed triple identified: %d" % len(distinct))
assert len(distinct) == 518
print("all checks passed, the count of distinct drawings included")
