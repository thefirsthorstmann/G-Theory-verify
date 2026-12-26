"""section_2_9_v_is_needed_the_drawings_on_twenty_five_marks_on_their_passed_marks.py -- 24 December 2026.

A mark that neither part passes carries no switch (lines 325 to 326 of `curves` in section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py: its two arcs join), and
crossings of chords depend only on the order of their ends around the circle, so a drawing keeps its curves and its
crossings when such marks are removed. The 25-mark counts are read this way:
  - the eight drawings with 11 crossings on 25-10-5-20-15 are one drawing on nine passed marks, V V S V S S V S V in
    the order of the circle, the vector through places 0, 3, 1, 8, 6 and the scalar through 2, 4, 7, 5, in one stroke
    with every switch open and 11 crossings on the nine-mark circle; the forty under the five turns are the same;
  - with the pentagon, each orbit of ten fills two marks of every gap, so the 285 drawings with 25 crossings on an
    orbit are drawings on fifteen passed marks, 31 of them up to the ten maps, and the other orbit gives the same.
This program checks both on that battery's counter (read only):
  1. the eight reduce to one chord set on nine marks, with the stated places, one stroke, 11 crossings, kept by the
     mirror through the start; each of the forty, turned, reduces to it up to the maps of the nine-mark circle;
  2. on the fifteen-mark circle with the pentagon at 0, 3, 6, 9, 12 and the scalar through the other ten places, all
     181,439 closed lines other than the polygon, the nine settings of U': no drawing in one stroke has fewer than 25
     crossings; 285 have 25, all with every switch open; 31 classes under the ten maps; 5 kept by the mirror through 0.
Usage: python3 -B this.py
"""
import importlib.util, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
BAT = os.path.join(HERE, "section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py")
spec = importlib.util.spec_from_file_location("foundations_battery", BAT)
fb = importlib.util.module_from_spec(spec)
sys.path.insert(0, os.path.dirname(BAT))
spec.loader.exec_module(fb)
t0 = time.time()
key = lambda chords: frozenset(frozenset(c) for c in chords)


def reduce(n, chords):
    passed = sorted({x for c in chords for x in c})
    place = {x: i for i, x in enumerate(passed)}
    return len(passed), [(place[a], place[b]) for a, b in chords], passed


# 1. the eight drawings with 11 crossings on 25-10-5-20-15
N, VEC = 25, (0, 10, 5, 20, 15)
SCALARS = [(a, b, N - a, N - b) for a in (6, 7, 8, 9) for b in (11, 12)]
reduced = set()
for sc in SCALARS:
    ch = fb.line_chords(VEC) + fb.line_chords(sc)
    assert fb.crossing_number(N, ch) == 11
    sw = {x: "open" for x in set(VEC) | set(sc)}
    assert fb.curves(N, ch, sw) == 1
    n9, rch, passed = reduce(N, ch)
    assert n9 == 9
    pattern = " ".join("V" if x in VEC else "S" for x in passed)
    assert pattern == "V V S V S S V S V", pattern
    reduced.add(key(rch))
assert len(reduced) == 1
R = next(iter(reduced))
place = {x: i for i, x in enumerate(sorted(set(VEC) | {6, 11, 14, 19}))}
rvec = tuple(place[x] for x in VEC)
rsc = tuple(place[x] for x in (6, 11, 19, 14))
assert rvec == (0, 3, 1, 8, 6) and rsc == (2, 4, 7, 5), (rvec, rsc)
rch = fb.line_chords(rvec) + fb.line_chords(rsc)
assert key(rch) == R
print("the eight reduce to one drawing on nine passed marks, V V S V S S V S V; vector places %s, scalar places %s"
      % ("-".join(map(str, rvec)), "-".join(map(str, rsc))))
print("on the nine-mark circle: %d curve(s) with every switch open, %d crossings"
      % (fb.curves(9, rch, "open"), fb.crossing_number(9, rch)))
assert fb.curves(9, rch, "open") == 1 and fb.crossing_number(9, rch) == 11
mirror9 = key([((-a) % 9, (-b) % 9) for a, b in rch])
print("kept by the mirror through the start of the nine-mark circle:", mirror9 == R)
assert mirror9 == R
maps9 = [lambda x, k=k: (x + k) % 9 for k in range(9)] + [lambda x, k=k: (k - x) % 9 for k in range(9)]
images9 = {key([(f(a), f(b)) for a, b in rch]) for f in maps9}
for k in range(5):
    for sc in SCALARS:
        ch = [((a + 5 * k) % N, (b + 5 * k) % N) for a, b in fb.line_chords(VEC) + fb.line_chords(sc)]
        assert key(reduce(N, ch)[1]) in images9
print("each of the forty drawings under the five turns reduces to it up to the maps of the nine-mark circle: checked")

# 2. the pentagon on the fifteen-mark circle of its passed marks
M, PENT15 = 15, [(0, 3), (3, 6), (6, 9), (9, 12), (12, 0)]
VMARKS, SMARKS = (0, 3, 6, 9, 12), tuple(x for x in range(15) if x % 3)
found = {}
n_lines = 0
for line in fb.closed_lines(SMARKS):
    if line == SMARKS:
        continue
    n_lines += 1
    ch = PENT15 + fb.line_chords(line)
    x = fb.crossing_number(M, ch)
    if x > 25:
        continue
    for tv in fb.TYPES:
        for ts in fb.TYPES:
            total = x + (5 if tv == "crossed" else 0) + (10 if ts == "crossed" else 0)
            if total > 25:
                continue
            sw = {v: tv for v in VMARKS}
            sw.update({v: ts for v in SMARKS})
            if fb.curves(M, ch, sw) == 1:
                found.setdefault(total, []).append((line, tv, ts))
print("fifteen-mark circle, pentagon at 0-3-6-9-12: %d lines; drawings in one stroke with at most 25 crossings: %s"
      % (n_lines, [(t, len(v)) for t, v in sorted(found.items())]))
best = found.get(25, [])
print("   settings at 25:", sorted({(d[1], d[2]) for d in best}))
maps15 = [lambda x, k=k: (x + 3 * k) % 15 for k in range(5)] + [lambda x, k=k: (3 * k - x) % 15 for k in range(5)]
keys = {key(fb.line_chords(d[0])) for d in best}
classes = set()
for kk in keys:
    classes.add(min(tuple(sorted(tuple(sorted((f(a), f(b)))) for a, b in kk)) for f in maps15))
kept = sum(1 for kk in keys if key([((-a) % 15, (-b) % 15) for a, b in kk]) == kk)
print("   classes under the ten maps: %d; kept by the mirror through 0: %d" % (len(classes), kept))
assert sorted(found) == [25] and len(best) == 285 and len(classes) == 31 and kept == 5
print("all checks passed; runtime %.0f s" % (time.time() - t0))
