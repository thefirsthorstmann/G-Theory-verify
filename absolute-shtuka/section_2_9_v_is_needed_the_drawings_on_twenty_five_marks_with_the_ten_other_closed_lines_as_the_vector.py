"""section_2_9_v_is_needed_the_drawings_on_twenty_five_marks_with_the_ten_other_closed_lines_as_the_vector.py -- 24 December 2026.

This program checks the cases on 25 marks in which the vector is one of the ten closed lines through the five
marks other than the pentagon and the pentagram (Section 2.9, the paragraph on the bound on 25 marks), on the curve
counter and crossing count of the battery section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py (read only):
  - the ten closed lines through the five marks 25-5-10-15-20 other than the pentagon and the pentagram fall into two
    orbits of five under the turns; one representative of each, 25-10-5-20-15 and 25-5-15-10-20, is kept by the mirror
    through 25 (x -> -x), so C asks that the scalar's marks be a union of the ten pairs {a, 25 - a};
  - for the scalar through four, six and eight marks (45, 120 and 210 sets), every closed line other than the polygon,
    under all nine settings of U', the drawings in one stroke with at most 11 crossings (of chords, the vector's own
    included, and one at each crossed switch), and the fewest;
  - the pentagram's lines with exactly five chords between gaps, each gap passed along the path that avoids neighbours
    (768 sequences, 384 lines): their crossings of chords (that note: 40 to 60).
Usage: python3 -B this.py
"""
import importlib.util, itertools, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
BAT = os.path.join(HERE, "section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py")
spec = importlib.util.spec_from_file_location("foundations_battery", BAT)
fb = importlib.util.module_from_spec(spec)
sys.path.insert(0, os.path.dirname(BAT))
spec.loader.exec_module(fb)

N, FIVE, THRESHOLD = 25, (0, 5, 10, 15, 20), 11
t0 = time.time()
lines5 = [l for l in fb.closed_lines(FIVE)]
assert len(lines5) == 12
key = lambda l: frozenset(frozenset(c) for c in fb.line_chords(l))
turn = lambda l, k: tuple((x + 5 * k) % N for x in l)
mirror = lambda l: tuple((-x) % N for x in l)
pent, gram = key((0, 5, 10, 15, 20)), key((0, 10, 20, 5, 15))
others = [l for l in lines5 if key(l) not in (pent, gram)]
orbits = []
for l in others:
    if not any(key(l) in o for o in orbits):
        orbits.append({key(turn(l, k)) for k in range(5)})
print("closed lines through the five marks: 12; other than the pentagon and the pentagram: %d, in %d orbits of sizes %s under the turns"
      % (len(others), len(orbits), sorted(len(o) for o in orbits)))
REPS = {"25-10-5-20-15": (0, 10, 5, 20, 15), "25-5-15-10-20": (0, 5, 15, 10, 20)}
for name, l in REPS.items():
    assert key(mirror(l)) == key(l), name
    kept_by_a_turn = [k for k in range(1, 5) if key(turn(l, k)) == key(l)]
    assert not kept_by_a_turn
    print("%s: kept by the mirror through 25 and by no turn; its own crossings %d" % (name, fb.crossing_number(N, fb.line_chords(l))))
PAIRS = [(a, N - a) for a in (1, 2, 3, 4, 6, 7, 8, 9, 11, 12)]
for name, l in REPS.items():
    vec = fb.line_chords(l)
    for m in (4, 6, 8):
        n_sets = n_lines = 0
        found = {}
        for pairs in itertools.combinations(PAIRS, m // 2):
            n_sets += 1
            marks = tuple(sorted(x for p in pairs for x in p))
            for line in fb.closed_lines(marks):
                if line == marks:
                    continue
                n_lines += 1
                ch = vec + fb.line_chords(line)
                x = fb.crossing_number(N, ch)
                for tv in fb.TYPES:
                    for ts in fb.TYPES:
                        total = x + (5 if tv == "crossed" else 0) + (m if ts == "crossed" else 0)
                        if total > THRESHOLD:
                            continue
                        sw = {v: tv for v in FIVE}
                        sw.update({v: ts for v in marks})
                        if fb.curves(N, ch, sw) == 1:
                            found.setdefault(total, []).append((line, tv, ts))
        lows = sorted(found)
        print("%s, scalar through %d marks: %d sets, %d lines; drawings in one stroke with at most %d crossings: %s"
              % (name, m, n_sets, n_lines, THRESHOLD, [(t, len(found[t])) for t in lows] or "none"))
        if lows:
            best = found[lows[0]]
            print("   at %d: settings %s; scalars %s" % (lows[0], sorted({(d[1], d[2]) for d in best}),
                  sorted("-".join(str(x or 25) for x in d[0]) for d in best)))
            p6 = sum(1 for d in best if key(mirror(d[0])) == key(d[0]))
            print("   kept by the mirror through 25: %d of %d" % (p6, len(best)))
# the pentagram with five chords between gaps
GRAM = fb.line_chords((0, 10, 20, 5, 15))
paths = [p for p in itertools.permutations((1, 2, 3, 4)) if all(abs(p[i] - p[i + 1]) != 1 for i in range(3))]
counts, distinct = [], set()
for order in itertools.permutations(range(1, 5)):
    for dirs in itertools.product((0, 1), repeat=5):
        line = tuple(5 * k + x for k, d in zip((0,) + order, dirs) for x in paths[d])
        counts.append(fb.crossing_number(N, GRAM + fb.line_chords(line)))
        distinct.add(key(line))
print("pentagram, five chords between gaps: %d sequences, %d lines; crossings of chords from %d to %d"
      % (len(counts), len(distinct), min(counts), max(counts)))
# a chord between two gaps crosses two or four sides of the pentagram, a chord within a gap none
twenty = [x for x in range(N) if x % 5]
sides = {}
for a, b in itertools.combinations(twenty, 2):
    c = sum(fb.crosses(N, (a, b), s) for s in GRAM)
    sides.setdefault("within a gap" if a // 5 == b // 5 else "between gaps", set()).add(c)
print("pentagram sides crossed by the 190 chords of the twenty marks:", {k: sorted(v) for k, v in sides.items()})
print("runtime %.0f s" % (time.time() - t0))
