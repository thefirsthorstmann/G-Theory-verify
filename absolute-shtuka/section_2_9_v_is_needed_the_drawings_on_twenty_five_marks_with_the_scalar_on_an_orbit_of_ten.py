"""section_2_9_v_is_needed_the_drawings_on_twenty_five_marks_with_the_scalar_on_an_orbit_of_ten.py -- 24 December 2026.

This program checks the paragraph of Section 2.9 on the bound on 25 marks. On 25 marks with the pentagon
25-5-10-15-20 (or the pentagram on the same marks) as the vector, premise C admits three sets of marks for the scalar:
all twenty marks off the pentagon, and the two orbits of ten under the ten maps that keep it, the marks that are 1 or 4
modulo 5 and those that are 2 or 3. It uses the curve counter and crossing count of the battery
section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py, imported read only,
and counts every closed line through the ten marks other than their polygon (181,439) under
all nine settings of U' (open, closed or crossed for the vector's switch and for the scalar's). A mark the scalar does
not pass has its two arcs joined. Crossings are those of chords (with the vector's sides, among the scalar's chords,
and among the vector's) and one at each mark with a crossed switch. It reports the drawings in one stroke, the fewest
crossings, the drawings there, their classes under the ten maps, and the drawings the mirror through the start keeps
(P6). For the second orbit it reports the fewest crossings and the drawings there.
Usage: python3 -B this.py [limit]   (limit: only the first `limit` lines, for timing)
"""
import importlib.util, itertools, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
BAT = os.path.join(HERE, "section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py")
spec = importlib.util.spec_from_file_location("foundations_battery", BAT)
fb = importlib.util.module_from_spec(spec)
sys.path.insert(0, os.path.dirname(BAT))
spec.loader.exec_module(fb)

N = 25
LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else None
PENT = (0, 5, 10, 15, 20)
VECTORS = {"pentagon": [(0, 5), (5, 10), (10, 15), (15, 20), (20, 0)],
           "pentagram": [(0, 10), (10, 20), (20, 5), (5, 15), (15, 0)]}
ORBIT_A = tuple(x for x in range(N) if x % 5 in (1, 4))
ORBIT_B = tuple(x for x in range(N) if x % 5 in (2, 3))
MAPS = [lambda x, k=k: (x + 5 * k) % N for k in range(5)] + [lambda x, k=k: (5 * k - x) % N for k in range(5)]
MIRROR = MAPS[5]  # x -> -x, the mirror through the start


def lines_of(orbit):
    polygon = tuple(orbit)
    for i, line in enumerate(fb.closed_lines(orbit)):
        if LIMIT is not None and i >= LIMIT:
            return
        if line == polygon:
            continue
        yield line


def count(vector, orbit, prune=None):
    vec = VECTORS[vector]
    total_lines, one_stroke, by_total = 0, {"no closed": 0, "a closed": 0}, {}
    for line in lines_of(orbit):
        total_lines += 1
        lc = fb.line_chords(line)
        ch = vec + lc
        x = fb.crossing_number(N, ch)
        for tv in fb.TYPES:
            for ts in fb.TYPES:
                total = x + (5 if tv == "crossed" else 0) + (10 if ts == "crossed" else 0)
                if prune is not None and total > prune:
                    continue
                sw = {m: tv for m in PENT}
                sw.update({m: ts for m in orbit})
                if fb.curves(N, ch, sw) == 1:
                    one_stroke["a closed" if "closed" in (tv, ts) else "no closed"] += 1
                    by_total.setdefault(total, []).append((line, tv, ts))
    return total_lines, one_stroke, by_total


def classes(drawings):
    seen, out = set(), []
    key = lambda d: (frozenset(frozenset(c) for c in fb.line_chords(d[0])), d[1], d[2])
    for d in drawings:
        k = key(d)
        if k in seen:
            continue
        orbit = set()
        for g in MAPS:
            orbit.add((frozenset(frozenset((g(a), g(b))) for a, b in fb.line_chords(d[0])), d[1], d[2]))
        seen |= orbit
        out.append(len(orbit))
    return out


t0 = time.time()
for vector in ("pentagon", "pentagram"):
    n_lines, strokes, by_total = count(vector, ORBIT_A)
    totals = sorted(by_total)
    best = by_total[totals[0]] if totals else []
    sizes = classes(best)
    p6 = sum(1 for d in best
             if frozenset(frozenset(c) for c in fb.line_chords(d[0])) == frozenset(frozenset((MIRROR(a), MIRROR(b))) for a, b in fb.line_chords(d[0])))
    print("%s, scalar on the marks 1 or 4 modulo 5: %d lines; in one stroke %d without a closed switch, %d with one"
          % (vector, n_lines, strokes["no closed"], strokes["a closed"]))
    print("   fewest crossings %s on %d drawings, settings %s; the next counts %s"
          % (totals[0] if totals else "-", len(best), sorted({(d[1], d[2]) for d in best}),
             [(t, len(by_total[t])) for t in totals[1:3]]))
    print("   classes under the ten maps: %d (orbit sizes %s); kept by the mirror through the start: %d"
          % (len(sizes), sorted(set(sizes)), p6))
n_lines, strokes, by_total = count("pentagon", ORBIT_B, prune=27)
totals = sorted(by_total)
print("pentagon, scalar on the marks 2 or 3 modulo 5 (drawings with at most 27 crossings): fewest %s on %d drawings; next %s"
      % (totals[0] if totals else "-", len(by_total[totals[0]]) if totals else 0, [(t, len(by_total[t])) for t in totals[1:3]]))
print("runtime %.0f s" % (time.time() - t0))
