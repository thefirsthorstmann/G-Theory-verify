"""section_14_4_which_mirror_keeps_each_line_of_class_a.py -- 24 December 2026.

Checks cold the facts of Section 14.4 on P6 and the six maps: the marks 0..8 on the
circle (mark 9 written 0), the vector the triangle {0, 3, 6}, the six maps of the circle that keep it (rotations by
0, 3, 6 and the mirrors x -> a - x for a in {0, 3, 6}), and the three lines of class A, read as closed hexagons
through the six other marks.

Pinned, all exact:
  - the six maps permute the three lines of A transitively;
  - each line of A is kept by exactly one of the six maps besides the identity, a mirror;
  - that mirror's axis passes through exactly one mark, a mark of the vector: 0 (mark 9) for 1-4-2-8-5-7,
    3 for 1-4-7-5-2-8, 6 for 1-7-4-2-5-8;
  - with the start fixed, the maps keeping the triangle and the start are two, with five orbits on the marks.
"""

LINES = {"1-4-2-8-5-7": (1, 4, 2, 8, 5, 7), "1-4-7-5-2-8": (1, 4, 7, 5, 2, 8), "1-7-4-2-5-8": (1, 7, 4, 2, 5, 8)}
MAPS = {("rot", a): (lambda a: (lambda x: (x + a) % 9))(a) for a in (0, 3, 6)}
MAPS.update({("mirror", a): (lambda a: (lambda x: (a - x) % 9))(a) for a in (0, 3, 6)})
assert all(sorted(f(v) for v in (0, 3, 6)) == [0, 3, 6] for f in MAPS.values())


def chords(cycle):
    return frozenset(frozenset((cycle[i], cycle[(i + 1) % 6])) for i in range(6))


def image(f, cycle):
    return chords(tuple(f(v) for v in cycle))


name_of = {chords(c): n for n, c in LINES.items()}
for n, c in LINES.items():
    keepers = [k for k, f in MAPS.items() if image(f, c) == chords(c)]
    images = sorted(name_of.get(image(f, c), "not in A") for f in MAPS.values())
    nontrivial = [k for k in keepers if k != ("rot", 0)]
    assert len(nontrivial) == 1 and nontrivial[0][0] == "mirror"
    a = nontrivial[0][1]
    axis_marks = [x for x in range(9) if (2 * x - a) % 9 == 0]
    assert len(axis_marks) == 1 and axis_marks[0] in (0, 3, 6)
    print("%s: kept by %s x -> %d - x; axis through mark %d; images under the six maps: %s"
          % (n, nontrivial[0][0], a, axis_marks[0] or 9, ", ".join(images)))
    assert set(images) == set(LINES)

two = [f for (kind, a), f in MAPS.items() if f(0) == 0]
orbits, seen = [], set()
for x in range(9):
    if x not in seen:
        o = sorted({f(x) for f in two}); seen |= set(o); orbits.append(o)
print("maps keeping the triangle and the start: %d; their orbits: %s" % (len(two), orbits))
assert len(two) == 2 and len(orbits) == 5
print("all checks passed")
