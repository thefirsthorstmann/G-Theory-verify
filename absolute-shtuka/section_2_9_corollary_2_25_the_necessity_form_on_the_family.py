"""Corollary 2.25: the property N (necessity) on the family of settings (24 December 2026). On every setting of
the family the program compares the drawings with N with the drawings with the fewest crossings.

Builds on section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py, section_2_9_proposition_2_24_the_one_drawing_at_nine_and_eight_marks.py (setting) and section_2_9_library_the_candidates_on_the_family_of_settings.py (the family). N: every crossing of two line chords lies at a vertex
or at a gap, and no gap carries more than one. At a vertex v: both chords have v alone on one side. At a gap G: both
chords have exactly one end in G, one goes toward the vertex after G and the other toward the vertex before G; a
chord goes toward the vertices on its side that holds fewer of them, and toward none when the two sides hold as many.

On every setting of section_2_9_library_the_candidates_on_the_family_of_settings.py the program compares the admissible drawings with N against those with the fewest
crossings. On (15, 3) it checks N on the fifteen lines with the fewest crossings (23), as listed in the program.
"""
from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import Drawing, closed_lines, line_str, chords_cross
from section_2_9_proposition_2_24_the_one_drawing_at_nine_and_eight_marks import setting
from section_2_9_library_the_candidates_on_the_family_of_settings import SETTINGS, gaps_of


def sides(c, vec):
    a, b = sorted(c)
    s1 = frozenset(v for v in vec if a < v < b)
    s2 = frozenset(v for v in vec if v < a or v > b)
    return s1, s2


def toward(c, vec):
    s1, s2 = sides(c, vec)
    if len(s1) < len(s2):
        return s1
    if len(s2) < len(s1):
        return s2
    return None


def necessity(n, k, line):
    """None when the drawing is not one stroke with every switch open; else (N holds, number of crossings)."""
    vec, rest, step = setting(n, k)
    d = Drawing([vec, line], n=n)
    if d.curves(('O',) * n) != 1:
        return None
    vset = set(vec)
    lch = [c for c in d.chords if not set(c) <= vset]
    tw = {c: toward(c, vec) for c in lch}
    per_gap = {}
    ok = True
    gaps = gaps_of(n, step)
    for i in range(len(lch)):
        for j in range(i + 1, len(lch)):
            c, e = lch[i], lch[j]
            if not chords_cross(c, e, n):
                continue
            at_vertex = (tw[c] is not None and len(tw[c]) == 1 and tw[c] == tw[e])
            at_gap = []
            for gi, G in enumerate(gaps):
                Gs = set(G)
                if len(set(c) & Gs) != 1 or len(set(e) & Gs) != 1:
                    continue
                v_before, v_after = G[0] - 1, (G[-1] + 1) % n
                if tw[c] is None or tw[e] is None:
                    continue
                dc = ('after' if v_after in tw[c] else 'before' if v_before in tw[c] else None)
                de = ('after' if v_after in tw[e] else 'before' if v_before in tw[e] else None)
                if dc and de and dc != de:
                    at_gap.append(gi)
            if at_gap:
                for gi in at_gap:
                    per_gap[gi] = per_gap.get(gi, 0) + 1
            elif not at_vertex:
                ok = False
    if any(v > 1 for v in per_gap.values()):
        ok = False
    return ok, d.chord_crossings


def main():
    tally = []
    for n, k in SETTINGS:
        vec, rest, step = setting(n, k)
        rows = []
        for line in closed_lines(rest):
            r = necessity(n, k, line)
            if r is not None:
                rows.append((line, r[0], r[1]))
        xmin = min(x for l, ok, x in rows)
        p5 = {l for l, ok, x in rows if x == xmin}
        sel = {l for l, ok, x in rows if ok}
        xs = {}
        for l, ok, x in rows:
            if ok:
                xs[x] = xs.get(x, 0) + 1
        verdict = 'SAME AS P5' if sel == p5 else ('contains P5, larger' if p5 <= sel else 'differs')
        tally.append(((n, k), sel == p5))
        print("Setting (%d, %d): %d admissible, fewest %d on %d lines; N selects %d, crossings %s: %s%s" % (
            n, k, len(rows), xmin, len(p5), len(sel), dict(sorted(xs.items())), verdict,
            ("; N selects " + ", ".join(sorted(line_str(l, n) for l in sel))) if 0 < len(sel) <= 4 else ""))
    print("\nSetting (15, 3): N on the fifteen lines with the fewest crossings (23), as listed in this program.")
    best15 = """1-3-6-8-4-2-13-11-9-7-12-14
1-3-6-8-13-11-9-7-4-2-12-14
1-3-7-4-2-13-11-9-6-8-12-14
1-3-7-9-6-4-2-13-11-8-12-14
1-3-7-9-11-13-2-14-12-8-6-4
1-3-7-9-11-13-8-6-4-2-14-12
1-3-7-9-11-14-12-8-6-4-2-13
1-3-7-9-12-8-6-4-2-13-11-14
1-3-7-9-13-11-8-6-4-2-12-14
1-3-8-6-4-2-13-11-7-9-12-14
1-3-8-6-4-2-14-12-7-9-11-13
1-3-13-11-8-6-4-2-7-9-12-14
1-3-13-11-9-7-4-2-6-8-12-14
1-3-14-12-8-6-4-2-7-9-11-13
1-4-2-13-11-9-7-3-6-8-12-14""".split()
    held = 0
    for s in best15:
        line = tuple(int(x) for x in s.split('-'))
        ok, x = necessity(15, 3, line)
        assert x == 23
        held += ok
    print("  N holds on %d of the 15 lines with 23 crossings" % held)
    tally.append(((15, 3), 'N fails on every line with the fewest' if held == 0 else 'N holds on %d of 15' % held))
    print("\nSummary:", tally)


if __name__ == '__main__':
    main()
