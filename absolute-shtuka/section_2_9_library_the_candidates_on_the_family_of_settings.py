"""The candidates for a form of P5 stated inside one drawing, on the family of settings (24 December 2026). A
candidate is a property of one drawing, stated with no comparison across lines or settings; for each, the program
compares, setting by setting, the drawings that have it with the drawings with the fewest crossings.

Builds on section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py and on section_2_9_proposition_2_24_the_one_drawing_at_nine_and_eight_marks.py (setting, span).

A setting (n, k): n marks, the vector the evenly spaced k-gon through 0 (step s = n/k), one closed line through the
other n - k marks (their polygon allowed), every switch open, one stroke. For each setting the program enumerates
every line, keeps the admissible drawings (one stroke), finds the fewest crossings (P5), and for each candidate K1 to
K9 compares the drawings with K against the drawings with the fewest crossings. It also reports the comparison forms
C2 (least total span) and C3 (fewest arcs run against the others), and P6 (the mirror d -> -d) after each selection.

The candidates and the rule of comparison were fixed before this program ran.
"""
import sys
import time
from collections import Counter
from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import Drawing, closed_lines, line_str, chords_cross, act_line, canon_line
from section_2_9_proposition_2_24_the_one_drawing_at_nine_and_eight_marks import setting, span

SETTINGS = [(6, 3), (8, 4), (9, 3), (10, 5), (12, 3), (12, 4), (12, 6), (14, 7), (15, 5)]
NAMES = ['K1 SPAN', 'K2 NO-LONGEST', 'K3 LOAD', 'K4 ONE-REVERSAL', 'K5 GAP-LOCAL', 'K6 UNIFORM',
         'K7 NO-SELF-CROSSING', 'K8 EVERY-CHORD-MEETS-THE-LINE', 'K9 COHERENT']


def gaps_of(n, step):
    return [list(range(v + 1, v + step)) for v in range(0, n, step)]


def evaluate(n, k, line):
    vec, rest, step = setting(n, k)
    d = Drawing([vec, line], n=n)
    allopen = ('O',) * n
    if d.curves(allopen) != 1:
        return None
    X = d.chord_crossings
    vset = set(vec)
    vch = [c for c in d.chords if set(c) <= vset]
    lch = [c for c in d.chords if not set(c) <= vset]
    cross = {c: set() for c in d.chords}
    for a, b in d.chord_crossing_pairs:
        cross[a].add(b)
        cross[b].add(a)
    load = {c: len(cross[c]) for c in d.chords}
    spans = [span(c, n) for c in lch]
    cur = d.trace(allopen)[0]
    fw = sum(1 for s, a, b in cur if s < n and b == (a + 1) % n)
    rev = min(fw, n - fw)
    # K5: crossings at each gap between a line chord leaving it backward and one leaving it forward
    gap_ok = True
    for G in gaps_of(n, step):
        Gs = set(G)
        back, fwd = [], []
        for c in lch:
            ends = tuple(c)
            inG = [x for x in ends if x in Gs]
            if len(inG) != 1:
                continue
            x = inG[0]
            y = ends[0] if ends[1] == x else ends[1]
            f_, b_ = (y - x) % n, (x - y) % n
            if f_ < b_:
                fwd.append(c)
            elif b_ < f_:
                back.append(c)
        at_gap = sum(1 for c in back for e in fwd if e in cross[c])
        if at_gap > 1:
            gap_ok = False
    ll = [c for c in lch]
    K = [
        max(spans) <= step,
        all(s < n // 2 for s in spans),
        max(load[c] for c in lch) <= min(load[v] for v in vch),
        rev <= 1,
        gap_ok,
        len({load[c] for c in lch}) == 1,
        not any(e in cross[c] for c in ll for e in ll),
        all(any(e in cross[c] for e in ll) for c in ll),
        rev == 0,
    ]
    mirror = act_line((-1, 0), line, n) == canon_line(line)
    return dict(line=line, X=X, K=K, totspan=sum(spans), rev=rev, mirror=mirror)


def run(n, k):
    t0 = time.time()
    vec, rest, step = setting(n, k)
    lines = closed_lines(rest)
    rows = []
    for line in lines:
        r = evaluate(n, k, line)
        if r is not None:
            rows.append(r)
    out = dict(n=n, k=k, step=step, lines=len(lines), admissible=len(rows), seconds=time.time() - t0)
    if not rows:
        out['p5'] = None
        return out, rows
    xmin = min(r['X'] for r in rows)
    p5 = {r['line'] for r in rows if r['X'] == xmin}
    out['xmin'] = xmin
    out['p5'] = p5
    out['xdist'] = Counter(r['X'] for r in rows)
    res = []
    for i, name in enumerate(NAMES):
        sel = {r['line'] for r in rows if r['K'][i]}
        xs = Counter(r['X'] for r in rows if r['K'][i])
        res.append((name, sel == p5, len(sel), dict(sorted(xs.items())), p5 <= sel))
    out['K'] = res
    smin = min(r['totspan'] for r in rows)
    c2 = {r['line'] for r in rows if r['totspan'] == smin}
    rmin = min(r['rev'] for r in rows)
    c3 = {r['line'] for r in rows if r['rev'] == rmin}
    out['C2'] = (c2 == p5, len(c2), smin)
    out['C3'] = (c3 == p5, len(c3), rmin)
    out['p5_mirror'] = sorted(line_str(r['line'], n) for r in rows if r['line'] in p5 and r['mirror'])
    return out, rows


def main():
    summary = {name: [] for name in NAMES}
    for n, k in SETTINGS:
        out, rows = run(n, k)
        print("Setting (n, k) = (%d, %d), step %d: %d lines, %d admissible (one stroke, every switch open), %.1f s"
              % (n, k, out['step'], out['lines'], out['admissible'], out['seconds']))
        if out['p5'] is None:
            print("  no admissible drawing")
            for name in NAMES:
                summary[name].append(((n, k), 'no drawing'))
            continue
        p5names = sorted(line_str(l, n) for l in out['p5'])
        print("  crossings of the admissible drawings:", dict(sorted(out['xdist'].items())))
        print("  P5, the fewest crossings: %d, on %d lines%s; with P6: %s" % (
            out['xmin'], len(out['p5']), (": " + ", ".join(p5names)) if len(p5names) <= 8 else "", out['p5_mirror']))
        for name, same, size, xs, contains in out['K']:
            verdict = 'SAME AS P5' if same else ('contains P5, larger' if contains else 'differs')
            print("    %-32s %-20s selects %d: crossings %s" % (name, verdict, size, xs))
            summary[name].append(((n, k), same))
        print("    comparison C2 least total span: %s (selects %d, total %d); C3 fewest reversed arcs: %s (selects %d, %d)"
              % ('same as P5' if out['C2'][0] else 'differs', out['C2'][1], out['C2'][2],
                 'same as P5' if out['C3'][0] else 'differs', out['C3'][1], out['C3'][2]))
        sys.stdout.flush()
    print("\nSummary: settings where the candidate selects exactly the drawings with the fewest crossings")
    for name in NAMES:
        same = [s for s, v in summary[name] if v is True]
        print("  %-32s on the branches (9,3) and (8,4): %s, %s; in all: %d of %d: %s" % (
            name, dict(summary[name]).get((9, 3)), dict(summary[name]).get((8, 4)),
            len(same), sum(1 for s, v in summary[name] if v != 'no drawing'), same))


if __name__ == '__main__':
    main()
