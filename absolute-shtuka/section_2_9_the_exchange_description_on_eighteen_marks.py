"""The exchange description E_3 on eighteen marks (24 December 2026).

The program checks the paragraph of Section 2.9 on eighteen marks: E_3 on the eight lines with the fewest
crossings, on a line with N, on 20,000 random admissible lines and at the ends of 2,000 descents. Every statement
here is about the description of a drawn line.

Builds on:
- Definition 2.30 (the exchange description);
- section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py (the setting, admissibility, X, N's fast form, the random admissible lines);
- section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks.py (the enumeration of exchanges of at most three chords, the explicit test and the descents, checked there
  against the full list of lines on 9 and 12 marks).

E_3: an admissible line has E_3 when no exchange of at most three of its chords gives an admissible line with fewer
crossings.

Runs, fixed in advance:
- (a) the 8 lines with 21 crossings, the fewest on eighteen marks (Lemma 2.23 and the records of its search runs);
- (b) the line 3-7-4-8-5-9-13-10-14-11-15-1-16-2-17, which has N;
- (c) 20,000 random admissible lines drawn exactly as in section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py with seed 20261224 (the same lines), E_3 tested by
  explicit enumeration with exchanges of two chords first;
- (d) 2,000 descents (seed 20261225): at each step the distinct candidates in random order, the first that keeps one
  stroke and lowers X taken; a step with none ends the descent.
"""
import random
import time
from collections import Counter

from section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks import (
    admissible, X_of, crossing_pairs, n_fast, random_admissible, nm, dist, F18, NLINE18)
from section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks import lowering, descend3

T0 = time.time()


def out(*a):
    print(*a, flush=True)


def stamp():
    return '%.1f s' % (time.time() - T0)


def main():
    K = 6
    out('== 18 marks: E_3 [%s]' % stamp())
    for s in F18:
        line = tuple(int(x) for x in s.split('-'))
        X = X_of(line, K)
        adm = admissible(line, K)
        low = lowering(line, K, X)
        out('  fewest: %s X = %d, admissible %s, exchanges of at most three chords with fewer crossings that keep one '
            'stroke: %d, E_3 %s' % (s, X, adm, len(low), adm and not low))
    line = tuple(int(x) for x in NLINE18.split('-'))
    X = X_of(line, K)
    low = lowering(line, K, X)
    by = Counter(ex for _, ex, _ in low)
    out('  N line: %s X = %d, admissible %s, N %s; exchanges with fewer crossings that keep one stroke: %d (two chords '
        '%d, three chords %d); E_3 %s' % (nm(line), X, admissible(line, K), n_fast(line, K, crossing_pairs(line)),
                                         len(low), by[2], by[3], not low))
    if low:
        out('    their X: %s; N on them: %d' % (dist(Counter(x for _, _, x in low)),
                                               sum(1 for c, _, _ in low if n_fast(c, K, crossing_pairs(c)))))
    rng = random.Random(20261224)
    stats = Counter()
    Xa = Counter()
    Xe = Counter()
    for t in range(20000):
        line = random_admissible(K, rng, stats)
        X = X_of(line, K)
        Xa[X] += 1
        if not lowering(line, K, X, stop_at_first=True):
            Xe[X] += 1
    out('  20000 random admissible lines (seed 20261224, the draws of section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py: draws %d, with no chord between neighbours %d) '
        '[%s]' % (stats['draws'], stats['no adjacent chord'], stamp()))
    out('    X: %s' % dist(Xa))
    out('    with E_3: %d; X: %s' % (sum(Xe.values()), dist(Xe)))
    rng = random.Random(20261225)
    stats = Counter()
    ends = Counter()
    endsN = Counter()
    steps_c = Counter()
    end_lines = Counter()
    f18 = set(F18)
    for t in range(2000):
        s = random_admissible(K, rng, stats)
        e, st = descend3(s, K, rng)
        Xe_ = X_of(e, K)
        ends[Xe_] += 1
        steps_c[st] += 1
        end_lines[nm(e)] += 1
        if n_fast(e, K, crossing_pairs(e)):
            endsN[Xe_] += 1
        if (t + 1) % 250 == 0:
            out('    descents done: %d [%s]' % (t + 1, stamp()))
    hit = sum(c for l, c in end_lines.items() if l in f18)
    out('  2000 descents (seed 20261225): X at the end: %s; ending on one of the 8 fewest: %d; ending on N lines: %d '
        '(X: %s); distinct end lines: %d; steps: %s [%s]' % (
            dist(ends), hit, sum(endsN.values()), dist(endsN), len(end_lines), dist(steps_c), stamp()))
    low21 = sorted(l for l in end_lines if l not in f18 and X_of(tuple(int(x) for x in l.split('-')), K) <= 23)
    out('  end lines with at most 23 crossings that are not among the 8 fewest: %d; the first six: %s' % (
        len(low21), low21[:6]))
    out('done [%s]' % stamp())


if __name__ == '__main__':
    main()
