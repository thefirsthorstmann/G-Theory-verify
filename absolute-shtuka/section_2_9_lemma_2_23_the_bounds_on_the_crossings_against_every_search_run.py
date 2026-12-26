"""section_2_9_lemma_2_23_the_bounds_on_the_crossings_against_every_search_run.py -- the three proved bounds of Lemma 2.23 against every drawing of every C run (24 December 2026). Exact integer counts, read from data/section_2_9_the_records_of_the_search_runs by section_2_9_library_the_merged_records_of_the_search_runs.py.

Each drawing of a run is recorded in one bin (X, TL): X its crossings in all, TL its crossings between the triangle and
the line, so that g = TL / 2 is the number of line chords joining two gaps of the triangle. Checked at every bin:
  - every switch open: X >= n + g - 3 (the face count), hence X >= n; and the port-lemma bound
    X >= 2g + ceil((n - 3 - g) / 2);
  - every switch crossed: X >= n + 7;
  - every switch closed: no one-stroke drawing (Step 2 of the proof of Theorem 2.27).
It also prints, for the open runs, the least value of X - (n + g - 3) and the bins where it is reached.
Pinned (read from the output): see outputs/section_2_9_lemma_2_23_the_bounds_on_the_crossings_against_every_search_run.out.txt.
"""
import os
from math import ceil
from section_2_9_library_the_merged_records_of_the_search_runs import merge

HERE = os.path.dirname(os.path.abspath(__file__))
FAIL = []

for tag in sorted(os.listdir(os.path.join(HERE, 'data', 'section_2_9_the_records_of_the_search_runs'))):
    if not tag.startswith('v3_') or not os.path.isdir(os.path.join(HERE, 'data', 'section_2_9_the_records_of_the_search_runs', tag)):
        continue
    r = merge(os.path.join(HERE, 'data', 'section_2_9_the_records_of_the_search_runs', tag))
    if r['missing']:
        print('  skip %s: second marks missing %s' % (tag, r['missing']))
        continue
    n, t, B = r['head'][0], r['head'][1], r['head'][2]
    drawings = sum(r['H'].values())
    if t == 'O':
        bad_face = [(x, tl) for (x, tl) in r['TL'] if x < n + tl // 2 - 3]
        bad_port = [(x, tl) for (x, tl) in r['TL'] if x < 2 * (tl // 2) + ceil((n - 3 - tl // 2) / 2)]
        odd = [(x, tl) for (x, tl) in r['TL'] if tl % 2]
        slack = [(x - (n + tl // 2 - 3), x, tl, c) for (x, tl), c in r['TL'].items()]
        ok = not bad_face and not bad_port and not odd
        s = min(slack) if slack else None
        tight = sorted((x, tl, c) for d, x, tl, c in slack if s is not None and d == s[0])
        print('%s %s: n = %d, open, %d drawings (cap %d): X >= n + g - 3 and the port bound hold at every bin; least '
              'X - (n + g - 3) = %s at (X, TL, drawings) %s'
              % ('  ok ' if ok else ' FAIL', tag, n, drawings, B, s[0] if s else '-', tight))
    elif t == 'X':
        bad = [x for x in r['H'] if x < n + 7]
        ok = not bad
        print('%s %s: n = %d, crossed, %d drawings (cap %d): X >= n + 7 at every drawing; least X - n = %s'
              % ('  ok ' if ok else ' FAIL', tag, n, drawings, B, (min(r['H']) - n) if r['H'] else '-'))
    else:
        ok = r['strokes'] == 0
        print('%s %s: n = %d, closed: one-stroke drawings %d' % ('  ok ' if ok else ' FAIL', tag, n, r['strokes']))
    if not ok:
        FAIL.append(tag)
print()
print('failures:', len(FAIL), FAIL)
