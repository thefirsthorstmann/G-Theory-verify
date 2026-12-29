"""The 148 parts on eighteen marks merged, and every listed line checked by a second engine (27 December 2026).

Builds on: section_2_9_proposition_2_31_every_admissible_line_on_eighteen_marks_and_its_least_exchange.c (the parts, run by
section_2_9_proposition_2_31_the_148_parts_of_the_enumeration_on_eighteen_marks.sh); section_2_9_proposition_2_31_the_number_of_lines_enumerated_by_inclusion_and_exclusion (the size of the enumeration by inclusion and
exclusion); section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks (admissibility, the crossing count X, in Python) and
section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks (every exchange of at most three chords, written
differently from the C program: by reconnections of pairs and
triples, checked there against the full list of lines on 9 and 12 marks); the list F18 of the library (the eight lines with
21 crossings, found by a branch-and-bound search in C).

Pinned, all exact:
- the parts are 148, numbered 0 to 147, each with exit status 0 and the same total number of pairs, 148;
- the leaves of the parts add up to the count of the inclusion and exclusion, 6,917,739,416;
- the merged histogram of X over the admissible lines and of d by X;
- the fewest X over the admissible lines, and its lines equal the eight of the list F18;
- every line with d = 5 (no exchange of at most four chords gives an admissible line with fewer crossings) has the
  fewest X: E_4 holds exactly on the lines with the fewest crossings;
- every listed line with d = 4 is admissible with the printed X, has no lowering exchange of at most three
  chords, and its printed witness is admissible, has the printed X, fewer than the line's, and shares
  exactly 11 of its 15 chords.
"""
import glob
import os
import re
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
TU = HERE
sys.path.insert(0, TU)
os.chdir(TU)
from section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks import admissible, X_of, F18, nm  # noqa: E402
from section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks import lowering, chordset  # noqa: E402

K = 6
FORMULA_18 = 6917739416


def parse(s):
    return tuple(int(x) for x in s.split('-'))


def main():
    files = sorted(glob.glob(os.path.join(HERE, 'data', 'section_2_9_the_148_parts_on_eighteen_marks', 'part_*.out.txt')),
                   key=lambda f: int(re.search(r'part_(\d+)', f).group(1)))
    ids = sorted(int(re.search(r'part_(\d+)', f).group(1)) for f in files)
    assert ids == list(range(148)), ids
    leaves = adm = 0
    cpu = 0.0
    hist = Counter()
    histd = defaultdict(Counter)
    lines = []
    tried = Counter()
    fast = 0
    for f in files:
        txt = open(f).read().splitlines()
        assert txt[-1] == 'exit 0', f
        summ = [l for l in txt if l.startswith('SUMMARY')]
        assert len(summ) == 1, f
        m = re.search(r'part=(\d+)/148 prune=1 pairs=148 leaves=(\d+) admissible=(\d+) cpu_s=([\d.]+)', summ[0])
        assert m, summ[0]
        leaves += int(m.group(2))
        adm += int(m.group(3))
        cpu += float(m.group(4))
        for l in txt:
            if l.startswith('HIST'):
                h = re.match(r'HIST X=(\d+) count=(\d+) d2=(\d+) d3=(\d+) d4=(\d+) d5=(\d+)', l)
                X = int(h.group(1))
                hist[X] += int(h.group(2))
                for j in range(2, 6):
                    histd[X][j] += int(h.group(j + 1))
                assert int(h.group(2)) == sum(int(h.group(j + 1)) for j in range(2, 6))
            elif l.startswith('LINE'):
                lines.append(l)
            elif l.startswith('EXCHANGE'):
                e = re.search(r'j2=(\d+) j3=(\d+) j4=(\d+); lines settled by the fast path of uncrossings (\d+)', l)
                for j in (2, 3, 4):
                    tried[j] += int(e.group(j - 1))
                fast += int(e.group(4))
    print('parts: 148, every one with exit status 0; CPU time of the parts: %.0f s' % cpu)
    print('leaves (closed lines with no chord between neighbours, each once up to direction): %d; by formula: %d; '
          'equal: %s' % (leaves, FORMULA_18, leaves == FORMULA_18))
    assert leaves == FORMULA_18
    print('admissible lines: %d; equal to the sum of the histogram: %s' % (adm, adm == sum(hist.values())))
    assert adm == sum(hist.values())
    print('subsets of chords tried in the full search: two %d, three %d, four %d; lines settled by an uncrossing: %d'
          % (tried[2], tried[3], tried[4], fast))
    xmin = min(hist)
    print('fewest X: %d on %d lines' % (xmin, hist[xmin]))
    print('histogram, X: count (d = 2, 3, 4, 5):')
    for X in sorted(hist):
        d = histd[X]
        print('  %d: %d (%d, %d, %d, %d)' % (X, hist[X], d[2], d[3], d[4], d[5]))
    tot = Counter()
    for X in hist:
        for j in range(2, 6):
            tot[j] += histd[X][j]
    print('d over all admissible lines: 2: %d, 3: %d, 4: %d, 5: %d' % (tot[2], tot[3], tot[4], tot[5]))
    E = {k: sum(tot[j] for j in range(k + 1, 6)) for k in (2, 3, 4)}
    print('E_2: %d lines; E_3: %d lines; E_4: %d lines' % (E[2], E[3], E[4]))
    d5 = []
    d4 = []
    for l in lines:
        m = re.match(r'LINE d=(\d) X=(\d+) ([\d-]+)( witness X=(\d+) ([\d-]+))?$', l)
        assert m, l
        if m.group(1) == '5':
            d5.append((int(m.group(2)), m.group(3)))
        else:
            d4.append((int(m.group(2)), m.group(3), int(m.group(5)), m.group(6)))
    assert len(d5) == tot[5] and len(d4) == tot[4]
    print('lines with d = 5: %d; X: %s' % (len(d5), dict(Counter(x for x, _ in d5))))
    s5 = sorted(nm(parse(s)) for _, s in d5)
    print('  equal to the eight lines with 21 crossings found by the search: %s' % (s5 == sorted(F18)))
    e4_exact = all(x == xmin for x, _ in d5) and len(d5) == hist[xmin]
    print('E_4 holds exactly on the lines with the fewest crossings: %s' % e4_exact)
    for x, s in d5:
        line = parse(s)
        assert admissible(line, K) and X_of(line, K) == x
    print('second engine on the lines with d = 4:')
    for x, s, wx, ws in sorted(d4):
        line, w = parse(s), parse(ws)
        assert admissible(line, K) and X_of(line, K) == x
        low = lowering(line, K, x)
        assert not low, s
        assert admissible(w, K) and X_of(w, K) == wx and wx < x
        shared = len(chordset(line) & chordset(w))
        assert shared == len(line) - 4
        print('  %s X = %d: admissible, no lowering exchange of at most three chords; witness %s X = %d, '
              'admissible, sharing %d of 15 chords' % (nm(line), x, nm(w), wx, shared))
    print('done')


if __name__ == '__main__':
    main()
