"""section_2_9_library_the_merged_records_of_the_search_runs.py -- merges the per-second-mark runs of the C search of Lemma 2.23 (24 December 2026). Exact integer counts.

For each run folder named on the command line (data/section_2_9_the_records_of_the_search_runs/<tag>), it checks that every second mark u1 of the line has a
complete output (ending with END), adds the histograms, and prints: the number of one-stroke drawings with at most B
crossings, the fewest crossings and the lines that attain it, the histogram of crossings, the winding numbers, the
least number of crossings on any one chord, the crossings with the triangle, the mirror-symmetric lines (P6), and the
number of drawings in which a triangle chord is crossed an odd number of times; from the third version of the C search of Lemma 2.23,
also the least crossings on a triangle chord (TM) and the number of chords crossed exactly once (ONE).

Usage: python3 section_2_9_library_the_merged_records_of_the_search_runs.py data/section_2_9_the_records_of_the_search_runs/<tag> [data/section_2_9_the_records_of_the_search_runs/<tag> ...]
"""
import os
import sys
from collections import defaultdict


def expected_u1(n):
    k = n // 3
    return [u for u in range(2, n) if u % k != 0]


def paper(m, n):
    return n if m == 0 else m


def line_str(path, n):
    labs = [paper(m, n) for m in path]
    i = labs.index(min(labs))
    r = labs[i:] + labs[:i]
    if r[1] > r[-1]:
        r = [r[0]] + list(reversed(r[1:]))
    return '-'.join(str(x) for x in r)


def merge(folder):
    files = sorted(f for f in os.listdir(folder) if f.startswith('u1_') and f.endswith('.txt'))
    head = None
    H = defaultdict(int)
    W = defaultdict(int)
    M = defaultdict(int)
    LM = defaultdict(int)
    TL = defaultdict(int)
    P6 = defaultdict(int)
    TODD = defaultdict(int)
    TM = defaultdict(int)
    ONE = defaultdict(int)
    best = None
    bestrows = []
    trunc = 0
    nodes = 0
    strokes = 0
    seconds = 0
    seen = []
    notes = set()
    for f in files:
        lines = open(os.path.join(folder, f)).read().split('\n')
        lines = [x for x in lines if x]
        assert lines[-1] == 'END', (folder, f)
        run = lines[0].split()
        assert run[0] == 'RUN'
        kv = dict(x.split('=') for x in run[1:])
        h = (int(kv['n']), kv['type'], int(kv['B']), int(kv['lb']))
        if head is None:
            head = h
        assert h == head, (h, head)
        seen.append(int(kv['u1']))
        fbest = None
        frows = []
        for x in lines[1:]:
            p = x.split()
            tag = p[0]
            if tag == 'NODES':
                nodes += int(p[1])
            elif tag == 'STROKES':
                strokes += int(p[1])
            elif tag == 'SECONDS':
                seconds += int(p[1])
            elif tag == 'H':
                H[int(p[1])] += int(p[2])
            elif tag == 'W':
                W[(int(p[1]), int(p[2]))] += int(p[3])
            elif tag == 'M':
                M[(int(p[1]), int(p[2]))] += int(p[3])
            elif tag == 'LM':
                LM[(int(p[1]), int(p[2]))] += int(p[3])
            elif tag == 'TL':
                TL[(int(p[1]), int(p[2]))] += int(p[3])
            elif tag == 'P6':
                P6[int(p[1])] += int(p[2])
            elif tag == 'TODD':
                TODD[int(p[1])] += int(p[2])
            elif tag == 'TM':
                TM[(int(p[1]), int(p[2]))] += int(p[3])
            elif tag == 'ONE':
                ONE[(int(p[1]), int(p[2]))] += int(p[3])
            elif tag == 'BEST':
                fbest = int(p[1])
                frows.append(x)
            elif tag == 'TRUNC':
                if int(p[1]):
                    trunc = 1
            elif tag == 'NOTE':
                notes.add(' '.join(p[1:]))
        if fbest is not None:
            if best is None or fbest < best:
                best, bestrows = fbest, list(frows)
            elif fbest == best:
                bestrows.extend(frows)
    n = head[0]
    missing = sorted(set(expected_u1(n)) - set(seen))
    return dict(head=head, H=H, W=W, M=M, LM=LM, TL=TL, P6=P6, TODD=TODD, TM=TM, ONE=ONE, best=best, bestrows=bestrows,
                trunc=trunc, nodes=nodes, strokes=strokes, seconds=seconds, missing=missing, notes=notes)


def report(folder):
    r = merge(folder)
    n, t, B, lb = r['head']
    print('== %s: n = %d, switch %s at every mark, crossings kept up to %d, gap bound %s' % (folder, n, t, B, 'on' if lb else 'off'))
    print('   second marks missing: %s' % (r['missing'] if r['missing'] else 'none'))
    print('   search nodes %d, seconds %d' % (r['nodes'], r['seconds']))
    print('   one-stroke drawings with at most %d crossings (each line once): %d' % (B, r['strokes']))
    for x in sorted(r['notes']):
        print('   note: %s' % x)
    if r['best'] is None:
        print('   fewest: none')
        return r
    # the lines at the fewest, recomputed from the paths
    rows = []
    for x in r['bestrows']:
        p = x.split()
        i = p.index('path')
        j = p.index('w')
        path = [int(v) for v in p[i + 1:j]]
        w = int(p[j + 1])
        g = p.index('gaps')
        gaps = tuple(int(v) for v in p[g + 1:g + 4])
        c = p.index('cc')
        cc = [int(v) for v in p[c + 1:]]
        rows.append((line_str(path, n), w, gaps, cc))
    print('   fewest crossings %d, at %d lines%s:' % (r['best'], r['H'][r['best']], ' (list truncated)' if r['trunc'] else ''))
    for s, w, gaps, cc in sorted(rows):
        print('      %s  winding %d  inter-gap chords %s  crossings on each chord (triangle first) %s' % (s, w, gaps, cc))
    print('   histogram of crossings: ' + ', '.join('%d: %d' % (x, r['H'][x]) for x in sorted(r['H'])))
    print('   mirror-symmetric lines (P6) by crossings: ' + ', '.join('%d: %d' % (x, r['P6'][x]) for x in sorted(r['P6'])))
    mins = defaultdict(int)
    for (x, m), c in r['M'].items():
        mins[m] += c
    print('   least crossings on any one chord, over all drawings: ' + ', '.join('%d: %d' % (m, mins[m]) for m in sorted(mins)))
    lmins = defaultdict(int)
    for (x, m), c in r['LM'].items():
        lmins[m] += c
    print('   least crossings on any one line chord: ' + ', '.join('%d: %d' % (m, lmins[m]) for m in sorted(lmins)))
    tls = defaultdict(int)
    for (x, t2), c in r['TL'].items():
        tls[t2] += c
    print('   crossings with the triangle: ' + ', '.join('%d: %d' % (m, tls[m]) for m in sorted(tls)))
    ws = defaultdict(int)
    for (x, w), c in r['W'].items():
        ws[w] += c
    print('   winding numbers: ' + ', '.join('%d: %d' % (m, ws[m]) for m in sorted(ws)))
    wmin = sorted((w, c) for (x, w), c in r['W'].items() if x == r['best'])
    print('   winding numbers at the fewest: %s' % wmin)
    print('   drawings with a triangle chord crossed an odd number of times: %d' % sum(r['TODD'].values()))
    if r['TM']:
        tm = defaultdict(int)
        for (x, m), c in r['TM'].items():
            tm[m] += c
        print('   least crossings on a triangle chord: ' + ', '.join('%d: %d' % (m, tm[m]) for m in sorted(tm)))
        one = defaultdict(int)
        for (x, m), c in r['ONE'].items():
            one[m] += c
        print('   chords crossed exactly once, per drawing: ' + ', '.join('%d: %d' % (m, one[m]) for m in sorted(one)))
    return r


if __name__ == '__main__':
    for folder in sys.argv[1:]:
        report(folder)
        print()
