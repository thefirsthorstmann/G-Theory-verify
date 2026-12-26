"""The exchange description E_k on nine, twelve and fifteen marks (24 December 2026).

The program checks Definition 2.30 and Proposition 2.31 on nine, twelve and fifteen marks: for each k, whether the
lines with E_k are exactly the lines with the fewest crossings (P5), and the least k for which they are. Every
statement here is about the description of a drawn line, and "fewer crossings" compares one description with
another.

Builds on:
- Definition 2.30 (the exchange description);
- section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py: the setting, admissibility, the fast count of curves, X, N's fast
  form, the random admissible lines;
- section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open.py (the canonical form).

E_k: an admissible line has E_k when no exchange of at most k of its chords gives an admissible line with fewer
crossings. d(L), for an admissible line outside P5: the least number of chords whose exchange gives an admissible line
with fewer crossings. E_k is P5 together with the lines with d > k; k*(n) is the largest d over the admissible lines
outside P5 on n marks.

Runs, fixed in advance:
- 9 and 12 marks, every line: E_k from all pairs of admissible lines; E_2 and E_3 also by explicit enumeration of
  exchanges; the enumeration checked against the full list of lines; on 12 marks 2,000 descents (seed 20261226), each
  ending in E_3;
- 15 marks, the 1,530,168 admissible lines: R as in section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py; d on the lines of R outside P5 by numpy over chord sets; E_k;
  the explicit check of E_3 on 2,000 random admissible lines (seed 20261230, the picks of section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py) and on every line of E_3
  if there are at most 5,000; 500 descents (seed 20261229), each ending in E_3; N on the lines of R.
"""
import itertools
import random
import time
from collections import Counter

import numpy as np

import section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open as U
from section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks import (
    marks_off, curves_fast, admissible, crossing_pairs, chords_of, X_from, X_of, n_fast, adjacent_pairs,
    random_admissible, has_property, nm, dist, A9, B9, F15)

T0 = time.time()


def out(*a):
    print(*a, flush=True)


def stamp():
    return '%.1f s' % (time.time() - T0)


def chordset(line):
    L = len(line)
    s = set()
    for t in range(L):
        a, b = line[t], line[(t + 1) % L]
        s.add((a, b) if a < b else (b, a))
    return frozenset(s)


def exchanges(line):
    """Every line obtained by an exchange of two or three chords of the line, each once, with the number of chords
    exchanged: the reconnection of every pair of chords sharing no mark, and the four reconnections A B' C', A C B,
    A C B', A C' B of every triple. Exchanges of two chords come first."""
    line = tuple(line)
    m = len(line)
    base = chordset(line)
    seen = {}

    def add(c):
        cs = chordset(c)
        if cs != base and cs not in seen:
            seen[cs] = c

    for i in range(m - 1):
        for j in range(i + 2, m):
            if i == 0 and j == m - 1:
                continue
            add(line[:i + 1] + line[i + 1:j + 1][::-1] + line[j + 1:])
    for i in range(m - 2):
        for j in range(i + 1, m - 1):
            for l in range(j + 1, m):
                A = line[l + 1:] + line[:i + 1]
                B = line[i + 1:j + 1]
                C = line[j + 1:l + 1]
                add(A + B[::-1] + C[::-1])
                add(A + C + B)
                add(A + C + B[::-1])
                add(A + C[::-1] + B)
    return [(c, m - len(base & cs)) for cs, c in seen.items()]


def lowering(line, K, X, stop_at_first=False):
    """The exchanges of at most three chords that give an admissible line with fewer crossings: (line, chords, X)."""
    res = []
    for c, ex in exchanges(line):
        if admissible(c, K):
            Xc = X_of(c, K)
            if Xc < X:
                res.append((c, ex, Xc))
                if stop_at_first:
                    return res
    return res


def explicit_E(line, K, X):
    """(E_2, E_3) by explicit enumeration."""
    low = lowering(line, K, X)
    return (not any(ex == 2 for _, ex, _ in low)), (not low)


def descend3(line, K, rng):
    """Uniformly random exchanges of at most three chords that keep one stroke and lower X, until none is left: the
    distinct candidates in random order, the first that qualifies taken."""
    steps = 0
    X = X_of(line, K)
    while True:
        cands = exchanges(line)
        rng.shuffle(cands)
        nxt = None
        for c, ex in cands:
            if admissible(c, K):
                Xc = X_of(c, K)
                if Xc < X:
                    nxt, Xn = c, Xc
                    break
        if nxt is None:
            return line, steps
        assert Xn < X
        line, X = nxt, Xn
        steps += 1
        assert steps <= 10000


def popc(x):
    return bin(x).count('1')


# ------------------------------------------------------------------------------------ nine and twelve marks
def exhaustive(K, n_desc, seed):
    n = 3 * K
    M = marks_off(K)
    m = len(M)
    first, rest = M[0], M[1:]
    lines = [(first,) + p for p in itertools.permutations(rest) if p[0] < p[-1]]
    pairs = list(itertools.combinations(M, 2))
    assert len(pairs) <= 64
    bit = {p: 1 << t for t, p in enumerate(pairs)}

    def mask(line):
        v = 0
        for p in chordset(line):
            v |= bit[p]
        return v

    pm = [mask(l) for l in lines]
    masks = np.array(pm, dtype=np.uint64)
    adm = [t for t, l in enumerate(lines) if admissible(l, K)]
    X = {t: X_of(lines[t], K) for t in adm}
    # the enumeration of exchanges against the full list of lines
    checked = 0
    for t in adm:
        ov = np.bitwise_count(masks & masks[t])
        near = {lines[u] for u in np.nonzero(ov >= m - 3)[0] if u != t}
        ex = exchanges(lines[t])
        got = {U.canon(c) for c, e in ex}
        assert near == got, nm(lines[t])
        for c, e in ex:
            assert e == m - popc(pm[t] & mask(c)) and e in (2, 3)
            checked += 1
    xmin = min(X.values())
    p5 = sorted(t for t in adm if X[t] == xmin)
    am = masks[adm]
    ax = np.array([X[t] for t in adm])
    d = {}
    nearest = {}
    for t in adm:
        lower = np.nonzero(ax < X[t])[0]
        if len(lower) == 0:
            continue
        ov = np.bitwise_count(am[lower] & masks[t])
        best = int(ov.max())
        d[t] = m - best
        nearest[t] = adm[lower[int(np.argmax(ov))]]
    assert set(d) == set(adm) - set(p5)
    kstar = max(d.values()) if d else 0
    E = {k: set(p5) | {t for t in d if d[t] > k} for k in range(2, max(kstar, 3) + 1)}
    R = {t for t in adm if has_property(lines[t], K)}
    Nset = {t for t in adm if n_fast(lines[t], K, crossing_pairs(lines[t]))}
    # explicit E_2 and E_3
    for t in adm:
        e2, e3 = explicit_E(lines[t], K, X[t])
        assert e2 == (t in E[2]) and e3 == (t in E[3]), nm(lines[t])
    assert E[2] <= R
    out('== %d marks: every line (%d); admissible %d; the enumeration of exchanges equals, for every admissible line, the '
        'lines sharing at least m - 3 of its chords (%d candidates checked); E_2 and E_3 by explicit enumeration equal '
        'the distances [%s]' % (n, len(lines), len(adm), checked, stamp()))
    out('  P5: X = %d on %d lines: %s' % (xmin, len(p5), [nm(lines[t]) for t in p5]))
    out('  section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py property R: %d lines; N: %d lines' % (len(R), len(Nset)))
    out('  d over the admissible lines outside P5: %s' % dist(Counter(d.values())))
    for k in sorted(E):
        out('  E_%d: %d lines; X: %s; equal to P5: %s; equal to N: %s' % (
            k, len(E[k]), dist(Counter(X[t] for t in E[k])), E[k] == set(p5), E[k] == Nset))
    out('  k*(%d) = %d: the least k with E_k equal to P5' % (n, kstar))
    if len(E[3]) <= 30:
        out('  E_3 lines: %s' % sorted(nm(lines[t]) for t in E[3]))
    big = sorted((t for t in d if d[t] == kstar), key=lambda t: (X[t], nm(lines[t])))
    for t in big[:6]:
        u = nearest[t]
        out('    d = %d: %s (X = %d); a nearest line with fewer crossings %s (X = %d), sharing %d chords' % (
            d[t], nm(lines[t]), X[t], nm(lines[u]), X[u], m - d[t]))
    if K == 3:
        for t in adm:
            if nm(lines[t]) in B9:
                u = nearest[t]
                out('    B: %s d = %d, nearest with fewer crossings %s (X = %d)' % (nm(lines[t]), d[t], nm(lines[u]), X[u]))
    if n_desc:
        rng = random.Random(seed)
        stats = Counter()
        ends = Counter()
        steps_c = Counter()
        e3names = {lines[t] for t in E[3]}
        for _ in range(n_desc):
            s = random_admissible(K, rng, stats)
            e, st = descend3(s, K, rng)
            assert U.canon(e) in e3names
            ends[X_of(e, K)] += 1
            steps_c[st] += 1
        out('  %d descents (seed %d): every end lies in E_3; X at the end: %s; steps: %s [%s]' % (
            n_desc, seed, dist(ends), dist(steps_c), stamp()))
    return dict(n=n, adm=len(adm), p5=len(p5), xmin=xmin, R=len(R), N=len(Nset),
                E={k: len(v) for k, v in E.items()}, E3isP5=(E[3] == set(p5)), E3isN=(E[3] == Nset),
                kstar=kstar, dist=Counter(d.values()), E3N=len(E[3] & Nset))


# ----------------------------------------------------------------------------------------------- fifteen marks
def fifteen():
    K = 5
    n = 15
    M = marks_off(K)
    m = len(M)
    adj = adjacent_pairs(K)
    bad = set(adj) | {(b, a) for a, b in adj}
    nbrs = {x: [y for y in M if y != x and (x, y) not in bad] for x in M}
    first = M[0]
    close_ok = {x: (x, first) not in bad for x in M}
    BIT = [[0] * n for _ in range(n)]
    idx = 0
    for p in range(m):
        for q in range(p + 1, m):
            BIT[M[p]][M[q]] = BIT[M[q]][M[p]] = 1 << idx
            idx += 1
    nonadj = [(a, b) for a, b in itertools.combinations(M, 2) if (a, b) not in adj]
    assert len(nonadj) == 57
    B57 = [[0] * n for _ in range(n)]
    for t, (a, b) in enumerate(nonadj):
        B57[a][b] = B57[b][a] = 1 << t

    def mask66(line):
        v = 0
        for t in range(m):
            v |= BIT[line[t]][line[(t + 1) % m]]
        return v

    def mask57(line):
        v = 0
        for t in range(m):
            v |= B57[line[t]][line[(t + 1) % m]]
        return v

    store = bytearray()
    m57 = []
    set66 = set()
    path = [first] * m
    used = {x: False for x in M}
    used[first] = True

    def rec(depth, last):
        if depth == m:
            if path[1] < last and close_ok[last]:
                line = tuple(path)
                if curves_fast(line, K) == 1:
                    store.extend(line)
                    set66.add(mask66(line))
                    m57.append(mask57(line))
            return
        for y in nbrs[last]:
            if not used[y]:
                used[y] = True
                path[depth] = y
                rec(depth + 1, y)
                used[y] = False

    rec(1, first)
    nadm = len(m57)
    assert nadm == 1530168 and len(set66) == nadm
    masks = np.array(m57, dtype=np.uint64)
    del m57
    Xa = np.zeros(nadm, dtype=np.int16)
    inR = np.zeros(nadm, dtype=bool)
    Nflag = np.zeros(nadm, dtype=bool)
    for r in range(nadm):
        line = tuple(store[r * m:(r + 1) * m])
        ch = chords_of(line)
        pairs = crossing_pairs(line)
        Xa[r] = X_from(line, K, pairs)
        Nflag[r] = n_fast(line, K, pairs)
        mm = mask66(line)
        has = True
        for i, j in pairs:
            a, b = ch[i]
            c, dd = ch[j]
            if (((mm ^ BIT[a][b]) ^ BIT[c][dd]) | BIT[a][c] | BIT[b][dd]) in set66:
                has = False
                break
        inR[r] = has
    xmin = int(Xa.min())
    p5 = set(np.nonzero(Xa == xmin)[0].tolist())
    Ridx = np.nonzero(inR)[0].tolist()
    out('== 15 marks: admissible lines %d (as section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py and Lemma 2.23); P5: X = %d on %d lines; R: %d lines [%s]' % (
        nadm, xmin, len(p5), len(Ridx), stamp()))
    assert len(p5) == 15 and xmin == 23 and len(Ridx) == 3921
    order = np.argsort(Xa, kind='stable')
    sX = Xa[order]
    sM = masks[order]

    def dist_of(r):
        pl = int(np.searchsorted(sX, Xa[r], side='left'))
        if pl == 0:
            return None, None
        ov = np.bitwise_count(sM[:pl] & masks[r])
        a = int(np.argmax(ov))
        return m - int(ov[a]), int(order[a])

    d = {}
    nearest = {}
    for r in Ridx:
        if r in p5:
            continue
        d[r], nearest[r] = dist_of(r)
    kstar = max(max(d.values()), 2)
    out('  d over the lines of R outside P5 (every other admissible line outside P5 has d = 2): %s; k*(15) = %d [%s]' % (
        dist(Counter(d.values())), kstar, stamp()))
    E = {k: p5 | {r for r in d if d[r] > k} for k in range(2, max(kstar, 3) + 1)}
    Nall = set(np.nonzero(Nflag)[0].tolist())
    assert len(Nall) == 27
    Nset = Nall & set(Ridx)
    for k in sorted(E):
        out('  E_%d: %d lines; X: %s; equal to P5: %s; N lines in it: %d' % (
            k, len(E[k]), dist(Counter(int(Xa[r]) for r in E[k])), E[k] == p5, len(E[k] & Nset)))
    out('  N lines: %d, of them in R: %d; E_3 equal to N: %s' % (len(Nall), len(Nset), E[3] == Nall))

    def L(r):
        return tuple(store[r * m:(r + 1) * m])

    big = sorted((r for r in d if d[r] == kstar), key=lambda r: (int(Xa[r]), nm(L(r))))
    out('  lines with d = %d: %d; the first six:' % (kstar, len(big)))
    for r in big[:6]:
        u = nearest[r]
        out('    %s (X = %d); a nearest line with fewer crossings %s (X = %d), sharing %d chords' % (
            nm(L(r)), int(Xa[r]), nm(L(u)), int(Xa[u]), m - d[r]))
    # checks
    rng = random.Random(20261230)
    picks = [rng.randrange(nadm) for _ in range(2000)]
    agree = 0
    for r in picks:
        line = L(r)
        dr, _ = dist_of(r)
        e2, e3 = explicit_E(line, K, int(Xa[r]))
        if r in p5:
            assert e2 and e3
        else:
            assert e2 == (dr > 2) and e3 == (dr > 3)
            if not inR[r]:
                assert dr == 2
        assert e3 == (r in E[3])
        agree += 1
    out('  check: E_2 and E_3 by explicit enumeration equal the distances on %d random admissible lines (seed 20261230); '
        'every one outside R has d = 2 [%s]' % (agree, stamp()))
    if len(E[3]) <= 5000:
        for r in E[3]:
            e2, e3 = explicit_E(L(r), K, int(Xa[r]))
            assert e3
        out('  check: every line of E_3 (%d) has E_3 by explicit enumeration [%s]' % (len(E[3]), stamp()))
    e3m = {mask66(L(r)) for r in E[3]}
    rng = random.Random(20261229)
    stats = Counter()
    ends = Counter()
    steps_c = Counter()
    for _ in range(500):
        s = random_admissible(K, rng, stats)
        e, st = descend3(s, K, rng)
        assert mask66(e) in e3m
        ends[X_of(e, K)] += 1
        steps_c[st] += 1
    out('  500 descents (seed 20261229): every end lies in E_3; X at the end: %s; steps: %s [%s]' % (
        dist(ends), dist(steps_c), stamp()))
    return dict(n=n, adm=nadm, p5=len(p5), xmin=xmin, R=len(Ridx), N=len(Nall),
                E={k: len(v) for k, v in E.items()}, E3isP5=(E[3] == p5), E3isN=(E[3] == Nall),
                kstar=kstar, dist=Counter(d.values()), E3N=len(E[3] & Nset))


if __name__ == '__main__':
    r9 = exhaustive(3, 0, 0)
    out()
    r12 = exhaustive(4, 2000, 20261226)
    out()
    r15 = fifteen()
    out()
    out('SUMMARY: n | admissible | P5 (X, lines) | R | E_2 | E_3 | E_3 = P5 | E_3 = N | N lines in E_3 | k*(n)')
    for r in (r9, r12, r15):
        out('  %2d | %d | %d, %d | %d | %d | %d | %s | %s | %d | %d' % (
            r['n'], r['adm'], r['xmin'], r['p5'], r['R'], r['E'][2], r['E'][3], r['E3isP5'], r['E3isN'], r['E3N'],
            r['kstar']))
    out('  the least k with E_k equal to P5 on 9, 12 and 15 marks together: %d' % max(r['kstar'] for r in (r9, r12, r15)))
    out('done [%s]' % stamp())
