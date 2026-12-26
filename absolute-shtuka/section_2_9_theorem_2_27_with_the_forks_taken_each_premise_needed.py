"""Theorem 2.27 with its premises in the form the paper takes them (the vector drawn first, S read in places, C
as one placement): the selection and the need for each premise (24 December 2026). The program checks that the
premises select the line 1-4-2-8-5-7 with every switch open, and what remains when each premise is dropped.

Builds on section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py (per-mark switches), section_2_9_corollary_2_25_the_necessity_form_on_the_family.py (N), section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open.py (one stroke on 3k marks).

The premises: (S) exactly one proper sub-return through the start, read in places (the orbits of runs,
one for each divisor of n), the vector drawn through it; (V) every two chords of the vector share a mark; (C) the set
of marks the scalar passes has one placement under the maps of the circle that keep the vector; (U) the same switch at
every mark; (P3) no switch makes a crossing at its mark; (P4) one stroke; (N) every crossing of two line chords lies
at a vertex or at a gap, at most one at each gap; (P6) the mirror carries the line to itself.

Checked (stated before the first run):
1. S holds exactly when n = p^2 for a prime p (n = 2 to 400), and then the vector's marks are the p multiples of p.
2. V: a closed line through p marks has every two chords sharing a mark exactly when p = 3 (p = 3 to 8).
3. C on nine marks: of the 64 sets of marks off 3-6-9, exactly the empty set and all six have one placement.
4. The selection on nine marks with all premises: the line 1-4-2-8-5-7 with every switch open, alone.
5. Without U (P3 kept: open or closed at each mark, not all open): the figures on nine marks meeting the rest.
6. Without P3 (U kept: every switch crossed): the figures on nine marks meeting the rest.
7. Without P4 (every switch open): the lines meeting C, N and P6; the polygon 1-2-4-5-7-8 among them.
8. Without N: 1-4-2-8-5-7 and 1-5-2-8-4-7. Without P6: the three lines of A.
9. Without S: on eighteen marks the triangle 0-6-12 with 3-7-4-8-5-9-13-10-14-11-15-1-16-2-17 meets V, C, U, P3,
   P4, N and P6.
10. Without C (as invariance under the maps fixing the start): the quadrilaterals 1-4-8-5 and 2-4-7-5 with
   3-6-9 satisfy N and are kept by the mirror; their single stroke with every switch open, stated in Proposition
   2.29, is not recomputed here.
The marks are residues; the paper's 9 is 0.
"""
import time
from itertools import product

from section_2_9_library_the_drawings_of_definitions_2_1_and_2_2 import Drawing, closed_lines, line_str, chords_cross, polygon
from section_2_9_proposition_2_24_the_one_drawing_at_nine_and_eight_marks import setting
from section_2_9_library_the_candidates_on_the_family_of_settings import gaps_of
from section_2_9_corollary_2_25_the_necessity_form_on_the_family import toward, necessity
import section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open as U

T0 = time.time()


def n_holds(n, k, line):
    """N on the line's own chords (section_2_9_corollary_2_25_the_necessity_form_on_the_family.py's rule, without its one-stroke check)."""
    vec, rest, step = setting(n, k)
    L = len(line)
    lch = [tuple(sorted((line[i], line[(i + 1) % L]))) for i in range(L)]
    tw = {c: toward(c, vec) for c in lch}
    per_gap, ok = {}, True
    gaps = gaps_of(n, step)
    for i in range(len(lch)):
        for j in range(i + 1, len(lch)):
            c, e = lch[i], lch[j]
            if not chords_cross(c, e, n):
                continue
            at_vertex = tw[c] is not None and len(tw[c]) == 1 and tw[c] == tw[e]
            at_gap = []
            for gi, G in enumerate(gaps):
                Gs = set(G)
                if len(set(c) & Gs) != 1 or len(set(e) & Gs) != 1 or tw[c] is None or tw[e] is None:
                    continue
                vb, va = G[0] - 1, (G[-1] + 1) % n
                dc = 'after' if va in tw[c] else 'before' if vb in tw[c] else None
                de = 'after' if va in tw[e] else 'before' if vb in tw[e] else None
                if dc and de and dc != de:
                    at_gap.append(gi)
            if at_gap:
                for gi in at_gap:
                    per_gap[gi] = per_gap.get(gi, 0) + 1
            elif not at_vertex:
                ok = False
    return ok and all(v <= 1 for v in per_gap.values())


def mirror_keeps(line, n):
    L = len(line)
    ch = {frozenset((line[i], line[(i + 1) % L])) for i in range(L)}
    return {frozenset((-a) % n for a in c) for c in ch} == ch


# 1. S
for n in range(2, 401):
    divs = [d for d in range(1, n + 1) if n % d == 0]
    is_p2 = any(n == p * p and all(p % q for q in range(2, p)) for p in range(2, 21))
    assert (len(divs) == 3) == is_p2, n
print('1. exactly one proper sub-return through the start exactly at n = p^2 (n = 2 to 400)')

# 2. V
from itertools import permutations
for p in range(3, 9):
    ok_all = True
    for perm in permutations(range(1, p)):
        cyc = (0,) + perm
        ch = [frozenset((cyc[i], cyc[(i + 1) % p])) for i in range(p)]
        if not all(a & b for a in ch for b in ch):
            ok_all = False
    assert ok_all == (p == 3), p
print('2. every two chords of a closed line through p marks share a mark exactly at p = 3 (p = 3 to 8)')

# 3. C
n, vec = 9, (0, 3, 6)
maps = [lambda x, s=s, e=e: (e * x + s) % 9 for s in range(9) for e in (1, -1)]
keep = [f for f in maps if {f(v) for v in vec} == set(vec)]
assert len(keep) == 6
off = [1, 2, 4, 5, 7, 8]
one = []
for mask in range(64):
    S = frozenset(x for i, x in enumerate(off) if mask >> i & 1)
    if len({frozenset(f(x) for x in S) for f in keep}) == 1:
        one.append(sorted(S))
assert one == [[], off], one
print('3. one placement under the six maps keeping the circle and 3-6-9: the empty set and all six marks only')

# 4 to 8, nine marks
vec, rest, step = setting(9, 3)
lines = list(closed_lines(rest))
assert len(lines) == 60
full = []
for ln in lines:
    d = Drawing([vec, ln], n=9)
    if d.curves(('O',) * 9) == 1 and n_holds(9, 3, ln) and mirror_keeps(ln, 9):
        full.append(line_str(ln))
print('4. all premises:', full)
assert full == ['1-4-2-8-5-7']

noU = set()
for ln in lines:
    if not (n_holds(9, 3, ln) and mirror_keeps(ln, 9)):
        continue
    d = Drawing([vec, ln], n=9)
    for a in product('CO', repeat=9):
        if 'C' in a and d.curves(a) == 1:
            noU.add((line_str(ln), ''.join(a)))
print(f'5. without U (open or closed, not all open), meeting C, P3, P4, N, P6: {len(noU)} figures;',
      sorted(noU)[:6])

noP3 = sorted(line_str(ln) for ln in lines
              if Drawing([vec, ln], n=9).curves(('X',) * 9) == 1 and n_holds(9, 3, ln) and mirror_keeps(ln, 9))
print('6. without P3 (every switch crossed), meeting C, U, P4, N, P6:', noP3)

noP4 = sorted((line_str(ln), Drawing([vec, ln], n=9).curves(('O',) * 9)) for ln in lines
              if n_holds(9, 3, ln) and mirror_keeps(ln, 9))
print('7. without P4 (every switch open), meeting C, N, P6, with the number of curves:', noP4)
assert ('1-2-4-5-7-8', 4) in noP4

noN = sorted(line_str(ln) for ln in lines if Drawing([vec, ln], n=9).curves(('O',) * 9) == 1 and mirror_keeps(ln, 9))
noP6 = sorted(line_str(ln) for ln in lines if Drawing([vec, ln], n=9).curves(('O',) * 9) == 1 and n_holds(9, 3, ln))
print('8. without N:', noN, '; without P6:', noP6)
assert noN == ['1-4-2-8-5-7', '1-5-2-8-4-7'] and len(noP6) == 3

# 9. without S
line18 = (3, 7, 4, 8, 5, 9, 13, 10, 14, 11, 15, 1, 16, 2, 17)
assert sorted(line18) == [x for x in range(18) if x % 6]
assert U.is_one_stroke(line18, 6) and necessity(18, 3, line18) == (True, 48) and mirror_keeps(line18, 18)
print('9. without S: eighteen marks, 0-6-12 with', '-'.join(map(str, line18)),
      ': one stroke, every switch open, N, the mirror keeps it, 48 crossings')

# 10. without C
for q in ((1, 4, 8, 5), (2, 4, 7, 5)):
    L = len(q)
    chs = [tuple(sorted((q[i], q[(i + 1) % L]))) for i in range(L)]
    tri = [(0, 3), (3, 6), (0, 6)]
    X = sum(1 for i, a in enumerate(chs + tri) for b in (chs + tri)[i + 1:] if chords_cross(a, b, 9))
    print(f'10. without C: 3-6-9 with {"-".join(map(str, q))}: N {n_holds(9, 3, q)}, mirror {mirror_keeps(q, 9)}, '
          f'{X} crossings')
    assert n_holds(9, 3, q) and mirror_keeps(q, 9) and X == 9

print(f'\nruntime {time.time() - T0:.1f} s')
print('exit 0')
