"""The representatives of the orbits of closing pairs at 36, 60 and 84 with their class functions, and the 2,880
candidates at 84 tested at every placement and listed by orbits of placements: Theorem 13.4.1, steps 1 and 2
(25 December 2026; this version 26 December 2026).

The first version of this program printed "four candidates at every placement: True" after testing only the first
placement, in lexicographic order, of each of the fourteen orbits of placements at 84, and its total of 168 closing
pairs from the rows rested on the number of closing candidates being constant on each orbit, which it did not test.
This version tests all 720 placements; checks, for each placement and each of the 72 elements of the group, that the
element carries the class functions, the four candidates and the closing pairs at the placement onto those at its
image; and prints each line as what it tests. Its lines for 36, 60 and 84 and its 56 rows are those of the first
version.

Builds on: the paper text, for the criteria of Rules 13.4.7 to 13.4.9 and the conventions of Lemma 13.4.5(i); the
group's action (Lemma 13.4.41) and the four candidates (Lemma 13.4.15) are tested at 84 by this program, at every
placement. No other program is imported.

Conventions of the paper: at n = 9, 15, 21 the classes j (m = +-2^j modulo n), the representatives beta' = 1 (mod 3),
and the sign vector s = S (Lemma 13.4.5(i)). The group: rotations and reflections of the hexagon (places of j and s
together) and the shifts j -> j + h (the scaling by u = 2^h (mod n), u = 1 (mod 4), which fixes S). Closing by the
criteria proved in the paper text: Z + omega E4 = 0 at 36 (z_k = s_k omega^(t_k), beta'_k = 1 + 3t_k); at 60 and 84 the
class function A (A = G0 - G2 on Z/5 with r = 2 sigma_J.beta' at 60, A = G0 - G1 on Z/7 with r = 5 sigma_J.beta' at 84,
G_i the terms with |J| = i (mod 3), weights (-1)^E(J) s_J), constant off 0 or A(r) - A(0) = mu (r/q) off 0. The
representative printed for each orbit is a choice: for an orbit of closing pairs, its first pair (j, s) in the
lexicographic order of the integer tuples (-1 before +1); for an orbit of placements at 84, its first permutation in
lexicographic order. Any element of the orbit would serve, since the group keeps closing.

Pinned, all exact:
- the closing pairs number 270, 228 and 168 at 36, 60 and 84 (the totals of Rules 13.4.7, 13.4.8 and 13.4.9), over all
  3^6, 4^6 and 6^6 placements of classes with all 64 sign vectors; each orbit lies in the closing set, and the orbits
  cover it; one representative of each orbit, with its class function (Z and E4 at 36 as a + b omega; A at 60 and 84);
- at 84: the 168 closing pairs have six distinct classes, so their placements are among the 720 permutations of Z/6;
  at each of the 720 permutations each r = 1, ..., 6 receives exactly six of the 43 sets J with a nonzero coefficient,
  so A(r) is a sum of six signs whose product is (-1)^((6 - A(r))/2); at each of the 720 placements the sign vectors
  whose six-term products are constant on {1, 2, 4} and on {3, 5, 6} number exactly four (2,880 candidates in all), and
  each of the 168 closing pairs is one of the four candidates at its placement;
- for each of the 720 placements j and each of the 72 group elements g, with h the shift of g: A at (g j, g s) is A at
  (j, s) read at 3^h r, for all 64 sign vectors s; g carries the four candidates at j onto the four candidates at g j,
  and the closing pairs at j onto the closing pairs at g j;
- the 720 placements fall into 14 orbits (one of 12, one of 24, five of 36, seven of 72); the closing candidates summed
  over all 720 placements number 168 and are, as a set of pairs, the 168 closing pairs; their number is constant on each
  orbit; one row per orbit lists, at its first placement, the four candidates with A(0..6) and the decision of the
  criterion, and orbit size times the closing candidates of the row, summed over the 14 rows, is 168.
"""
import itertools
import numpy as np
from sympy import jacobi_symbol

PL = range(6)
SUBS = np.array(list(itertools.product([0, 1], repeat=6)), dtype=np.int64)
SIZES = SUBS.sum(axis=1)
EDGE = np.array([sum(int(x[k]) * int(x[(k + 1) % 6]) for k in PL) for x in SUBS])
SIGNS = np.array(list(itertools.product([1, -1], repeat=6)), dtype=np.int64)
W = 1 - 2 * (((SIGNS < 0).astype(np.int64) @ SUBS.T + EDGE[None, :]) % 2)
ok = True


def reps_of(n, nclass):
    out = []
    for j in range(nclass):
        v = pow(2, j, n)
        out.append(v if v % 3 == 1 else (-v) % n)
    return out


def dihedral():
    for r in range(6):
        for refl in (False, True):
            yield [(r - k) % 6 if refl else (r + k) % 6 for k in PL]


def orbit(j, s, nclass):
    out = set()
    for sh in range(nclass):
        j2 = tuple((x + sh) % nclass for x in j)
        for idx in dihedral():
            out.add((tuple(j2[i] for i in idx), tuple(s[i] for i in idx)))
    return out


def class_fn(beta, q, mult, drop):
    x = 2 * (SUBS @ beta) - int(beta.sum())
    rr = (mult * x) % q
    coef = np.where(SIZES % 3 == 0, 1, np.where(SIZES % 3 == drop, -1, 0))
    oh = np.zeros((64, q), dtype=np.int64)
    oh[np.arange(64), rr] = coef
    return W @ oh


def criterion(A, q):
    chi = np.array([0] + [int(jacobi_symbol(x, q)) for x in range(1, q)])
    rat = np.all(A[:, 1:] == A[:, [1]], axis=1)
    leg = np.all((A[:, 1:] - A[:, [0]]) == chi[None, 1:] * (A[:, [1]] - A[:, [0]]), axis=1)
    return rat, leg


def braced(t):
    return '{' + ', '.join(str(x) for x in t) + '}'


def sign_word(s):
    return "".join("+" if v > 0 else "-" for v in s)


# 36
def mul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)
Wp = [(1, 0), (0, 1), (-1, -1)]
reps9 = reps_of(9, 3)                       # j -> beta' : 1, 7, 4  (t = 0, 2, 1)
tj = [(b - 1) // 3 for b in reps9]
closing36 = {}
for j in itertools.product(range(3), repeat=6):
    t = [tj[x] for x in j]
    for s in itertools.product([1, -1], repeat=6):
        z = [(s[k] * Wp[t[k]][0], s[k] * Wp[t[k]][1]) for k in PL]
        Z = (sum(v[0] for v in z), sum(v[1] for v in z))
        E4 = (0, 0)
        for k, l in itertools.combinations(PL, 2):
            pr = (1, 0)
            for m in PL:
                if m not in (k, l):
                    pr = mul(pr, z[m])
            sg = -1 if (l - k) % 6 in (1, 5) else 1
            E4 = (E4[0] + sg * pr[0], E4[1] + sg * pr[1])
        wE = mul((0, 1), E4)
        if Z[0] + wE[0] == 0 and Z[1] + wE[1] == 0:
            closing36[(j, s)] = (Z, E4)
seen = set(); reps = []
for key in sorted(closing36):
    if key in seen:
        continue
    o = orbit(key[0], key[1], 3)
    ok &= o <= set(closing36)
    seen |= o
    reps.append((key, len(o)))
ok &= len(closing36) == 270 and sum(n for _, n in reps) == 270
print(f'36: closing pairs {len(closing36)} (270); orbits {len(reps)}; one representative of each (classes j, sign vector s, orbit size, Z and E4 as a + b omega):')
for (j, s), n in reps:
    Z, E4 = closing36[(j, s)]
    print(f'      j = {j}  s = {sign_word(s)}  {n:3d}  Z = {Z[0]} + {Z[1]} w,  E4 = {E4[0]} + {E4[1]} w')

# 60 and 84
CLOSING = {}
for n, nclass, q, mult, drop, expect in ((15, 4, 5, 2, 2, 228), (21, 6, 7, 5, 1, 168)):
    R = reps_of(n, nclass)
    closing = {}
    for j in itertools.product(range(nclass), repeat=6):
        beta = np.array([R[x] for x in j], dtype=np.int64)
        A = class_fn(beta, q, mult, drop)
        rat, leg = criterion(A, q)
        for ai in np.nonzero(rat | leg)[0]:
            closing[(j, tuple(int(v) for v in SIGNS[ai]))] = ('rational' if rat[ai] else 'character', [int(v) for v in A[ai]])
    seen = set(); reps = []
    for key in sorted(closing):
        if key in seen:
            continue
        o = orbit(key[0], key[1], nclass)
        ok &= o <= set(closing)
        seen |= o
        reps.append((key, len(o)))
    ok &= len(closing) == expect and sum(m for _, m in reps) == expect
    print(f'{4 * n}: closing pairs {len(closing)} ({expect}); orbits {len(reps)}; one representative of each (classes j, s, orbit size, branch, A(0..{q - 1})):')
    for (j, s), m in reps:
        br, A = closing[(j, s)]
        print(f'      j = {j}  s = {sign_word(s)}  {m:3d}  {br:9s} {A}')
    CLOSING[4 * n] = closing

# 84: the candidates at every placement, the group at every placement, and the orbits of placements
closing84 = CLOSING[84]
R = reps_of(21, 6)
SQ, NSQ = (1, 2, 4), (3, 5, 6)                  # the squares and the non-squares modulo 7
SHIFT_BASE = 3   # j -> j + 1 multiplies beta' by -2 modulo 21, so r by 5 modulo 7, and A is read at 5^-1 r = 3 r
COEF7 = np.where(SIZES % 3 == 0, 1, np.where(SIZES % 3 == 1, -1, 0))
SIDX = {tuple(int(v) for v in SIGNS[ai]): ai for ai in range(64)}
GROUP = [(h, idx) for h in range(6) for idx in dihedral()]
N_POS = len({tuple(idx) for _, idx in GROUP})
ROWS_OF = {}                                   # sign vector index ai at j  ->  index of g s at g j
for h, idx in GROUP:
    ROWS_OF[(h, tuple(idx))] = np.array([SIDX[tuple(int(SIGNS[ai][i]) for i in idx)] for ai in range(64)])
COLS_OF = {h: np.array([(pow(SHIFT_BASE, h, 7) * r) % 7 for r in range(7)]) for h in range(6)}


def act(g, j):
    h, idx = g
    return tuple((j[i] + h) % 6 for i in idx)


PERMS = list(itertools.permutations(range(6)))
INFO = {}
six_terms = True
for j in PERMS:
    beta = np.array([R[x] for x in j], dtype=np.int64)
    rr = (5 * (2 * (SUBS @ beta) - int(beta.sum()))) % 7
    six_terms &= all(int(np.count_nonzero((rr == r) & (COEF7 != 0))) == 6 for r in range(1, 7))
    A = class_fn(beta, 7, 5, 1)
    par = ((6 - A[:, 1:]) // 2) % 2                     # parity of the number of minus terms at r = 1..6
    cand = frozenset(ai for ai in range(64) if len({int(par[ai, r - 1]) for r in SQ}) == 1 and len({int(par[ai, r - 1]) for r in NSQ}) == 1)
    rat, leg = criterion(A, 7)
    close = frozenset(int(ai) for ai in np.nonzero(rat | leg)[0])
    INFO[j] = (A, cand, close, rat, leg)

distinct = all(len(set(j)) == 6 for (j, s) in closing84)
four_every = all(len(INFO[j][1]) == 4 for j in PERMS)
n_cand = sum(len(INFO[j][1]) for j in PERMS)
closing_are_cand = distinct and all(SIDX[s] in INFO[j][1] for (j, s) in closing84)
ok &= distinct and six_terms and four_every and n_cand == 2880 and closing_are_cand
print(f'84, placements: the {len(closing84)} closing pairs above (all 6^6 = 46,656 placements of classes with all 64 sign vectors) have six distinct classes: {distinct}; their placements are among the 720 permutations of the six classes')
print(f'84, six terms: at each of the {len(PERMS)} placements each r = 1, ..., 6 receives exactly six of the {int(np.count_nonzero(COEF7))} sets J with a nonzero coefficient: {six_terms}')
print(f'84, candidates: at each of the {len(PERMS)} placements the sign vectors whose six-term products (-1)^((6 - A(r))/2) are constant on {braced(SQ)} and on {braced(NSQ)} number exactly four: {four_every}; candidates in all: {n_cand} (2880)')
print(f'84, candidates: each of the {len(closing84)} closing pairs is one of the four candidates at its placement: {closing_are_cand}')

A_law = cand_law = close_law = True
for j in PERMS:
    A, cand, close = INFO[j][0], INFO[j][1], INFO[j][2]
    for g in GROUP:
        h, idx = g
        gj = act(g, j)
        rows_g = ROWS_OF[(h, tuple(idx))]
        A_law &= bool(np.array_equal(INFO[gj][0][rows_g, :], A[:, COLS_OF[h]]))
        cand_law &= frozenset(int(rows_g[ai]) for ai in cand) == INFO[gj][1]
        close_law &= frozenset(int(rows_g[ai]) for ai in close) == INFO[gj][2]
ok &= A_law and cand_law and close_law
print(f'84, the group ({len(GROUP)} elements: the shifts j -> j + h, h = 0, ..., 5, with the {N_POS} rotations and reflections), at each of the {len(PERMS)} placements j and for each element g:')
print(f'      A at (g j, g s) equals A at (j, s) read at {SHIFT_BASE}^h r, for all 64 sign vectors s: {A_law}')
print(f'      g carries the four candidates at j onto the four candidates at g j: {cand_law}')
print(f'      g carries the closing pairs at j onto the closing pairs at g j: {close_law}')

place_seen = set()
rows = []
for j in PERMS:
    if j in place_seen:
        continue
    orb = {act(g, j) for g in GROUP}
    place_seen |= orb
    rows.append((j, orb))
sizes = sorted(len(orb) for _, orb in rows)
close_cand_all = {(j, tuple(int(v) for v in SIGNS[ai])) for j in PERMS for ai in INFO[j][1] & INFO[j][2]}
equal_to_enum = close_cand_all == set(closing84)
const_on_orbits = all(len({len(INFO[x][1] & INFO[x][2]) for x in orb}) == 1 for _, orb in rows)
total_rows = sum(len(orb) * len(INFO[j][1] & INFO[j][2]) for j, orb in rows)
ok &= len(place_seen) == 720 and len(rows) == 14 and sizes == [12, 24] + [36] * 5 + [72] * 7
ok &= len(close_cand_all) == 168 and equal_to_enum and const_on_orbits and total_rows == 168
print(f'84, orbits: the {len(place_seen)} placements fall into {len(rows)} orbits under the group, of sizes {sizes}')
print(f'84, totals: closing candidates summed over all 720 placements: {len(close_cand_all)} (168); equal, as a set of pairs, to the {len(closing84)} closing pairs above: {equal_to_enum}')
print(f'84, totals: the number of closing candidates is constant on each orbit: {const_on_orbits}; orbit size times the closing candidates at the first placement of the orbit, summed over the {len(rows)} orbits: {total_rows} (168)')
print(f'84: one row per orbit, at its first placement in lexicographic order, with its four candidates, A(0..6) and the decision of the criterion:')
for j, orb in rows:
    A, cand, close, rat, leg = INFO[j]
    print(f'   placement j = {j} (orbit {len(orb)}):')
    for ai in sorted(cand):
        Ai = [int(v) for v in A[ai]]
        d = ('closes, ' + ('rational' if rat[ai] else 'character')) if (rat[ai] or leg[ai]) else 'fails'
        print(f'      s = {sign_word(SIGNS[ai])}  A(0..6) = {Ai}  {d}')
print('ALL HOLD:', ok)
