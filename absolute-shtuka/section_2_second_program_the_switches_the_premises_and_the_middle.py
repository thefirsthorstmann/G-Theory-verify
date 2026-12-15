"""Checks Propositions 2.8, 2.9, 2.15, 2.16 and 2.17 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program on the figure of nine marks, with Definition 2.2 written afresh; it shares no code with the first
programs. Exact (integers and cyclic order); floating point only for the position of the middle crossing, printed beside
its exact value.
- P28: Proposition 2.8 in the setting of the triangle 3-6-9 and the 60 lines through the six other marks.
- P28 with each premise dropped, in three universes: the 60 lines; the 59 lines of Definition 2.3, whose scalar is not a
  polygon, so the convex hexagon is excluded; and, for P1, the 84 x 60 figures and every drawing of Definition 2.2.
- P29 (Proposition 2.9), P215 (Proposition 2.15), P216 (Proposition 2.16) and T217 (Proposition 2.17; the label follows
  an earlier numbering): the unit on closing, the middle, the periods of level seven, the completions of 2.999997, the
  pair identity and the symmetric completions for odd p < 30, bases 2 to 12, n <= 4.

Exit status 0 when every check holds. Runtime about 12 seconds.
"""
import itertools, math, sys
from fractions import Fraction

OUT = []
def claim(tag, text, ok):
    OUT.append(bool(ok)); print(("HOLDS  " if ok else "FAILS  ") + tag + "  " + text)

N = 9
def alt(a, b, c, d):
    if len({a, b, c, d}) < 4: return False
    lo, hi = min(a, b), max(a, b)
    return (lo < c < hi) != (lo < d < hi)
def sides(c): return [(c[i], c[(i + 1) % len(c)]) for i in range(len(c))]
def lines_through(marks):
    m0, rest = marks[0], marks[1:]
    for perm in itertools.permutations(rest):
        if perm[0] > perm[-1]: continue
        yield (m0,) + perm

def analyse(cycles, switch):
    """cycles: closed lines covering all marks 1..N; switch: dict mark -> 'o', 'c' or 'x'.
    Returns (number of closed curves, chord crossings + crossed switches). Ends at a mark: F (arc to k+1), B (arc to k-1),
    and the two chords; the nearer chord is the one whose far end is fewer marks ahead (clockwise)."""
    chords = [s for c in cycles for s in sides(c)]
    at = {k: [] for k in range(1, N + 1)}
    for i, (a, b) in enumerate(chords):
        at[a].append((i, b)); at[b].append((i, a))
    pair = {}
    for k in range(1, N + 1):
        (i1, f1), (i2, f2) = at[k]
        d1, d2 = (f1 - k) % N, (f2 - k) % N
        near, far = (('c', i1), ('c', i2)) if d1 < d2 else (('c', i2), ('c', i1))
        F, B = ('F',), ('B',)
        s = switch[k]
        P = [(F, B), (near, far)] if s == 'c' else ([(F, near), (far, B)] if s == 'o' else [(F, far), (near, B)])
        for u, v in P:
            pair[(k, u)] = (k, v); pair[(k, v)] = (k, u)
    def other_end(k, slot):
        if slot == ('F',): return (k % N + 1, ('B',))
        if slot == ('B',): return ((k - 2) % N + 1, ('F',))
        i = slot[1]; a, b = chords[i]
        return (b if k == a else a, slot)
    seen, curves = set(), 0
    for start in list(pair):
        if start in seen: continue
        curves += 1; cur = start
        while cur not in seen:
            seen.add(cur); nxt = other_end(*cur); seen.add(nxt); cur = pair[nxt]
    cross = sum(alt(*chords[i], *chords[j]) for i in range(len(chords)) for j in range(i + 1, len(chords)))
    return curves, cross + sum(1 for k in switch if switch[k] == 'x')

ALLOPEN = {k: 'o' for k in range(1, N + 1)}
TRI = (3, 6, 9); SIX = [1, 2, 4, 5, 7, 8]; HEX = (1, 2, 4, 5, 7, 8)
L60 = list(lines_through(SIX)); assert len(L60) == 60
def canon(c):
    k = c.index(min(c)); f = c[k:] + c[:k]; r = (f[0],) + tuple(reversed(f[1:]))
    return min(f, r)
def name(c): return "".join(map(str, canon(c)))
A = {"142857", "147528", "174258"}; B = {"147285", "148527", "152847"}

# ---------------------------------------------------------------- P28 with all five premises
res = {name(L): analyse([L, TRI], ALLOPEN) for L in L60}
one = {k: v for k, v in res.items() if v[0] == 1}
claim("P28", f"triangle 3-6-9, every point open: one-stroke lines {sorted(one)}; crossings A {sorted({one[k][1] for k in A})}, "
      f"B {sorted({one[k][1] for k in B})}", set(one) == A | B and all(one[k][1] == 15 for k in A) and all(one[k][1] == 19 for k in B))
selfx = {k: sum(alt(*s, *t) for s, t in itertools.combinations(sides(tuple(map(int, k))), 2)) for k in one}
span = lambda k: sum(min((b - a) % N, (a - b) % N) for a, b in sides(tuple(map(int, k))))
claim("P28-span", f"self-crossings A {sorted({selfx[k] for k in A})} B {sorted({selfx[k] for k in B})}; spans A "
      f"{sorted({span(k) for k in A})} B {sorted({span(k) for k in B})}",
      {selfx[k] for k in A} == {3} and {selfx[k] for k in B} == {7} and {span(k) for k in A} == {16} and {span(k) for k in B} == {20})

def drop(universe, mode):
    """mode: 'P2' switches in {o, c}; 'P3' in {o, x}; 'P4' all open, any curves; 'P5' all open, one stroke, no minimum."""
    best, rows = None, []
    for cyc in universe:
        if mode == 'P4':
            cv, cr = analyse(cyc, ALLOPEN); cand = [(cr, 0)]
        elif mode == 'P5':
            cv, cr = analyse(cyc, ALLOPEN); cand = [(cr, 0)] if cv == 1 else []
        else:
            alt_s = 'c' if mode == 'P2' else 'x'; cand = []
            for bits in itertools.product('o' + alt_s, repeat=N):
                sw = dict(zip(range(1, N + 1), bits)); cv, cr = analyse(cyc, sw)
                if cv == 1: cand.append((cr, bits.count(alt_s)))
        for cr, k in cand: rows.append((cr, k, cyc))
    if mode == 'P5': return rows
    m = min(r[0] for r in rows)
    win = {}
    for cr, k, cyc in rows:
        if cr == m:
            key = tuple(name(c) for c in cyc); win[key] = min(win.get(key, 99), k)
    return m, win

U60 = [[L, TRI] for L in L60]
U59 = [[L, TRI] for L in L60 if canon(L) != HEX]
for U, tag in ((U60, "U60"), (U59, "U59")):
    for mode in ('P2', 'P3', 'P4'):
        m, win = drop(U, mode)
        print(f"     {tag} without {mode}: fewest crossings {m}, by {sorted(win.items())[:6]}{' ...' if len(win) > 6 else ''}"
              f" ({len(win)} drawings; value = fewest {'closed' if mode == 'P2' else 'crossed' if mode == 'P3' else ''} switches)")
        if tag == "U60":
            claim(f"P28-{mode}-U60", f"paper's universe without {mode}: the convex hexagon alone at {m}",
                  set(win) == {(name(HEX), '369')} and m == (9 if mode == 'P3' else 6) and (mode != 'P2' or win[(name(HEX), '369')] == 3))
        else:
            sel = {k[0] for k in win}
            claim(f"P28-{mode}-U59", f"Definition 2.3's universe without {mode}: fewest {m}, selected lines {sorted(sel)}; "
                  f"A selected: {sel == A}", sel != A)
U5040 = [[L, T] for T in itertools.combinations(range(1, 10), 3)
         for L in lines_through([k for k in range(1, 10) if k not in T])]
r = drop(U5040, 'P5'); m = min(x[0] for x in r); win = sorted({tuple(name(c) for c in x[2]) for x in r if x[0] == m})
claim("P28-P1", f"paper's 5040 without P1: {len(r)} one-stroke, fewest {m} by {len(win)} figures, e.g. {win[0]}",
      len(r) == 216 and m == 11 and len(win) == 9 and ("286479", "135") in win)
U4956 = [[L, T] for L, T in U5040 if canon(L) != tuple(sorted(L))]
r = drop(U4956, 'P5'); m2 = min(x[0] for x in r); win2 = sorted({tuple(name(c) for c in x[2]) for x in r if x[0] == m2})
claim("P28-P1-U", f"same with the scalar not a polygon (4956 figures): fewest {m2} by {len(win2)} figures", m2 == 11)
# every drawing of Definition 2.2: closed lines of >= 3 marks covering the nine marks
def partitions(s):
    if not s: yield []; return
    first, rest = s[0], s[1:]
    for k in range(2, len(rest) + 1):
        for comb in itertools.combinations(rest, k):
            left = [x for x in rest if x not in comb]
            for p in partitions(left): yield [(first,) + comb] + p
ALLD = []
for part in partitions(list(range(1, 10))):
    if any(len(b) < 3 for b in part): continue
    for cycs in itertools.product(*[list(lines_through(list(b))) for b in part]): ALLD.append(list(cycs))
r = drop(ALLD, 'P5'); m3 = min(x[0] for x in r); win3 = sorted({tuple(sorted(name(c) for c in x[2])) for x in r if x[0] == m3})
print(f"     all {len(ALLD)} drawings of Definition 2.2, every point open, one stroke: {len(r)}; fewest {m3} by {win3[:6]}")
claim("P28-P1-all", f"over all {len(ALLD)} drawings, P2-P5 do not select the enneagram (fewest {m3} < 15)", m3 < 15)

# ---------------------------------------------------------------- P29, P215, P216, T217
units = [1, 2, 4, 5, 7, 8]
first_one = lambda o: next(j for j in range(1, 7) if sum(o[:j]) % 9 == 0)
late = [o for o in itertools.permutations(units) if first_one(o) == 6]
midy = [o for o in itertools.permutations(units) if all(o[j + 3] == 9 - o[j] for j in range(3))]
claim("P29", f"orders reaching 1 only at the sixth mark: {len(late)} of 720; mirror orders {len(midy)}, all among them",
      len(late) == 480 and len(midy) == 48 and all(o in late for o in midy))
import mpmath as mp
mp.mp.dps = 50
pos = lambda k: (mp.sin(2 * mp.pi * k / 9), mp.cos(2 * mp.pi * k / 9))
def meet(c, d):
    (x1, y1), (x2, y2), (x3, y3), (x4, y4) = pos(c[0]), pos(c[1]), pos(d[0]), pos(d[1])
    den = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
    t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / den
    return (x1 + t * (x2 - x1), y1 + t * (y2 - y1))
L = (1, 4, 2, 8, 5, 7); chords = sides(L) + sides(TRI)
X = [(c, d) for c, d in itertools.combinations(chords, 2) if alt(*c, *d)]
mir = lambda c: tuple(sorted(((9 - c[0]) % 9 or 9, (9 - c[1]) % 9 or 9)))
key = lambda c, d: frozenset([tuple(sorted(c)), tuple(sorted(d))])
fixed = [(c, d) for c, d in X if key(mir(c), mir(d)) == key(c, d)]
on_axis = [(c, d) for c, d in X if abs(meet(c, d)[0]) < mp.mpf(10) ** -40]
y = meet((2, 8), (7, 1))[1]; exact = mp.sin(mp.pi * 2 / 3) / (mp.sin(mp.pi * 4 / 9) + mp.sin(mp.pi * 2 / 9))
claim("P215", f"15 crossings: {len(X)}; mirror-fixed {[(c, d) for c, d in fixed]}; on the axis {len(on_axis)}; y = {mp.nstr(y, 12)}"
      f" = 1/(2cos20) = sin120/(sin80+sin40), and 2cos20 is a root of x^3 - 3x - 1",
      len(X) == 15 and len(fixed) == 1 and len(on_axis) == 1 and abs(y - 1 / (2 * mp.cos(mp.pi / 9))) < mp.mpf(10) ** -45
      and abs(y - exact) < mp.mpf(10) ** -45 and abs((2 * mp.cos(mp.pi / 9)) ** 3 - 3 * 2 * mp.cos(mp.pi / 9) - 1) < mp.mpf(10) ** -45)
claim("P215c", "no rotation carries {1,2,4} onto {5,7,8}", all({(x + t - 1) % 9 + 1 for x in (1, 2, 4)} != {5, 7, 8} for t in range(9)))
# P216 in Z[x]/(Phi_7), exact
def mulmod(a, b):
    r = [0] * 13
    for i, x in enumerate(a):
        for j, y_ in enumerate(b): r[i + j] += x * y_
    for k in range(12, 6, -1):          # x^7 = 1, then reduce by 1 + x + ... + x^6 = 0
        r[k - 7] += r[k]; r[k] = 0
    r = r[:7]; c = r[6]; return [r[i] - c for i in range(6)] + [0]
def el(exps): v = [0] * 7; [v.__setitem__(e, v[e] + 1) for e in exps]; c = v[6]; return [v[i] - c for i in range(6)] + [0]
e0, e1 = el([1, 2, 4]), el([3, 5, 6])
prod = mulmod(e0, e1); diff = [a - b for a, b in zip(e0, e1)]; sq = mulmod(diff, diff)
claim("P216", f"e0 e1 = {prod[0]}, (e0 - e1)^2 = {sq[0]} (constants), e0 + e1 = -1",
      prod == [2, 0, 0, 0, 0, 0, 0] and sq == [-7, 0, 0, 0, 0, 0, 0] and [a + b for a, b in zip(e0, e1)] == [-1, 0, 0, 0, 0, 0, 0])
# which odd p = 3 mod 4 have 2 split in Q(sqrt -p): -p = 1 mod 8, i.e. p = 7 mod 8 (the exchange of two primes over 2)
claim("P216-2", "for p = 3 mod 4 two primes over 2 exist in Q(sqrt -p) exactly when p = 7 mod 8 (11, 19, 43 have one)",
      all(((-p) % 8 == 1) == (p % 8 == 7) for p in range(3, 200, 4)))
# T217
fr = [Fraction(10 ** 6 * r // 7, 10 ** 6) for r in range(1, 7)]
claim("T217-a", f"six sevenths cut to six places sum to {float(sum(fr))}, each pair to 0.999999",
      sum(fr) == Fraction(2999997, 10 ** 6) and all(fr[r - 1] + fr[6 - r] == Fraction(999999, 10 ** 6) for r in range(1, 4)))
comp = list(itertools.product((0, 1), repeat=6)); reach = [c for c in comp if sum(c) == 3]
sym = [c for c in reach if all(c[r] == c[5 - r] for r in range(3))]
onepair = [c for c in reach if all(c[r] + c[5 - r] == 1 for r in range(3))]
claim("T217-b", f"64 completions, {len(reach)} reach 3, {len(sym)} symmetric, {len(onepair)} one per pair, {len(reach) - len(onepair)} neither",
      len(comp) == 64 and len(reach) == 20 and not sym and len(onepair) == 8)
ok = True
for p in [3, 5, 7, 11, 13, 17, 19, 23, 29]:
    for Bs in range(2, 13):
        if Bs % p == 0: continue
        for n in range(1, 5):
            tr = [Bs ** n * r // p for r in range(1, p)]
            ok &= all(tr[r - 1] + tr[p - r - 1] == Bs ** n - 1 for r in range(1, p))
            reachable = any(sum(2 * t for t in c) == (p - 1) // 2 for c in itertools.product((0, 1), repeat=(p - 1) // 2))
            ok &= reachable == (p % 4 == 1)
claim("T217-c", "pair identity and symmetric reachability (exactly p = 1 mod 4) for odd p < 30, bases 2..12, n <= 4", ok)
print(f"\n{sum(OUT)} of {len(OUT)} hold")
sys.exit(0 if all(OUT) else 1)
