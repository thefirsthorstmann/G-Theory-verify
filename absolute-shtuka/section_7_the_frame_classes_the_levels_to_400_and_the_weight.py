"""Checks Proposition 6.3, Proposition 7.4, Theorem 7.7, Remark 7.8, Propositions 8.1 and 8.3, Proposition 9.3 and Lemma 9.5 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

Uses the helper module walk_library_zeta28_and_frames.py, which must lie in the same folder: arithmetic in Z[zeta_28]
modulo the 28th cyclotomic polynomial, the 24 rotations of the cube as unit quaternions, the letters exp(i pi m/N sigma)
with the product taken left to right, and the exact negative lift of the complements.
- B1 (Proposition 6.3): phi(N) = 6 exactly at 7, 9, 14, 18 to 20,000; no pair (N, b) to 2000 with ord(b) = phi(N) = 6 and
  b^3 != -1; the rivals (37, 10) and (11, 10).
- B2 (Proposition 7.4): of the 2304 words at (7, 10), exact in Z[zeta_28], exactly the 48 matched ones have a rational
  trace, and exactly they have a trace sigma_b leaves unchanged; all -5/8.
- B3 (Remark 7.8): 8 tr V for the five frame classes at 7, 9, 14 and 18, both generators, whole within 1e-9.
- B4 (Theorem 7.7(a)): Phi_n(-1) is odd for every n from 3 to 400 not a power of 2, so 1 + eta is a unit over 2 (the
  values are formed in floating point and checked to be whole); the levels to 400 with a six-letter complement division
  are 222, with 594 pairs (N, b), none a power of 2.
- B5: the weight 6/f against the number of places over 2 at 7, 9, 13, 21 and 63 (Proposition 9.8 at 7 and 9).
- B6 (Proposition 9.3, Lemma 9.5): 8V at level 7 has characteristic polynomial y^2 + 5y + 64 with root valuations 0 and 6
  at 2; the lemma d(L, gL) >= the eigenvalue gap on 20,000 random integer matrices.
- B7 (Propositions 8.1 and 8.3): the bases 3, 10, 17, 24, 31 write the same walk at 7; at (13, 10) the two cycles' cleared
  traces sum to -7 with odd norm; 63 divides b^6 - 1 for every b to 10,000 prime to 21.

The step V of the paper is written U in the output. Exit status 0 when every check holds. Runtime about 1 second.
"""
import math, sys, random, itertools
from collections import Counter, defaultdict
from walk_library_zeta28_and_frames import *

OUT, TAGS = [], []
def claim(tag, text, ok):
    OUT.append(bool(ok)); TAGS.append(tag); print(f"{'HOLDS' if ok else 'FAILS'}  [{tag}] {text}")
def order(b, N):
    if math.gcd(b, N) != 1: return 0
    k, x = 1, b % N
    while x != 1: x = x * b % N; k += 1
    return k
LIM = 20000; PHI = list(range(LIM + 1))
for p in range(2, LIM + 1):
    if PHI[p] == p:
        for q in range(p, LIM + 1, p): PHI[q] -= PHI[q] // p

# B1
phi6 = [N for N in range(3, LIM + 1) if PHI[N] == 6]
bad = [(N, b) for N in range(3, 2001) if PHI[N] == 6 for b in range(2, N) if order(b, N) == 6 and pow(b, 3, N) != N - 1]
claim("B1", f"phi(N) = 6 exactly at {phi6} to {LIM}; no (N, b) to 2000 with ord = phi = 6 and b^3 != -1 ({len(bad)}); "
      f"(37, 10) and (11, 10) also fail clause 3 (orders {order(10, 37)}, {order(10, 11)} against phi {PHI[37]}, {PHI[11]})",
      phi6 == [7, 9, 14, 18] and not bad and order(10, 37) != PHI[37] and order(10, 11) != PHI[11])

# B2: the 2304 literal assignments at (7, 10), exact in Z[zeta_28]
halves = [(p, s) for p in itertools.permutations('xyz') for s in itertools.product((1, -1), repeat=3)]
def half(ms, h): 
    M = None
    for m, ax, s in zip(ms, h[0], h[1]):
        L = letter2(m, ax, s); M = L if M is None else mm2(M, L)
    return M
A = {h: half((1, 3, 2), h) for h in halves}; B = {h: half((-1, -3, -2), h) for h in halves}
rat, fixed, vals = set(), set(), Counter()
for h1 in halves:
    for h2 in halves:
        T = tr2(A[h1], B[h2])
        if not any(T[1:]): rat.add((h1, h2))
        if galois(T, 17) == T: fixed.add((h1, h2))
        if h1 == h2: vals[T[0] if not any(T[1:]) else 'irr'] += 1
matched = {(h, h) for h in halves}
kinds = Counter('axes kept, a sense changed' if h1[0] == h2[0] else 'axes changed' for h1 in halves for h2 in halves if h1 != h2)
print(f"       B2: rational {len(rat)}, sigma_b-fixed {len(fixed)}, matched {len(matched)}; 64 tr U on the matched {dict(vals)}; unmatched kinds {dict(kinds)}")
claim("B2", "of 2304 assignments at (7, 10), exactly the 48 matched (letter j+3 with the axis and sense of letter j) have a rational "
      "trace, and exactly they have a trace sigma_b leaves unchanged; all are -5/8; the other 2256 are 336 with a sense changed and 1920 with the axes changed",
      len(halves) ** 2 == 2304 and rat == matched == fixed and vals == Counter({-40: 48})
      and kinds == Counter({'axes changed': 1920, 'axes kept, a sense changed': 336}))

# B3: the 24 frames on the division's word, a = 1, both primitive roots
ROOTS = {7: (3, 5), 9: (2, 5), 14: (3, 5), 18: (5, 11)}
tab, nonint = defaultdict(set), []
for q in frames():
    c = cls(q)
    for N, bs in ROOTS.items():
        for b in bs:
            v = 8 * (walk(q, N, b)[0][0] + walk(q, N, b)[1][1])
            if abs(v.imag) > 1e-9 or abs(v.real - round(v.real)) > 1e-9: nonint.append((c, N, b, v))
            tab[(c, N)].add(round(v.real))
for c in ('third', 'quarter_perp', 'half_45', 'commuting', 'half_perp'):
    print(f"       B3: {c:13s}", {N: sorted(tab[(c, N)]) for N in ROOTS})
exp = {'third': (-5, 1, 5, -1), 'quarter_perp': (7, 15, 9, 13), 'half_45': (-9, -13, -7, -15), 'half_perp': (-16, 8, 16, -8)}
ok3 = not nonint and all(tab[(c, N)] == {v} for c, vs in exp.items() for N, v in zip(ROOTS, vs)) \
      and all(tab[('commuting', N)] <= {16, -16, 0} for N in ROOTS)
odd_whole = all(x % 2 for c in ('third', 'quarter_perp', 'half_45') for N in ROOTS for x in tab[(c, N)])
idU = walk([1.0, 0, 0, 0], 7, 10 % 7)
claim("B3", "the table of 8 tr U of Remark 7.8 holds for all five frame classes at 7, 9, 14, 18 (both primitive roots); the third turns, "
      "the quarter turns about perpendicular axes and the half turns at 45 degrees are whole and odd, so never return; the identity frame at (7, 10) gives U = 1",
      ok3 and odd_whole and abs(idU[0][0] - 1) < 1e-12 and abs(idU[1][1] - 1) < 1e-12)

# B4: 1 + eta is a unit over 2 when ord(eta) is not a power of 2; the levels with a six-letter complement division
def phi_at_minus1(n):
    p = 1 + 0j
    for j in range(1, n + 1):
        if math.gcd(j, n) == 1: p *= (-1 - cmath.exp(2j * math.pi * j / n))
    return p
pw2 = lambda n: n & (n - 1) == 0
vals4 = {n: phi_at_minus1(n) for n in range(3, 401) if not pw2(n)}
odd4 = all(abs(v.imag) < 1e-6 and abs(v.real - round(v.real)) < 1e-6 and round(v.real) % 2 for v in vals4.values())
pairs = [(N, b) for N in range(3, 401) for b in range(2, N) if math.gcd(b, N) == 1 and order(b, N) == 6 and pow(b, 3, N) == N - 1]
levels = sorted({N for N, _ in pairs})
claim("B4", f"Phi_n(-1) is odd for every n from 3 to 400 not a power of 2 (values seen: {sorted(set(round(v.real) for v in vals4.values()))[:8]}...); "
      f"the levels to 400 with a six-letter complement division number {len(levels)}, with {len(pairs)} pairs (as stated: 222 and 594), none a power of 2",
      odd4 and len(levels) == 222 and len(pairs) == 594 and not any(pw2(N) for N in levels))

# B5
odd_part = lambda N: N // 2 ** (len(bin(N)) - len(bin(N).rstrip('0')))
rows = {N: (Fr := __import__('fractions').Fraction(6, order(2, odd_part(N))), PHI[odd_part(N)] // order(2, odd_part(N))) for N in (7, 9, 13, 21, 63)}
print(f"       B5: (weight 6/f, places over 2) {rows}")
claim("B5", "weight equals the number of places over 2 at 7 and 9 only because 2c = phi = 6; at 13, 21, 63 the two are 1/2 and 1, 1 and 2, 1 and 6",
      all(w == g for N, (w, g) in rows.items() if N in (7, 9)) and [(rows[N][0], rows[N][1]) for N in (13, 21, 63)] == [(__import__('fractions').Fraction(1, 2), 1), (1, 2), (1, 6)])

# B6: C3 by the lemma
v2 = lambda n: (len(bin(abs(n))) - len(bin(abs(n)).rstrip('0'))) if n else 10 ** 9
tr8, det8 = -5, 64
newton = sorted([v2(tr8), v2(det8) - v2(tr8)]) if 2 * v2(tr8) < v2(det8) else [v2(det8) / 2] * 2
random.seed(14122026); viol = 0
for _ in range(20000):
    g = [[random.randint(-64, 64) for _ in range(2)] for _ in range(2)]
    d = g[0][0] * g[1][1] - g[0][1] * g[1][0]
    if d == 0: continue
    a = min(v2(x) for row in g for x in row); t = g[0][0] + g[1][1]
    gap = (v2(d) - 2 * v2(t)) if (t and 2 * v2(t) < v2(d)) else 0
    if v2(d) - 2 * a < gap: viol += 1
claim("B6", f"8U at level 7 has characteristic polynomial y^2 + 5y + 64, root valuations {newton} at 2, gap 6, so 12 at a place with e = 2 "
      f"and 4 per application of the Frobenius at 2; the lemma d(L, gL) = v(det g) - 2a >= gap holds on 20000 random integer matrices ({viol} violations)",
      newton == [0, 6] and 2 * (newton[1] - newton[0]) // 3 == 4 and viol == 0)

# B7
seqs = {b: [pow(b, k, 7) for k in range(6)] for b in (3, 10, 17, 24, 31)}
third = next(q for q in frames() if cls(q) == 'third')
trs = {b: round((8 * (walk(third, 7, b % 7)[0][0] + walk(third, 7, b % 7)[1][1])).real) for b in seqs}
w13 = [8 * (walk(third, 13, 10, a)[0][0] + walk(third, 13, 10, a)[1][1]) for a in (1, 2)]
s13, p13 = (w13[0] + w13[1]).real, (w13[0] * w13[1]).real
div63 = all((b ** 6 - 1) % 63 == 0 for b in range(1, 10001) if math.gcd(b, 21) == 1)
print(f"       B7: remainders {set(map(tuple, seqs.values()))}, b - 1 = {[b - 1 for b in seqs]}, traces {trs}; at (13, 10) the two cycles' 8 tr U "
      f"{[round(x.real, 6) for x in w13]}, sum {s13:.6f}, product {p13:.6f}")
claim("B7", "the bases 3, 10, 17, 24, 31 write the same walk at 7 (remainders 1, 3, 2, 6, 4, 5; 8 tr U = -5) with different b - 1; "
      "at (13, 10) the period is six with 10^3 = -1, 076923 + 923076 = 999999, and the two cycles' cleared traces have sum -7 and odd norm -69; "
      "63 divides b^6 - 1 for every b to 10000 prime to 21",
      len(set(map(tuple, seqs.values()))) == 1 and seqs[10] == [1, 3, 2, 6, 4, 5] and set(trs.values()) == {-5}
      and order(10, 13) == 6 and pow(10, 3, 13) == 12 and 76923 + 923076 == 999999
      and abs(s13 + 7) < 1e-9 and abs(p13 + 69) < 1e-9 and div63)

failed = [tg for tg, ok in zip(TAGS, OUT) if not ok]
print(f"\n{sum(OUT)} of {len(OUT)} claims hold; failing: {failed}"); sys.exit(0 if all(OUT) else 1)
