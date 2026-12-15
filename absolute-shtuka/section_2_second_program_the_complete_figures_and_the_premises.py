"""Checks Definition 2.6 and Propositions 2.5, 2.8, 2.9, 2.10, 2.15, 2.17 and 2.18 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program, written from the definitions of the paper; it shares no code with the other programs of Section 2.
Pure Python, exact integer arithmetic throughout, except one floating-point position printed beside its exact value.

Computed:
- Proposition 2.18 (the complete figures): the gap lemma for each n < 6000 with two distinct prime factors; the digits of
  the 63 prime powers below 300,000 are the non-multiples of q, and b = p + q^(m-1); the complete figures with at most
  3^66 marks, by Lucas's test with the base as witness, searched over every odd prime q and every m >= 6 with no
  congruence assumed: 2, 4, 9, 729, 3^66 and 135 rings q^6, all q = 7 mod 12, the least 367^6; the step -1/(q - 1).
- Definition 2.6 read literally, every ring with base at most 20,000: the complete figures 2, 4, 9 and 729.
- Proposition 2.5 with the vector a triangle (the complete circles from 3 to 60 marks are the multiples of 3 from 9 on),
  and with the vector any evenly spaced polygon (least circle eight).
- Proposition 2.8 in its setting: the 59 lines of Definition 2.3, the premises P2, P3 and P4 dropped, P1 dropped among
  the 4956 figures whose scalar is not a polygon, the 30,016 drawings of Definition 2.2, and the convex hexagon.
- Proposition 2.9: N(1 - zeta_n) = Phi_n(1), 7 and 3. Proposition 2.10: d(p - r) = b - 1 - d(r) for every prime p < 400
  and every base p < b < 3p prime to p. Proposition 2.15(a): 2 cos 20 degrees is a root of x^3 - 3x - 1, exactly in
  Z[x]/(Phi_18). Proposition 2.17: for the 40 primes p = 3 mod 4 below 400, 2 splits in Q(sqrt(-p)) exactly when
  p = 7 mod 8, and the product of the periods (1 + p)/4 is 2 only at 7.

Exit status 0 when every check holds. Runtime about 15 seconds.
"""
from itertools import permutations, combinations, product
from math import gcd, cos, pi, isclose

RESULTS = []
def claim(text, ok):
    RESULTS.append(bool(ok))
    print(("holds  " if ok else "FAILS  ") + text)

# ------------------------------------------------------------------ arithmetic helpers
def sieve(m):
    s = bytearray([1]) * (m + 1); s[0] = s[1] = 0
    for i in range(2, int(m ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return s

def prime_factors(m):
    f, d = set(), 2
    while d * d <= m:
        while m % d == 0: f.add(d); m //= d
        d += 1
    if m > 1: f.add(m)
    return f

def totient(n):
    r = n
    for f in prime_factors(n): r = r // f * (f - 1)
    return r

def complete_by_lucas(q, m):
    """n = q^m, p = q^(m-1)(q-1) + 1, b = n + 1: True exactly when p is prime and b is a primitive root mod p."""
    p, b = q ** (m - 1) * (q - 1) + 1, q ** m + 1
    if p == 2: return True                      # n = 2: base 3 is 1 mod 2, of order 1 = p - 1
    fs = prime_factors(q - 1) | ({q} if m > 1 else set())
    return pow(b, p - 1, p) == 1 and all(pow(b, (p - 1) // f, p) != 1 for f in fs)

def complete_by_definition(n):
    """Definition 2.6 read literally: p = phi(n) + 1 prime, b = n + 1 a primitive root, the period writes the units once."""
    p, b = totient(n) + 1, n + 1
    if p < 2 or any(p % d == 0 for d in range(2, int(p ** 0.5) + 1)): return False
    r, digits = 1, []
    for _ in range(p - 1):
        digits.append(b * r // p); r = b * r % p
        if r == 1: break
    return r == 1 and len(digits) == p - 1 and sorted(digits) == [u for u in range(1, n) if gcd(u, n) == 1]

# ------------------------------------------------------------------ Proposition 2.18
cf = [n for n in range(2, 20000) if complete_by_definition(n)]
claim(f"Definition 2.6 read literally, every ring with base n + 1 <= 20,000: complete figures {cf}", cf == [2, 4, 9, 729])

two_primes = [n for n in range(2, 6000) if len(prime_factors(n)) >= 2]
def neighbouring_nonunits(n):
    return any(gcd(x, n) > 1 and gcd(x + 1, n) > 1 for x in range(2, n - 2))
claim(f"gap lemma: each of the {len(two_primes)} n < 6000 with two distinct primes has two neighbouring non-units in "
      "[2, n - 2], so a gap of 3 or more between units", all(neighbouring_nonunits(n) for n in two_primes))

ok, cases = True, 0
for q in (2, 3, 5, 7, 11, 13, 17, 19, 23):
    m = 1
    while q ** m < 300000:
        n, p, b = q ** m, q ** (m - 1) * (q - 1) + 1, q ** m + 1
        ok &= [b * r // p for r in range(1, p)] == [u for u in range(1, n) if u % q]
        ok &= (b - q ** (m - 1)) == p
        cases += 1; m += 1
claim(f"for {cases} prime powers q^m < 300,000: the digits floor(b r/p), r = 1..p-1, are the non-multiples of q in order, "
      "and b = p + q^(m-1)", ok)

PR = sieve(5000)
small = [(q, m) for q in range(2, 5000) if PR[q] for m in range(1, 7) if q ** m < 10 ** 19 and complete_by_lucas(q, m)]
def admissible(q, m):
    if q == 2: return m in (1, 2)
    return m % 2 == 0 and (m - 1) % 3 != 0 and (q == 3 or q % 12 == 7) and (m != 2 or q == 3)
claim(f"every complete q^m with q < 5000, m <= 6, q^m < 10^19, found directly: {[(q, m) for q, m in small]}; each meets "
      "the necessary conditions (q = 2 with m = 1, 2; else m even, 3 not dividing m - 1, q = 3 or 7 mod 12, m = 2 only at 3)",
      all(admissible(q, m) for q, m in small) and (2, 1) in small and (2, 2) in small and (3, 2) in small)
assert all(complete_by_lucas(q, m) == complete_by_definition(q ** m) for q, m in [(2, 1), (2, 2), (3, 2), (5, 2), (3, 3), (7, 2)])

LIM = 3 ** 66
QMAX = 3 ** 11
PQ = sieve(QMAX)
found, tested = [], 0
for m in range(1, 300):
    if 2 ** m > LIM: break
    tested += 1
    if complete_by_lucas(2, m): found.append((2, m))
for q in range(3, QMAX + 1, 2):
    if not PQ[q]: continue
    m = 6
    while q ** m <= LIM:
        tested += 1
        if complete_by_lucas(q, m): found.append((q, m))
        m += 1
found += [(3, 2)]                       # m = 2 needs no search: only q = 2, 3 (Theorem 2.7); m = 3, 4, 5 are excluded
found = sorted(set(found), key=lambda t: t[0] ** t[1])
outside = [(q, m) for q, m in found if q > 3]
print(f"       searched {tested} pairs (q = 2 every m; every odd prime q <= 3^11 and every m >= 6), no congruence assumed")
claim(f"with at most 3^66 marks the complete figures are {[(q, m) for q, m in found if q <= 3]} and {len(outside)} rings "
      f"q^6, q from {outside[0][0]} to {outside[-1][0]}, all q = 7 mod 12",
      [(q, m) for q, m in found if q <= 3] == [(2, 1), (2, 2), (3, 2), (3, 6), (3, 66)] and len(outside) == 135
      and all(m == 6 and q % 12 == 7 for q, m in outside) and outside[0][0] == 367)
q = 367; n, p = q ** 6, q ** 5 * (q - 1) + 1
claim(f"the least ring off the series: 367^6 = {n:,}, p = {p:,}, 7 cyclotomic parts", n == 2443410216924769
      and p == 2436752423418163 and complete_by_lucas(367, 6))
steps = []
for q, m in found:
    p, b = q ** (m - 1) * (q - 1) + 1, q ** m + 1
    steps.append(((b * (q - 1) + 1) % p == 0, (2 * b + 1) % p == 0, (b + 2) % p == 0, q))
claim("on every complete figure b(q - 1) = -1 mod p, so the step is -1/(q - 1); it is -1/2 exactly for q = 3 and -2 on none "
      "with q >= 3", all(s[0] for s in steps) and all(s[1] == (s[3] == 3) for s in steps if s[3] > 2)
      and not any(s[2] for s in steps if s[3] > 2))

# ------------------------------------------------------------------ figures on a circle, by cyclic order
def alternate(c, d):
    a, b = sorted(c); x, y = d
    if len({a, b, x, y}) < 4: return False
    return (a < x < b) != (a < y < b)

def chords(line):
    return [tuple(sorted((line[i], line[(i + 1) % len(line)]))) for i in range(len(line))]

def chord_crossings(lines):
    ch = [c for L in lines for c in chords(L)]
    return sum(alternate(c, d) for c, d in combinations(ch, 2))

def closed_lines(marks):
    first, rest = marks[0], marks[1:]
    for perm in permutations(rest):
        if len(perm) < 2 or perm[0] < perm[-1]: yield (first,) + perm

def curves(n, lines, sw):
    """closed curves of the circle with the given closed lines; sw[k] in 'o', 'c', 'x' (open, closed, crossed)."""
    ends = [(k, k % n + 1, 'arc') for k in range(1, n + 1)] + [(a, b, 'chord') for L in lines for a, b in chords(L)]
    at = {k: [] for k in range(1, n + 1)}
    for e, (a, b, _) in enumerate(ends):
        at[a].append((e, 0)); at[b].append((e, 1))
    pair = {}
    for k in range(1, n + 1):
        def key(h):
            e, side = h; a, b, kind = ends[e]; other = b if side == 0 else a
            if kind == 'arc': return 0 if (other - k) % n == 1 else n
            return (other - k) % n          # the nearer chord is the one whose far end comes first going forward
        h = sorted(at[k], key=key)
        P = {'o': ((0, 1), (2, 3)), 'c': ((0, 3), (1, 2)), 'x': ((0, 2), (1, 3))}[sw[k]]
        for i, j in P: pair[h[i]], pair[h[j]] = h[j], h[i]
    seen, count = set(), 0
    for h0 in pair:
        if h0 in seen: continue
        count += 1; h = h0
        while h not in seen:
            seen.add(h); far = (h[0], 1 - h[1]); seen.add(far); h = pair[far]
    return count

def polygon(marks): return tuple(sorted(marks))
def canon(line):
    L = list(line); i = L.index(min(L)); L = L[i:] + L[:i]
    return tuple(L) if L[1] < L[-1] else tuple([L[0]] + L[1:][::-1])

# Proposition 2.5 and the reading with any evenly spaced polygon
def has_scalar(k):                      # a closed line through k marks that is not their polygon
    return k >= 3 and any(chord_crossings([L]) > 0 for L in closed_lines(list(range(1, k + 1)))) if k <= 9 else k >= 4
T = [n for n in range(3, 61) if n % 3 == 0 and has_scalar(n - 3)]
def least_even_polygon(n): return next((d for d in range(3, n + 1) if n % d == 0), None)
L = [n for n in range(3, 61) if has_scalar(n - least_even_polygon(n))]
composite = [n for n in range(8, 61) if any(n % d == 0 for d in range(2, n))]
claim(f"Proposition 2.5, the vector a triangle: complete circles 3..60 = multiples of 3 from 9 on; least {T[0]}",
      T == list(range(9, 61, 3)))
claim(f"with any evenly spaced polygon as the vector: complete circles 3..60 = composite n >= 8, least {L[0]}; at eight the "
      f"square 2-4-6-8 and the line 1-5-3-7, crossing itself {chord_crossings([(1, 5, 3, 7)])} time",
      L == composite and L[0] == 8 and chord_crossings([(1, 5, 3, 7)]) == 1 and least_even_polygon(8) == 4)

# Proposition 2.8 with its setting
N9, TRI, UNITS = 9, (3, 6, 9), [1, 2, 4, 5, 7, 8]
lines60 = list(closed_lines(UNITS))
HEX = polygon(UNITS)
lines59 = [Lx for Lx in lines60 if canon(Lx) != HEX]
OPEN = {k: 'o' for k in range(1, 10)}
def best(universe, allowed, need_one):
    """fewest crossings (chord crossings + crossed switches) over drawings and switch choices from `allowed`."""
    rows = []
    for lines in universe:
        base = chord_crossings(lines)
        for choice in product(allowed, repeat=9):
            sw = dict(zip(range(1, 10), choice)); c = curves(9, lines, sw)
            if need_one and c != 1: continue
            rows.append((base + choice.count('x'), lines, choice.count('c') + choice.count('x'), c))
    m = min(r[0] for r in rows)
    return m, [r for r in rows if r[0] == m]
A = {canon(x) for x in [(1, 4, 2, 8, 5, 7), (1, 4, 7, 5, 2, 8), (1, 7, 4, 2, 5, 8)]}
one = [Lx for Lx in lines59 if curves(9, [Lx, TRI], OPEN) == 1]
m5, w5 = best([[Lx, TRI] for Lx in lines59], 'o', True)
claim(f"setting and P1-P5 (59 lines): {len(one)} lines in one stroke, fewest {m5} by {sorted({canon(r[1][0]) for r in w5})}",
      len(one) == 6 and m5 == 15 and {canon(r[1][0]) for r in w5} == A)
W = {canon(x) for x in [(1, 2, 4, 5, 8, 7), (1, 2, 5, 4, 7, 8), (1, 2, 8, 7, 5, 4)]}
m2, w2 = best([[Lx, TRI] for Lx in lines59], 'oc', True)
m3, w3 = best([[Lx, TRI] for Lx in lines59], 'ox', True)
m4, w4 = best([[Lx, TRI] for Lx in lines59], 'o', False)
claim(f"without P2: fewest {m2} by {sorted({canon(r[1][0]) for r in w2})}, closed switches at the fewest "
      f"{min(r[2] for r in w2)}", m2 == 7 and {canon(r[1][0]) for r in w2} == W and min(r[2] for r in w2) == 3)
claim(f"without P3: fewest {m3} = 7 + {min(r[2] for r in w3)} crossed switches, by the same lines",
      m3 == 10 and {canon(r[1][0]) for r in w3} == W and min(r[2] for r in w3) == 3)
claim(f"without P4: fewest {m4} by the same lines, as {sorted({r[3] for r in w4})} closed curves with every switch open",
      m4 == 7 and {canon(r[1][0]) for r in w4} == W)
turn = lambda line: canon(tuple((k + 2) % 9 + 1 for k in line))
HSEQ = [1, 2, 4, 5, 7, 8]
def swap(i):
    s_ = HSEQ[:]; j = (i + 1) % 6; s_[i], s_[j] = s_[j], s_[i]; return canon(tuple(s_))
claim("the three witnesses are one class under the turn by a third: the hexagon 1-2-4-5-7-8 with the two marks of one "
      "third, 1 and 2, 4 and 5, or 7 and 8, transposed", {turn(x) for x in W} == W and W == {swap(0), swap(2), swap(4)})
mh2, wh2 = best([[HEX, TRI]], 'oc', True); mh4, wh4 = best([[HEX, TRI]], 'o', False)
claim(f"the convex hexagon, a polygon, if admitted: {mh2} crossings with {min(r[2] for r in wh2)} closed switches, "
      f"{wh4[0][3]} curves with every switch open", mh2 == 6 and min(r[2] for r in wh2) == 3 and wh4[0][3] == 4)
U4956 = [[Lx, T3] for T3 in combinations(range(1, 10), 3)
         for Lx in closed_lines([k for k in range(1, 10) if k not in T3]) if canon(Lx) != polygon(Lx)]
r1 = [(chord_crossings(d), d) for d in U4956 if curves(9, d, OPEN) == 1]
m1 = min(r[0] for r in r1); w1 = [d for c, d in r1 if c == m1]
claim(f"without P1, the 4956 figures whose scalar is not a polygon: {len(r1)} in one stroke, fewest {m1} by {len(w1)} "
      f"figures, with triangles of gaps {sorted({tuple(sorted(((d[1][1] - d[1][0]), (d[1][2] - d[1][1]), 9 - d[1][2] + d[1][0]))) for d in w1})}",
      len(U4956) == 4956 and m1 == 11 and len(w1) == 9)
def partitions(s):
    if not s: yield []; return
    f, rest = s[0], s[1:]
    for k in range(2, len(rest) + 1):
        for comb in combinations(rest, k):
            left = [x for x in rest if x not in comb]
            for p_ in partitions(left): yield [(f,) + comb] + p_
ALL = [list(c) for part in partitions(list(range(1, 10))) for c in product(*[list(closed_lines(list(b))) for b in part])]
r_all = [(chord_crossings(d), d) for d in ALL if curves(9, d, OPEN) == 1]
ma = min(r[0] for r in r_all); wa = [d for c, d in r_all if c == ma]
claim(f"over all {len(ALL)} drawings of Definition 2.2: {len(r_all)} in one stroke with every point open; the fewest "
      f"crossings, {ma}, by {[[canon(x) for x in d] for d in wa]}, the star 9/2",
      len(ALL) == 30016 and len(r_all) == 1445 and ma == 9 and wa == [[(1, 3, 5, 7, 9, 2, 4, 6, 8)]])

with_tri = [d for d in ALL if (3, 6, 9) in [canon(x) for x in d]]
r_t = [(chord_crossings(d), d) for d in with_tri if curves(9, d, OPEN) == 1]
mt = min(r[0] for r in r_t); wt = sorted(tuple(sorted(canon(x) for x in d)) for c, d in r_t if c == mt)
claim(f"P1 without the setting: of the {len(with_tri)} drawings that contain the triangle 3-6-9, {len(r_t)} are in one stroke "
      f"with every point open, and the fewest crossings, {mt}, select {wt}",
      len(with_tri) == 70 and mt == 15 and {d[0] for d in wt} == A)

# ------------------------------------------------------------------ Propositions 2.9, 2.10, 2.15, and Section 2.6
def cyclotomic(n, memo={}):
    if n in memo: return memo[n]
    num = [-1] + [0] * (n - 1) + [1]                      # z^n - 1, low degree first
    for d in range(1, n):
        if n % d == 0:
            den = cyclotomic(d); q_ = [0] * (len(num) - len(den) + 1); r = num[:]
            for i in range(len(q_) - 1, -1, -1):
                q_[i] = r[i + len(den) - 1]
                for j, c in enumerate(den): r[i + j] -= q_[i] * c
            num = q_
    memo[n] = num; return num
claim("N(1 - zeta_n) = Phi_n(1): Phi_7(1) = 7 and Phi_9(1) = 3", sum(cyclotomic(7)) == 7 and sum(cyclotomic(9)) == 3)
ok = all((b * (p - r)) // p == b - 1 - (b * r) // p for p in range(3, 400) if all(p % d for d in range(2, p))
         for b in range(p + 1, 3 * p) if b % p for r in range(1, p))
claim("Proposition 2.10: d(p - r) = b - 1 - d(r) for every prime p < 400, every base p < b < 3p prime to p, every r", ok)
def mulmod(x, y, mod):                                    # polynomials in Z[z]/(mod), mod monic
    r = [0] * (len(x) + len(y) - 1)
    for i, a in enumerate(x):
        for j, c in enumerate(y): r[i + j] += a * c
    for i in range(len(r) - 1, len(mod) - 2, -1):
        c = r[i]
        if c:
            for j, m_ in enumerate(mod): r[i - len(mod) + 1 + j] -= c * m_
    return (r + [0] * len(mod))[:len(mod) - 1]
P18 = cyclotomic(18)                                      # z^6 - z^3 + 1
z17 = [1, 0, 0, 0, 0, 0]                                  # z^-1 = z^17 modulo Phi_18
for _ in range(17): z17 = mulmod(z17, [0, 1, 0, 0, 0, 0], P18)
x = [a + b for a, b in zip([0, 1, 0, 0, 0, 0], z17)]      # 2 cos 20 deg = z + z^-1, z = zeta_18
cube = mulmod(mulmod(x, x, P18), x, P18)
claim("2 cos 20 deg is a root of x^3 - 3x - 1, exactly in Z[z]/(Phi_18)",
      [c - 3 * a - (1 if i == 0 else 0) for i, (c, a) in enumerate(zip(cube, x))] == [0] * 6)
import cmath
mk = lambda k: cmath.exp(1j * (pi / 2 - 2 * pi * k / 9))
def meet(p1, p2, p3, p4):
    d1, d2 = p2 - p1, p4 - p3
    den = d1.real * d2.imag - d1.imag * d2.real
    s = ((p3 - p1).real * d2.imag - (p3 - p1).imag * d2.real) / den
    return p1 + s * d1
pt = meet(mk(2), mk(8), mk(7), mk(1))
claim(f"Proposition 2.15(a): 2-8 meets 7-1 on the axis at {pt.imag:.6f} (floating point) = 1/(2 cos 20 deg), the chord 2-8 "
      "at distance 1/2 from the centre along the radius at 20 deg from the axis",
      abs(pt.real) < 1e-12 and isclose(pt.imag, 1 / (2 * cos(pi / 9)), rel_tol=1e-12)
      and isclose(abs((mk(2) + mk(8)) / 2), 0.5, rel_tol=1e-12))
P = [p for p in range(3, 400) if all(p % d for d in range(2, p)) and p % 4 == 3]
split = lambda p: any((x_ * x_ + x_ + (1 + p) // 4) % 2 == 0 for x_ in (0, 1))
claim(f"for the {len(P)} primes p = 3 mod 4 below 400: 2 splits in Q(sqrt(-p)) exactly when p = 7 mod 8 (not at 11, 19, 43), "
      "and the product of the periods (1 + p)/4 is 2 only at 7",
      all(split(p) == (p % 8 == 7) for p in P) and not any(split(p) for p in (11, 19, 43))
      and [p for p in P if (1 + p) // 4 == 2] == [7])

print(f"\n{sum(RESULTS)} of {len(RESULTS)} hold")
raise SystemExit(0 if all(RESULTS) else 1)
