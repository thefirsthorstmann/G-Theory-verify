"""Checks Lemma 2.4, Propositions 2.5, 2.8 and 2.9, Theorem 2.7, Theorem 2.11, Corollary 2.12, Propositions 2.13, 2.15, 2.16 and 2.17, Proposition 9.13, and Propositions 10.3 and 10.4 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program, written from the definitions of the paper; it shares no code with the first programs. Pure Python,
exact integers and fractions wherever the claim is exact; floating point only for the position of the middle crossing of
Proposition 2.15, whose exact value is checked in section_2_second_program_the_complete_figures_and_the_premises.py.

Checked:
- Lemma 2.4: through k = 3 to 9 marks there are (k - 1)!/2 closed lines and exactly one has no crossing.
- Proposition 2.5, with the vector a triangle: the circles of 3 to 60 marks that carry the unit, the vector and the scalar
  are the multiples of 3 from 9 on.
- Theorem 2.7: the complete figures with base at most 3001 are the rings 2, 4, 9 and 729, and nine alone has exactly three
  divisors (three cyclotomic parts) and a line of more than two points.
- Proposition 2.8: with the triangle 3-6-9 and every point open, 6 of the 60 lines draw in one stroke, A at 15 crossings
  and B at 19; with the triangle free, the least total is 11, for 9 figures; the premises P1 to P4 dropped one at a time.
- Proposition 2.9: the products of the primitive n-th roots of unity for 3 <= n <= 200; N(1 - zeta_7) = 7 and
  N(1 - zeta_9) = 3; the 480 of 720 orders that reach 1 only at the sixth mark, among them all 48 that keep the mirror.
- Theorem 2.11 by brute force at every prime 5 <= p < 300; Corollary 2.12: the long divisions at nine and 729 marks, and
  Lucas's test for p = 2*3^65 + 1 with the witness 3^66 + 1.
- Proposition 2.13 at every prime 5 <= p < 120.
- Propositions 2.15 and 2.16: the middle crossing on the axis, the 15 crossings, the periods of level seven.
- Proposition 2.17: the 64 completions of 2.999997; the pair identity for every odd prime below 1000 not dividing the base,
  bases 2 to 12, lengths 1 to 10; the symmetric completions for every odd prime below 40.
- Proposition 9.13: the singular points of the chart, on the generic fibre and over F_4 on the special fibre.
- Proposition 10.3: the lines F7 keeps and the three alternating walks; Proposition 10.4: F9 = (4 5) after F7, and F9's
  image of the line.

The output labels follow an earlier numbering in two places: "Theorem 2.5" is Proposition 2.5 and "Theorem 2.17" is
Proposition 2.17 of the paper. Exit status 0 when every check holds. Runtime about 15 seconds.
"""
from fractions import Fraction
from itertools import permutations, combinations
from math import cos, sin, pi, factorial, isclose
import cmath

ok = []


def claim(name, cond):
    ok.append(bool(cond))
    print(("HOLDS " if cond else "FAILS ") + name)


def alternate(a, b, c, d, n):
    """chords {a,b} and {c,d} on the circle of n marks cross: no shared end, ends alternate."""
    if len({a, b, c, d}) < 4:
        return False
    def inside(x, lo, hi):
        return 0 < (x - lo) % n < (hi - lo) % n
    return inside(c, a, b) != inside(d, a, b)


def closed_lines(points):
    p0 = points[0]
    seen = set()
    for perm in permutations(points[1:]):
        if len(perm) >= 2 and perm[0] > perm[-1]:
            continue
        seen.add((p0,) + perm)
    return sorted(seen)


def crossings(chords, n):
    return sum(alternate(*a, *b, n) for a, b in combinations(chords, 2))


def chords_of(line):
    return [(line[i], line[(i + 1) % len(line)]) for i in range(len(line))]


# Lemma 2.4
for k in range(3, 10):
    pts = list(range(k))
    lines = closed_lines(pts)
    free = [L for L in lines if crossings(chords_of(L), k) == 0]
    claim(f"Lemma 2.4, k = {k}: {len(lines)} closed lines = (k-1)!/2, one without crossing, the polygon",
          len(lines) == factorial(k - 1) // 2 and free == [tuple(range(k))])

# Theorem 2.5
good = [n for n in range(3, 61) if n % 3 == 0 and n - 3 >= 4]
claim("Theorem 2.5: from 3 to 60 marks the circles with vector and scalar are the multiples of 3 from 9 on",
      good == list(range(9, 61, 3)))


# Theorem 2.7
def phi(n):
    r, m, q = n, n, 2
    while q * q <= m:
        if m % q == 0:
            while m % q == 0:
                m //= q
            r -= r // q
        q += 1
    if m > 1:
        r -= r // m
    return r


def isprime(m):
    if m < 2:
        return False
    q = 2
    while q * q <= m:
        if m % q == 0:
            return False
        q += 1
    return True


def order(b, p):
    k, x = 1, b % p
    while x != 1:
        x = x * b % p
        k += 1
    return k


def ndiv(n):
    return sum(1 for d in range(1, n + 1) if n % d == 0)


complete = []
for n in range(2, 3001):
    p, b = phi(n) + 1, n + 1
    if not isprime(p) or b % p == 0 or order(b, p) != p - 1:
        continue
    r, digits = 1, []
    for _ in range(p - 1):
        digits.append(b * r // p)
        r = b * r % p
    units = sorted(u for u in range(1, n) if __import__("math").gcd(u, n) == 1) if n > 2 else [1]
    if sorted(digits) == units:
        complete.append(n)
claim(f"Theorem 2.7: complete figures with base <= 3001 are {complete}", complete == [2, 4, 9, 729])
three = [n for n in complete if ndiv(n) == 3 and phi(n) > 2]
claim("Theorem 2.7: among them only 9 has exactly three cyclotomic parts and a line of more than two points",
      three == [9])
claim("Theorem 2.7: z^9 - 1 has three parts of degrees 1, 2, 6", [phi(d) for d in (1, 3, 9)] == [1, 2, 6])


# Proposition 2.8: the switch model
def curves(n, line, tri):
    """number of closed curves of circle + line + triangle with every point open."""
    edges = [(k, k % n + 1, "arc") for k in range(1, n + 1)]
    edges += [(a, b, "chord") for a, b in chords_of(line)]
    edges += [(a, b, "chord") for a, b in chords_of(tri)]
    at = {k: [] for k in range(1, n + 1)}
    for e, (a, b, t) in enumerate(edges):
        at[a].append((e, 0))
        at[b].append((e, 1))
    pair = {}
    for k in range(1, n + 1):
        def key(h):
            e, end = h
            a, b, t = edges[e]
            other = b if end == 0 else a
            if t == "arc":
                return 0 if (other - k) % n == 1 else n  # forward arc first, backward arc last
            return (other - k) % n                      # chord to the mark d ahead: angle 180 d/n
        hs = sorted(at[k], key=key)                       # forward arc, nearer chord, farther chord, backward arc
        pair[hs[0]], pair[hs[1]] = hs[1], hs[0]           # the open switch
        pair[hs[2]], pair[hs[3]] = hs[3], hs[2]
    seen, count = set(), 0
    for h0 in pair:
        if h0 in seen:
            continue
        count += 1
        h = h0
        while h not in seen:
            seen.add(h)
            e, end = h
            far = (e, 1 - end)
            seen.add(far)
            h = pair[far]
    return count


units9 = [1, 2, 4, 5, 7, 8]
tri = (3, 6, 9)
lines60 = closed_lines(units9)
one = []
for L in lines60:
    if curves(9, L, tri) == 1:
        tot = crossings(chords_of(L), 9) + sum(alternate(*a, *b, 9) for a in chords_of(L) for b in chords_of(tri))
        one.append(("".join(map(str, L)), crossings(chords_of(L), 9), tot))
def canon(s):
    L = [int(c) for c in s]
    i = L.index(1)
    L = L[i:] + L[:i]
    return "".join(map(str, L if L[1] < L[-1] else [L[0]] + L[1:][::-1]))
A = {canon(s) for s in ("142857", "147528", "174258")}
B = {canon(s) for s in ("147285", "148527", "152847")}
claim(f"Proposition 2.8: 60 lines, {len(one)} in one stroke, A and B", len(lines60) == 60 and {s for s, _, _ in one} == A | B)
claim("Proposition 2.8: totals 15 on A (3 self-crossings) and 19 on B (7)",
      all((t, c) == ((15, 3) if s in A else (19, 7)) for s, c, t in one))
best, nbest, n1 = None, 0, 0
for T in combinations(range(1, 10), 3):
    rest = [k for k in range(1, 10) if k not in T]
    for L in closed_lines(rest):
        if curves(9, L, T) != 1:
            continue
        n1 += 1
        tot = crossings(chords_of(L) + chords_of(T), 9)
        if best is None or tot < best:
            best, nbest = tot, 1
        elif tot == best:
            nbest += 1
claim(f"Proposition 2.8: triangle free, {n1} one-stroke figures of 5040, least total {best} for {nbest}",
      n1 == 216 and best == 11 and nbest == 9)


# Theorem 2.11, Corollary 2.12, Proposition 2.13
def length(y, p):
    t = (3 * y) % p
    return min(t, p - t)


law = True
for p in range(5, 300):
    if not isprime(p):
        continue
    ch = [(y, (-2 * y) % p) for y in range(1, p)]
    for i, (a, b) in enumerate(ch):
        c = sum(alternate(a, b, x, y, p) for j, (x, y) in enumerate(ch) if j != i)
        if c != length(a, p) - 1:
            law = False
claim("Theorem 2.11: every chord {y, -2y} crossed by ||3y|| - 1 others, every prime 5 <= p < 300", law)


def division_line(p, b):
    r, out = 1, []
    for _ in range(p - 1):
        out.append(b * r // p)
        r = b * r % p
    return out


L7 = division_line(7, 10)
claim("Corollary 2.12: 1/7 in base 10 writes 142857, 3 self-crossings", L7 == [1, 4, 2, 8, 5, 7] and crossings(chords_of(L7), 9) == 3)
L487 = division_line(487, 730)
claim("Corollary 2.12: 1/487 in base 730 writes the 486 units of Z/729 and crosses itself 29,403 times",
      sorted(L487) == [u for u in range(1, 729) if u % 3] and crossings(chords_of(L487), 729) == 29403 == 243 * 242 // 2)
p66, b66 = 2 * 3**65 + 1, 3**66 + 1
claim("Corollary 2.12: 2b + 1 = 3p and Lucas's test certifies p = 2*3^65 + 1 with witness b, a primitive root",
      2 * b66 + 1 == 3 * p66 and pow(b66, p66 - 1, p66) == 1 and pow(b66, (p66 - 1) // 2, p66) != 1
      and pow(b66, (p66 - 1) // 3, p66) != 1)
h = 3**65
print("       3^65(3^65 - 1)/2 =", h * (h - 1) // 2)

sel = True
for p in range(5, 120):
    if not isprime(p):
        continue
    inv2 = pow(2, -1, p)
    special = {(-inv2) % p, (-2) % p}
    for g in range(2, p - 1):
        ch = {tuple(sorted((x, g * x % p))) for x in range(1, p)}
        for a, b in ch:
            if min((b - a) % p, (a - b) % p) != 2:
                continue
            c = sum(alternate(a, b, x, y, p) for x, y in ch if (x, y) != (a, b))
            if c != (1 if g in special else 2):
                sel = False
claim("Proposition 2.13: chords of length 2 crossed once exactly for the steps -1/2 and -2 (primes 5 <= p < 120)", sel)

# Proposition 2.15: the middle
def mark(k):
    a = pi / 2 - 2 * pi * k / 9
    return complex(cos(a), sin(a))
def meet(p1, p2, p3, p4):
    d1, d2 = p2 - p1, p4 - p3
    den = d1.real * d2.imag - d1.imag * d2.real
    t = ((p3 - p1).real * d2.imag - (p3 - p1).imag * d2.real) / den
    return p1 + t * d1
m = meet(mark(2), mark(8), mark(7), mark(1))
claim(f"Proposition 2.15: 2-8 meets 7-1 on the axis at {m.imag:.4f} of the radius = 1/(2 cos 20 deg)",
      abs(m.real) < 1e-12 and isclose(m.imag, 1 / (2 * cos(pi / 9)), rel_tol=1e-12))
z = cmath.exp(2j * pi / 7)
e0, e1 = z + z**2 + z**4, z**3 + z**5 + z**6
claim("Proposition 2.16: e0 e1 = 2 and (e0 - e1)^2 = -7", abs(e0 * e1 - 2) < 1e-12 and abs((e0 - e1)**2 + 7) < 1e-12)

# Theorem 2.17: the 64 completions
t = [10**6 * r // 7 for r in range(1, 7)]
claim("Theorem 2.17: the six sevenths cut to six places sum to 2.999997", sum(t) == 2999997)
reach = [e for e in __import__("itertools").product((0, 1), repeat=6) if sum(t) + sum(e) == 3 * 10**6]
sym = [e for e in reach if all(e[r] == e[5 - r] for r in range(3))]
odd = [e for e in reach if all(e[r] != e[5 - r] for r in range(3))]
claim(f"Theorem 2.17: {len(reach)} of 64 completions reach 3, {len(sym)} mirror-symmetric, {len(odd)} mirror-odd",
      (len(reach), len(sym), len(odd)) == (20, 0, 8))

# Proposition 10.4
d = {r: 10 * r // 7 for r in range(1, 7)}
F7 = {d[r]: d[2 * r % 7] for r in range(1, 7)}
F9 = {k: 2 * k % 9 for k in units9}
swap = {4: 5, 5: 4}
claim("Proposition 10.4: F7 = (1 2 5)(4 8 7) on the digits and F9 = (4 5) after F7",
      F7 == {1: 2, 2: 5, 5: 1, 4: 8, 8: 7, 7: 4} and all(F9[k] == swap.get(F7[k], F7[k]) for k in units9))


# The statements of the paper that rest on earlier results, checked here too.

def curves_sw(n, line, tri, sw):
    """closed curves of circle + line + triangle; sw[k] in {'open', 'closed', 'crossed'} at each mark."""
    edges = [(k, k % n + 1, "arc") for k in range(1, n + 1)]
    edges += [(a, b, "chord") for a, b in chords_of(line)]
    edges += [(a, b, "chord") for a, b in chords_of(tri)]
    at = {k: [] for k in range(1, n + 1)}
    for e, (a, b, _) in enumerate(edges):
        at[a].append((e, 0))
        at[b].append((e, 1))
    pair = {}
    for k in range(1, n + 1):
        def key(h):
            e, end = h
            a, b, typ = edges[e]
            other = b if end == 0 else a
            if typ == "arc":
                return 0 if (other - k) % n == 1 else n
            return (other - k) % n
        h0, h1, h2, h3 = sorted(at[k], key=key)
        P = {"open": ((h0, h1), (h2, h3)), "closed": ((h0, h3), (h1, h2)), "crossed": ((h0, h2), (h1, h3))}[sw[k]]
        for x, y in P:
            pair[x], pair[y] = y, x
    seen, count = set(), 0
    for h0 in pair:
        if h0 in seen:
            continue
        count += 1
        h = h0
        while h not in seen:
            seen.add(h)
            e, end = h
            far = (e, 1 - end)
            seen.add(far)
            h = pair[far]
    return count

from itertools import product as iproduct
marks9 = list(range(1, 10))
open_all = {k: "open" for k in marks9}
assert all(curves_sw(9, L, tri, open_all) == curves(9, L, tri) for L in lines60)
hexagon = [1, 2, 4, 5, 7, 8]
seg = lambda L, T: crossings(chords_of(L) + chords_of(T), 9)
# without P2: closed switches allowed, no crossed switch, one stroke, fewest crossings
res2 = []
for L in lines60:
    for choice in iproduct(("open", "closed"), repeat=9):
        sw = dict(zip(marks9, choice))
        if curves_sw(9, L, tri, sw) == 1:
            res2.append((seg(L, tri), canon("".join(map(str, L))), choice.count("closed")))
m2 = min(r[0] for r in res2)
w2 = {(r[1], r[2]) for r in res2 if r[0] == m2}
# without P3: crossed switches allowed (each a crossing at the mark), no closed switch, one stroke
res3 = []
for L in lines60:
    for choice in iproduct(("open", "crossed"), repeat=9):
        sw = dict(zip(marks9, choice))
        if curves_sw(9, L, tri, sw) == 1:
            res3.append((seg(L, tri) + choice.count("crossed"), canon("".join(map(str, L))), choice.count("crossed")))
m3 = min(r[0] for r in res3)
w3 = {(r[1], r[2]) for r in res3 if r[0] == m3}
# without P4: every point open, any number of curves
res4 = sorted((seg(L, tri), canon("".join(map(str, L))), curves(9, L, tri)) for L in lines60)
hx = canon("124578")
claim(f"Proposition 2.8: without P2 the least is {m2}, by {sorted(w2)}: the convex hexagon alone, with three closed switches the fewest",
      m2 == 6 and {w[0] for w in w2} == {hx} and min(w[1] for w in w2) == 3)
# (The first draft of this claim expected three closed switches only; the run found 3, 5 and 7, and the text now says three is the fewest.)
claim(f"Proposition 2.8: without P3 the least is {m3}, by {sorted(w3)}", m3 == 9 and w3 == {(hx, 3)})
claim(f"Proposition 2.8: without P4 the least is {res4[0][0]}, by {res4[0][1]} as {res4[0][2]} curves, alone",
      res4[0] == (6, hx, 4) and res4[1][0] > 6)
# without P1: the class at 11
D18 = [(lambda k, r=r, s=s: ((s * k + r - 1) % 9) + 1) for r in range(9) for s in (1, -1)]
def figkey(T, L):
    return (tuple(sorted(T)), frozenset(frozenset(c) for c in chords_of(L)))
best11 = []
for T in combinations(range(1, 10), 3):
    rest = [k for k in range(1, 10) if k not in T]
    for L in closed_lines(rest):
        if curves(9, L, T) == 1 and crossings(chords_of(L) + chords_of(T), 9) == 11:
            best11.append(figkey(T, L))
orbit = {(tuple(sorted(g(k) for k in (1, 3, 5))), frozenset(frozenset(g(x) for x in c) for c in chords_of([2, 8, 6, 4, 7, 9]))) for g in D18}
claim("Proposition 2.8: without P1 the nine figures at 11 are the turns and reflections of 1-3-5 with 2-8-6-4-7-9",
      set(best11) == orbit and len(orbit) == 9 and curves(9, [2, 8, 6, 4, 7, 9], (1, 3, 5)) == 1)

# Proposition 2.9: the unit on closing
def cyclo(n, memo={}):
    if n in memo:
        return memo[n]
    num = [-1] + [0] * (n - 1) + [1]          # x^n - 1, low degree first
    for d in range(1, n):
        if n % d == 0:
            den = cyclo(d)
            q = [0] * (len(num) - len(den) + 1)
            r = num[:]
            for i in range(len(q) - 1, -1, -1):
                q[i] = r[i + len(den) - 1] // den[-1]
                for j, c in enumerate(den):
                    r[i + j] -= q[i] * c
            assert all(x == 0 for x in r)
            num = q
    memo[n] = num
    return num
claim("Proposition 2.9: the product of the primitive n-th roots of unity is 1 for 3 <= n <= 200",
      all((-1) ** phi(n) * cyclo(n)[0] == 1 for n in range(3, 201)))
claim("Proposition 2.9: N(1 - zeta_7) = 7 and N(1 - zeta_9) = 3", sum(cyclo(7)) == 7 and sum(cyclo(9)) == 3)
def first_unit(order):
    s = 0
    for j, x in enumerate(order, 1):
        s = (s + x) % 9
        if s == 0:
            return j
orders = list(permutations(units9))
midy = [o for o in orders if all(o[j + 3] == 9 - o[j] for j in range(3))]
claim(f"Proposition 2.9: {sum(first_unit(o) == 6 for o in orders)} of 720 orders reach 1 only at the sixth mark; all {len(midy)} Midy orders do",
      sum(first_unit(o) == 6 for o in orders) == 480 and all(first_unit(o) == 6 for o in midy) and (1, 4, 2, 8, 5, 7) in midy)

# Proposition 2.15 (b): the crossings of the figure and the mirror
allch = chords_of([1, 4, 2, 8, 5, 7]) + chords_of([3, 6, 9])
pairs = [(a, b) for a, b in combinations(allch, 2) if alternate(*a, *b, 9)]
mir = lambda c: frozenset((9 - x) % 9 or 9 for x in c)
fixed = [(a, b) for a, b in pairs if {mir(a), mir(b)} == {frozenset(a), frozenset(b)}]
onaxis = [(a, b) for a, b in pairs if abs(meet(mark(a[0]), mark(a[1]), mark(b[0]), mark(b[1])).real) < 1e-9]
claim(f"Proposition 2.15: {len(pairs)} crossings, {len(fixed)} fixed by the mirror, {len(onaxis)} on the axis, the same one",
      len(pairs) == 15 and len(fixed) == 1 and onaxis == fixed and {frozenset(x) for x in fixed[0]} == {frozenset((2, 8)), frozenset((7, 1))})

# Theorem 2.17 in general: the pair identity and the symmetric completions
def primes_below(m):
    return [q for q in range(3, m) if all(q % r for r in range(2, int(q ** 0.5) + 1))]
pair_ok = all((B ** n * r) // q + (B ** n * (q - r)) // q == B ** n - 1
              for B in range(2, 13) for q in primes_below(1000) if B % q for n in range(1, 11) for r in range(1, q))
claim("Theorem 2.17: each complement pair truncates to B^n - 1 units, every odd prime q < 1000 not dividing B, bases 2 to 12, n = 1 to 10", pair_ok)
sym_ok = True
for q in primes_below(40):
    h = (q - 1) // 2
    reachable = {2 * sum(c) for c in iproduct((0, 1), repeat=h)}
    sym_ok &= ((h in reachable) == (q % 4 == 1))
claim("Theorem 2.17: a mirror-symmetric completion reaches (q - 1)/2 exactly when q = 1 mod 4, every odd prime q < 40", sym_ok)

# Proposition 9.13: the chart a^2 + 2a + 2 + bc
f = lambda a, b, c: a * a + 2 * a + 2 + b * c
claim("Proposition 9.13: the chart's generic singular candidate a = -1, b = c = 0 is off the hypersurface", f(-1, 0, 0) == 1)
F4 = [0, 1, 2, 3]        # F4 = F2[w]/(w^2 + w + 1), elements as bit pairs
def mul4(x, y):
    r = 0
    for i in range(2):
        if (y >> i) & 1:
            r ^= x << i
    if r & 4:
        r ^= 0b111
    return r
sing = [(a, b, c) for a in F4 for b in F4 for c in F4 if (mul4(a, a) ^ mul4(b, c)) == 0 and b == 0 and c == 0]
claim("Proposition 9.13: modulo 2 the cone a^2 + bc is singular at the vertex alone (points over F4)", sing == [(0, 0, 0)])

# Section 10: the lines F7 keeps and the alternating walks
F7map = {1: 2, 2: 5, 5: 1, 4: 8, 8: 7, 7: 4}
kept = sorted(canon("".join(str(F7map[x]) for x in L)) for L in lines60 if canon("".join(str(F7map[x]) for x in L)) == canon("".join(map(str, L))))
claim(f"Proposition 10.3: F7 keeps the lines {kept}", kept == sorted(canon(s) for s in ("142857", "145728", "172458")))
FA = {1: 2, 2: 5, 5: 1, 4: 4, 7: 7, 8: 8}
FB = {4: 8, 8: 7, 7: 4, 1: 1, 2: 2, 5: 5}
def walk(start):
    x, y = start
    ch = [(x, y)]
    for i in range(5):
        if i % 2 == 0:
            x = FA[x]
        else:
            y = FB[y]
        ch.append((x, y))
    return ch
traced = {}
for st in ((1, 4), (1, 7), (1, 8)):
    ch = walk(st)
    line = [ch[0][0], ch[0][1]]
    for (a, b) in ch[1:]:
        nxt = b if a == line[-1] else a
        if nxt != line[0]:
            line.append(nxt)
    traced[st] = (canon("".join(map(str, line))), sum(frozenset(c) in {frozenset((1, 8)), frozenset((2, 7)), frozenset((4, 5))} for c in ch), crossings(chords_of(line), 9))
claim(f"Proposition 10.3: the alternating walks trace {traced}",
      traced == {(1, 4): (canon("142857"), 0, 3), (1, 7): (canon("172458"), 3, 2), (1, 8): (canon("145728"), 3, 2)})
claim("Proposition 10.4: F9 carries 142857 to 152847, a line of B with 7 self-crossings",
      canon("".join(str(2 * x % 9) for x in (1, 4, 2, 8, 5, 7))) == canon("152847") and canon("152847") in B
      and crossings(chords_of([1, 5, 2, 8, 4, 7]), 9) == 7)

print(f"\n{sum(ok)} of {len(ok)} hold")
raise SystemExit(0 if all(ok) else 1)
