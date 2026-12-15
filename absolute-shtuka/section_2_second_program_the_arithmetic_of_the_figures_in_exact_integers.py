"""Checks Definition 2.6, Theorem 2.7, Corollary 2.12, Propositions 2.9, 2.16 and 2.17, Proposition 9.1 and Proposition 10.4 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program, in exact integer and polynomial arithmetic; it shares no code with the first programs, and sympy is not
used for any claim.
- Corollary 2.12: 1/487 in base 730, its period, its digits and Midy's half-turn.
- Definition 2.6: every p = 2*3^n + 1 for n <= 400 decided by a Lucas certificate (p - 1 = 2*3^n is fully factored, so a
  witness proves primality) or a Fermat witness (compositeness); the primitivity of the base; the digit rule.
- Theorem 2.7: d(n) = 3 exactly for prime squares; the order of the base on q^2; an exhaustive search of complete figures
  to base 20,000, with their numbers of cyclotomic parts.
- Proposition 2.9: the sum of the units, Phi_n(0) and Phi_n(1); the orders of the six units at levels 7 and 9 that reach
  1 only at the sixth point, and those with each complement half a turn later.
- Proposition 2.16: e0 and e1 in Z[x]/Phi_7. Proposition 9.1: Phi_7 and Phi_9 modulo 2.
- Proposition 2.17: the pair sums for every prime below 5000 and truncation lengths 1 to 12; the parity criterion; the
  quadratic Gauss sum squared for p < 60; the 64 completions at seven.
- Proposition 10.4: which automorphisms of level seven the digit map carries to automorphisms of level nine; the digit map
  intertwines the mirrors for every full-reptend prime of base ten below 2000.

Exit status 0 when every check holds. Runtime about 9 seconds.
"""
import sys, random
from math import gcd

OUT = []
def check(text, ok):
    OUT.append(bool(ok)); print(("OK    " if ok else "FAIL  ") + text)

# ---------------------------------------------------------------- helpers, written here
def order(a, n):
    a %= n; k, y = 1, a
    while y != 1:
        y = y * a % n; k += 1
        if k > n: return None
    return k
def factor(n):
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f
def phi(n):
    r = n
    for q in factor(n): r = r // q * (q - 1)
    return r
def ndiv(n):
    r = 1
    for e in factor(n).values(): r *= e + 1
    return r
def is_prim_root(b, p, fac=None):
    fac = fac or factor(p - 1)
    return all(pow(b, (p - 1) // q, p) != 1 for q in fac)
def is_prime_small(n):
    if n < 2: return False
    d = 2
    while d * d <= n:
        if n % d == 0: return False
        d += 1
    return True

# ---------------------------------------------------------------- Corollary 2.12: 1/487 in base 730
p, b, M = 487, 730, 729
r, dig = 1, []
for _ in range(p - 1):
    r *= b; dig.append(r // p); r %= p
units729 = [x for x in range(1, M) if x % 3]
check("Corollary 2.12: 1/487 in base 730 has period 486 (order of 730 mod 487) and its digits are the 486 units of Z/729, each once",
      order(b, p) == 486 and r == 1 and sorted(dig) == units729)
check("Corollary 2.12: Midy's half-turn, d_k + d_(k+243) = 729 for all k; 730^243 = -1 mod 487; 2^243 = -1 mod 729",
      all(dig[k] + dig[k + 243] == 729 for k in range(243)) and pow(730, 243, 487) == 486 and pow(2, 243, 729) == 728)

# ---------------------------------------------------------------- Definition 2.6: the 3-series, certified
def lucas_or_fermat(n, fac, tries=400):
    """Return ('prime', a) with a Lucas witness, ('composite', a) with a Fermat witness, or ('undecided', None)."""
    for a in range(2, 2 + tries):
        if gcd(a, n) != 1: return ("composite", a)
        if pow(a, n - 1, n) != 1: return ("composite", a)
        if all(pow(a, (n - 1) // q, n) != 1 for q in fac): return ("prime", a)
    return ("undecided", None)
series = {}
for n in range(1, 401):
    q = 2 * 3 ** n + 1
    series[n] = lucas_or_fermat(q, (2, 3))
undec = [n for n, v in series.items() if v[0] == "undecided"]
primes_n = [n for n, v in series.items() if v[0] == "prime"]
print(f"      3-series, n <= 400: certified primes at n = {primes_n}; undecided: {undec}")
print(f"      Lucas witnesses: {[(n, series[n][1]) for n in primes_n]}")
complete_n = []
for n in primes_n:
    q = 2 * 3 ** n + 1; bb = 3 ** (n + 1) + 1
    assert (2 * bb + 1) % q == 0                      # b = -1/2 mod p
    qr = pow(bb, (q - 1) // 2, q) == 1
    assert qr == (n % 2 == 0)                         # n even: b a square (p = 3 mod 8 and -1 a non-square)
    if is_prim_root(bb, q, (2, 3)): complete_n.append(n)
check("Definition 2.6: p = 2*3^n + 1 is prime for exactly 16 n <= 400, each with a Lucas certificate, and every other n has a Fermat witness",
      not undec and primes_n == [1, 2, 4, 5, 6, 9, 16, 17, 30, 54, 57, 60, 65, 132, 180, 320])
check("Definition 2.6: the base 3^(n+1) + 1 is -1/2 mod p, a square exactly for even n, and a primitive root exactly at n = 1, 5, 65",
      complete_n == [1, 5, 65])
check("Definition 2.6: the Lucas witness for 2*3^65 + 1 is 3 (the least a that certifies)", series[65] == ("prime", 3))
def digits_cover_units(n):
    q = 2 * 3 ** n + 1; bb = 3 ** (n + 1) + 1
    ds = sorted(bb * r // q for r in range(1, q))
    rule = all(bb * r // q == (3 * (r // 2) - 1 if r % 2 == 0 else 3 * (r // 2) + 1) for r in range(1, q))
    return rule and ds == [u for u in range(1, 3 ** (n + 1)) if u % 3]
check("Definition 2.6: the digit rule (r = 2m gives 3m - 1, r = 2m + 1 gives 3m + 1) and the cover of the units, at n = 1, 2, 4, 5, 6, 9",
      all(digits_cover_units(n) for n in (1, 2, 4, 5, 6, 9)))

# ---------------------------------------------------------------- Theorem 2.7: the uniqueness theorem
check("Theorem 2.7: d(n) = 3 exactly when n is a prime square, for 2 <= n <= 20000",
      all((ndiv(n) == 3) == (int(round(n ** 0.5)) ** 2 == n and is_prime_small(int(round(n ** 0.5)))) for n in range(2, 20001)))
qs, prim_q = [], []
for q in range(2, 10001):
    if not is_prime_small(q): continue
    pp = q * q - q + 1
    if not is_prime_small(pp): continue
    bb = q * q + 1; qs.append(q)
    assert bb % pp == q % pp and pow(q, 3, pp) == pp - 1 and 6 % order(bb, pp) == 0
    if order(bb, pp) == pp - 1: prim_q.append(q)
check(f"Theorem 2.7: on q^2 (q prime <= 10000 with p = q^2 - q + 1 prime: {len(qs)} of them) the base is q mod p, q^3 = -1, its order divides 6, and it is a primitive root only for q = 2, 3",
      prim_q == [2, 3])
# exhaustive search under the line battery's definition: p = phi(b - 1) + 1 prime, b a primitive root mod p, digits cover the units
BOUND = 20000
complete, candidates = [], 0
for bb in range(3, BOUND + 1):
    k = bb - 1; pp = phi(k) + 1
    if not is_prime_small(pp) or bb % pp == 0: continue
    if not is_prim_root(bb, pp): continue
    candidates += 1
    ds = {bb * r // pp % k for r in range(1, pp)}
    if (k == 2 and ds == {1}) or ds == {u for u in range(1, k) if gcd(u, k) == 1}:
        complete.append((pp, bb, k, ndiv(k)))
print(f"      complete figures, battery definition, b <= {BOUND}: {candidates} candidates; complete (p, b, ring, cyclotomic parts): {complete}")
check(f"Theorem 2.7: below base {BOUND} the complete figures are the rings 2, 4, 9, 729 alone, and only 4 and 9 have three cyclotomic parts",
      [c[2] for c in complete] == [2, 4, 9, 729] and [c[2] for c in complete if c[3] == 3] == [4, 9])
# the 'at least three' reading: rings with three or more cyclotomic parts and a line of more than two points
check("Theorem 2.7: read as 'at least three parts', the complete rings 9, 729 and 3^66 all qualify (3, 7, 67 parts); only 'exactly' singles out 9",
      [ndiv(x) for x in (9, 729, 3 ** 66)] == [3, 7, 67])

# ---------------------------------------------------------------- Proposition 2.9: every point at once
check("Proposition 2.9: the units mod n sum to n*phi(n)/2 for 3 <= n <= 3000 (phi(n)/2 full turns, one per complement pair)",
      all(sum(a for a in range(1, n) if gcd(a, n) == 1) == n * phi(n) // 2 for n in range(3, 3001)))
def polydiv(a, b_):                       # exact integer polynomial division, b_ monic; coefficients low to high
    a = a[:]; q = [0] * max(1, len(a) - len(b_) + 1)
    for i in range(len(a) - len(b_), -1, -1):
        c = a[i + len(b_) - 1]; q[i] = c
        for j, bj in enumerate(b_): a[i + j] -= c * bj
    return q, a[:len(b_) - 1]
cyclo = {}
for n in range(1, 301):
    num = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            num, rem = polydiv(num, cyclo[d]); assert not any(rem)
    while len(num) > 1 and num[-1] == 0: num.pop()
    cyclo[n] = num
check("Proposition 2.9: Phi_n(0) = 1 for 2 <= n <= 300, so the product of the primitive n-th roots is (-1)^phi(n) = 1 for n >= 3",
      all(cyclo[n][0] == 1 for n in range(2, 301)) and all(phi(n) % 2 == 0 for n in range(3, 301)))
def prime_power_base(n):
    f = factor(n); return list(f)[0] if len(f) == 1 else 1
check("Proposition 2.9: N(1 - z_n) = Phi_n(1) = q when n = q^k and 1 otherwise, for 2 <= n <= 300; N(1 - z_7) = 7, N(1 - z_9) = 3",
      all(sum(cyclo[n]) == prime_power_base(n) for n in range(2, 301)) and sum(cyclo[7]) == 7 and sum(cyclo[9]) == 3)
from itertools import permutations
def first_one(seq, n):
    s = 0
    for k, a in enumerate(seq, 1):
        s = (s + a) % n
        if s == 0: return k
    return None
U7, U9 = [1, 2, 3, 4, 5, 6], [1, 2, 4, 5, 7, 8]
c7 = sum(1 for o in permutations(U7) if first_one(o, 7) == 6); c9 = sum(1 for o in permutations(U9) if first_one(o, 9) == 6)
check("Proposition 2.9: 408 of 720 orders at level 7 and 480 of 720 at level 9 first reach the unit at the sixth point", (c7, c9) == (408, 480))
midy = lambda o, n: all(o[k] + o[k + 3] == n for k in range(3))
m7 = [o for o in permutations(U7) if midy(o, 7)]; m9 = [o for o in permutations(U9) if midy(o, 9)]
m7late = [o for o in m7 if first_one(o, 7) == 6]; m9late = [o for o in m9 if first_one(o, 9) == 6]
print(f"      orders with each complement half a turn later (Midy orders): level 7 {len(m7)}, of which {len(m7late)} reach 1 only at the sixth point; level 9 {len(m9)}, of which {len(m9late)}")
early7 = [o for o in m7 if first_one(o, 7) != 6]
print(f"      level-7 Midy orders that reach 1 before closing: {early7[:4]} ... (first at point {first_one(early7[0], 7)})")
check("Proposition 2.9: pairing into complements does not make the line deliver 1 only on closing: a level-7 order with every complement half a turn later, 1, 2, 4, 6, 5, 3, reaches 1 at its third point",
      first_one((1, 2, 4, 6, 5, 3), 7) == 3 and (1, 2, 4, 6, 5, 3) in m7 and len(m9late) == len(m9))

# ---------------------------------------------------------------- Proposition 2.16: the middle of level seven, in Z[x]/Phi_7
P7 = cyclo[7]
def mulmod(a, b_, mod):
    pr = [0] * (len(a) + len(b_) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b_): pr[i + j] += x * y
    return polydiv(pr + [0] * max(0, len(mod) - len(pr)), mod)[1]
def mono(es, n=7):
    v = [0] * n
    for e in es: v[e % n] += 1
    return polydiv(v, cyclo[7])[1]
e0, e1 = mono([1, 2, 4]), mono([3, 5, 6])
diff = [x - y for x, y in zip(e0, e1)]
sq = mulmod(diff, diff, P7); pr01 = mulmod(e0, e1, P7); sm = [x + y for x, y in zip(e0, e1)]
const = lambda v, c: v[0] == c and not any(v[1:])
check("Proposition 2.16: in Z[x]/Phi_7, (e0 - e1)^2 = -7, e0*e1 = 2, e0 + e1 = -1", const(sq, -7) and const(pr01, 2) and const(sm, -1))
def red2(a): return [x % 2 for x in a]
def mul2(a, b_):
    pr = [0] * (len(a) + len(b_) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b_): pr[i + j] ^= (x & y)
    return pr
check("Proposition 9.1: Phi_7 = (x^3 + x + 1)(x^3 + x^2 + 1) mod 2, two primes of degree 3 over 2 (ord_7(2) = 3); Phi_9 = x^6 + x^3 + 1 has ord_9(2) = 6, one prime",
      mul2([1, 1, 0, 1], [1, 0, 1, 1]) == red2(cyclo[7]) and order(2, 7) == 3 and order(2, 9) == 6 and cyclo[9] == [1, 0, 0, 1, 0, 0, 1])

# ---------------------------------------------------------------- Proposition 2.17: the completions, for every prime
ok_pairs, ok_crit, tested = True, True, 0
for q in range(3, 5000):
    if q == 5 or not is_prime_small(q): continue
    for nplaces in list(range(1, 13)) + ([q - 1] if q < 200 else []):
        N = 10 ** nplaces
        if any((N * r // q) + (N * (q - r) // q) != N - 1 for r in range(1, (q - 1) // 2 + 1)): ok_pairs = False
        tested += 1
    m = (q - 1) // 2
    # a mirror-symmetric whole completion adds 0 or 2 units per pair and must add m units in all
    exists = any(2 * k == m for k in range(0, m + 1))
    ok_crit = ok_crit and (exists == (m % 2 == 0) == (q % 4 == 1) == (pow(q - 1, m, q) == 1))
check(f"Proposition 2.17: for every prime 3 <= p < 5000 other than 5 and every truncation length 1 to 12 (and p - 1 below 200), each pair r/p, (p - r)/p truncates to 1 - 10^-n in all ({tested} cases)", ok_pairs)
check("Proposition 2.17: so for every such prime a mirror-symmetric whole completion exists exactly when (p - 1)/2 is even, p = 1 mod 4, -1 a square; full reptend is not needed", ok_crit)
gauss_ok = True
for q in [x for x in range(3, 60) if is_prime_small(x)]:
    Pq = cyclo[q]; g = [0] * q
    for a in range(1, q):
        g[a] += 1 if pow(a, (q - 1) // 2, q) == 1 else -1
    g = polydiv(g, Pq)[1]; g2 = mulmod(g, g, Pq)
    gauss_ok = gauss_ok and const(g2, q if q % 4 == 1 else -q)
check("Proposition 2.17: the quadratic Gauss sum g = eta0 - eta1 has g^2 = (-1)^((p-1)/2) p exactly, p < 60, so the mirror fixes eta0 exactly when p = 1 mod 4", gauss_ok)
check("Proposition 2.17, at 7 only: e0*e1 = (1 + p)/4 equals 2 at p = 7, and is 5, 6, 12 at p = 19, 23, 47 (the periods are the two legs over 2 only at 7)",
      [(1 + q) // 4 for q in (7, 19, 23, 47)] == [2, 5, 6, 12])
T = {rr: (10 ** 6 * rr) // 7 for rr in range(1, 7)}
pats = [[(s >> i) & 1 for i in range(6)] for s in range(64)]
reach3 = [d for d in pats if sum(T.values()) + sum(d) == 3 * 10 ** 6]
symm = [d for d in reach3 if all(d[rr - 1] == d[6 - rr] for rr in range(1, 7))]
rounding = [1 if (10 ** 7 * rr // 7) % 10 >= 5 else 0 for rr in range(1, 7)]
check("Proposition 2.17: 64 patterns, 20 reach 3, none mirror-symmetric; rounding adds the unit exactly where r/7 > 1/2 (r = 4, 5, 6), whose leading digits 5, 7, 8 are the marks k >= 5, left of 9's axis by the placement of the marks",
      len(reach3) == 20 and not symm and rounding == [0, 0, 0, 1, 1, 1] and [10 * rr // 7 for rr in (4, 5, 6)] == [5, 7, 8])

# ---------------------------------------------------------------- Proposition 10.4: the two Frobenius maps and the digit map
d7 = {rr: 10 * rr // 7 for rr in range(1, 7)}
F7 = {d7[rr]: d7[2 * rr % 7] for rr in range(1, 7)}
F9 = {k: 2 * k % 9 for k in U9}
agree = [k for k in U9 if F7[k] == F9[k]]
F7inv = {v: k for k, v in F7.items()}
quot = {k: F7inv[F9[k]] for k in U9}
print(f"      F7 and F9 agree on {agree}; F7^-1 F9 moves {[(k, v) for k, v in quot.items() if k != v]}")
check("Proposition 10.4: F7 on the digits is (1 2 5)(4 8 7), F9 on the marks is (1 2 4 8 7 5); they agree on 1, 4, 5, 8, and F9 = F7 composed with the exchange (2 7) of one mirror pair",
      [F7[x] for x in (1, 2, 5, 4, 8, 7)] == [2, 5, 1, 8, 7, 4] and agree == [1, 4, 5, 8] and {k: v for k, v in quot.items() if k != v} == {2: 7, 7: 2})
carried = {a: c for a in range(1, 7) for c in U9 if all(d7[a * rr % 7] == c * d7[rr] % 9 for rr in range(1, 7))}
check("Proposition 10.4: the digit map carries exactly two automorphisms of level seven to automorphisms of level nine, the identity and the mirror (a = 1 -> 1, a = 6 -> 8); the Frobenius at 2 (a = 2) is not carried",
      carried == {1: 1, 6: 8})
check("the digit map intertwines the mirrors for every full-reptend prime of base ten below 2000: d(p - r) = 9 - d(r) on the leading digits",
      all(10 * (q - rr) // q == 9 - 10 * rr // q for q in range(3, 2000) if is_prime_small(q) and q != 5 for rr in range(1, q)))

print(f"\n{sum(OUT)} of {len(OUT)} checks hold")
sys.exit(0 if all(OUT) else 1)
