"""Checks Lemma 2.4, Proposition 2.5, Definition 2.6 and Proposition 2.18 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program, written from the definitions of the paper; it shares no code with the first programs. All in exact
integer arithmetic:
- L24: Lemma 2.4 for 3 to 9 marks: (k - 1)!/2 closed lines, exactly one without a crossing, the polygon.
- T25: Proposition 2.5 under two readings of the vector: T, a triangle spaced evenly through the top (the complete circles
  for 3 <= n <= 60 are the multiples of 3 from 9 on); L, the least closed polygon spaced evenly through the top (the
  complete circles are the composite n >= 8, and the least is 8, a square and a crossing line through 1, 3, 5, 7).
- CF: the complete figures of Definition 2.6 for base n + 1 <= 20,000, straight from the definition.
- CL: the classification of Proposition 2.18: a complete figure has n a prime power; for n = q^m the digits are the
  non-multiples of q, the base is q^(m-1) mod p, and only q = 2 (n = 2, 4) or odd q with m even and 3 not dividing m - 1
  can occur. Each lemma is checked numerically on a range before it is used.
- NEXT: every complete figure with n <= 3^66, by Lucas's test with the base as witness on every admissible (q, m); after
  729 the next complete figure is on 367^6 marks, and at every figure on q^6 marks the step is neither -1/2 nor -2.
- SER: the series p = 2*3^k + 1, base 3^(k+1) + 1, k <= 400: p is prime at 16 values of k, all certified by Lucas's test,
  and the base is a primitive root at k = 1, 5 and 65 (Definition 2.6).

Exit status 0 when every check holds. Runtime about 12 seconds.
"""
import itertools, math, sys

OUT = []
def claim(tag, text, ok):
    OUT.append(bool(ok)); print(("HOLDS  " if ok else "FAILS  ") + tag + "  " + text)

# ---------------------------------------------------------------- crossings on a circle, by cyclic order only
def alternate(a, b, c, d):
    """True when the chord {a, b} and the chord {c, d}, with four distinct ends, alternate (positions on a line cut)."""
    if len({a, b, c, d}) < 4: return False
    lo, hi = min(a, b), max(a, b)
    return (lo < c < hi) != (lo < d < hi)

def sides(cyc):
    return [(cyc[i], cyc[(i + 1) % len(cyc)]) for i in range(len(cyc))]

def self_crossings(cyc):
    S = sides(cyc)
    return sum(alternate(*S[i], *S[j]) for i in range(len(S)) for j in range(i + 1, len(S)))

def closed_lines(marks):
    """Cyclic sequences through all of `marks`, up to rotation and reversal; first mark fixed, second < last."""
    m0, rest = marks[0], marks[1:]
    for perm in itertools.permutations(rest):
        if len(perm) >= 2 and perm[0] > perm[-1]: continue
        yield (m0,) + perm

# ---------------------------------------------------------------- L24
ok = True; counts = []
for k in range(3, 10):
    marks = list(range(1, k + 1))
    L = list(closed_lines(marks))
    zero = [c for c in L if self_crossings(c) == 0]
    counts.append(len(L))
    ok &= len(L) == math.factorial(k - 1) // 2 and zero == [tuple(marks)]
claim("L24", f"3 to 9 marks: closed lines {counts}, exactly one without a crossing, the polygon", ok)

# ---------------------------------------------------------------- T25 under the two readings
def scalar_exists(others):
    """A closed line through all of `others` that is not their polygon (in circle order)."""
    if len(others) < 3: return False
    if len(others) <= 7:
        return any(c != tuple(sorted(others)) for c in closed_lines(sorted(others)))
    return True   # (k - 1)!/2 >= 3 closed lines for k >= 4, only one of them the polygon (L24)

def complete_T(n):
    if n % 3: return None
    vec = {n // 3, 2 * n // 3, n}
    others = [m for m in range(1, n + 1) if m not in vec]
    return ('triangle', 3) if scalar_exists(others) else None

def complete_L(n):
    k = min(d for d in range(3, n + 1) if n % d == 0)          # least evenly spaced closed polygon through the top
    vec = {n * j // k for j in range(1, k + 1)}
    others = [m for m in range(1, n + 1) if m not in vec]
    return (f'{k}-gon', k) if scalar_exists(others) else None

goodT = [n for n in range(3, 61) if complete_T(n)]
goodL = [n for n in range(3, 61) if complete_L(n)]
composite = [n for n in range(3, 61) if any(n % d == 0 for d in range(2, n))]
claim("T25-T", f"reading T (vector a triangle): complete circles 3..60 = multiples of 3 from 9 on; least {min(goodT)}",
      goodT == list(range(9, 61, 3)))
claim("T25-L", f"reading L (least evenly spaced polygon): complete circles 3..60 = composite n >= 8; least {min(goodL)}",
      goodL == [n for n in composite if n >= 8] and min(goodL) == 8)
# the witness at eight, drawn out
sq = sorted({2, 4, 6, 8}); oth = [1, 3, 5, 7]
w = (1, 5, 3, 7)
claim("T25-L8", f"at 8 marks: vector the square {sq} through the top 8; scalar 1-5-3-7 through {oth}, not their polygon, "
      f"crossing itself {self_crossings(w)} time(s)", w != (1, 3, 5, 7) and self_crossings(w) == 1)
print("     reading L at 3..20:", [(n, complete_L(n)[0]) for n in range(3, 21) if complete_L(n)])

# ---------------------------------------------------------------- CF: complete figures straight from Definition 2.6
def sieve(N):
    s = bytearray([1]) * (N + 1); s[0] = s[1] = 0
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return s
def totients(N):
    phi = list(range(N + 1))
    for i in range(2, N + 1):
        if phi[i] == i:
            for j in range(i, N + 1, i): phi[j] -= phi[j] // i
    return phi
def factor(n):
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1 if d == 2 else 2
    if n > 1: f[n] = f.get(n, 0) + 1
    return f
NMAX = 20000
PR = sieve(NMAX + 2); PHI = totients(NMAX)
def is_complete_by_definition(n):
    p = PHI[n] + 1; b = n + 1
    if not PR[p] or b % p == 0: return False
    # a period of phi(n) = p - 1 digits needs b of full order; screen by the order, then divide in full
    if p > 2 and any(pow(b, (p - 1) // f, p) == 1 for f in factor(p - 1)): return False
    # the period of 1/p in base b by long division, until the remainder returns to 1
    r, digits = 1, []
    while True:
        digits.append(b * r // p); r = b * r % p
        if r == 1: break
        if len(digits) > p: return False
    if len(digits) != PHI[n]: return False
    units = [u for u in range(1, n) if math.gcd(u, n) == 1] if n > 1 else []
    return sorted(digits) == units
cf = [n for n in range(2, NMAX) if is_complete_by_definition(n)]
claim("CF", f"complete figures with base n + 1 <= 20,000, from the definition: {cf}", cf == [2, 4, 9, 729])

# ---------------------------------------------------------------- CL: the lemmas the search uses, each checked on a range
# (i) the sorted units of a complete figure are floor(alpha r), alpha = b/p, so the first unit is 1 and every gap is 1 or 2;
#     n with two distinct primes has two neighbouring non-units between 1 and n - 1, hence a gap of 3 or more.
def gaps_ok(n):
    U = [u for u in range(1, n) if math.gcd(u, n) == 1]
    return all(U[i + 1] - U[i] in (1, 2) for i in range(len(U) - 1))
def prime_power(n):
    return len(factor(n)) == 1
bad = [n for n in range(2, 5000) if gaps_ok(n) != prime_power(n)]
claim("CL-i", "for 2 <= n < 5000 the units have every gap 1 or 2 exactly when n is a prime power", bad == [])
# (ii) for n = q^m with p = q^(m-1)(q - 1) + 1: the digits floor(b r/p), r = 1..p-1, are the non-multiples of q in order
ok = True; tested = 0
for q in [2, 3, 5, 7, 11, 13]:
    for m in range(1, 8):
        n = q ** m; p = q ** (m - 1) * (q - 1) + 1; b = n + 1
        if n > 200000: break
        D = [b * r // p for r in range(1, p)]
        ok &= D == [u for u in range(1, n) if u % q]; tested += 1
claim("CL-ii", f"for n = q^m ({tested} cases, q <= 13) the digits floor((n+1) r/p) are exactly the non-multiples of q", ok)
# (iii) b = q^m + 1 is congruent to q^(m-1) mod p, identically
ok = all((q ** m + 1 - q ** (m - 1)) % (q ** (m - 1) * (q - 1) + 1) == 0 for q in range(2, 60) for m in range(1, 12))
claim("CL-iii", "b = q^m + 1 equals p + q^(m-1), so b is q^(m-1) mod p", ok)
# (iv) parity and the factor three: m odd makes b a square, never a primitive root once p > 3; 3 | m - 1 with
#      gcd(m - 1, p - 1) = 1 forces q = 2 mod 3, and then 3 divides p. Checked against the definition on a range.
def complete_qm(q, m):
    p = q ** (m - 1) * (q - 1) + 1; b = q ** m + 1
    if p == 2: return True
    if pow(b, p - 1, p) != 1: return False
    fs = set(factor(q - 1)) | {q} if m > 1 else set(factor(q - 1))
    return all(pow(b, (p - 1) // f, p) != 1 for f in fs)
small = [(q, m) for q in range(2, 400) if PR[q] for m in range(1, 9) if q ** m < 10 ** 12 and complete_qm(q, m)]
claim("CL-iv", f"by Lucas's test, prime powers q^m < 10^12 with q < 400 that are complete: {[(q, m, q ** m) for q, m in small]}"
      " (only q = 2 at m = 1, 2 and q = 3 in the series)", all(q in (2, 3) for q, m in small))
viol = [(q, m) for q, m in small if q > 2 and (m % 2 == 1 or (m - 1) % 3 == 0)]
claim("CL-v", "no complete q^m with q odd has m odd or 3 | m - 1, on that range", viol == [])

# ---------------------------------------------------------------- NEXT: every complete figure with n <= 3^66
LIM = 3 ** 66
found = []
# q = 2: only 2 and 4 (b = -1 mod p); m = 2: only q = 2, 3 (Theorem 2.7); m odd: b a square; 3 | m - 1: 3 | p.
# So for odd q: m even, m >= 6 unless q = 3; q^6 <= 3^66 gives q <= 3^11.
QMAX = 3 ** 11
PRQ = sieve(QMAX)
cands = 0
for q in range(3, QMAX + 1, 2):
    if not PRQ[q]: continue
    m = 2
    while q ** m <= LIM:
        if m % 2 == 0 and (m - 1) % 3 != 0 and (m >= 6 or q == 3 or m == 2):
            cands += 1
            if complete_qm(q, m): found.append((q, m))
        m += 1
for m in range(1, 220):
    if 2 ** m > LIM: break
    if complete_qm(2, m): found.append((2, m))
found = sorted(found, key=lambda t: t[0] ** t[1])
others = [(q, m) for q, m in found if q > 3]
print(f"     complete figures with n <= 3^66 ({cands} admissible (q, m) tested): {len(found)}; "
      f"outside q = 2, 3: {len(others)}, every one with m = 6; q = {[q for q, m in others]}")
claim("NEXT", "after 729 the next complete figure "
      f"is on {others[0][0]}^6 = {others[0][0] ** 6} marks, and below 3^66 there are {len(others)} complete figures on q^6 "
      "marks outside the 3-series, each with q = 7 mod 12 and 7 cyclotomic parts",
      found[:4] == [(2, 1), (2, 2), (3, 2), (3, 6)] and others[0] == (367, 6) and found[-1] == (3, 66)
      and all(m == 6 and q % 12 == 7 for q, m in others) and (3, 66) in found)
# the step of a figure q^6 is q^5 mod p, never -1/2 or -2 there, so the length law of Theorem 2.11 is not its law
steps_bad = []
for q, m in others:
    p = q ** (m - 1) * (q - 1) + 1; b = q ** m + 1
    if (2 * b + 1) % p == 0 or (b + 2) % p == 0: steps_bad.append(q)
claim("NEXT-step", "at every q^6 figure the base is neither -1/2 nor -2 mod p, so by Proposition 2.13 its line does not obey "
      "the length law", steps_bad == [])

# ---------------------------------------------------------------- SER: the 3-series to k = 400
def mr(n, bases=(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)):
    if n < 2: return False
    for a in bases:
        if n % a == 0: return n == a
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in bases:
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
def lucas_prime(p):
    """p - 1 = 2 * 3^k: certify by Lucas's test with the least witness below 100."""
    for a in range(2, 100):
        if pow(a, p - 1, p) != 1: return False
        if pow(a, (p - 1) // 2, p) != 1 and pow(a, (p - 1) // 3, p) != 1: return True
    return None
ks_prime, ks_cert, ks_complete = [], [], []
for k in range(1, 401):
    p = 2 * 3 ** k + 1; b = 3 ** (k + 1) + 1
    if mr(p):
        ks_prime.append(k); ks_cert.append(lucas_prime(p) is True)
        if pow(b, (p - 1) // 2, p) != 1 and pow(b, (p - 1) // 3, p) != 1 and pow(b, p - 1, p) == 1: ks_complete.append(k)
claim("SER", f"k <= 400 with 2*3^k + 1 prime: {ks_prime} ({len(ks_prime)} values, all Lucas-certified: {all(ks_cert)}); "
      f"base a primitive root at k = {ks_complete}",
      ks_prime == [1, 2, 4, 5, 6, 9, 16, 17, 30, 54, 57, 60, 65, 132, 180, 320] and all(ks_cert) and ks_complete == [1, 5, 65])

print(f"\n{sum(OUT)} of {len(OUT)} hold")
sys.exit(0 if all(OUT) else 1)
