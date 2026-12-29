"""27 December 2026. Integers and polynomials over F_2 only; exact.

For an odd exponent r >= 3 and a nonzero integer k, the Frobenius locus of degree k on the r-perfected torus is
the set of odd levels N >= 3 with r^k = 2 modulo N: the divisors of M_k = r^k - 2 (k > 0) or of
M_k = 2 r^|k| - 1 (k < 0). A level N has the degrees k in k0 + n Z, n the order of r modulo N.

Pinned, all exact:
- A. At the levels 7 and 9, for each letter, the degrees; the least positive one (2, 4, 1, 5: Proposition 9.4 of
  version 8) and the one of least absolute value (2, -2, 1, -1: the lifts of Theorem 13.1.108). For the letter 5 the
  two differ.
- B. For the four joint exponents 101, 59, 47, 5 and for r = 3, 11: M_k for |k| <= 4, its odd divisors, and that
  level 7 or 9 divides M_k exactly when k is one of its degrees.
- C. For distinct odd N, N' <= 199 the cyclotomic polynomials Phi_N, Phi_N' are coprime modulo 2, and x^M - 1 is
  separable modulo 2 for odd M: the levels are disjoint over Z_2, so Z_2[x]/(x^M - 1) is the product of the
  Z_2[zeta_N], N | M.
- D. Predictions at the levels 5, 11, 13, 15, 17, 21: for every unit b, whether 2 is a power of b, the least
  positive degree, the degree of least absolute value, the number of places over 2, the number of orbits of b
  on them.
- E. Null model. Among odd levels 3 <= N <= 99 and units b with 2 in <b>: how often the least |k| equals the
  number of places over 2 in the orbit (as it does at 7 and 9 for every letter). The count of an independent program
  (708 of 954 coprime pairs) is recomputed, and beside it the number of pairs at which two levels have
  different degrees of least absolute value for some r.
- F. The least positive degree k of a level N satisfies r^k >= N + 2, so only finitely many levels have a
  degree of absolute value at most J.
"""
import sys
from math import gcd
ok = True
def need(c, what):
    global ok
    if not c:
        ok = False; print("FAIL:", what)

def order(b, N):
    x, n = b % N, 1
    while x != 1: x = x * b % N; n += 1
    return n
def degrees(b, N):
    """(n, k0): n the order of b modulo N, k0 the least k > 0 with b^k = 2 modulo N, or (n, None)."""
    n = order(b, N); x = 1
    for k in range(1, n + 1):
        x = x * b % N
        if x == 2 % N: return n, k
    return n, None
def least_abs(n, k0):
    return k0 if k0 <= n - k0 else k0 - n          # k0 - n < 0; ties (k0 = n/2) are reported as positive
def places(N):                                     # number of places of Q(zeta_N) over 2
    phi = sum(1 for x in range(1, N) if gcd(x, N) == 1)
    return phi // order(2, N), phi
def orbits_on_places(b, N):                        # orbits of <b> on (Z/N)^x / <2>
    units = [x for x in range(1, N) if gcd(x, N) == 1]
    H = set(); x = 1
    while True:
        H.add(x); x = x * 2 % N
        if x == 1: break
    seen = set(); m = 0
    for u in units:
        c = min(u * h % N for h in H)
        if c in seen: continue
        m += 1; y = c
        while True:
            seen.add(min(y * h % N for h in H)); y = y * b % N
            if min(y * h % N for h in H) == c: break
    return m

print("A. The degrees at the levels 7 and 9")
pub_pos = {(7, 3): 2, (7, 5): 4, (9, 2): 1, (9, 5): 5}       # v8 Proposition 9.4
pub_abs = {(7, 3): 2, (7, 5): -2, (9, 2): 1, (9, 5): -1}     # Theorem 13.1.108: Phi^2, Phi^-2, Phi, Phi^-1
pub_legs = {(7, 3): 2, (7, 5): 2, (9, 2): 1, (9, 5): 1}      # Theorems 13.1.106, 13.1.107
for (N, b) in sorted(pub_pos):
    n, k0 = degrees(b, N); ka = least_abs(n, k0); g, phi = places(N)
    print("   level %d letter %d: order %d, degrees %d + %dZ, least positive %d, least absolute %+d, places over 2: %d"
          % (N, b, n, k0, n, k0, ka, g))
    need(k0 == pub_pos[(N, b)], "least positive degree against Proposition 9.4")
    need(ka == pub_abs[(N, b)], "degree of least absolute value against Theorem 13.1.108")
    need(abs(ka) == pub_legs[(N, b)], "number of legs against Theorems 13.1.106, 13.1.107")
    need(abs(ka) == g, "legs = places over 2 at 7 and 9")
need([pub_pos[x] == abs(pub_abs[x]) for x in sorted(pub_pos)] == [True, False, True, False],
     "least positive = least absolute exactly for the letters 3 (level 7) and 2 (level 9)")

print("B. The Frobenius loci for the joint exponents")
def M(r, k): return r ** k - 2 if k > 0 else 2 * r ** (-k) - 1
def odd_divisors(m, cap=10 ** 4):
    return [d for d in range(3, min(m, cap) + 1, 2) if m % d == 0]
for r in (101, 59, 47, 5, 3, 11):
    for k in (1, 2, 3, 4, -1, -2, -3, -4):
        m = M(r, k); need(m % 2 == 1 and gcd(m, r) == 1, "M_k odd and prime to r")
        for N in (7, 9):
            if gcd(r, N) != 1: continue
            n, k0 = degrees(r, N)
            indeg = k0 is not None and (k - k0) % n == 0
            need((m % N == 0) == indeg, "level %d in the locus of degree %d for r = %d" % (N, k, r))
        if abs(k) <= 2:
            print("   r = %3d, degree %+d: M = %d, levels up to 10^4: %s" % (r, k, m, odd_divisors(m)))

print("C. The levels are disjoint over Z_2")
def cyclo2(n, _c={}):                              # Phi_n modulo 2 as a bit mask
    if n not in _c:
        p = (1 << n) | 1
        for d in range(1, n):
            if n % d == 0: p = pdiv(p, cyclo2(d))
        _c[n] = p
    return _c[n]
def pdivmod(a, b):
    q = 0; db = b.bit_length()
    while a.bit_length() >= db:
        s = a.bit_length() - db; q |= 1 << s; a ^= b << s
    return q, a
def pdiv(a, b):
    q, rem = pdivmod(a, b); assert rem == 0; return q
def pgcd(a, b):
    while b: a, b = b, pdivmod(a, b)[1]
    return a
odd = list(range(1, 200, 2)); pairs = 0
for i, N1 in enumerate(odd):
    for N2 in odd[i + 1:]:
        pairs += 1; need(pgcd(cyclo2(N1), cyclo2(N2)) == 1, "Phi_%d, Phi_%d coprime modulo 2" % (N1, N2))
print("   %d pairs of distinct odd N, N' <= 199: Phi_N and Phi_N' coprime modulo 2: %s" % (pairs, ok))

print("D. Predictions at levels where nothing is published")
for N in (5, 11, 13, 15, 17, 21):
    g, phi = places(N); rows = []
    for b in range(2, N):
        if gcd(b, N) != 1: continue
        n, k0 = degrees(b, N)
        if k0 is None: rows.append("%d: none" % b); continue
        ka = least_abs(n, k0)
        rows.append("%d: %d|%+d|%d" % (b, k0, ka, orbits_on_places(b, N)))
    print("   level %2d (phi = %d, places over 2: %d). letter: least positive | least absolute | orbits on places"
          % (N, phi, g))
    print("      " + "; ".join(rows))

print("E. Null model")
tot = hit = totgen = hitgen = 0
for N in range(3, 100, 2):
    g, phi = places(N)
    for b in range(2, N):
        if gcd(b, N) != 1: continue
        n, k0 = degrees(b, N)
        if k0 is None: continue
        ka = abs(least_abs(n, k0)); gb = n // order(2, N)   # places over 2 in the orbit of b
        tot += 1; hit += (ka == gb)
        if n == phi: totgen += 1; hitgen += (ka == gb)
print("   odd levels 3..99, letters b with 2 in <b>: %d; least |k| = places in the orbit: %d" % (tot, hit))
print("   of these, b a generator of the units: %d; least |k| = places over 2: %d" % (totgen, hitgen))
lv = list(range(3, 100, 2)); P = Q = D = 0
tab = {n: [(b,) + degrees(b, n) for b in range(1, n) if gcd(b, n) == 1] for n in lv}
for i, n1 in enumerate(lv):
    for n2 in lv[i + 1:]:
        if gcd(n1, n2) != 1: continue
        P += 1; q = d = False
        # by the Chinese remainder theorem r runs over the pairs (r mod n1, r mod n2) of units;
        # r^k = 2 modulo n1 n2 has a solution exactly when k1 = k2 modulo gcd(a1, a2)
        for (b1, a1, k1) in tab[n1]:
            if k1 is None: continue
            for (b2, a2, k2) in tab[n2]:
                if k2 is None: continue
                if (k1 - k2) % gcd(a1, a2) != 0: q = True
                if abs(least_abs(a1, k1)) != abs(least_abs(a2, k2)): d = True
            if q and d: break
        Q += q; D += d
print("   coprime pairs of odd levels up to 99: %d; no joint iterate for some r: %d; different numbers of legs for some r: %d"
      % (P, Q, D))
need(P == 954 and Q == 708, "the independent count 708 of 954")

print("F. The least positive degree grows with the level")
for r in (3, 5, 101):
    for N in range(3, 2000, 2):
        if gcd(N, r) != 1: continue
        n, k0 = degrees(r, N)
        if k0 is None: continue
        need(r ** k0 >= N + 2, "r^k >= N + 2")
    div = {k: set(odd_divisors(r ** k - 2, 10 ** 6)) for k in (1, 2, 3)}
    cnt = {J: len(set().union(*[div[k] for k in range(1, J + 1)])) for J in (1, 2, 3)}
    print("   r = %3d: r^k >= N + 2 at every level to 1999; levels up to 10^6 with a positive degree at most J: %s" % (r, cnt))
print("ALL CHECKS HOLD" if ok else "FAILURE")
sys.exit(0 if ok else 1)
