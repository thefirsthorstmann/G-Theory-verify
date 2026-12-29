"""27 December 2026. Written independently of the first programs.

The null model for the mirror quotient: the same rule at the primes 3, 5, 7, 11, 13.
For a prime p and a level N1 >= 3 prime to p (even levels included), the divisor j*(level N1) over F_p is
T^phi(N1) Phi_N1(T + 1/T) mod p. Its roots lie in mu_(q-1) or mu_(q+1), q = p^f, f the order of p modulo N1
(section_13_6_theorem_13_6_5_the_mirror_quotient_identity_and_its_census_at_the_prime_2, part B, and by hand), so for N1 > 20 only levels d dividing q - 1 or q + 1 are tried; for
N1 <= 20 every level is tried and the filter is asserted to lose nothing.
Pinned, exact: for each p, the list of N1 <= NMAX at which j*(level N1) is (a) a sum of whole levels, each once,
(b) level N1 plus exactly one other whole level. Rule (b) is the rule under which (7, 9) arrives at p = 2.
Arithmetic: integer lists reduced modulo p. No floating point.
"""
import sys
from math import gcd

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 127
PRIMES = (3, 5, 7, 11, 13)

def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] += x * y
    return r
def pdivexact(a, b):
    a = a[:]; q = [0] * (len(a) - len(b) + 1)
    for i in range(len(q) - 1, -1, -1):
        q[i] = a[i + len(b) - 1] // b[-1]
        for j, y in enumerate(b): a[i + j] -= q[i] * y
    assert all(x == 0 for x in a)
    return q
_cyc = {}
def cyclo(n):
    if n not in _cyc:
        p = [-1] + [0] * (n - 1) + [1]
        for d in range(1, n):
            if n % d == 0: p = pdivexact(p, cyclo(d))
        _cyc[n] = p
    return _cyc[n]
def compose_j(P):
    n = len(P) - 1; r = [0] * (2 * n + 1); pw = [1]
    for k in range(n + 1):
        if P[k]:
            for i, x in enumerate(pw): r[i + n - k] += P[k] * x
        pw = pmul(pw, [1, 0, 1])
    return r
def red(a, p):
    a = [x % p for x in a]
    while a and a[-1] == 0: a.pop()
    return a
def modp(a, b, p):
    a = a[:]; inv = pow(b[-1], p - 2, p); db = len(b) - 1
    while len(a) - 1 >= db:
        c = a[-1] * inv % p; s = len(a) - 1 - db
        if c: a[s:] = [(x - c * y) % p for x, y in zip(a[s:], b)]
        while a and a[-1] == 0: a.pop()
    return a
def gcdp(a, b, p):
    while b: a, b = b, modp(a, b, p)
    return a
def deriv(a, p): return red([k * a[k] for k in range(1, len(a))], p)
def order(p, n):
    k, x = 1, p % n
    while x != 1: x = x * p % n; k += 1
    return k
def phi(n): return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)
_phi = {}
def ph(n):
    if n not in _phi: _phi[n] = phi(n)
    return _phi[n]

DEGMAX = 2 * (NMAX - 1)
# A level d can be whole in the divisor only if phi(d) <= DEGMAX. For d < 223092870 (the product of the primes
# to 23, the least d with d/phi(d) >= 6) one has phi(d) > d/6, so every such d is below DCAP = 6 DEGMAX.
DCAP = 6 * DEGMAX
assert DCAP < 223092870
total_b = 0
for p in PRIMES:
    whole_hits, plus_one = [], []
    left_out = 0
    for N in range(3, NMAX + 1):
        if N % p == 0: continue
        P = red(compose_j(cyclo(N)), p); n = len(P) - 1
        assert n == 2 * ph(N)
        f = order(p, N); sq = gcdp(P, deriv(P, p), p)
        distinct = n - (len(sq) - 1)
        whole, part, acc = [], [], 0
        for d in range(1, DCAP + 1):
            if d % p == 0 or ph(d) > n: continue
            passes = pow(p, f, d) in (1 % d, (d - 1) % d)
            if not passes and N > 20: continue          # the filter; for N1 <= 20 every d is tried
            m = len(gcdp(P, red(cyclo(d), p), p)) - 1
            assert passes or m == 0                     # the filter loses nothing where it is tested
            if m > 0:
                acc += m
                if m == ph(d): whole.append(d)
                else: part.append((d, m, ph(d)))
        rest = distinct - acc
        left_out += rest
        is_whole = (not part) and rest == 0 and distinct == n
        if is_whole: whole_hits.append((N, whole))
        if is_whole and len(whole) == 2 and N in whole: plus_one.append((N, whole))
    total_b += len(plus_one)
    print("p = %2d, N1 from 3 to %d prime to p:" % (p, NMAX))
    print("   roots in levels d with phi(d) above the degree (never whole), summed over N1: %d" % left_out)
    print("   (a) sum of whole levels, each once: %s" % whole_hits)
    print("   (b) level N1 plus exactly one other whole level: %s" % plus_one)
print("number of (p, N1) with rule (b) at the odd primes tried: %d" % total_b)
