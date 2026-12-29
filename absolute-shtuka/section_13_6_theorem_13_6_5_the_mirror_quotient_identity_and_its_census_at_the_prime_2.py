"""27 December 2026. Written independently of the first programs.

Pinned, all exact:
- A. Over the integers: T^3 Psi_7(T + 1/T) = Phi_7(T), T^3 Psi_9(T + 1/T) = Phi_9(T),
  Phi_7(X) - Psi_7(X) Psi_9(X) = 2 (3X^4 + 2X^3 - 3X^2 + 1), and the difference
  T^6 Phi_7(T + 1/T) - Phi_7(T) Phi_9(T) has content exactly 2.
- B. For q = p^f (p = 2, 3, 5, 7; f = 1..4): (T^2 + 1)^q - T^(q-1) (T^2 + 1) = (T^(q-1) - 1)(T^(q+1) - 1) mod p,
  which is T^q ((T + 1/T)^q - (T + 1/T)) = (T^(q-1) - 1)(T^(q+1) - 1).
- C. Census at the prime 2 for odd N1 from 3 to NMAX: the divisor j*(level N1) = T^phi(N1) Phi_N1(T + 1/T) mod 2,
  decomposed by the exact orders of its roots. No filter on the orders: every odd d with phi(d) <= degree is tried.
Arithmetic: integer lists over Z; Python integers as bit-polynomials over F_2. No floating point.
"""
import sys
from math import gcd

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 255
fails = 0
def check(name, ok):
    global fails
    if not ok: fails += 1
    print(("ok   " if ok else "FAIL ") + name)

# ---------- integer polynomials (lists, index = degree) ----------
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] += x * y
    return r
def psub(a, b):
    n = max(len(a), len(b)); r = [0] * n
    for i, x in enumerate(a): r[i] += x
    for i, y in enumerate(b): r[i] -= y
    while len(r) > 1 and r[-1] == 0: r.pop()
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
    """T^n P(T + 1/T) for P of degree n, over Z."""
    n = len(P) - 1; r = [0] * (2 * n + 1); pw = [1]
    for k in range(n + 1):
        if P[k]:
            for i, x in enumerate(pw): r[i + n - k] += P[k] * x
        pw = pmul(pw, [1, 0, 1])
    return r
def phi(n): return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)

print("A. identities over the integers")
Psi7 = [-1, -2, 1, 1]; Psi9 = [1, -3, 0, 1]
check("T^3 Psi_7(T + 1/T) = Phi_7(T)", compose_j(Psi7) == cyclo(7))
check("T^3 Psi_9(T + 1/T) = Phi_9(T)", compose_j(Psi9) == cyclo(9))
check("Phi_7(X) - Psi_7(X) Psi_9(X) = 2 (3X^4 + 2X^3 - 3X^2 + 1)",
      psub(cyclo(7), pmul(Psi7, Psi9)) == [2, 0, -6, 4, 6])
D = psub(compose_j(cyclo(7)), pmul(cyclo(7), cyclo(9)))
g = 0
for x in D: g = gcd(g, abs(x))
print("   difference T^6 Phi_7(T + 1/T) - Phi_7(T) Phi_9(T) =", D)
check("its content is exactly 2", g == 2)

print("B. the general identity modulo p, q = p^f")
for p in (2, 3, 5, 7):
    for f in (1, 2, 3, 4):
        q = p ** f
        if q > 700: continue
        lhs = [1]
        for _ in range(q): lhs = [x % p for x in pmul(lhs, [1, 0, 1])]
        lhs = psub(lhs, [0] * (q - 1) + [1, 0, 1])
        rhs = pmul([-1] + [0] * (q - 2) + [1], [-1] + [0] * q + [1])
        m = max(len(lhs), len(rhs)); lhs += [0] * (m - len(lhs)); rhs += [0] * (m - len(rhs))
        ok = all((x - y) % p == 0 for x, y in zip(lhs, rhs))
        check("p = %d, q = %d" % (p, q), ok)

# ---------- bit-polynomials over F_2 ----------
def bdeg(a): return a.bit_length() - 1
def bmod(a, b):
    db = bdeg(b)
    while a and bdeg(a) >= db: a ^= b << (bdeg(a) - db)
    return a
def bgcd(a, b):
    while b: a, b = b, bmod(a, b)
    return a
def bdivexact(a, b):
    q = 0; db = bdeg(b)
    while a and bdeg(a) >= db:
        s = bdeg(a) - db; q |= 1 << s; a ^= b << s
    assert a == 0
    return q
_c2 = {}
def cyclo2(n):
    if n not in _c2:
        p = (1 << n) | 1
        for d in range(1, n):
            if n % d == 0: p = bdivexact(p, cyclo2(d))
        _c2[n] = p
    return _c2[n]
def compose_j2(P):
    n = bdeg(P); r = 0; pw = 1
    for k in range(n + 1):
        if (P >> k) & 1: r ^= pw << (n - k)
        pw = (pw << 2) ^ pw
    return r

print("C. census at the prime 2, odd N1 from 3 to %d" % NMAX)
for N in (7, 9, 15, 21, 63):
    Pz = compose_j(cyclo(N)); b = 0
    for i, x in enumerate(Pz): b |= (x & 1) << i
    check("the F_2 route equals the integer route reduced, N1 = %d" % N, b == compose_j2(cyclo2(N)))
DEGMAX = 2 * (NMAX - 1)
B = 2 * DEGMAX * DEGMAX + 2          # phi(n) >= sqrt(n/2): beyond B every d has phi(d) > DEGMAX
ph = list(range(B + 1))
for i in range(2, B + 1):
    if ph[i] == i:
        for k in range(i, B + 1, i): ph[k] -= ph[k] // i
DMAX = max(d for d in range(1, B + 1, 2) if ph[d] <= DEGMAX)
print("   every odd d with phi(d) <= %d is at most %d (sieve to %d)" % (DEGMAX, DMAX, B))
whole_hits, two_hits, plus_one_hits = [], [], []
for N in range(3, NMAX + 1, 2):
    P = compose_j2(cyclo2(N)); n = bdeg(P)
    dP = 0
    for k in range(1, n + 1, 2):
        if (P >> k) & 1: dP |= 1 << (k - 1)
    assert n == 2 * ph[N] and bgcd(P, dP) == 1          # degree, and no repeated root
    whole, part, acc = [], [], 0
    for d in range(1, DMAX + 1, 2):
        if ph[d] > n: continue
        m = bdeg(bgcd(P, cyclo2(d)))
        if m > 0:
            acc += m
            (whole if m == ph[d] else part).append(d if m == ph[d] else (d, m, ph[d]))
    rest = n - acc
    is_whole = (not part) and rest == 0
    if is_whole: whole_hits.append((N, whole))
    if is_whole and len(whole) == 2: two_hits.append((N, whole))
    if is_whole and len(whole) == 2 and N in whole: plus_one_hits.append((N, whole))
    if is_whole or N in (15, 63) or N <= 21:
        print("   N1 = %3d: degree %3d, whole levels %s, partial (level, roots, phi) %s, roots of larger order %d"
              % (N, n, whole, part, rest))
print("   sum of whole levels:", whole_hits)
print("   exactly two whole levels:", two_hits)
print("   level N1 plus exactly one other whole level:", plus_one_hits)
check("whole levels exactly at N1 = 3, 7, 31, 127 (those in range)",
      [h[0] for h in whole_hits] == [x for x in (3, 7, 31, 127) if x <= NMAX])
check("level N1 plus one other level only at N1 = 7, with level 9", plus_one_hits == [(7, [7, 9])])
print("ALL CHECKS HOLD" if fails == 0 else "FAILURES: %d" % fails)
sys.exit(0 if fails == 0 else 1)
