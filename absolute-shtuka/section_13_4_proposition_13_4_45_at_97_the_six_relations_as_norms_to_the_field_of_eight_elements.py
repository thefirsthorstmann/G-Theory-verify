"""27 December 2026.  At p = 97, the six shortest relations that are not orbits of
doubling, written as relations among norms to the field with eight elements.  From the
definitions; imports no other program.

f = 24, M = 2^24 - 1, and 7 = 2^3 - 1 divides M.  M/7 = sum_(i<8) 2^(3i), so k (M/7) for
1 <= k <= 6 has the binary digits of k repeated in each block of three: the classes 2^(3i + c),
c a binary digit of k, which is the union of the orbits of t -> 8t through 2^c.  For a class r
put N(r) = prod_(i<8) gamma_(8^i r), the norm of gamma_r from the field with 2^24 elements to the
field with 8 elements (the product of its Frobenius conjugates under the cube of Frobenius).

Pinned, all exact:
  - for every (k0, k1) in {0..6}^2 the product N(1)^k0 N(w)^k1 is computed and compared with 1;
    exactly the pairs (k0, k1) found are relations;
  - each relation pair (k0, k1) != (0, 0) gives the set of classes 2^(3i+c) (c a digit of k0)
    and 2^(3i+c) w (c a digit of k1); these sets are printed and multiplied out.
"""
from itertools import product as iproduct

p = 97
mask = (1 << p) - 1
E = mask ^ 1


def rot(a, i):
    i %= p
    return a if i == 0 else ((a << i) | (a >> (p - i))) & mask


def mul(a, b):
    r, i = 0, 0
    while b:
        if b & 1:
            r ^= rot(a, i)
        b >>= 1
        i += 1
    return r


def gamma(t):
    t %= p
    return (1 << t) | (1 << ((-t) % p))


def prod(S):
    r = E
    for t in S:
        r = mul(r, gamma(t))
    return r


def cls(t):
    t %= p
    return min(t, p - t)


def pw(a, n):
    r = E
    for _ in range(n):
        r = mul(r, a)
    return r


f = 24
O1 = {cls(pow(2, i, p)) for i in range(f)}
w = min(t for t in range(2, 49) if t not in O1)
N1 = prod([cls(pow(8, i, p)) for i in range(8)])
Nw = prod([cls(pow(8, i, p) * w) for i in range(8)])
print(__doc__)
print("w =", w, "; N(1) = 1:", N1 == E, "; N(w) = 1:", Nw == E)
print("N(1)^7 = 1:", pw(N1, 7) == E, "; N(w)^7 = 1:", pw(Nw, 7) == E)
rel = [(k0, k1) for k0, k1 in iproduct(range(7), repeat=2) if mul(pw(N1, k0), pw(Nw, k1)) == E]
print("pairs (k0, k1) in {0..6}^2 with N(1)^k0 N(w)^k1 = 1:", rel)
ok = True
for k0, k1 in rel:
    if (k0, k1) == (0, 0):
        continue
    S = sorted({cls(pow(2, 3 * i + c, p)) for i in range(8) for c in range(3) if (k0 >> c) & 1} |
               {cls(pow(2, 3 * i + c, p) * w) for i in range(8) for c in range(3) if (k1 >> c) & 1})
    good = prod(S) == E
    ok &= good and len(S) == 24
    print("  (%d, %d): %d classes, product = 1: %s\n     %s" % (k0, k1, len(S), good, S))
print("ALL HOLD:", ok and len(rel) == 7)
