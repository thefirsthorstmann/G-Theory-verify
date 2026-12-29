"""27 December 2026. Each step of the hand proof at level 68 (p = 17), checked.
 (1) In F_2[z]/(Phi_17) = the product of two fields of 256 elements, gamma_t = z^t + z^-t. In the first field
     alpha = gamma_1 has order 15; gamma_3 = alpha^e; the conditions prod gamma = 1 in both fields read
     h1 + e h2 = 0 and e h1 + 8 h2 = 0 (mod 15), with determinant 8 - e^2. Checked: the order, the value of e,
     gamma_9 = gamma_8 = alpha^8, and that 8 - e^2 is prime to 15 for EVERY e modulo 15.
 (2) The multisets of six classes in {1..8} with prod gamma = 1 (equivalently d(r) odd off 0, d(0) even):
     found by enumeration of all 1716 multisets, to be compared with the twelve derived by hand.
 (3) The multiset {1,1,1,2,2,8}: over all 60 placements and 64 sign data, the formulas for A(15), A(13), A(16),
     A(11), A(3); the pairs of tail I or Gc that pass the five values of the rational branch (all 1) and those
     that pass the five values of the character branch (the Legendre symbols); their values A(7) and A(9).
 (4) The multiset {1,1,1,4,4,4}: d(r) = 1 at every r != 0; the Legendre symbols used in the text.
Integer arithmetic throughout; polynomials over F_2 are Python integers used as bit masks."""
from itertools import product, combinations, combinations_with_replacement, permutations
from collections import Counter
from math import gcd
p = 17
EDGES = [(k, (k + 1) % 6) for k in range(6)]
SUB = [tuple(k for k in range(6) if (m >> k) & 1) for m in range(64)]
DATA = list(product((1, -1), repeat=6)); show = lambda d: "".join("+" if v > 0 else "-" for v in d)
def sgn(J, d):
    s = 1
    for k in J: s *= d[k]
    for a, b in EDGES:
        if a in J and b in J: s = -s
    return s
def tail(d): return {(1, 1): "I", (-1, 1): "Ga", (1, -1): "Gb", (-1, -1): "Gc"}[(d[0] * d[2] * d[4], d[1] * d[3] * d[5])]
def leg(r): return 1 if pow(r % p, (p - 1) // 2, p) == 1 else -1
# ---------- (1) the fields
def pmod(a, m):
    dm = m.bit_length() - 1
    while a.bit_length() - 1 >= dm: a ^= m << (a.bit_length() - 1 - dm)
    return a
def pmul(a, b, m):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return pmod(r, m)
def ppow(a, e, m):
    r = 1
    while e:
        if e & 1: r = pmul(r, a, m)
        a = pmul(a, a, m); e >>= 1
    return r
PHI = (1 << 17) - 1                         # 1 + z + ... + z^16
facs = [f for f in range(1 << 8, 1 << 9) if pmod(PHI, f) == 0]
print("(1) factors of Phi_17 over F_2 of degree 8:", [bin(f) for f in facs], "| product equals Phi_17:", pmul(facs[0], facs[1], 1 << 40) == PHI)
m1 = facs[0]
zinv = ppow(2, 16, m1)                      # z^16 = z^-1 because z^17 = 1
def gam(t, m=m1): return ppow(2, t % 17, m) ^ ppow(2, (-t) % 17, m)
alpha = gam(1)
order = next(k for k in range(1, 256) if ppow(alpha, k, m1) == 1)
e = next(k for k in range(15) if ppow(alpha, k, m1) == gam(3))
print("    order of alpha = gamma_1 in the first field:", order, "| alpha^5 = 1:", ppow(alpha, 5, m1) == 1, "| alpha^3 = 1:", ppow(alpha, 3, m1) == 1)
print("    gamma_3 = alpha^e with e =", e, "| gamma_9 = gamma_8 = alpha^8:", gam(9) == gam(8) == ppow(alpha, 8, m1))
print("    gamma_(2^i) = alpha^(2^i) for i = 0..3:", all(gam(1 << i) == ppow(alpha, 1 << i, m1) for i in range(4)),
      "| gamma_(3*2^i) = alpha^(e*2^i):", all(gam(3 << i) == ppow(alpha, e << i, m1) for i in range(4)))
print("    8 - e^2 modulo 15 at this e:", (8 - e * e) % 15, "| gcd(8 - e^2, 15) = 1 for every e modulo 15:", all(gcd(8 - x * x, 15) == 1 for x in range(15)))
print("    gamma_1 gamma_4 + 1, times z^5, modulo z^17 - 1: exponents", sorted(set([10, 8, 5, 2, 0])), "(degree 10 < 16, not a multiple of Phi_17)")
# ---------- (2) the multisets with prod gamma = 1
def d_of(t):
    d = [0] * p
    for J in SUB: d[sum(-t[k] if k in J else t[k] for k in range(6)) % p] += 1
    return d
good = [t for t in combinations_with_replacement(range(1, 9), 6) if d_of(t)[0] % 2 == 0 and all(v % 2 == 1 for v in d_of(t)[1:])]
both_fields = [t for t in combinations_with_replacement(range(1, 9), 6) if all(
    __import__("functools").reduce(lambda a, b: pmul(a, b, m), [gam(x, m) for x in t], 1) == 1 for m in facs)]
print("(2) multisets of six classes: 1716 tried; d(r) odd off 0 and d(0) even on %d; prod gamma = 1 in both fields on %d; same sets: %s" % (len(good), len(both_fields), good == both_fields))
hand = sorted(tuple(sorted(min(u * x % p, p - u * x % p) for x in ms)) for u in range(1, 9) for ms in ((1, 1, 1, 4, 4, 4), (1, 1, 1, 2, 2, 8)))
print("    the twelve of the hand list u{1,1,1,4,4,4} (four) and u{1,1,1,2,2,8} (eight):", sorted(set(hand)) == good, "|", sorted(set(hand)))
# ---------- (3) the multiset {1,1,1,2,2,8}
def A_of(t, d):
    A = [0] * p
    for J in SUB: A[sum(-t[k] if k in J else t[k] for k in range(6)) % p] += sgn(J, d)
    return A
placements = sorted(set(permutations((1, 1, 1, 2, 2, 8))))
badf = 0; rat = []; cha = []
for t in placements:
    X = [k for k in range(6) if t[k] == 1]; Y = [k for k in range(6) if t[k] == 2]; z = t.index(8)
    for d in DATA:
        A = A_of(t, d); P = d[0] * d[1] * d[2] * d[3] * d[4] * d[5]
        f15 = 1; f13 = sum(d[k] for k in X); f16 = d[z]
        f11 = sum(sgn(pair, d) for pair in combinations(X, 2)) + sum(d[k] for k in Y)
        f3 = P * d[z] * sum(d[j] * (-1 if (j - z) % 6 in (1, 5) else 1) for j in X)
        if (A[15], A[13], A[16], A[11], A[3], A[0]) != (f15, f13, f16, f11, f3, 0): badf += 1
        if P == 1:
            if (A[1], A[3], A[11], A[13], A[15]) == (1, 1, 1, 1, 1): rat.append((t, d, tail(d), A[7], A[9]))
            if (A[1], A[3], A[11], A[13], A[15]) == tuple(leg(r) for r in (1, 3, 11, 13, 15)): cha.append((t, d, tail(d), A[7], A[9]))
print("(3) {1,1,1,2,2,8}: placements %d, pairs %d; disagreements with the formulas for A(15), A(13), A(16), A(11), A(3), A(0): %d" % (len(placements), 64 * len(placements), badf))
print("    pairs with product of signs +1 passing A(1) = A(3) = A(11) = A(13) = A(15) = 1:", len(rat), "| by (tail, A(7), A(9)):", dict(Counter((x[2], x[3], x[4]) for x in rat)))
for t, d, tl, a7, a9 in rat[:2]: print("       e.g. classes %s signs %s tail %s A(7) = %d" % (t, show(d), tl, a7))
print("    pairs passing the Legendre values at 1, 3, 11, 13, 15 = %s:" % (tuple(leg(r) for r in (1, 3, 11, 13, 15)),), len(cha), "| by (tail, A(7), A(9)):", dict(Counter((x[2], x[3], x[4]) for x in cha)))
for t, d, tl, a7, a9 in cha[:2]: print("       e.g. classes %s signs %s tail %s A(9) = %d" % (t, show(d), tl, a9))
print("    Legendre symbols modulo 17 at 7 and 9:", leg(7), leg(9), "| squares modulo 17:", sorted(r for r in range(1, 17) if leg(r) == 1))
# ---------- (4) the multiset {1,1,1,4,4,4}
print("(4) {1,1,1,4,4,4}: d(r) =", d_of((1, 1, 1, 4, 4, 4)), "| {1,1,1,2,2,8}: d(r) =", d_of((1, 1, 1, 2, 2, 8)))
