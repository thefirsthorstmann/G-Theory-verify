"""The two primes 97 and 199, at which the shortest relations among the elements
gamma_t = z^t + z^(-t) are not all products over orbits of doubling or over half orbits,
checked from the definitions; with the hand statements on the short divisors and on the
one-class words at level 20.

This program does not import the other programs of the folder.  A polynomial of
F_2[z]/(z^p - 1) is an integer whose binary digit r is the coefficient of z^r, and the product
with gamma_t is rot(x, t) xor rot(x, -t).  An element is 1 in A_p = F_2[z]/(Phi_p) exactly when
it is 1 or 1 + Phi_p = z + ... + z^(p-1) in F_2[z]/(z^p - 1).

(A) p = 97.  f = 24, g = 2, M = 2^24 - 1 = 3^2.5.7.13.17.241, and w is the least class with
    w^2 = 2 modulo 97 up to sign for which the classes are +-2^i w^j, 0 <= i < 24, j = 0, 1.
    - Six sets of 24 distinct classes, each a union of three orbits of t -> 8t and none an orbit
      of doubling or a half orbit, have product 1.  They are listed.
    - No set of fewer than 24 distinct classes has product 1.  The exponent vectors (h_0, h_1)
      modulo M with gamma_1^(h_0) gamma_w^(h_1) = 1 form a group R.  For every prime l dividing
      M, every vector (M/l)(a, b) with (a, b) not (0, 0) modulo l is tested; exactly six are
      relations, all at l = 7.  As 7 divides M once, R has seven elements, and its six nonzero
      elements have 24 binary digits each.
(B) p = 199.  f = 99, g = 1, M = 2^99 - 1 = 7.23.73.89.199.153649.599479.33057806959.
    gamma_1^(M/7) = 1 and gamma_1^(M/(7l)) is not 1 for the other seven primes l, so gamma_1 has
    order M/7.  The multiples of M/7 below M have 33, 33, 66, 33, 66 and 66 binary digits, so
    l(199) = 33 = f/3, and the three shortest relations are the orbits of t -> 8t.  As f is odd
    there is no half orbit.
(C) The short divisors at 19, 23, 29, 37, 47 and 53 as derived by hand, against the enumeration
    of the numbers below 2^f - 1 with at most six binary digits 1; and the least number of
    powers of two whose sum is a positive multiple of 2^e - 1, which is e (e = 7, 9, 13).
(D) The one-class words at level 20: on the classes (1,1,1,1,1,1) and (2,2,2,2,2,2) the closing
    sign data are the nine with exactly two entries -1 at places that are not adjacent, all in
    the rational branch, six with tail I and three with tail Gc; with the closed forms of the
    five class sums used in the proof.

Exact arithmetic.  Run time under a minute.
"""
import sys
import time
from itertools import combinations, product

from sympy import isprime, factorint

t0 = time.time()
ok = True


def check(name, cond):
    global ok
    ok &= bool(cond)
    print(f"   {name}: {bool(cond)}")


def rot(x, s, p):
    s %= p
    if s == 0:
        return x
    full = (1 << p) - 1
    return ((x << s) | (x >> (p - s))) & full


def prod_gammas(classes, p):
    x = 1
    for t in classes:
        x = rot(x, t, p) ^ rot(x, -t, p)
    return x


def is_one(x, p):
    return x == 1 or x == ((1 << p) - 1) ^ 1


def cls(x, p):
    x %= p
    return min(x, p - x)


def classes_of_exponent(h, r, p, f):
    """the classes +-2^i r over the binary digits i of h, 0 <= h < 2^f"""
    return [cls(pow(2, i, p) * r, p) for i in range(f) if (h >> i) & 1]


def power_is_one(hs, rs, p, f):
    """prod over j of gamma_(r_j)^(h_j), by the Frobenius map: a product of binomials"""
    cl = []
    for h, r in zip(hs, rs):
        cl += classes_of_exponent(h, r, p, f)
    return is_one(prod_gammas(cl, p), p)


# ------------------------------------------------------------------------------------ (A)
print("(A) p = 97")
p, f, g = 97, 24, 2
M = (1 << f) - 1
check("the order of 2 modulo 97 up to sign is 24", all(cls(pow(2, i, p), p) != 1 for i in range(1, f)) and cls(pow(2, f, p), p) == 1)
w = min(x for x in range(2, 49) if cls(x * x, p) == 2
        and len({cls(pow(2, i, p) * pow(x, j, p), p) for i in range(f) for j in range(g)}) == 48)
check(f"w = {w} has w^2 = 2 up to sign, and the 48 classes are +-2^i w^j", cls(w * w, p) == 2
      and len({cls(pow(2, i, p) * pow(w, j, p), p) for i in range(f) for j in range(g)}) == 48)
check("M = 2^24 - 1 = 3^2.5.7.13.17.241", factorint(M) == {3: 2, 5: 1, 7: 1, 13: 1, 17: 1, 241: 1})


def orbit8(r):
    return frozenset(cls(pow(8, s, p) * r, p) for s in range(8))


O = {(i, j): orbit8(pow(2, i, p) * pow(w, j, p)) for i in range(3) for j in range(2)}
check("the six orbits of t -> 8t have eight classes each and are disjoint",
      all(len(v) == 8 for v in O.values()) and len(frozenset().union(*O.values())) == 48)
doubling_orbits = [frozenset().union(*(O[(i, j)] for i in range(3))) for j in range(2)]
half_orbits = [frozenset(cls(pow(4, s, p) * r, p) for s in range(12)) for r in (1, 2, w, 2 * w)]
tests = 0
found = {}
for l in (3, 5, 7, 13, 17, 241):
    hits = []
    for a, b in product(range(l), repeat=2):
        if a == 0 and b == 0:
            continue
        tests += 1
        if power_is_one(((M // l) * a % M, (M // l) * b % M), (1, w), p, f):
            hits.append((a, b))
    found[l] = hits
print(f"      vectors (M/l)(a, b) tested: {tests}; relations found by l: { {l: v for l, v in found.items() if v} }")
a0 = [a for a, b in found[7] if b == 1]
check("the only relations among them are six at l = 7, the multiples of one vector (a0, 1) with a0^2 = 2 modulo 7",
      all(not found[l] for l in (3, 5, 13, 17, 241)) and len(a0) == 1 and (a0[0] * a0[0]) % 7 == 2
      and sorted(found[7]) == sorted(((a0[0] * k) % 7, k) for k in range(1, 7)))
a0 = a0[0]
print(f"      a0 = {a0}: gamma_1^({a0} M/7) gamma_w^(M/7) = 1, with w = {w}")
weights = [bin((M // 7) * a % M).count("1") + bin((M // 7) * b % M).count("1") for a, b in found[7]]
check(f"the six nonzero elements of R have {sorted(set(weights))} binary digits, so l(97) = 24 with eight shortest relations",
      set(weights) == {24})

six = []
for k in range(1, 7):
    c0, c1 = (a0 * k) % 7, k % 7
    S = frozenset().union(*([O[(i, 0)] for i in range(3) if (c0 >> i) & 1] + [O[(i, 1)] for i in range(3) if (c1 >> i) & 1]))
    six.append(S)
    print(f"      k = {k}: digits ({c0}, {c1}) modulo 7; the set {sorted(S)}")
check("each of the six sets has 24 distinct classes and product 1 in A_97",
      all(len(S) == 24 and is_one(prod_gammas(sorted(S), p), p) for S in six))
check("none of the six is an orbit of doubling, a half orbit, or kept by t -> 2t or t -> 4t",
      all(S not in doubling_orbits and S not in half_orbits
          and frozenset(cls(2 * t, p) for t in S) != S and frozenset(cls(4 * t, p) for t in S) != S for S in six))
check("each of the six is kept by t -> 8t and meets both orbits of doubling",
      all(frozenset(cls(8 * t, p) for t in S) == S and all(S & D for D in doubling_orbits) for S in six))
check("the two orbits of doubling have product 1", all(is_one(prod_gammas(sorted(D), p), p) for D in doubling_orbits))
check("the four half orbits do not have product 1", all(not is_one(prod_gammas(sorted(H), p), p) for H in half_orbits))
check("the classes of the six elements of R are the six sets above",
      {frozenset(classes_of_exponent((M // 7) * a % M, 1, p, f) + classes_of_exponent((M // 7) * b % M, w, p, f))
       for a, b in found[7]} == set(six))

# ------------------------------------------------------------------------------------ (B)
print()
print("(B) p = 199")
p, f = 199, 99
M = (1 << f) - 1
primes = [7, 23, 73, 89, 199, 153649, 599479, 33057806959]
pr = 1
for q in primes:
    pr *= q
check("the order of 2 modulo 199 up to sign is 99, so there is one orbit of doubling",
      all(cls(pow(2, i, p), p) != 1 for i in range(1, f)) and cls(pow(2, f, p), p) == 1)
check("M = 2^99 - 1 = 7.23.73.89.199.153649.599479.33057806959, all prime", pr == M and all(isprime(q) for q in primes))
check("gamma_1^(M/7) = 1: the product over the 33 classes +-8^i is 1", power_is_one((M // 7,), (1,), p, f)
      and sorted(classes_of_exponent(M // 7, 1, p, f)) == sorted(cls(pow(8, i, p), p) for i in range(33)))
check("gamma_1^(M/(7l)) is not 1 for the other seven primes l, so gamma_1 has order M/7",
      all(not power_is_one((M // (7 * q),), (1,), p, f) for q in primes if q != 7))
wts = [bin((M // 7) * c).count("1") for c in range(1, 7)]
check(f"the multiples c M/7, c = 1, ..., 6, have {wts} binary digits", wts == [33, 33, 66, 33, 66, 66])
third = [sorted(cls(pow(8, i, p) * r, p) for i in range(33)) for r in (1, 2, 4)]
check("the three shortest relations are the orbits of t -> 8t through 1, 2 and 4, of 33 classes each",
      all(len(set(S)) == 33 and is_one(prod_gammas(S, p), p) for S in third)
      and {frozenset(S) for S in third} == {frozenset(classes_of_exponent((M // 7) * c, 1, p, f)) for c in (1, 2, 4)})
print(f"      the orbit of t -> 8t through 1: {third[0]}")

# ------------------------------------------------------------------------------------ (C)
print()
print("(C) the short divisors at 19, 23, 29, 37, 47 and 53")


def divisors_of(n):
    ds = [1]
    for q, e in factorint(n).items():
        ds = [d * q**i for d in ds for i in range(e + 1)]
    return sorted(ds)


def short_divisors(f):
    M = (1 << f) - 1
    ds = divisors_of(M)
    short = set()
    for k in range(1, 7):
        for pos in combinations(range(f), k):
            n = sum(1 << i for i in pos)
            if n < M:
                for d in ds:
                    if d not in short and n % d == 0:
                        short.add(d)
    return short, ds


def maximal(short):
    return sorted(d for d in short if not any(e != d and e % d == 0 for e in short))


hand = {
    19: (9, lambda d: d != 511, [7, 73]),
    23: (11, lambda d: d != 2047, [23, 89]),
    29: (14, lambda d: d % 127 != 0, [129]),
    37: (18, lambda d: d % 511 != 0, [3591, 37449]),
    47: (23, lambda d: d in (1, 47), [47]),
    53: (26, lambda d: d % 8191 != 0, [8193]),
}
for pp, (ff, rule, maxi) in hand.items():
    short, ds = short_divisors(ff)
    check(f"p = {pp}, f = {ff}: the short divisors are those of the hand rule, and the maximal ones are {maxi}",
          short == {d for d in ds if rule(d)} and maximal(short) == maxi)

for e in (7, 9, 13):
    m = (1 << e) - 1
    reach = {0}
    least = None
    for k in range(1, e + 1):
        reach = {(r + (1 << a)) % m for r in reach for a in range(e)}
        if 0 in reach:
            least = k
            break
    check(f"the least number of powers of two with sum a positive multiple of 2^{e} - 1 is {e}", least == e)

q = 178481
check("47 . 178481 = 2^23 - 1", 47 * q == (1 << 23) - 1)
qr = {(x * x) % 47 for x in range(1, 47)}
pc = {k: bin(k * q).count("1") for k in range(1, 47)}
check("k . 178481 has 9 binary digits 1 when k is a square modulo 47 and 14 when it is not (k = 1, ..., 46)",
      all(pc[k] == (9 if k in qr else 14) for k in range(1, 47)))
check("the squares modulo 47 above 47/2 are 24, 25, 27, 28, 32, 34, 36, 37, 42",
      sorted(x for x in qr if x > 23) == [24, 25, 27, 28, 32, 34, 36, 37, 42])
digits_ok = all(bin(num).count("1") == digits for num, digits in
                ((3591, 6), (37449, 6), (129, 2), (8193, 2), (47, 5), (23, 4), (89, 4), (7, 3), (73, 3)))
check("3591 and 37449 have six binary digits 1; 129 and 8193 two; 47 five; 23 and 89 four; 7 and 73 three", digits_ok)

# ------------------------------------------------------------------------------------ (D)
print()
print("(D) the one-class words at level 20")
EDGES = [(k, (k + 1) % 6) for k in range(6)]


def sgn(J, delta):
    s = 1
    for k in range(6):
        if (J >> k) & 1:
            s *= delta[k]
    e = sum(1 for a, b in EDGES if (J >> a) & 1 and (J >> b) & 1)
    return -s if e & 1 else s


def class_sums(p, t, delta):
    A = [0] * p
    for J in range(64):
        c = sum(-t[k] if (J >> k) & 1 else t[k] for k in range(6))
        A[c % p] += sgn(J, delta)
    return A


def tail(delta):
    o = delta[0] * delta[2] * delta[4]
    e = delta[1] * delta[3] * delta[5]
    return {(1, 1): "I", (-1, 1): "Ga", (1, -1): "Gb", (-1, -1): "Gc"}[(o, e)]


def closes_at_5(A, tl):
    rational = tl in ("I", "Gc") and A[1] == A[2] == A[3] == A[4]
    character = tl == "Gc" and A[0] == 0 and A[1] == A[4] == -A[2] == -A[3]
    return rational, character


forms_ok = True
for c in (1, 2):
    closing = []
    for delta in product((1, -1), repeat=6):
        A = class_sums(5, (c,) * 6, delta)
        s = sum(delta)
        pi = 1
        for d in delta:
            pi *= d
        eps = sum(delta[a] * delta[b] for a, b in EDGES)
        e2 = (s * s - 6) // 2 - 2 * eps
        e3 = sum(sgn(J, delta) for J in range(64) if bin(J).count("1") == 3)
        # the closed forms of the proof, for the class c = 1; for c = 2 the residues are doubled
        B = [A[(c * r) % 5] for r in range(5)]
        forms_ok &= (B[1] == 1 + pi * s and B[4] == s + pi and B[2] == e2 and B[3] == pi * e2 and B[0] == e3)
        forms_ok &= (pi == 1 or e3 == 0)
        rat, cha = closes_at_5(A, tail(delta))
        if rat or cha:
            closing.append((delta, tail(delta), "rational" if rat else "character"))
    minus_sets = [tuple(k for k in range(6) if d[k] == -1) for d, _, _ in closing]
    good = (len(closing) == 9 and all(len(m) == 2 and (m[1] - m[0]) % 6 in (2, 3, 4) for m in minus_sets)
            and all(br == "rational" for _, _, br in closing)
            and sum(1 for _, tl, _ in closing if tl == "I") == 6 and sum(1 for _, tl, _ in closing if tl == "Gc") == 3)
    check(f"classes ({c},{c},{c},{c},{c},{c}): nine closing sign data, those with two entries -1 not adjacent; "
          f"all rational, six of tail I and three of tail Gc", good)
check("the closed forms A(1) = 1 + pi s, A(4) = s + pi, A(2) = e_2, A(3) = pi e_2, A(0) = e_3, "
      "e_2 = (s^2 - 6)/2 - 2 eps, and e_3 = 0 when pi = -1, at all 64 sign data", forms_ok)

print()
print("ALL HOLD:", ok)
print(f"({time.time() - t0:.1f} s)")
sys.exit(0 if ok else 1)
