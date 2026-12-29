"""At p = 1051 the fifth powers are a relation of 105 classes, and no orbit of
t -> 2^e t with e > 1 is a relation.  Two arithmetics that do not use the bit rotations of section_13_4_propositions_13_4_45c_and_13_4_45e_the_products_over_the_subgroups_of_the_classes.

(a) Coefficient lists modulo Phi_p(z) over F_2: the product of the 105 elements z^t + z^(p-t), t running
    over the classes of the nonzero fifth powers modulo 1051, reduced modulo Phi_p after every factor.
(b) Exact integer counts of subset sums: by Proposition 13.4.38(iv), in its form for any set S of classes,
    prod_{t in S} gamma_t = 1 exactly when the numbers c(r) of subsets of S with sum = r (mod p) are odd for
    every residue r but one, the exception being r = (sum of S)/2 (mod p).  The c(r) are computed as integers.
(c) Every orbit of t -> 2^e t through 1, e a divisor of f = 175, with the arithmetic of (a): the product is 1
    only for e = 1.  Since the automorphism z -> z^r carries the orbit through 1 to the orbit through r, this
    covers every orbit.
Also printed: f, g, the classes of the relation, and that it is the subgroup of index 5.
"""
p = 1051
n = (p - 1) // 2

def reduce_phi(c):
    """c: list of p coefficients mod 2 of a polynomial of degree < p; reduce modulo Phi_p = 1 + z + ... + z^(p-1)."""
    if c[p - 1]:
        c = [x ^ 1 for x in c]
    return c[:p - 1]                      # degree <= p - 2

def times_gamma(a, t):
    """a: list of p-1 coefficients (degree <= p-2); returns a * (z^t + z^(p-t)) modulo Phi_p."""
    out = [0] * p
    for i, x in enumerate(a):
        if x:
            out[(i + t) % p] ^= 1         # z^p = 1 holds modulo Phi_p
            out[(i - t) % p] ^= 1
    return reduce_phi(out)

def product(classes):
    a = [1] + [0] * (p - 2)
    for t in classes:
        a = times_gamma(a, t)
    return a

ONE = [1] + [0] * (p - 2)
f = 1
while pow(2, f, p) not in (1, p - 1): f += 1
g = n // f
print("p = %d, n = %d, f = %d, g = %d" % (p, n, f, g))

fifth = sorted({min(pow(x, 5, p), p - pow(x, 5, p)) for x in range(1, p)})
print("classes of the nonzero fifth powers: %d" % len(fifth))
print("is a subgroup of the classes:", all(min(a * b % p, p - a * b % p) in set(fifth) for a in fifth for b in fifth))
print("contains the class of 2:", 2 in fifth, "  contains the class of 2^5 = 32:", 32 in fifth)
ra = product(fifth) == ONE
print("(a) product over the 105 classes equals 1 modulo Phi_p, coefficient lists:", ra)

# (b) exact integer subset-sum counts
c = [0] * p; c[0] = 1
for t in fifth:
    c = [c[r] + c[(r - t) % p] for r in range(p)]
assert sum(c) == 2 ** len(fifth)
even = [r for r in range(p) if c[r] % 2 == 0]
T = sum(fifth) % p
half = T * pow(2, -1, p) % p
print("(b) residues reached by an even number of subsets:", even, "  (sum of the classes)/2 mod p =", half)
rb = even == [half]
print("(b) every residue but (sum)/2 is reached an odd number of times:", rb)

# (c) the orbits of t -> 2^e t through 1
divs = [e for e in range(1, f + 1) if f % e == 0]
rc = True
for e in divs:
    orbit = sorted({min(pow(2, e * k, p), p - pow(2, e * k, p)) for k in range(f // e)})
    assert len(orbit) == f // e
    is_one = product(orbit) == ONE
    print("(c) e = %3d: orbit of %3d classes, product equals 1: %s" % (e, f // e, is_one))
    rc = rc and (is_one == (e == 1))
print("classes of the relation:", fifth)
print("RESULT:", "PASS" if (ra and rb and rc and len(fifth) == 105 and f == 175 and g == 3) else "FAIL")
