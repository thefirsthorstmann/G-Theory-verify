"""The eleven primes of Proposition 13.4.45e(a), second arithmetic.

At each prime p of the list and for the stated index k, the product of gamma_t over the subgroup of index k
is recomputed with polynomials held as Python sets of exponents modulo p (multiplication by z^t + z^(-t) is
the symmetric difference of two shifted sets; no bit rotations).  The product is 1 in A_p exactly when the set
is {0} or its complement {1, ..., p-1} (the two representatives of 1 modulo Phi_p in F_2[z]/(z^p - 1)).
Then, for every prime q dividing f, the orbit of t -> 2^q t through 1 is shown not to be a relation.  If
N_e(gamma_1) = 1 for some e > 1 dividing f, then N_q(gamma_1) = 1 for every prime q | e, because the orbit of
t -> 2^q t is a union of orbits of t -> 2^e t; so this proves e_max(p) = 1.
The subgroup of index k is generated here as the set of k-th powers, not from a primitive root.
"""
LIST = [(1051, 5), (1831, 5), (2801, 5), (3697, 3), (3769, 3), (4441, 3), (5281, 3), (7297, 3), (8737, 3),
        (10321, 3), (11833, 3)]

def product_is_one(p, classes):
    a = {0}
    for t in classes:
        a = {(x + t) % p for x in a} ^ {(x - t) % p for x in a}
    return a == {0} or a == set(range(1, p))

def prime_divisors(m):
    out = []; q = 2
    while q * q <= m:
        if m % q == 0:
            out.append(q)
            while m % q == 0: m //= q
        q += 1
    if m > 1: out.append(m)
    return out

allok = True
for p, k in LIST:
    n = (p - 1) // 2; f = 1
    while pow(2, f, p) not in (1, p - 1): f += 1
    g = n // f
    H = sorted({min(pow(x, k, p), p - pow(x, k, p)) for x in range(1, p)})
    sub = len(H) == n // k
    rel = product_is_one(p, H)
    norms = []
    for q in prime_divisors(f):
        orbit = sorted({min(pow(2, q * j, p), p - pow(2, q * j, p)) for j in range(f // q)})
        assert len(orbit) == f // q
        norms.append((q, product_is_one(p, orbit)))
    good = sub and rel and all(not r for _, r in norms) and len(H) < f and product_is_one(
        p, sorted({min(pow(2, j, p), p - pow(2, j, p)) for j in range(f)}))
    allok &= good
    print("p=%d f=%d g=%d: the %d-th powers are %d classes (index %d: %s); product 1: %s; %d < f: %s; "
          "N_q(gamma_1) = 1 for the primes q | f: %s; orbit of doubling has product 1 (control); %s"
          % (p, f, g, k, len(H), k, sub, rel, len(H), len(H) < f, norms, "PASS" if good else "FAIL"), flush=True)
print("RESULT:", "PASS" if allok else "FAIL")
