"""27 December 2026.  The shortest relations at p = 97 and p = 199, from the definitions.

This program imports no other program of another folder.  It uses only integer arithmetic in
F_2[z]/(z^p - 1) (bit i = coefficient of z^i) and sympy's factorint.

At 97 (f = 24, g = 2, M = 2^24 - 1 = 3^2.5.7.13.17.241):
  (A) For every prime power l^a || M and every (a0, a1) in (Z/l^a)^2 the product
      gamma_1^(a0 (M/l^a)) gamma_w^(a1 (M/l^a)) is computed and compared with the unit of A_p.
      This gives each part R_l of the ideal of relations by testing every vector.
  (B) R = {V in (Z/M)^2 : V mod l^a in R_l for every l} is listed by the Chinese remainder
      theorem, and l(97) and every shortest relation are read off.  Each shortest relation is
      multiplied out as a product of binomials and compared with the unit.
  (C) Each shortest relation is classified: kept by t -> 2t, 4t, 8t or not; meets which orbits.
  (D) The products over the four half orbits and the six orbits of t -> 8t are computed.
At 199 (f = 99, g = 1):
  (E) The order of gamma_1 in A_p is found from the factorisation of M; the multiples of the order
      below or equal to M are listed with their numbers of binary digits 1; the shortest
      relations are multiplied out and classified.

Why (A)-(B) is complete: every product of gamma_t over a set S of classes is
gamma_1^(V_0) gamma_w^(V_1), where the binary digits of V_j list the classes 2^i w^j in S; the
units of A_p^+ (product of fields with 2^f elements) have exponent dividing M, so the product is
1 exactly when, for every l^a || M, its (M/l^a)-th power is 1, and that depends only on V mod l^a.
"""
from itertools import product as iproduct
from sympy import factorint


def make(p):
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

    def pw(a, n):
        r = E
        for bit in (bin(n)[2:] if n > 0 else ""):
            r = mul(r, r)
            if bit == "1":
                r = mul(r, a)
        return r

    def gamma(t):
        t %= p
        return (1 << t) | (1 << ((-t) % p))

    def prod(S):
        r = E
        for t in S:
            r = mul(r, gamma(t))
        return r

    return E, mul, pw, gamma, prod


def cls(t, p):
    t %= p
    return min(t, p - t)


def orbit(t, step, p):
    out, v = set(), cls(t, p)
    while v not in out:
        out.add(v)
        v = cls(v * step, p)
    return out


def at_97():
    p = 97
    E, mul, pw, gamma, prod = make(p)
    f = next(k for k in range(1, p) if pow(2, k, p) in (1, p - 1))
    n = (p - 1) // 2
    g = n // f
    M = (1 << f) - 1
    print("p = 97: f = %d, g = %d, M = %d = %s" % (f, g, M, factorint(M)))
    O1 = orbit(1, 2, p)
    w = min(t for t in range(2, n + 1) if t not in O1)
    Ow = orbit(w, 2, p)
    assert len(O1) == len(Ow) == f and not (O1 & Ow)
    print("orbits of doubling: through 1 and through w = %d" % w)
    # index each class as 2^i or 2^i w
    where = {}
    for i in range(f):
        where[cls(pow(2, i, p), p)] = (i, 0)
        where[cls(pow(2, i, p) * w, p)] = (i, 1)
    assert len(where) == n
    # (A)
    parts = {}
    for l, a in sorted(factorint(M).items()):
        m = l ** a
        y0 = pw(gamma(1), M // m)
        y1 = pw(gamma(w), M // m)
        P0 = [E]
        P1 = [E]
        for _ in range(m - 1):
            P0.append(mul(P0[-1], y0))
            P1.append(mul(P1[-1], y1))
        Rl = [(a0, a1) for a0, a1 in iproduct(range(m), repeat=2) if mul(P0[a0], P1[a1]) == E]
        parts[l] = (m, Rl)
        print("(A) l^a = %d: |R_l| = %d of %d vectors tested; nonzero elements: %s"
              % (m, len(Rl), m * m, [v for v in Rl if v != (0, 0)][:12]))
    # (B)
    R = [(0, 0)]
    for l, (m, Rl) in sorted(parts.items()):
        c = (M // m) * pow(M // m, -1, m) % M
        R = [((x0 + c * v0) % M, (x1 + c * v1) % M) for (x0, x1) in R for (v0, v1) in Rl]
    print("(B) |R| = %d" % len(R))

    def digits(V):
        return bin(V[0]).count("1") + bin(V[1]).count("1")

    nz = [V for V in R if V != (0, 0)]
    print("    binary digits of the nonzero elements of R:", sorted(digits(V) for V in nz))
    ell = min([f] + [digits(V) for V in nz])
    short_vecs = [V for V in nz if digits(V) == ell]
    sets = [sorted(O1), sorted(Ow)] if ell == f else []
    for V in short_vecs:
        S = sorted([cls(pow(2, i, p), p) for i in range(f) if (V[0] >> i) & 1] +
                   [cls(pow(2, i, p) * w, p) for i in range(f) if (V[1] >> i) & 1])
        sets.append(S)
    print("    l(97) = %d; shortest relations: %d" % (ell, len(sets)))
    allok = True
    for S in sets:
        ok = prod(S) == E
        allok &= ok
        keeps = [e for e in (1, 2, 3, 4, 6, 8, 12) if {cls(pow(2, e, p) * t, p) for t in S} == set(S)]
        o8 = {frozenset(orbit(t, 8, p)) for t in S}
        print("    %s\n      product = 1: %s; kept by t -> 2^e t for e in %s; orbits of t -> 8t: %d; meets O(1): %d, O(w): %d"
              % (S, ok, keeps, len(o8), len(set(S) & O1), len(set(S) & Ow)))
    # (D)
    halves = {frozenset(orbit(t, 4, p)) for t in range(1, n + 1)}
    eights = {frozenset(orbit(t, 8, p)) for t in range(1, n + 1)}
    print("(D) half orbits (orbits of t -> 4t): %d; products equal to 1: %s"
          % (len(halves), [prod(sorted(h)) == E for h in halves]))
    print("    orbits of t -> 8t: %d; products equal to 1: %s"
          % (len(eights), [prod(sorted(h)) == E for h in eights]))
    # the chance expectation
    from math import comb
    from fractions import Fraction
    nl = Fraction(comb(n, ell) * len(R), M ** g)
    print("    null: C(48, %d) |R| / M^2 = %.4g" % (ell, float(nl)))
    return allok


def at_199():
    p = 199
    E, mul, pw, gamma, prod = make(p)
    f = next(k for k in range(1, p) if pow(2, k, p) in (1, p - 1))
    n = (p - 1) // 2
    M = (1 << f) - 1
    fac = factorint(M)
    print("p = 199: f = %d, g = %d, M = 2^%d - 1 = %s" % (f, n // f, f, fac))
    y = gamma(1)
    assert pw(y, M) == E
    d = M
    for q, a in fac.items():
        while d % q == 0 and pw(y, d // q) == E:
            d //= q
    print("(E) order of gamma_1: M/%d" % (M // d))
    mults = [k * d for k in range(1, M // d + 1)]
    print("    multiples of the order up to M and their binary digits 1:",
          [(k, bin(k * d).count("1")) for k in range(1, M // d + 1)])
    ell = min(bin(v).count("1") for v in mults)
    short = [v for v in mults if bin(v).count("1") == ell]
    allok = True
    for v in short:
        S = sorted(cls(pow(2, i, p), p) for i in range(f) if (v >> i) & 1)
        ok = prod(S) == E
        allok &= ok
        keeps = [e for e in (1, 3, 9, 11, 33) if {cls(pow(2, e, p) * t, p) for t in S} == set(S)]
        is8 = set(S) == orbit(S[0], 8, p)
        print("    l(199) = %d: %s\n      product = 1: %s; kept by t -> 2^e t for e in %s; one orbit of t -> 8t: %s"
              % (ell, S, ok, keeps, is8))
    return allok


if __name__ == "__main__":
    print(__doc__)
    a = at_97()
    print()
    b = at_199()
    print()
    print("ALL HOLD:", a and b)
