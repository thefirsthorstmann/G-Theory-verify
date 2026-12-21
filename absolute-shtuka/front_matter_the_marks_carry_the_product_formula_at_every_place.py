"""Checks the statement on the product formula in the logical definition of C. Horstmann, "The Absolute Shtuka on
Discrete Terms" (2026), version 6, doi:10.5281/zenodo.25237675 (the identifier of all versions).

The statement. The levels of Proposition 2.5 are the n divisible by 3 with n >= 9. Every prime p divides such a level,
and at such a level N, with zeta = exp(2 pi i/N), the p - 1 chords 1 - zeta^(jN/p), j = 1, ..., p - 1, from the
reference mark to the other marks of the regular polygon of p marks through it, multiply to p. So the marks meet the
requirement of the product formula at every place.
(a) Every prime p below 10000 divides a level of Proposition 2.5; the least such level is 12 for p = 2, 9 for p = 3 and
    3p for p >= 5.
(b) For every prime p below 60 and every level N <= 200 of Proposition 2.5 that p divides, 147 pairs (p, N), the product
    of the p - 1 chords, reduced modulo the cyclotomic polynomial Phi_N, is the integer p. The identity holds at every
    level that p divides, since the chords are 1 - zeta_p^j and their product is Phi_p(1) = p; the second way computes
    that product in floating point to 40 digits for every prime below 60.
(c) For every prime p below 60, Phi_p(x + 1) is Eisenstein at p with constant term p: p is totally ramified in
    Q(zeta_p), each of the chords has size p^(-1/(p - 1)) at every place above p, and size 1 at every other finite
    place, its norm being p.
(d) For 2000 random nonzero rationals x (seed 21122026), 9 times the product of the primes dividing x is a level of
    Proposition 2.5 that every prime of x divides, and |x| times the product of p^(-e_p) over those primes, e_p the
    exponent of p in x, is 1: the product formula for x, each prime's factor carried by its chords at that one level.
(e) Of the four levels of Definition 6.2, 9 and 18 are levels of Proposition 2.5 and 7 and 14 are not; 7 divides the
    levels 21, 42 and 63 of Proposition 2.5.

Exact arithmetic throughout, except the second way in (b): integer polynomials reduced modulo the cyclotomic
polynomial, and fractions for the rationals.

Runs under pytest, or on its own, printing HOLDS or FAILS for each check. Exit status 0 when every check holds.
Runtime under thirty seconds.
"""
import random
from fractions import Fraction
from math import prod

import mpmath as mp
import sympy as sp

x = sp.Symbol("x")
SMALL = list(sp.primerange(2, 60))


def in_the_family(n):
    return n % 3 == 0 and n >= 9


def least_level(p):
    n = 9
    while n % p:
        n += 3
    return n


def chord_product(p, n):
    phi = sp.Poly(sp.cyclotomic_poly(n, x), x)
    out = sp.Poly(1, x)
    for j in range(1, p):
        out = (out * sp.Poly(1 - x ** (j * n // p), x)).rem(phi)
    return out


PAIRS = [(p, n) for p in SMALL for n in range(9, 201, 3) if n % p == 0]


def test_every_prime_below_10000_divides_a_level_of_the_family():
    for p in sp.primerange(2, 10000):
        n = least_level(p)
        assert in_the_family(n) and n % p == 0
        assert n == (12 if p == 2 else 9 if p == 3 else 3 * p)


def test_the_chords_to_the_polygon_of_p_marks_multiply_to_p_at_every_level_to_200():
    assert len(PAIRS) == 147
    for p, n in PAIRS:
        assert chord_product(p, n) == sp.Poly(p, x)


def test_the_same_products_to_40_digits_in_floating_point():
    mp.mp.dps = 50
    for p in SMALL:
        z = mp.mpc(1)
        for j in range(1, p):
            z *= 1 - mp.expj(2 * mp.pi * j / p)
        assert abs(z - p) < mp.mpf(10) ** -40


def test_phi_p_of_x_plus_one_is_eisenstein_at_p_with_constant_term_p():
    for p in SMALL:
        c = sp.Poly(sp.expand(sp.cyclotomic_poly(p, x).subs(x, x + 1)), x).all_coeffs()
        assert c[0] == 1 and all(t % p == 0 for t in c[1:]) and c[-1] == p


def test_one_level_carries_every_prime_of_a_rational_and_the_product_formula_holds():
    rng = random.Random(21122026)
    for _ in range(2000):
        q = Fraction(rng.choice((-1, 1)) * rng.randint(1, 10 ** 6), rng.randint(1, 10 ** 6))
        primes = sp.primefactors(abs(q.numerator) * q.denominator)
        level = 9 * prod(primes)
        assert in_the_family(level) and all(level % p == 0 for p in primes)
        e = {p: sp.multiplicity(p, abs(q.numerator)) - sp.multiplicity(p, q.denominator) for p in primes}
        assert abs(q) * prod((Fraction(p) ** -e[p] for p in primes), start=Fraction(1)) == 1


def test_of_the_four_levels_the_family_holds_9_and_18_and_7_divides_21_42_63():
    assert [n for n in (7, 9, 14, 18) if in_the_family(n)] == [9, 18]
    assert all(in_the_family(n) and n % 7 == 0 for n in (21, 42, 63))


if __name__ == "__main__":
    import sys
    tests = [(k, v) for k, v in list(globals().items()) if k.startswith("test_") and callable(v)]
    failed = 0
    for name, f in tests:
        try:
            f()
            print("HOLDS", name)
        except AssertionError:
            failed += 1
            print("FAILS", name)
    print(f"{len(tests) - failed} of {len(tests)} hold")
    sys.exit(1 if failed else 0)
