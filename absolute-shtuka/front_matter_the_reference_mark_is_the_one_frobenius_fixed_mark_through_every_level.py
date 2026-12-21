"""Checks Proposition O of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 3, doi:10.5281/zenodo.25237675.

The statement. Take a level n of the family (3 divides n and n >= 9, Proposition 2.5), with the marks as the residues
mod n and the reference mark at 0, and let F(n) be the set of marks fixed by the Frobenius at every prime p not
dividing n, which acts as multiplication by p (requirement (5) of the logical definition). Then F(n) = {0} when n is
odd and F(n) = {0, n/2} when n is even, and the only choice of one mark in F(n) at every level, compatible with every
reduction from a level to a level dividing it, is the reference mark at every level. By the proof, the Frobenius maps
compose to multiplication by every unit mod n, so F(n) is the set of marks fixed by every unit.

At every level n of the family from 9 to 600, in integer arithmetic:
- F(n) computed by brute force over the units and from the gcd of the numbers u - 1 over the units agree (to 150).
- F(n) = {0} at every odd level and F(n) = {0, n/2} at every even level.
- The half turn n/2 is the reduction mod n of no mark of F(2n): it does not continue through a doubling.
- The half turn continues along a tripling: 3n/2 reduces to n/2 mod n.
- Every mark of F(2n) reduces to 0 mod n, so a compatible choice takes the reference mark at every level.

Runs under pytest, or on its own, printing HOLDS or FAILS for each check. Exit status 0 when every check holds.
Runtime under one second.
"""
from functools import reduce
from math import gcd

LEVELS = [n for n in range(9, 601) if n % 3 == 0]


def units(n):
    return [u for u in range(1, n) if gcd(u, n) == 1]


def fixed_brute(n):
    return [x for x in range(n) if all((u - 1) * x % n == 0 for u in units(n))]


def fixed(n):
    g = reduce(gcd, [(u - 1) % n for u in units(n)], n)
    return list(range(0, n, n // gcd(n, g)))


def test_the_brute_force_and_the_gcd_form_agree():
    assert all(fixed_brute(n) == fixed(n) for n in LEVELS if n <= 150)


def test_odd_levels_fix_the_reference_mark_alone():
    assert all(fixed(n) == [0] for n in LEVELS if n % 2 == 1)


def test_even_levels_fix_the_reference_mark_and_the_half_turn():
    assert all(fixed(n) == [0, n // 2] for n in LEVELS if n % 2 == 0)


def test_the_half_turn_does_not_continue_through_a_doubling():
    assert all(all(y % n != n // 2 for y in fixed(2 * n)) for n in LEVELS if n % 2 == 0)


def test_the_half_turn_continues_along_a_tripling():
    assert all(any(y % n == n // 2 for y in fixed(3 * n)) for n in LEVELS if n % 2 == 0)


def test_exactly_one_compatible_choice_survives_every_doubling():
    # A compatible choice takes at level n the reduction of its mark at 2n; every mark of F(2n) reduces to 0 mod n.
    assert all({y % n for y in fixed(2 * n)} == {0} for n in LEVELS)


if __name__ == "__main__":
    import sys
    checks = [f for name, f in list(globals().items()) if name.startswith("test_") and callable(f)]
    failed = 0
    for check in checks:
        try:
            check()
            print("HOLDS", check.__name__)
        except AssertionError:
            failed += 1
            print("FAILS", check.__name__)
    print("%d of %d checks hold" % (len(checks) - failed, len(checks)))
    sys.exit(1 if failed else 0)
