"""Checks the front matter's statement on the identity of a repeated step, in C. Horstmann, "The Absolute Shtuka on
Discrete Terms" (2026), version 5, doi:10.5281/zenodo.25237675 (the identifier of all versions).

The statement. Write a for a step and a, a^2, a^3, ... for its repetitions.
(a) If no repetition comes back, no repetition leaves the others unchanged: there is no identity.
(b) If the repetitions come back after an index r with period m (a^(r+m) = a^r), there is an identity exactly when
    r = 1, the return to the first step, and it is a^m; there is always exactly one idempotent. A return gives the
    unit, and the least return gives the count m.
(c) In the division of one by N in base ten the remainder 1 comes back exactly when N is prime to ten (N up to 1500),
    and for N = 7 the remainders 1, 3, 2, 6, 4, 5 come back to 1 after six steps.

Exact integer arithmetic throughout: each finite semigroup is multiplied out in full for every index and period up
to 12, and the free one on exponents up to 1000.

Runs under pytest, or on its own, printing HOLDS or FAILS for each check. Exit status 0 when every check holds.
Runtime under ten seconds.
"""
from math import gcd


def monogenic(r, m):
    """The identities and the idempotents of a, a^2, ..., a^(r+m-1) with a^(r+m) = a^r, as exponents."""
    n = r + m - 1

    def mul(i, j):
        k = i + j
        while k > n:
            k -= m
        return k

    elements = range(1, n + 1)
    return ([e for e in elements if all(mul(e, i) == i for i in elements)],
            [e for e in elements if mul(e, e) == e])


def test_a_step_that_never_comes_back_has_no_identity():
    assert not any(e + j == j for e in range(1, 1001) for j in range(1, 1001))


def test_an_identity_exists_exactly_when_the_return_is_to_the_first_step():
    for r in range(1, 13):
        for m in range(1, 13):
            identities, idempotents = monogenic(r, m)
            assert identities == ([m] if r == 1 else []), (r, m)
            assert len(idempotents) == 1, (r, m)


def test_the_remainder_one_comes_back_exactly_when_n_is_prime_to_ten():
    for n in range(2, 1501):
        assert any(pow(10, k, n) == 1 for k in range(1, n + 1)) == (gcd(n, 10) == 1), n


def test_at_seven_the_remainders_come_back_to_one_after_six_steps():
    assert [pow(10, k, 7) for k in range(7)] == [1, 3, 2, 6, 4, 5, 1]
    assert min(k for k in range(1, 7) if pow(10, k, 7) == 1) == 6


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
