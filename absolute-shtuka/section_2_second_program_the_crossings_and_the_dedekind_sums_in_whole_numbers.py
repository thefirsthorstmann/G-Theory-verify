"""Checks Lemmas 2.19 and 2.20 and Theorems 2.21 and 2.22 of C. Horstmann, "The Absolute Shtuka on Discrete Terms"
(2026), version 6, doi:10.5281/zenodo.25237675 (the identifier of all versions), in whole numbers. A second program: it
shares no code with the first programs and counts the crossings by a different method.

S(a, m) = sum over x = 1, ..., m - 1 of (2x - m)(2(ax mod m) - m) is the whole number 4m^2 s(a, m).
(a) Lemma 2.19 in whole numbers: 3a^2 S(a, m) + 3m^2 S(m, a) = am(a^2 + m^2 + 1 - 3am) at every coprime pair
    1 <= a, m <= 150; S(1, m) = m(m - 1)(m - 2)/3 to m = 400, and S(2, m) = m(m - 1)(m - 5)/6 for odd m to 399.
(b) Lemma 2.20 from the definition: 9|S(a, m)| < m^3 at every pair with 3 <= m <= 300 and 1 <= a < m/2 prime to m,
    a not congruent to +-1 or +-2 and 2a not congruent to +-1 modulo m.
(c) Theorem 2.21 in whole numbers: 12p^2 X(g) = 3p^2(p-1)(p-4) - p(p-1)(p-2)(p-3) + 3((p-2) S(g, p) + 2 S(g-1, p)
    - 2 S(1 - 1/g, p)), with X(g) counted by a Fenwick tree over the chords' end points, at every step g for every prime
    5 <= p <= 211.
(d) Theorem 2.22: by those counts the steps of least X are exactly -2 and -1/2, with X = h(h - 1)/2, h = (p - 1)/2, at
    every prime 5 <= p <= 211; the two bounds of the proof, 72p times each, equal p^3 - 52p^2 + 123p - 78 and
    6p^3 - 80p^2 + 174p - 108 at every prime 5 <= p <= 211, with S(1, p) and S(2, p) from the definition; and the
    decompositions p^2 (p - 52) + 123p - 78 and 2p^2 (3p - 40) + 174p - 108 of these cubics hold at p = 0, ..., 10.

Whole-number arithmetic throughout, with fractions only in (d) to divide by 4p^2.

Runs under pytest, or on its own, printing HOLDS or FAILS for each check. Exit status 0 when every check holds.
Runtime under a minute.
"""
from fractions import Fraction
from math import gcd


def is_prime(n):
    return n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))


PRIMES = [p for p in range(5, 212) if is_prime(p)]


def S(a, m):
    a %= m
    return sum((2 * x - m) * (2 * (a * x % m) - m) for x in range(1, m))


def count_crossings(p, g):
    chords = sorted((min(x, g * x % p), max(x, g * x % p)) for x in range(1, p))
    tree = [0] * (p + 1)

    def add(i):
        while i <= p:
            tree[i] += 1
            i += i & -i

    def upto(i):
        total = 0
        while i > 0:
            total += tree[i]
            i -= i & -i
        return total

    count, k = 0, 0
    while k < len(chords):
        j = k
        while j < len(chords) and chords[j][0] == chords[k][0]:
            lo, hi = chords[j]
            count += upto(hi - 1) - upto(lo)
            j += 1
        for lo, hi in chords[k:j]:
            add(hi)
        k = j
    return count


def test_the_reciprocity_law_in_whole_numbers_to_150():
    for a in range(1, 151):
        for m in range(1, 151):
            if gcd(a, m) == 1:
                assert 3 * a * a * S(a, m) + 3 * m * m * S(m, a) == a * m * (a * a + m * m + 1 - 3 * a * m)


def test_the_closed_values_at_one_and_two():
    assert all(3 * S(1, m) == m * (m - 1) * (m - 2) for m in range(1, 401))
    assert all(6 * S(2, m) == m * (m - 1) * (m - 5) for m in range(3, 400, 2))


def test_the_bound_off_the_six_classes_from_the_definition_to_300():
    for m in range(3, 301):
        for a in range(1, m):
            if 2 * a < m and gcd(a, m) == 1 and a not in (1, 2) and (2 * a) % m not in (1, m - 1):
                assert 9 * abs(S(a, m)) < m ** 3


def test_the_formula_in_whole_numbers_against_the_counts_to_211():
    for p in PRIMES:
        table = [0] + [S(a, p) for a in range(1, p)]
        for g in range(2, p - 1):
            inverse = pow(g, -1, p)
            right = (3 * p * p * (p - 1) * (p - 4) - p * (p - 1) * (p - 2) * (p - 3)
                     + 3 * ((p - 2) * table[g] + 2 * table[g - 1] - 2 * table[(1 - inverse) % p]))
            assert 12 * p * p * count_crossings(p, g) == right


def test_the_steps_of_least_crossings_by_count_to_211():
    for p in PRIMES:
        h = (p - 1) // 2
        counts = {g: count_crossings(p, g) for g in range(2, p - 1)}
        least = min(counts.values())
        assert least == h * (h - 1) // 2
        assert sorted(g for g, c in counts.items() if c == least) == sorted({p - 2, h})


def test_the_two_bounds_of_the_proof_and_their_decompositions():
    for p in PRIMES:
        s1, s2 = Fraction(S(1, p), 4 * p * p), Fraction(S(2, p), 4 * p * p)
        assert 72 * p * ((p - 2) * (s2 - Fraction(p, 36)) - 4 * s1 - Fraction(4 * p, 36)) == p ** 3 - 52 * p ** 2 + 123 * p - 78
        assert 72 * p * ((p - 2) * 2 * s2 - 4 * s1 - Fraction(4 * p, 36)) == 6 * p ** 3 - 80 * p ** 2 + 174 * p - 108
    for p in range(11):
        assert p * p * (p - 52) + 123 * p - 78 == p ** 3 - 52 * p ** 2 + 123 * p - 78
        assert 2 * p * p * (3 * p - 40) + 174 * p - 108 == 6 * p ** 3 - 80 * p ** 2 + 174 * p - 108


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
