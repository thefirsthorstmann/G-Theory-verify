"""Checks Lemmas 2.19 and 2.20 and Theorems 2.21 and 2.22 of C. Horstmann, "The Absolute Shtuka on Discrete Terms"
(2026), version 6, doi:10.5281/zenodo.25237675 (the identifier of all versions).

The statements. ((t)) is the sawtooth function, t - floor(t) - 1/2 for t not a whole number and 0 otherwise, and
s(a, m), the sum over x modulo m of ((x/m))((ax/m)), is the Dedekind sum.
Lemma 2.19 (Dedekind's reciprocity law). s(a, m) + s(m, a) = (a/m + m/a + 1/(am))/12 - 1/4 for coprime a, m >= 1;
    s(1, m) = (m - 1)(m - 2)/(12m), and s(2, m) = (m - 1)(m - 5)/(24m) for odd m.
Lemma 2.20. For m >= 3 and a prime to m, with a not congruent to +-1 or +-2 and 2a not congruent to +-1 modulo m,
    |s(a, m)| < m/36.
Theorem 2.21. For a prime p >= 5 and a step g other than 0, 1 and -1, the number X(g) of crossing pairs among the p - 1
    chords {x, gx}, x not 0, is (p-1)(p-4)/4 - (p-1)(p-2)(p-3)/(12p) + (p-2) s(g, p) + 2 s(g-1, p) - 2 s(1 - 1/g, p).
Theorem 2.22. For every prime p >= 5 and every step g from 2 to p - 2 other than -2 and -1/2,
    X(g) > X(-2) = X(-1/2) = h(h - 1)/2 with h = (p - 1)/2.

What is checked.
(a) Lemma 2.19: the three identities of the proof, (i) for s(a, m) through T(a, m), the sum of x floor(ax/m), (ii) for
    Q(a, m), the sum of floor(ax/m)^2, and (iii) for Q(a, m) from the lattice points of the rectangle, and the law, at
    every coprime pair 1 <= a, m <= 80, with s from its definition; the elimination of (i) to (iii) as an identity of
    rational functions; s(1, m) to m = 300 and s(2, m) for odd m to 299.
(b) Lemma 2.20: the bound at every pair with 3 <= m <= 600 and 1 <= a < m/2 prime to m off the six classes, with s from
    the law by Euclid's algorithm, which agrees with the definition at every pair with m <= 150.
(c) Theorem 2.21: the formula against a direct count of the crossing pairs, at every step g for every prime
    5 <= p <= 113.
(d) Theorem 2.22: the two bounds of the proof as identities of rational functions, and their positivity from p = 52 and
    from p = 14 by the decompositions p^2 (p - 52) + 123p - 78 and 2p^2 (3p - 40) + 174p - 108; by the formula, the steps
    of least X are exactly -2 and -1/2, with X = h(h - 1)/2, at every prime 5 <= p < 1000.

Exact arithmetic throughout: fractions for the sums, sympy for the identities, whole-number comparisons for the counts.
The second program, section_2_second_program_the_crossings_and_the_dedekind_sums_in_whole_numbers.py, checks the same
statements in whole numbers with a different count.

Runs under pytest, or on its own, printing HOLDS or FAILS for each check. Exit status 0 when every check holds.
Runtime under a minute.
"""
from fractions import Fraction as Fr
from math import gcd

import numpy as np
import sympy as sp


def saw(t):
    return Fr(0) if t.denominator == 1 else t - (t.numerator // t.denominator) - Fr(1, 2)


def s_definition(a, m):
    return sum((saw(Fr(x, m)) * saw(Fr(a * x, m)) for x in range(m)), Fr(0))


def s_law(a, m):
    a %= m
    total, sign = Fr(0), 1
    while m > 1 and a != 0:
        if a == 1:
            return total + sign * Fr((m - 1) * (m - 2), 12 * m)
        total += sign * ((Fr(a, m) + Fr(m, a) + Fr(1, a * m)) / 12 - Fr(1, 4))
        sign, a, m = -sign, m % a, a
    return total


def off_the_six_classes(a, m):
    return a % m not in (1, m - 1, 2, m - 2) and (2 * a) % m not in (1, m - 1)


def crossings_direct(p, g):
    x = np.arange(1, p)
    y = (g * x) % p
    lo, hi = np.minimum(x, y), np.maximum(x, y)
    L, H = lo[:, None], hi[:, None]
    return int(np.sum((L < lo[None, :]) & (lo[None, :] < H) & (H < hi[None, :])))


def crossings_formula(p, g, s=s_law):
    gi = pow(g, -1, p)
    return (Fr((p - 1) * (p - 4), 4) - Fr((p - 1) * (p - 2) * (p - 3), 12 * p)
            + (p - 2) * s(g, p) + 2 * s(g - 1, p) - 2 * s(1 - gi, p))


def test_the_three_identities_of_the_proof_and_the_law_to_80():
    T = lambda a, m: sum(x * (a * x // m) for x in range(1, m))
    Q = lambda a, m: sum((a * x // m) ** 2 for x in range(1, m))
    for a in range(1, 81):
        for m in range(1, 81):
            if gcd(a, m) != 1:
                continue
            s = s_definition(a, m)
            assert s == Fr(a * (m - 1) * (2 * m - 1), 6 * m) - Fr(m - 1, 4) - Fr(T(a, m), m)
            assert Q(a, m) == Fr(a * a * (m - 1) * (2 * m - 1), 6 * m) - 2 * a * s - Fr(a * (m - 1), 2) + Fr((m - 1) * (2 * m - 1), 6 * m)
            assert Q(a, m) == (m - 1) * (a - 1) ** 2 - 2 * T(m, a) + Fr((a - 1) * (m - 1), 2)
            assert s + s_definition(m, a) == (Fr(a, m) + Fr(m, a) + Fr(1, a * m)) / 12 - Fr(1, 4)


def test_the_elimination_gives_the_law():
    a, m, S, Sp, Tm = sp.symbols("a m S Sp Tm")
    t_ma = sp.solve(sp.Eq(Sp, m * (a - 1) * (2 * a - 1) / (6 * a) - (a - 1) / 4 - Tm / a), Tm)[0]
    ii = a**2 * (m - 1) * (2 * m - 1) / (6 * m) - 2 * a * S - a * (m - 1) / 2 + (m - 1) * (2 * m - 1) / (6 * m)
    iii = (m - 1) * (a - 1)**2 - 2 * t_ma + (a - 1) * (m - 1) / 2
    s_am = sp.solve(sp.Eq(ii, iii), S)[0]
    assert sp.simplify(s_am + Sp - ((a / m + m / a + 1 / (a * m)) / 12 - sp.Rational(1, 4))) == 0


def test_s_of_1_and_of_2_in_closed_form():
    assert all(s_definition(1, m) == Fr((m - 1) * (m - 2), 12 * m) for m in range(1, 301))
    assert all(s_definition(2, m) == Fr((m - 1) * (m - 5), 24 * m) for m in range(3, 300, 2))


def test_euclids_algorithm_by_the_law_agrees_with_the_definition_to_150():
    for m in range(1, 151):
        for a in range(m):
            if gcd(a, m) == 1:
                assert s_law(a, m) == s_definition(a, m)


def test_off_the_six_classes_a_dedekind_sum_is_below_a_36th_of_its_modulus_to_600():
    pairs = 0
    for m in range(3, 601):
        for a in range(1, (m + 1) // 2):
            if 2 * a < m and gcd(a, m) == 1 and off_the_six_classes(a, m):
                pairs += 1
                assert abs(s_law(a, m)) < Fr(m, 36)
    assert pairs > 50000


def test_the_formula_equals_the_direct_count_at_every_step_to_113():
    for p in sp.primerange(5, 114):
        for g in range(2, p - 1):
            assert crossings_formula(p, g) == crossings_direct(p, g)


def test_the_two_bounds_of_the_proof_and_their_positivity():
    p = sp.Symbol("p", positive=True)
    S1, S2 = (p - 1) * (p - 2) / (12 * p), (p - 1) * (p - 5) / (24 * p)
    c1, c2 = p**3 - 52 * p**2 + 123 * p - 78, 6 * p**3 - 80 * p**2 + 174 * p - 108
    assert sp.simplify((p - 2) * (S2 - p / 36) - 4 * S1 - 4 * p / 36 - c1 / (72 * p)) == 0
    assert sp.simplify((p - 2) * 2 * S2 - 4 * S1 - 4 * p / 36 - c2 / (72 * p)) == 0
    assert sp.expand(p**2 * (p - 52) + 123 * p - 78 - c1) == 0
    assert sp.expand(2 * p**2 * (3 * p - 40) + 174 * p - 108 - c2) == 0


def test_the_steps_of_least_crossings_are_minus_2_and_minus_one_half_at_every_prime_below_1000():
    for p in sp.primerange(5, 1000):
        h = (p - 1) // 2
        counts = {g: crossings_formula(p, g) for g in range(2, p - 1)}
        least = min(counts.values())
        assert least == h * (h - 1) // 2
        assert sorted(g for g, c in counts.items() if c == least) == sorted({p - 2, (p - 1) // 2})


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
