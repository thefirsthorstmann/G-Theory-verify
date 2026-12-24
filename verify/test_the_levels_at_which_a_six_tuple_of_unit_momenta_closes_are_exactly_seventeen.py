# -*- coding: utf-8 -*-
"""The levels at which a six-tuple of unit momenta closes are exactly seventeen (23 December 2026; CC: "Bank it then",
"Journal it", "Pin it", and, while it was being pinned, "always keep the forks though so if we need to backtrack we can!").

Builds on: the journal entries of 23 December 2026 in catalog/journal.txt, "THE LEVELS AT WHICH A SIX-TUPLE OF UNIT MOMENTA
CLOSES ARE EXACTLY SEVENTEEN" and "THE SEVENTEEN CLOSING LEVELS HOLD FOR EVERY THIRD TURN OF VERSION 6"; the shtuka notes
(THE-MULTI-PRIME-ARGUMENT-FOR-OPEN-PROBLEM-5-2026-12-22.md with Registrations 1 to 17; session 36's note on Open problem 5
above 120; the single-prime reduction in paper form and its Addendum 1; the closing data of 20 December); the absolute
shtuka, version 6 (line 492: a word closes when kappa is a whole number; line 472: the eight third turns about the
diagonals of the cube; Theorem 7.3); the forks register, catalog/THE-OPEN-FORKS-FOR-REVIEW-2026-12.md, section 8.

The statement: with a third-turn frame F and E(m) = diag(eta^-m, eta^m), eta = exp(i pi/N), the word
W = F E(m_1) F E(m_2) ... F E(m_6) of six unit momenta modulo N closes when kappa = (8 tr W)^2 is a whole number, and for
N >= 3 this happens exactly at N = 3, 4, 6, 7, 8, 9, 12, 14, 18, 20, 28, 36, 44, 52, 60, 68, 84. Its proof has four parts:
every level to 120 enumerated (programs of 19 and 20 December, and a second kernel of 23 December from 3 to 84); session
36's hand reduction of a least closing level above 120 to a divisor of the base below, read line by line by two board
seats; the nine levels that reduction uses outside both computed layers, empty on the second kernel; and the 1,851
divisors of the base above 120, excluded by the multi-prime argument. The runs of hours are in the notes with their
outputs and hashes; this battery pins the parts that re-run in seconds.

Pinned, all exact:
- the base is 2^7 3^4 5^3 7^2 11 13 = 9,081,072,000, with 1,920 divisors, 69 of them at most 120 and 1,851 above;
- the nine levels outside both layers are 124, 128 and 4p for p = 37, 41, 43, 47, 53, 59, 61; of these only 128 divides
  the base; their word counts 2 phi(N)^5 total 151,778,279,424;
- the largest |det| of a 5 x 5 matrix of 0s and 1s is 5, over all 169,911 sets of five distinct nonzero rows, so a +-1
  matrix of order 6, normalized to first row and column 1 and reduced by its first row, has |det| at most 2^5 x 5 = 160,
  which is attained; a bad six-tuple modulo p makes p divide a nonzero minor of order at most 6 of a 0, +-1 matrix (the
  determinant is affine in each entry), so p is at most 160, and the ten primes 163 to 211 leave the computed table;
- each of the sixteen third-turn matrices (1/2)(+-I +- i sigma_x +- i sigma_y +- i sigma_z) is +-Q F0 Q^-1 with Q
  diagonal, commuting with E(m), or diagonal times i sigma_y, carrying E(m) to E(-m); so 8 tr W_F(m) = 8 tr W_F0(+-m) for
  every word, and every third turn has F0's closing levels;
- closing is decided exactly: T = 8 tr W = -i tr prod A E(m_j), with F = ((1 + i)/2) A and the entries of A powers of i,
  is a sum of 64 roots of unity of order dividing lcm(4, 2N), and kappa is rational exactly when sigma_u(T) = +-T at
  generators u of the units; over every word at 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 15, 16, 18, 20, 24 and 30 the counts are
  those of 20 December, 32, 64, 0, 32, 48, 1,280, 48, 0, 4,096, 48, 0, 0, 48, 19,072, 0 and 0, with an irrational trace
  1,280 at 8, 2,048 at 12 and 8,192 at 20 and none elsewhere, so among these levels closing happens exactly at the
  members of the list;
- every third turn closes 48 words at 7 (version 6, Theorem 7.3) and all 4,096 at 12;
- levels 1 and 2 close, every word, with T = +-16 (Lemma 7 of the single-prime reduction in paper form).

The forks the statement carries, open for review (register, section 8): the criterion, kappa whole against T whole, which
removes 8 and 44 (the 20 December data; at 8 every closing word has an irrational trace, as pinned here) and leaves
fifteen levels from 3; and the start, N >= 3 against N >= 1, which adds 1 and 2. Section 10: the count seventeen arises
under two of the four pairs of conventions, kappa whole from 3 and T whole from 1, and its coincidence with the corpus's
seventeen cyclic families is noted, not read.

READING, open (may or may not be physics in terms of our current understanding): none is offered with this battery; the
readings stay CC's.
"""
import functools
import itertools
import math

import numpy as np
import sympy as sp

SEVENTEEN = (3, 4, 6, 7, 8, 9, 12, 14, 18, 20, 28, 36, 44, 52, 60, 68, 84)
BASE = 2 ** 7 * 3 ** 4 * 5 ** 3 * 7 ** 2 * 11 * 13
THIRD_TURNS = tuple(itertools.product((1, -1), repeat=4))


def units(n):
    return [u for u in range(n) if math.gcd(u, n) == 1]


def frame_exponents(s):
    """Twice the entries of (1/2)(s0 I + s1 i sigma_x + s2 i sigma_y + s3 i sigma_z), as Gaussian integers (a, b), divided
    by 1 + i exactly; each quotient is a power of i, and its exponent is returned."""
    twice = [[(s[0], s[3]), (s[2], s[1])], [(-s[2], s[1]), (s[0], -s[3])]]
    power = {(1, 0): 0, (0, 1): 1, (-1, 0): 2, (0, -1): 3}
    return [[power[((a + b) // 2, (b - a) // 2)] for (a, b) in row] for row in twice]


@functools.lru_cache(maxsize=None)
def reduction(L):
    """Row j holds the coordinates of zeta_L^j on 1, zeta_L, ..., zeta_L^(phi(L) - 1)."""
    x = sp.symbols('x')
    phi = sp.Poly(sp.cyclotomic_poly(L, x), x)
    R = np.zeros((L, phi.degree()), dtype=np.int64)
    for j in range(L):
        coeffs = sp.Poly(x ** j, x).rem(phi).all_coeffs()[::-1]
        R[j, :len(coeffs)] = [int(c) for c in coeffs]
    return R


@functools.lru_cache(maxsize=None)
def generators(L):
    group, gens = {1 % L}, []
    for u in units(L):
        if u not in group:
            gens.append(u)
            while True:
                grown = group | {(h * g) % L for h in group for g in gens}
                if grown == group:
                    break
                group = grown
    assert group == set(units(L))
    return tuple(gens)


def exponents(N, s, words):
    """The 64 exponents k with T = sum of zeta_L^k, for each row of unit momenta, L = lcm(4, 2N)."""
    L = math.lcm(4, 2 * N)
    e = frame_exponents(s)
    paths = list(itertools.product((0, 1), repeat=6))
    const = np.array([(L // 4) * (3 + sum(e[a[j]][a[(j + 1) % 6]] for j in range(6))) for a in paths], dtype=np.int64)
    sign = np.array([[2 * a[(j + 1) % 6] - 1 for j in range(6)] for a in paths], dtype=np.int64)
    return L, (const[None, :] + (L // (2 * N)) * (words @ sign.T)) % L


def coordinates(L, k):
    rows = np.repeat(np.arange(k.shape[0]), k.shape[1])
    counts = np.bincount(rows * L + k.ravel(), minlength=k.shape[0] * L).reshape(k.shape[0], L)
    # every product and partial sum is an integer far below 2**53, so float64 carries it exactly
    c = counts.astype(np.float64) @ reduction(L).astype(np.float64)
    out = np.rint(c).astype(np.int64)
    assert np.array_equal(out, c)
    return out


def count(N, s=(1, 1, 1, 1), chunk=32768):
    """Words of six unit momenta at level N with the frame of signs s: (all, closing, closing with an irrational trace)."""
    U = np.array(units(N), dtype=np.int64)
    n = len(U) ** 6
    closing = irrational = 0
    for start in range(0, n, chunk):
        idx = np.arange(start, min(n, start + chunk))
        words = U[np.array(np.unravel_index(idx, (len(U),) * 6)).T]
        L, k = exponents(N, s, words)
        t = coordinates(L, k)
        plus = np.ones(len(idx), dtype=bool)
        either = np.ones(len(idx), dtype=bool)
        for u in generators(L):
            v = coordinates(L, (u * k) % L)
            same = np.all(v == t, axis=1)
            plus &= same
            either &= same | np.all(v == -t, axis=1)
        closing += int(either.sum())
        irrational += int((either & ~plus).sum())
    return n, closing, irrational


def bareiss(rows):
    M = [list(r) for r in rows]
    n, sign, prev = len(M), 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            swap = next((r for r in range(k + 1, n) if M[r][k] != 0), None)
            if swap is None:
                return 0
            M[k], M[swap] = M[swap], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def test_the_base_is_9081072000_with_1920_divisors_and_1851_of_them_above_120():
    assert BASE == 9_081_072_000
    divisors = sp.divisors(BASE)
    assert len(divisors) == 1920
    assert sum(d <= 120 for d in divisors) == 69
    assert sum(d > 120 for d in divisors) == 1851


def test_the_nine_levels_outside_both_layers_are_124_128_and_four_times_each_prime_from_37_to_61():
    primes = list(sp.primerange(37, 62))
    assert primes == [37, 41, 43, 47, 53, 59, 61]
    nine = [124, 128] + [4 * p for p in primes]
    assert nine == [124, 128, 148, 164, 172, 188, 212, 236, 244]
    assert [n for n in nine if BASE % n == 0] == [128]
    assert sum(2 * int(sp.totient(n)) ** 5 for n in nine) == 151_778_279_424


def test_a_bad_six_tuple_modulo_a_prime_forces_the_prime_to_be_at_most_160():
    rows = [r for r in itertools.product((0, 1), repeat=5) if any(r)]
    largest, maximiser, sets = 0, None, 0
    for chosen in itertools.combinations(rows, 5):
        sets += 1
        d = abs(bareiss(chosen))
        if d > largest:
            largest, maximiser = d, chosen
    assert sets == 169_911 and largest == 5
    signed = [[1] * 6] + [[1] + [1 - 2 * b for b in r] for r in maximiser]
    assert abs(bareiss(signed)) == 2 ** 5 * largest == 160
    assert list(sp.primerange(161, 212)) == [163, 167, 173, 179, 181, 191, 193, 197, 199, 211]


def test_every_third_turn_is_the_turning_unit_conjugated_by_the_torus_or_its_flip():
    I2 = sp.eye(2)
    pauli = (sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]]))

    def frame(s):
        return sp.Rational(1, 2) * (s[0] * I2 + sum((s[j + 1] * sp.I * pauli[j] for j in range(3)), sp.zeros(2)))

    def vanishes(A):
        return all(sp.expand(entry) == 0 for entry in A)

    F0 = frame((1, 1, 1, 1))
    assert vanishes(F0 - sp.Rational(1, 2) * (1 + sp.I) * sp.Matrix([[1, 1], [sp.I, -sp.I]]))
    w, wbar = (1 + sp.I) / sp.sqrt(2), (1 - sp.I) / sp.sqrt(2)
    J = sp.I * pauli[1]
    x = sp.symbols('x', nonzero=True)
    E, E_flipped = sp.diag(1 / x, x), sp.diag(x, 1 / x)
    torus = []
    for k in range(4):
        D = sp.diag(w ** k, wbar ** k)
        torus += [(D, False), (D * J, True)]
    for Q, flips in torus:
        assert vanishes(Q * Q.H - I2)
        assert vanishes(Q.H * E * Q - (E_flipped if flips else E))
    images = [(Q * F0 * Q.H).applyfunc(sp.expand) for Q, _ in torus]
    for s in THIRD_TURNS:
        S = frame(s)
        assert any(vanishes(S - sign * C) for C in images for sign in (1, -1)), s


def test_closing_is_decided_exactly_and_agrees_with_the_counts_of_20_december():
    counts = {3: 32, 4: 64, 5: 0, 6: 32, 7: 48, 8: 1280, 9: 48, 10: 0, 12: 4096, 14: 48, 15: 0, 16: 0, 18: 48,
              20: 19072, 24: 0, 30: 0}
    irrational = {8: 1280, 12: 2048, 20: 8192}
    for N, expected in counts.items():
        n, closing, with_irrational_trace = count(N)
        assert n == len(units(N)) ** 6
        assert closing == expected, N
        assert with_irrational_trace == irrational.get(N, 0), N
    assert sorted(N for N, c in counts.items() if c) == sorted(set(SEVENTEEN) & set(counts))


def test_every_third_turn_closes_48_words_at_7_and_all_4096_at_12():
    for s in THIRD_TURNS:
        assert count(7, s)[1] == 48, s
        assert count(12, s)[1] == 4096, s


def test_levels_1_and_2_close_with_trace_16_so_the_count_seventeen_rests_on_starting_at_3():
    for N in (1, 2):
        word = np.repeat(np.array([units(N)], dtype=np.int64), 6, axis=1)
        L, k = exponents(N, (1, 1, 1, 1), word)
        t = coordinates(L, k)[0]
        assert abs(int(t[0])) == 16 and not t[1:].any(), (N, t)
        assert count(N) == (1, 1, 0)
