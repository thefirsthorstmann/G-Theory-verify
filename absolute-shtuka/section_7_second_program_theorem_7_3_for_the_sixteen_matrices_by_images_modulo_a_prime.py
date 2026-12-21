"""Checks Theorem 7.3 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 6,
doi:10.5281/zenodo.25237675 (the identifier of all versions), for each of the sixteen matrices of the third turns.

The statement. At each of the levels N = 7, 9, 14 and 18, with a third turn F as frame, exactly 48 of the 46,656
six-tuples (m1, ..., m6) of unit momenta give a word W = F Ez(m1) ... F Ez(m6), Ez(m) = diag(eta^-m, eta^m) with
eta = exp(i pi/N), that closes, that is whose T = 8 tr W has a whole square; they are the tuples with complement halves,
m(j+3) = -m(j), and one momentum from each pair; for them T^2 is 25, 1, 25 and 1. The third turns are the sixteen
matrices (a I + i (b sx + c sy + d sz))/2 with a, b, c, d = +-1, the eight rotations of order three of the cube, each
with its two signs in SU(2).

The method: images modulo a prime, with no expansion of the trace. Let L = lcm(2N, 4), 28 or 36, and l a prime with
l = 1 (mod 252) below 2^30, so that l splits completely in Z[zeta_L]. For each unit u of L the map zeta_L -> g^u, with
g of order L modulo l, is the reduction modulo one prime of Z[zeta_L] above l, and the phi(L) maps are the reductions
modulo all of them. Each word is multiplied out as 2 x 2 matrices over the integers modulo l, at every unit u, and
T_u = 8 tr W is read. The verdict:
- if the values T_u^2 differ, T^2 is not rational, so not whole, and the word does not close;
- if they agree, let D be their common value lifted to (-l/2, l/2). T^2 - D is a sum of roots of unity of order L with
  coefficients of absolute sum at most 64^2 + |D|; its image vanishes modulo every prime above l, so it is l times an
  algebraic integer. When |D| <= 4096 every conjugate of that integer has modulus below 8192/l < 1, so it is 0 and
  T^2 = D: the word closes. When |D| > 4096 the word does not close, since |T| <= 64 bounds a whole T^2 by 4096.
Both verdicts are exact. The matrices are built from the residues of i = zeta_L^(L/4) and eta = zeta_L^(L/(2N)), and the
inverse of 2 modulo l.

What is checked: for each level and each of the sixteen matrices, every one of the 46,656 tuples is decided, and the
closing tuples are exactly the 48, with T^2 = 25, 1, 25, 1; each matrix has cube +-I and determinant 1 modulo l.

Exact arithmetic throughout: integers modulo l in numpy int64, products below 2^61. The first program,
section_7_the_converse_of_theorem_7_3_by_two_counts_of_signed_sums.py, checks the proof step by step; this program shares
no code with it.

Runs under pytest, or on its own, printing HOLDS or FAILS for each check. Exit status 0 when every check holds.
Runtime about a minute.
"""
import itertools
import math

import numpy as np

STEP_LEVELS = {7: 25, 9: 1, 14: 25, 18: 1}


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def the_prime():
    l = (2**30 - 1) // 252 * 252 + 1
    while l >= 2**30 or not is_prime(l):
        l -= 252
    return l


def element_of_order(L, l):
    """An element of exact order L modulo l."""
    q = (l - 1) // L
    for r in range(2, 1000):
        g = pow(r, q, l)
        if all(pow(g, L // p, l) != 1 for p in {2, 3, 7} if L % p == 0):
            return g
    raise AssertionError("no element of order L")


def units_of(n):
    return [m for m in range(1, n) if math.gcd(m, n) == 1]


def matmul(X, Y, l):
    """2 x 2 matrices over Z/l as tuples of four int64 arrays (or ints), row-major."""
    a, b, c, d = X
    e, f, g, h = Y
    return ((a * e + b * g) % l, (a * f + b * h) % l, (c * e + d * g) % l, (c * f + d * h) % l)


def decide_level(N, l):
    L = 2 * N * 4 // math.gcd(2 * N, 4)          # lcm(2N, 4)
    g = element_of_order(L, l)
    units = units_of(N)
    tuples = np.array(list(itertools.product(range(6), repeat=6)), dtype=np.int64)   # indices into units
    inv2 = pow(2, -1, l)
    results = {}
    for a, b, c, d in itertools.product((1, -1), repeat=4):
        per_unit = []
        for u in units_of(L):
            i_ = pow(g, u * L // 4, l)
            eta = pow(g, u * L // (2 * N), l)
            Fm = (((a + i_ * d) * inv2) % l, ((c + i_ * b) * inv2) % l,
                  ((-c + i_ * b) * inv2) % l, ((a - i_ * d) * inv2) % l)
            F3 = matmul(matmul(Fm, Fm, l), Fm, l)
            assert F3 in ((1, 0, 0, 1), (l - 1, 0, 0, l - 1))
            assert (Fm[0] * Fm[3] - Fm[1] * Fm[2]) % l == 1
            letters = []
            for m in units:
                e_minus, e_plus = pow(eta, (2 * N - m) % (2 * N), l), pow(eta, m, l)
                letters.append(matmul(Fm, (e_minus, 0, 0, e_plus), l))
            lt = [np.array([letters[k][q] for k in range(6)], dtype=np.int64) for q in range(4)]
            W = tuple(lt[q][tuples[:, 0]] for q in range(4))
            for j in range(1, 6):
                W = matmul(W, tuple(lt[q][tuples[:, j]] for q in range(4)), l)
            T = (8 * (W[0] + W[3])) % l
            per_unit.append(T * T % l)
        sq = np.stack(per_unit)
        agree = np.all(sq == sq[0], axis=0)
        D = np.where(sq[0] > l // 2, sq[0] - l, sq[0])
        closes = agree & (np.abs(D) <= 4096)
        results[(a, b, c, d)] = (closes, D)
    return units, tuples, results


def the_48_mask(units, tuples, N):
    m = np.array(units, dtype=np.int64)[tuples]
    comp = np.all((m[:, :3] + m[:, 3:]) % N == 0, axis=1)
    rep = np.minimum(m[:, :3] % N, (-m[:, :3]) % N)
    distinct = (rep[:, 0] != rep[:, 1]) & (rep[:, 0] != rep[:, 2]) & (rep[:, 1] != rep[:, 2])
    return comp & distinct


def check_level(N):
    l = the_prime()
    assert l % 252 == 1 and l < 2**30 and is_prime(l)
    units, tuples, results = decide_level(N, l)
    mask = the_48_mask(units, tuples, N)
    assert int(mask.sum()) == 48
    for key, (closes, D) in results.items():
        assert np.array_equal(closes, mask), (N, key, int(closes.sum()))
        assert set(D[mask].tolist()) == {STEP_LEVELS[N]}, (N, key)


def test_the_closing_words_at_level_7_are_the_48_for_each_of_the_sixteen_matrices():
    check_level(7)


def test_the_closing_words_at_level_9_are_the_48_for_each_of_the_sixteen_matrices():
    check_level(9)


def test_the_closing_words_at_level_14_are_the_48_for_each_of_the_sixteen_matrices():
    check_level(14)


def test_the_closing_words_at_level_18_are_the_48_for_each_of_the_sixteen_matrices():
    check_level(18)


if __name__ == "__main__":
    import sys
    tests = [(k, v) for k, v in list(globals().items()) if k.startswith("test_") and callable(v)]
    failed = 0
    for name, f in tests:
        try:
            f()
            print("HOLDS", name)
        except AssertionError as err:
            failed += 1
            print("FAILS", name, err)
    print(f"{len(tests) - failed} of {len(tests)} hold")
    sys.exit(1 if failed else 0)
