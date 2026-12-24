"""Checks Lemma A.4.4 (the class sizes for kappa = 245) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026),
version 7, doi:10.5281/zenodo.25584453.

The statement. For kappa = 245 in alternative (ii) of Theorem A.3.17 (Lemma A.4.4), every nonzero class of s.mu, mu = m
mod p, holds at least two sign vectors and the class of 0 at least 16. Among the 16^5 = 1,048,576 mu with mu_1 = 1 at 17
and the 18^5 = 1,889,568 at 19, those whose nonzero classes all hold two or more sign vectors number 699,840 and
1,000,320, and in them the class of 0 holds at most 8 and 6; so no mu meets both bounds.

The method. Setting: p in {17, 19}, p dividing N once, case (a) of Lemma A.3.2 with kappa_N = 245: T_N = c sqrt(5), c =
+-7, B = 2 cos(2 pi k/n) with n in {5, 10}, A_c = B for every class c != 0, A_0 = T_N + B. Every A_c is a sum of as many
roots of unity as its class holds sign vectors, and so is each conjugate, so the size of the class of c is at least
|sigma(A_c)| for both embeddings sigma of Q(sqrt 5).

Part H (exact, sympy): for every survivor (p, n, k, c) printed by
appendix_a_4_second_program_the_irrational_values_of_b_at_17_and_19_at_60_digits.py, the least class sizes these bounds
force: every nonzero class at least ceil(max |sigma B|), the class of 0 at least ceil(max |sigma A_0|), rounded up to an
even number (the class of 0 is closed under s -> -s and never holds s = -s).

Part K (exact integers): every mu mod p with mu_1 = 1 and units elsewhere; the classes of s.mu mod p over the 64 sign
vectors; mu passes when the class of 0 and every nonzero class meet the least sizes of part H. It prints the passing
count, and the largest class of 0 among the mu whose nonzero classes all hold at least 2.

Usage: python3 appendix_a_4_the_class_sizes_that_kappa_245_needs_at_17_and_19.py. A last line HOLDS (no mu passes) or
FAILS; the exit status is 0 in every case. Runtime about 6 seconds.
"""
import itertools
import math
import sys

import numpy as np
import sympy as sp

SIGNS = np.array(list(itertools.product((1, -1), repeat=6)), dtype=np.int64)  # 64 x 6
SURVIVORS = [  # (p, n, k, c), the survivors printed by appendix_a_4_second_program_the_irrational_values_of_b_at_17_and_19_at_60_digits.py
    (17, 5, 1, -7), (17, 5, 2, 7), (17, 5, 3, 7), (17, 5, 4, -7),
    (17, 10, 1, -7), (17, 10, 3, 7), (17, 10, 7, 7), (17, 10, 9, -7),
    (19, 5, 1, -7), (19, 5, 2, 7), (19, 5, 3, 7), (19, 5, 4, -7),
    (19, 10, 1, -7), (19, 10, 3, 7), (19, 10, 7, 7), (19, 10, 9, -7),
]
CHUNK = 200000


def least_sizes(n, k, c):
    r5 = sp.sqrt(5)
    b = sp.nsimplify(sp.radsimp(2 * sp.cos(2 * sp.pi * k / n)), [r5])
    a0 = c * r5 + b
    assert sp.simplify(b ** 2 - b * (sp.Rational(1) if n == 10 else sp.Rational(-1)) - 1) == 0  # root of psi_n
    embeddings = [lambda x: x, lambda x: x.subs(r5, -r5)]
    bmax = max(abs(sp.N(e(b), 50)) for e in embeddings)
    amax = max(abs(sp.N(e(a0), 50)) for e in embeddings)
    nonzero = math.ceil(float(bmax))
    zero = math.ceil(float(amax))
    zero += zero % 2
    return b, a0, bmax, amax, nonzero, zero


def passing_mu(p, zero_min, nonzero_min):
    rows = itertools.product(range(1, p), repeat=5)
    total = passed = 0
    best_zero_when_nonzero_ok = -1
    examples = []
    while True:
        block = list(itertools.islice(rows, CHUNK))
        if not block:
            break
        mu = np.empty((len(block), 6), dtype=np.int64)
        mu[:, 0] = 1
        mu[:, 1:] = np.array(block, dtype=np.int64)
        w = (mu @ SIGNS.T) % p
        idx = np.arange(len(block), dtype=np.int64)[:, None]
        counts = np.bincount((w + p * idx).ravel(), minlength=p * len(block)).reshape(len(block), p)
        nonzero_ok = counts[:, 1:].min(axis=1) >= nonzero_min
        ok = nonzero_ok & (counts[:, 0] >= zero_min)
        total += len(block)
        passed += int(ok.sum())
        if nonzero_ok.any():
            best_zero_when_nonzero_ok = max(best_zero_when_nonzero_ok, int(counts[nonzero_ok, 0].max()))
        for i in np.nonzero(ok)[0][: max(0, 5 - len(examples))]:
            examples.append(tuple(int(x) for x in mu[i]))
    return total, passed, best_zero_when_nonzero_ok, examples


def main():
    need = {}
    print("Part H, exact least class sizes:")
    for p, n, k, c in SURVIVORS:
        b, a0, bmax, amax, nz, z = least_sizes(n, k, c)
        print(f"  p {p} n {n:2d} k {k} c {c:+d}: B = {b}, A_0 = {a0}; max|sigma B| = {float(bmax):.4f} -> nonzero "
              f"classes >= {nz}; max|sigma A_0| = {float(amax):.4f} -> class 0 >= {z}")
        z0, nz0 = need.get(p, (10 ** 9, 10 ** 9))
        need[p] = (min(z0, z), min(nz0, nz))
    verdict = True
    print("Part K, every mu with mu_1 = 1:")
    for p in (17, 19):
        zero_min, nonzero_min = need[p]
        total, passed, best, examples = passing_mu(p, zero_min, nonzero_min)
        verdict &= passed == 0
        print(f"  p {p}: least sizes class 0 >= {zero_min}, nonzero >= {nonzero_min}; mu tested {total}, passing "
              f"{passed}; largest class 0 among mu with every nonzero class >= {nonzero_min}: {best}; "
              f"examples {examples}")
    print("Lemma A.4.4, the class sizes for kappa = 245:", "HOLDS (no mu passes)" if verdict else "FAILS (some mu pass; listed above)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
