"""Checks Lemma A.4.4 (the class sizes for kappa = 245) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026),
version 7, doi:10.5281/zenodo.25584453.

The statement. For kappa = 245 in alternative (ii) of Theorem A.3.17 (Lemma A.4.4), every nonzero class of s.mu, mu = m
mod p, holds at least two sign vectors and the class of 0 at least 16. Among the 16^5 = 1,048,576 mu with mu_1 = 1 at 17
and the 18^5 = 1,889,568 at 19, those whose nonzero classes all hold two or more sign vectors number 699,840 and
1,000,320, and in them the class of 0 holds at most 8 and 6; so no mu meets both bounds.

The method. A second method, a convolution, which shares no code with
appendix_a_4_the_class_sizes_that_kappa_245_needs_at_17_and_19.py. For mu = (mu_1, ..., mu_6) modulo p the class sizes
n_r = #{s in {+1,-1}^6 : s.mu = r mod p} are the coefficients of prod_i (x^mu_i + x^-mu_i) modulo x^p - 1. Six
convolution steps on exact integer vectors give them for all mu at once: the vectors are indexed by the tuple (mu_2,
..., mu_6) built one coordinate at a time (mu_1 = 1 throughout). It prints, per prime, the mu tested, the mu whose class
of 0 holds at least 16 while every nonzero class holds at least 2, and the largest class of 0 among the mu whose nonzero
classes all hold at least 2.

Usage: python3 appendix_a_4_second_program_the_class_sizes_at_17_and_19_by_a_convolution.py. The exit status is 0 in
every case; the counts are compared with the statement by reading them. Runtime about 2 seconds.
"""
import sys

import numpy as np


def step(vectors, a, p):
    """Multiply every coefficient vector (last axis, length p) by x^a + x^-a modulo x^p - 1."""
    return np.roll(vectors, a, axis=-1) + np.roll(vectors, -a, axis=-1)


def class_sizes(p):
    start = np.zeros(p, dtype=np.int64)
    start[0] = 1
    current = step(start[None, :], 1, p)  # mu_1 = 1; shape (1, p)
    units = range(1, p)
    for _ in range(5):
        current = np.concatenate([step(current, a, p) for a in units], axis=0)  # new coordinate varies slowest
    return current  # shape ((p-1)^5, p)


def main():
    for p in (17, 19):
        sizes = class_sizes(p)
        assert (sizes.sum(axis=1) == 64).all()
        nonzero_ok = sizes[:, 1:].min(axis=1) >= 2
        passing = int((nonzero_ok & (sizes[:, 0] >= 16)).sum())
        largest = int(sizes[nonzero_ok, 0].max()) if nonzero_ok.any() else -1
        print(f"p {p}: mu tested {len(sizes)}, passing {passing}, largest class 0 among mu with every nonzero class "
              f">= 2: {largest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
