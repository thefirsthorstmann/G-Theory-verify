#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Lemma A.5.4 and Proposition A.5.5(iii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Lemma A.5.4: no closing level N with 2^7 exactly dividing N has an odd prime factor. Its computation is
that the single binary test on the classes of s.m modulo 64 rejects every tuple (1, m2, ..., m6) of odd residues modulo
64: some class other than 0 holds exactly one of the 64 sign vectors s. Proposition A.5.5(iii): no closing level has the
component 125, since no tuple (1, x2, ..., x6) of units modulo 125, taken up to the order and the signs of x2, ..., x6,
passes the single-component test of Definition A.5.3 at 125 for either character.

The method. (i) In numpy integer arithmetic the program forms the 32^5 = 33,554,432 tuples (1, m2, ..., m6) of odd
residues modulo 64 and, for every sign vector s, the class of s.m modulo 64 (computed as s.m/2 modulo 32, s.m being
even), and counts the tuples in which no class other than 0 holds exactly one sign vector. (ii) It reads the codes that
appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py wrote for the 3,162,510 tuples at 125
(work/s125_codes_0.txt, work/s125_codes_1.txt and work/multisets_with_1_mod_125.txt, one line per tuple; code 0 means
that the tuple passes), prints the distribution of the codes for each character, and decides 10,000 seeded tuples per
character again by the exact linear-algebra method over Q of
appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra.py, printing the number of disagreements.
Run it after appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py:
    python3 -B appendix_a_5_the_binary_test_at_a_7_and_the_single_test_at_125.py

The program prints its counts and does not assert them: the statements require 0 passing tuples at a = 7, no code 0 at
125 and 0 disagreements. Runtime about 2 minutes.
"""
import os, random, sys
import numpy as np
from itertools import product
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra import single_test
J = np.array(list(product((0, 1), repeat=6)), dtype=np.int64)          # 64 x 6, 1 = minus
odd = np.arange(1, 64, 2, dtype=np.int64)
passing = 0; total = 0
for a2 in odd:
    for a3 in odd:
        grid = np.array(list(product(odd, repeat=3)), dtype=np.int64)    # 32768 x 3
        mu = np.concatenate([np.ones((len(grid), 1), np.int64), np.full((len(grid), 1), a2), np.full((len(grid), 1), a3), grid], axis=1)
        S = mu.sum(axis=1)                                               # even
        sig = (mu @ J.T)                                                 # n x 64 subset sums
        cls = ((S[:, None] // 2) - sig) % 32
        cls.sort(axis=1)
        left = np.concatenate([np.full((len(cls), 1), -1), cls[:, :-1]], axis=1)
        right = np.concatenate([cls[:, 1:], np.full((len(cls), 1), -1)], axis=1)
        single = (cls != left) & (cls != right) & (cls != 0)
        passing += int((~single.any(axis=1)).sum()); total += len(cls)
print("(i) a = 7: binary tuples %d; passing the single binary test %d" % (total, passing))
codes = {0: open(os.path.join(HERE, "work", "s125_codes_0.txt")).read().split(), 1: open(os.path.join(HERE, "work", "s125_codes_1.txt")).read().split()}
lines = open(os.path.join(HERE, "work", "multisets_with_1_mod_125.txt")).read().split("\n")
rng = random.Random(125); bad = 0; dist = {0: {}, 1: {}}
for chi in (0, 1):
    for c in codes[chi]: dist[chi][c] = dist[chi].get(c, 0) + 1
    for _ in range(10000):
        i = rng.randrange(len(codes[chi])); mu = tuple(map(int, lines[i].split()))
        if str(single_test(5, 3, chi, mu)) != codes[chi][i]: bad += 1
print("(ii) 125: method-1 codes chi 0 %s, chi 1 %s; method 2 on 20,000 sampled: disagreements %d" % (dist[0], dist[1], bad))
