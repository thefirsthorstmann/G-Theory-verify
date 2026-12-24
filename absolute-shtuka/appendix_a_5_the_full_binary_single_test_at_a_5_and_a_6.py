#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(iv) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. In the proof of Proposition A.5.5(iv): at a = 6 the single binary test with t = 0 rejects all
32^5 = 33,554,432 tuples of odd residues modulo 64 with first entry 1, for both values of eps.

The method. With kappa(s) = (P(s) - 1) mod 2, the classes are rho(s) = ((s.m + 2^(a-1) kappa(s)) mod 2^a) / 2 and the
special class is eps 2^(a-2); a tuple is rejected for eps when a class other than the special one holds exactly one sign
vector, and it passes when it is not rejected for eps = 0 or for eps = 1. The program counts the passing tuples by
sorting the classes in numpy, sharing no code with the kernel, at a = 5 (16^5 = 1,048,576 tuples, of which 675,840 pass,
as the kernel's mode C finds) and at a = 6.
    python3 -B appendix_a_5_the_full_binary_single_test_at_a_5_and_a_6.py

The program prints its counts and does not assert them: the statement requires 0 passing tuples at a = 6. Runtime about
80 seconds.
"""
import numpy as np
from itertools import product
S = np.array(list(product((1, -1), repeat=6)), dtype=np.int64)
kap = ((S == 1).sum(axis=1) - 1) % 2
def count(a):
    M = 2 ** a; odd = np.arange(1, M, 2, dtype=np.int64); passing = total = 0
    rest = np.array(list(product(odd, repeat=3)), dtype=np.int64)
    for a2 in odd:
        for a3 in odd:
            mu = np.concatenate([np.ones((len(rest), 1), np.int64), np.full((len(rest), 1), a2), np.full((len(rest), 1), a3), rest], axis=1)
            r = (((mu @ S.T) + (2 ** (a - 1)) * kap[None, :]) % M) // 2
            r.sort(axis=1)
            left = np.concatenate([np.full((len(r), 1), -1), r[:, :-1]], axis=1); right = np.concatenate([r[:, 1:], np.full((len(r), 1), -1)], axis=1)
            single = (r != left) & (r != right)
            rej0 = (single & (r != 0)).any(axis=1); rej1 = (single & (r != 2 ** (a - 2))).any(axis=1)
            passing += int((~(rej0 & rej1)).sum()); total += len(r)
    return total, passing
for a in (5, 6):
    t, p = count(a)
    print("a = %d: tuples %d, passing the full single binary test %d" % (a, t, p), flush=True)
