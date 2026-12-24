#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(iv) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(iv): no closing level N lies in one of the 37 cells (a, Y) listed there; the binary
classes are those of Proposition A.5.1(B).

The method. This module decides one configuration of the full-resolution binary class joined to one odd component by
exact row reduction over Q, written from the statement and not from the kernel. kappa(s) = k(s) mod 2 is computed afresh
from the sign vector, with k(s) = (P - 1 + 2C) mod 4; full_classes gives the classes of Proposition A.5.1(B) and rstar
the special class. The unknowns are one constant per row other than the special row (r*, 0), and c and d for the
special row; full_bin_test returns 1 (d in the span of the empty-cell equations), 2 (a singleton of the special row
forced 0), 5 (a singleton of another row forced 0), 4 (the value B at Y forced 0, when requested) or 0; with eps = 2 a
configuration survives when it survives for eps 0 or for eps 1 (the code reported is that of eps 0).
appendix_a_5_the_full_binary_condition_table.py and appendix_a_5_second_program_the_triple_join_by_exact_linear_algebra.py
import it. It has no command line of its own.

The module asserts nothing.
"""
from itertools import product
from appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra import RowSpace, hfun

SIGNS = list(product((1, -1), repeat=6))


def kappa(s):
    P = sum(1 for x in s if x == 1)
    C = sum(1 for j in range(6) if s[j - 1] == 1 and s[j] == 1)
    return ((P - 1 + 2 * C) % 4) % 2


def full_classes(mu2, a):
    if a <= 1:
        return [kappa(s) for s in SIGNS], 2
    M = 2 ** a
    return [((sum(x * y for x, y in zip(s, mu2)) + 2 ** (a - 1) * kappa(s)) % M) // 2 for s in SIGNS], 2 ** (a - 1)


def rstar(a, eps):
    return eps if a <= 1 else eps * 2 ** (a - 2)


def test1(a, q, f, chi, needB, eps, mu2, muY):
    Y, Q1 = q ** f, q ** (f - 1)
    rs, R = full_classes(mu2, a)
    st = rstar(a, eps)
    occ = {}
    for r, s in zip(rs, SIGNS):
        y = sum(x * z for x, z in zip(s, muY)) % Y
        key = (r, y % Q1, y // Q1)
        occ[key] = occ.get(key, 0) + 1
    h = hfun(q, chi)
    rsp = RowSpace()
    for r in range(R):
        for cy in range(Q1):
            for k in range(q):
                if occ.get((r, cy, k), 0) == 0:
                    if (r, cy) == (st, 0):
                        v = {'c': 1}
                        if h[k]:
                            v['d'] = h[k]
                        rsp.add(v)
                    else:
                        rsp.add({('C', r, cy): 1})
    if rsp.contains({'d': 1}):
        return 1
    for k in range(q):
        if occ.get((st, 0, k), 0) == 1:
            v = {'c': 1}
            if h[k]:
                v['d'] = h[k]
            if rsp.contains(v):
                return 2
    for (r, cy, k), n in sorted(occ.items()):
        if n == 1 and (r, cy) != (st, 0) and rsp.contains({('C', r, cy): 1}):
            return 5
    if needB:
        if all(rsp.contains({('C', r, 0): 1}) for r in range(R) if r != st) and rsp.contains({'c': 1, 'd': 1}):
            return 4
    return 0


def full_bin_test(a, q, f, chi, needB, eps, mu2, muY):
    if eps < 2:
        return test1(a, q, f, chi, needB, eps, mu2, muY)
    c0 = test1(a, q, f, chi, needB, 0, mu2, muY)
    if c0 == 0 or test1(a, q, f, chi, needB, 1, mu2, muY) == 0:
        return 0
    return c0
