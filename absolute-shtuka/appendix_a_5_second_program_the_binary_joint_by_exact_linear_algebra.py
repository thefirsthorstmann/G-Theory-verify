#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks the coarse binary condition joined to one odd component, used with Proposition A.5.5(iii) and the coarse binary table of Table A.4, of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. The coarse binary classes of a six-tuple at 2^a are the classes of s.m modulo 2^(a-1), each the union of
two classes of Proposition A.5.1(B), with the special class 0; joined to one odd component Y = q^f, the row (0, 0) has
the value c + d h(k) with d != 0 and every other row a constant value.

The method. This module decides one configuration by exact row reduction over Q, with the unknowns one constant per row
other than (0, 0) and c, d for the row (0, 0). bin_test returns 1 (d in the span), 2 (a singleton of the row (0, 0)
forced 0), 5 (a singleton of another row forced 0), 4 (the value B at Y forced 0, f = 1, when requested) or 0;
single_binary is the single binary test. appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py imports it.
It has no command line of its own.

The module asserts nothing.
"""
from itertools import product
from appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra import RowSpace, hfun

SIGNS = list(product((1, -1), repeat=6))


def bin_classes(mu2, a):
    M = 2 ** (a - 1)
    return [(sum(x * y for x, y in zip(s, mu2)) % M) // 2 for s in SIGNS]


def single_binary(mu2, a):
    cnt = {}
    for r in bin_classes(mu2, a):
        cnt[r] = cnt.get(r, 0) + 1
    return 5 if any(n == 1 for r, n in cnt.items() if r != 0) else 0


def bin_test(a, q, f, chi, needB, mu2, muY):
    Y, Q1, R = q ** f, q ** (f - 1), 2 ** (a - 2)
    rs = bin_classes(mu2, a)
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
                    if (r, cy) == (0, 0):
                        v = {'c': 1}
                        if h[k]:
                            v['d'] = h[k]
                        rsp.add(v)
                    else:
                        rsp.add({('C', r, cy): 1})
    if rsp.contains({'d': 1}):
        return 1
    for k in range(q):
        if occ.get((0, 0, k), 0) == 1:
            v = {'c': 1}
            if h[k]:
                v['d'] = h[k]
            if rsp.contains(v):
                return 2
    for (r, cy, k), n in sorted(occ.items()):
        if n == 1 and (r, cy) != (0, 0) and rsp.contains({('C', r, cy): 1}):
            return 5
    if needB:
        if all(rsp.contains({('C', r, 0): 1}) for r in range(1, R)) and rsp.contains({'c': 1, 'd': 1}):
            return 4
    return 0
