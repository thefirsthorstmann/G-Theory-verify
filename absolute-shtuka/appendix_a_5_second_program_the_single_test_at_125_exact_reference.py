#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(iii), as the exact reference of appendix_a_5_second_program_the_single_test_at_125.py, of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. The occupancy tests with an optional binary component 2^a (a >= 3, class r = s.m mod 2^(a-1)) and t = 0,
1 or 2 odd components Y_i = q_i^f_i (cell coordinate x_i = s.m mod Y_i, block coordinate c_i = x_i mod q_i^(f_i - 1),
in-block coordinate k_i = x_i div q_i^(f_i - 1)); the block 0 has r = 0 and every c_i = 0. Away from the block 0 the
value is 0 (t = 0), a constant (t = 1) or w(k_1) + u(k_2) (t = 2); in the block 0 it is a value T != 0 (t = 0),
al + de h(k) (t = 1) or w(k_1) + u(k_2) + de h_1(k_1) h_2(k_2) (t = 2), with de != 0. An empty cell has value 0.
Failures: R1, de (or T) forced 0; R2, the value of a singly occupied cell forced 0; RB (when requested), the value B at
an odd prime dividing once with trivial character forced 0.

The method. This module is written from the statement and decides each failure by exact rational linear algebra
(fractions.Fraction): a functional is forced to vanish exactly when it lies in the row space of the empty-cell
equations. appendix_a_5_second_program_the_single_test_at_125.py imports it. It has no command line of its own.

The module asserts nothing.
"""
from fractions import Fraction
from itertools import product
import math

SIGNS = list(product((1, -1), repeat=6))


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def hfun(kind, q):
    if kind == 'T':
        return [0] + [1] * (q - 1)
    return [legendre(k, q) for k in range(q)]


class RowSpace:
    """incremental exact row echelon form over Q"""
    def __init__(self, n):
        self.n = n
        self.rows = {}           # pivot column -> row (list of Fraction), normalized pivot 1

    def reduce(self, v):
        v = [Fraction(x) for x in v]
        for piv in sorted(self.rows):
            if v[piv] != 0:
                c = v[piv]
                r = self.rows[piv]
                v = [a - c * b for a, b in zip(v, r)]
        return v

    def add(self, v):
        v = self.reduce(v)
        for j, x in enumerate(v):
            if x != 0:
                v = [a / x for a in v]
                # keep fully reduced
                for piv in list(self.rows):
                    r = self.rows[piv]
                    if r[j] != 0:
                        c = r[j]
                        self.rows[piv] = [a - c * b for a, b in zip(r, v)]
                self.rows[j] = v
                return True
        return False

    def contains(self, v):
        return not any(self.reduce(v))


def occupancy(comps, mus):
    """comps: list of ('B', a) and/or ('O', q, f); mus: matching list of 6-tuples of residues.
    returns dict cell -> count, cell = tuple of residues (r for binary, x for odd)."""
    cnt = {}
    for s in SIGNS:
        cell = []
        for comp, mu in zip(comps, mus):
            mod = 2 ** (comp[1] - 1) if comp[0] == 'B' else comp[1] ** comp[2]
            cell.append(sum(a * b for a, b in zip(s, mu)) % mod)
        cell = tuple(cell)
        cnt[cell] = cnt.get(cell, 0) + 1
    return cnt


def run_test(comps, mus, chars, need_B=(), verbose=False):
    """chars: for each odd component (in order) 'T' or 'L'.  need_B: indices (among odd components) where B != 0 is
    required (only meaningful for f = 1 and trivial character).  Returns (passes, reason)."""
    cnt = occupancy(comps, mus)
    has_bin = comps[0][0] == 'B'
    odd = [c for c in comps if c[0] == 'O']
    t = len(odd)
    rclasses = [0] if not has_bin else list(range(0, 2 ** (comps[0][1] - 1), 2))
    # every residue class r of s.m is even, the entries being odd; odd r never occur
    blocks = {}
    cvals = [range(q ** (f - 1)) for (_, q, f) in odd]
    for r in rclasses:
        for cs in product(*cvals):
            blocks[(r,) + tuple(cs)] = None
    hs = [hfun(ch, q) for ch, (_, q, f) in zip(chars, odd)]
    Bfuncs_forced = {i: True for i in need_B}
    for blk in blocks:
        r, cs = blk[0], blk[1:]
        is0 = (r == 0 and all(c == 0 for c in cs))
        qs = [q for (_, q, f) in odd]
        # unknown layout
        if t == 0:
            n = 1 if is0 else 0
        elif t == 1:
            n = 2 if is0 else 1
        else:
            n = qs[0] + qs[1] + (1 if is0 else 0)

        def cellfun(ks):
            v = [0] * n
            if t == 0:
                if is0:
                    v[0] = 1
            elif t == 1:
                v[0] = 1
                if is0:
                    v[1] = hs[0][ks[0]]
            else:
                v[ks[0]] = 1
                v[qs[0] + ks[1]] = 1
                if is0:
                    v[qs[0] + qs[1]] = hs[0][ks[0]] * hs[1][ks[1]]
            return v

        RS = RowSpace(n)
        ks_all = list(product(*[range(q) for q in qs]))
        cells = []
        for ks in ks_all:
            cell = [r] if has_bin else []
            for (_, q, f), c, k in zip(odd, cs, ks):
                cell.append(c + q ** (f - 1) * k)
            cells.append((ks, cnt.get(tuple(cell), 0)))
        for ks, c in cells:
            if c == 0 and n > 0:
                RS.add(cellfun(ks))
        # R1
        if is0:
            dvec = [0] * n
            dvec[n - 1] = 1          # T (t=0), de (t=1: index 1; t=2: last)
            if RS.contains(dvec):
                return False, ('R1', blk)
        # R2
        for ks, c in cells:
            if c == 1:
                if n == 0 or RS.contains(cellfun(ks)):
                    return False, ('R2', blk, ks)
        # B functionals
        for i in need_B:
            if not Bfuncs_forced[i]:
                continue
            # functionals: cell function at k_i = k0 != 0 (k0 = 1), as a function of the other odd coordinates,
            # must lie in the kernel of the remaining coordinates.
            others = [j for j in range(t) if j != i]
            k0 = 1
            funcs = []
            if t == 1:
                ks = [k0]
                funcs.append(cellfun(ks))                       # value must be 0
            else:
                j = others[0]
                qj = qs[j]
                base = [0, 0]
                base[i] = k0
                for kj in range(1, qj):
                    a = list(base); a[j] = kj
                    b = list(base); b[j] = 0
                    fa, fb = cellfun(a), cellfun(b)
                    funcs.append([x - y for x, y in zip(fa, fb)])   # constant in k_j
            if not all(RS.contains(f) for f in funcs):
                Bfuncs_forced[i] = False
    for i in need_B:
        if Bfuncs_forced[i]:
            return False, ('RB', i)
    return True, None
