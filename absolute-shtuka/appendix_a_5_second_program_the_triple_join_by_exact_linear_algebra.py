#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(v) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(v): no closing level N has v2(N) = a and both components of one of the twelve pairs at a
listed there.

The method. This module decides one configuration of the triple join by exact row reduction over Q, block by block,
written from the statement and not from the kernel. The binary classes are those of Proposition A.5.1(B), computed by
full_classes of appendix_a_5_second_program_the_full_binary_joint_by_exact_linear_algebra.py (kappa(s) from k(s) =
(P - 1 + 2C) mod 4); a = -1 collapses every sign vector into one class with special class 0. x = s.muX mod p^e is written
cX + p^(e-1) kX, and y likewise; the blocks are (r, cX, cY), each a p x q array of cells (kX, kY). In the special block
(r*, 0, 0) the unknowns are u(kX), v(kY) and D, with value u + v + D hX hY; every other block has its own u and v with
value u + v. h is the Legendre symbol when the character is nontrivial and [k != 0] otherwise. An empty cell has value 0
and a singly occupied cell a nonzero value. Codes, in order: 1 (D lies in the row space of the special block's empty-cell
equations), 2 (a singleton of the special block lies in it), 5 (a singleton of another block lies in its block's row
space), 0 (survives); eps = 2 means that a configuration survives when it survives for eps 0 or for eps 1. decision()
returns the decision (the binary-pair test of Proposition A.5.5(iv) at X and at Y, each with eps free, then the triple
with eps free) and, besides, the joint decision (one eps passes all three tests). appendix_a_5_the_triple_join.py imports
it. It has no command line of its own.

The module asserts nothing.
"""
from itertools import product
from appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra import RowSpace, hfun
from appendix_a_5_second_program_the_full_binary_joint_by_exact_linear_algebra import full_classes, rstar, full_bin_test

SIGNS = list(product((1, -1), repeat=6))


def cells(mu, p, e):
    X, P1 = p ** e, p ** (e - 1)
    out = []
    for s in SIGNS:
        x = sum(a * b for a, b in zip(s, mu)) % X
        out.append((x % P1, x // P1))
    return out


def triple_test1(a, p, e, q, f, chiX, chiY, eps, mu2, muX, muY):
    if a == -1:
        rs, st = [0] * 64, 0
    else:
        rs = full_classes(mu2, a)[0]
        st = rstar(a, eps)
    occ = {}
    for r, (cx, kx), (cy, ky) in zip(rs, cells(muX, p, e), cells(muY, q, f)):
        key = (r, cx, cy, kx, ky)
        occ[key] = occ.get(key, 0) + 1
    hX, hY = hfun(p, chiX), hfun(q, chiY)
    special, D = (st, 0, 0), ('D',)

    def eq(b, kx, ky):
        v = {('u', kx): 1, ('v', ky): 1}
        if b == special and hX[kx] * hY[ky] != 0:
            v[D] = hX[kx] * hY[ky]
        return v

    spaces = {}
    for b in sorted({k[:3] for k in occ} | {special}):
        rsp = RowSpace()
        for kx in range(p):
            for ky in range(q):
                if occ.get(b + (kx, ky), 0) == 0:
                    rsp.add(eq(b, kx, ky))
        spaces[b] = rsp
    if spaces[special].contains({D: 1}):
        return 1
    for key, n in sorted(occ.items()):
        if n == 1 and key[:3] == special and spaces[special].contains(eq(special, key[3], key[4])):
            return 2
    for key, n in sorted(occ.items()):
        if n == 1 and key[:3] != special and spaces[key[:3]].contains(eq(key[:3], key[3], key[4])):
            return 5
    return 0


def triple_test(a, p, e, q, f, chiX, chiY, eps, mu2, muX, muY):
    if eps < 2 or a == -1:
        return triple_test1(a, p, e, q, f, chiX, chiY, 0 if a == -1 else eps, mu2, muX, muY)
    c0 = triple_test1(a, p, e, q, f, chiX, chiY, 0, mu2, muX, muY)
    if c0 == 0:
        return 0
    return 0 if triple_test1(a, p, e, q, f, chiX, chiY, 1, mu2, muX, muY) == 0 else c0


def decision(a, p, e, q, f, chiX, chiY, mu2, muX, muY):
    """(the decision survives, the joint decision survives) for one triple."""
    if a == -1:
        ok = triple_test1(a, p, e, q, f, chiX, chiY, 0, mu2, muX, muY) == 0
        return ok, ok
    px = [full_bin_test(a, p, e, chiX, 0, eps, mu2, muX) == 0 for eps in (0, 1)]
    py = [full_bin_test(a, q, f, chiY, 0, eps, mu2, muY) == 0 for eps in (0, 1)]
    t = [triple_test1(a, p, e, q, f, chiX, chiY, eps, mu2, muX, muY) == 0 for eps in (0, 1)]
    return (any(px) and any(py) and any(t)), any(px[k] and py[k] and t[k] for k in (0, 1))
