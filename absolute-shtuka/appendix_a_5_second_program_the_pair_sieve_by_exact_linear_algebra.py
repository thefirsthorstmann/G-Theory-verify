#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(i) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(i): no closing level N has 7 and 13, or 11 and 13, each dividing N exactly once; the
configurations at two such primes are decided by the occupancy test of Definition A.5.3.

The method. This module decides one configuration by exact linear algebra over the rationals, written from the
statement of the test and not from the gain-graph kernel. The unknowns are x = (w_0, ..., w_(p-1), u_0, ..., u_(q-1), d)
and the joint form is A(r1, r2) = w(r1) + u(r2) + d h1(r1) h2(r2), with h(0) = 0 and h(r) = 1 (trivial character) or the
Legendre symbol (r/p). Every empty cell gives a row of a matrix E, and a functional vanishes on the solution space
exactly when it lies in the row space of E. test_exact returns, in the order checked: 1 when d vanishes (R1); 2 when a
cell holding one sign vector vanishes (R2); 3 (need_b1) when the value B at p vanishes; 4 (need_b2) when the value B at
q vanishes; 0 otherwise. appendix_a_5_the_pair_sieve.py imports it to decide a sample of every run of the kernel.
Run alone, it prints the codes of two hand cases:
    python3 -B appendix_a_5_second_program_the_pair_sieve_by_exact_linear_algebra.py

The module asserts nothing. Runtime under a second.
"""
from fractions import Fraction
from itertools import product

SIGNS = list(product((1, -1), repeat=6))


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def occupancy(p, q, mu1, mu2):
    occ = {}
    for s in SIGNS:
        r1 = sum(si * mi for si, mi in zip(s, mu1)) % p
        r2 = sum(si * mi for si, mi in zip(s, mu2)) % q
        occ[(r1, r2)] = occ.get((r1, r2), 0) + 1
    return occ


def rref(rows, ncols):
    """Reduced row echelon form over Q; returns list of (pivot column, row) with the pivot entry 1."""
    mat = [[Fraction(x) for x in r] for r in rows]
    piv = []
    rank = 0
    for col in range(ncols):
        sel = None
        for i in range(rank, len(mat)):
            if mat[i][col] != 0:
                sel = i
                break
        if sel is None:
            continue
        mat[rank], mat[sel] = mat[sel], mat[rank]
        pv = mat[rank][col]
        mat[rank] = [x / pv for x in mat[rank]]
        for i in range(len(mat)):
            if i != rank and mat[i][col] != 0:
                f = mat[i][col]
                mat[i] = [a - f * b for a, b in zip(mat[i], mat[rank])]
        piv.append((col, mat[rank]))
        rank += 1
    return piv


def in_rowspace(vec, piv):
    v = [Fraction(x) for x in vec]
    for col, row in piv:
        if v[col] != 0:
            f = v[col]
            v = [a - f * b for a, b in zip(v, row)]
    return all(x == 0 for x in v)


def test_exact(p, q, chi1, chi2, need_b1, need_b2, mu1, mu2):
    h1 = [0] + [(legendre(r, p) if chi1 else 1) for r in range(1, p)]
    h2 = [0] + [(legendre(r, q) if chi2 else 1) for r in range(1, q)]
    n = p + q + 1
    D = p + q
    occ = occupancy(p, q, mu1, mu2)

    def cell_vec(r1, r2):
        v = [0] * n
        v[r1] += 1
        v[p + r2] += 1
        v[D] += h1[r1] * h2[r2]
        return v

    rows = [cell_vec(r1, r2) for r1 in range(p) for r2 in range(q) if occ.get((r1, r2), 0) == 0]
    piv = rref(rows, n) if rows else []
    e_d = [0] * n
    e_d[D] = 1
    if in_rowspace(e_d, piv):
        return 1
    for (r1, r2), c in occ.items():
        if c == 1 and in_rowspace(cell_vec(r1, r2), piv):
            return 2
    if need_b1:
        F = []
        for r2 in range(q):
            v = [0] * n
            v[p + r2] = 1
            v[D] = h2[r2]
            F.append(v)
        if all(in_rowspace([a - b for a, b in zip(F[r2], F[0])], piv) for r2 in range(1, q)):
            return 3
    if need_b2:
        G = []
        for r1 in range(p):
            v = [0] * n
            v[r1] = 1
            v[D] = h1[r1]
            G.append(v)
        if all(in_rowspace([a - b for a, b in zip(G[r1], G[0])], piv) for r1 in range(1, p)):
            return 4
    return 0


if __name__ == "__main__":
    import sys
    # quick self-check on a few hand cases
    print(test_exact(13, 11, 0, 0, 1, 1, (1, 2, 3, 4, 5, 6), (1, 1, 1, 1, 1, 1)))
    print(test_exact(5, 3, 0, 1, 1, 0, (1, 1, 1, 1, 1, 1), (1, 1, 1, 1, 1, 1)))
