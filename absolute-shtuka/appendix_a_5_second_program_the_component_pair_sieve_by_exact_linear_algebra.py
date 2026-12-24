#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(ii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(ii): no closing level N has both components of one of the 22 pairs listed there; the
configurations are decided by the occupancy test of Definition A.5.3 at two odd components.

The method. This module decides one configuration by exact row reduction over Q (fractions), written from the statement
and not from the gain-graph kernel. RowSpace keeps a reduced basis of linear forms; pair_test builds, for two odd
components X = p^e and Y = q^f, the equations of the empty cells of every block (in the block (0, 0) the value
w(kX) + u(kY) + d hX(kX) hY(kY), in the other blocks w(kX) + u(kY)) and returns the code of the first failure: 1 (d in
the span), 2 (a singleton of the block (0, 0) forced 0), 5 (a singleton of another block forced 0), 3 or 4 (the value B
at X or Y forced 0, when requested), 0 (survives). single_test is the single-component test of Definition A.5.3 at one
component. appendix_a_5_the_component_pair_sieve.py and the programs of Proposition A.5.5(iii) to (vii) import it. Run
alone it decides two hand cases:
    python3 -B appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra.py

The module asserts nothing. Runtime under a second.
"""
from fractions import Fraction
from itertools import product

SIGNS = list(product((1, -1), repeat=6))


def legendre(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def hfun(p, chi):
    return [0] + [(legendre(k, p) if chi else 1) for k in range(1, p)]


def residues(mu, p, e):
    X, P1 = p ** e, p ** (e - 1)
    out = []
    for s in SIGNS:
        x = sum(a * b for a, b in zip(s, mu)) % X
        out.append((x % P1, x // P1))
    return out


class RowSpace:
    """Incremental reduced row space over Q (dict-sparse rows)."""
    def __init__(self):
        self.piv = {}            # pivot column -> row (dict col -> Fraction), pivot entry 1

    def reduce(self, v):
        v = {c: Fraction(x) for c, x in v.items() if x != 0}
        changed = True
        while changed:
            changed = False
            for c in list(v.keys()):
                if c in self.piv and v.get(c, 0) != 0:
                    f = v[c]
                    for cc, xx in self.piv[c].items():
                        nv = v.get(cc, 0) - f * xx
                        if nv == 0:
                            v.pop(cc, None)
                        else:
                            v[cc] = nv
                    changed = True
        return v

    def add(self, v):
        v = self.reduce(v)
        if not v:
            return
        c0 = min(v)
        f = v[c0]
        v = {c: x / f for c, x in v.items()}
        for c, row in self.piv.items():
            if c0 in row:
                g = row[c0]
                for cc, xx in v.items():
                    nv = row.get(cc, 0) - g * xx
                    if nv == 0:
                        row.pop(cc, None)
                    else:
                        row[cc] = nv
        self.piv[c0] = v

    def contains(self, v):
        return not self.reduce(v)


def pair_test(p, e, q, f, chiX, chiY, needBX, needBY, muX, muY):
    rX, rY = residues(muX, p, e), residues(muY, q, f)
    occ = {}
    for (cx, kx), (cy, ky) in zip(rX, rY):
        key = (cx, cy, kx, ky)
        occ[key] = occ.get(key, 0) + 1
    hX, hY = hfun(p, chiX), hfun(q, chiY)
    blocks = sorted({(k[0], k[1]) for k in occ} | {(0, 0)})
    D = ('d',)
    spaces = {}
    for b in blocks:
        rs = RowSpace()
        for kx in range(p):
            for ky in range(q):
                if occ.get((b[0], b[1], kx, ky), 0) == 0:
                    v = {('w', kx): 1, ('u', ky): 1}
                    if b == (0, 0) and hX[kx] * hY[ky] != 0:
                        v[D] = hX[kx] * hY[ky]
                    rs.add(v)
        spaces[b] = rs
    if spaces[(0, 0)].contains({D: 1}):
        return 1
    for (cx, cy, kx, ky), n in sorted(occ.items()):
        if n == 1 and (cx, cy) == (0, 0):
            v = {('w', kx): 1, ('u', ky): 1}
            if hX[kx] * hY[ky] != 0:
                v[D] = hX[kx] * hY[ky]
            if spaces[(0, 0)].contains(v):
                return 2
    for (cx, cy, kx, ky), n in sorted(occ.items()):
        if n == 1 and (cx, cy) != (0, 0):
            if spaces[(cx, cy)].contains({('w', kx): 1, ('u', ky): 1}):
                return 5
    if needBX:
        ok = all(spaces[b].contains({('u', ky): 1, ('u', 0): -1}) for b in blocks if b != (0, 0) for ky in range(1, q))
        ok = ok and all(spaces[(0, 0)].contains({('u', ky): 1, ('u', 0): -1, D: hY[ky]}) for ky in range(1, q))
        if ok:
            return 3
    if needBY:
        ok = all(spaces[b].contains({('w', kx): 1, ('w', 0): -1}) for b in blocks if b != (0, 0) for kx in range(1, p))
        ok = ok and all(spaces[(0, 0)].contains({('w', kx): 1, ('w', 0): -1, D: hX[kx]}) for kx in range(1, p))
        if ok:
            return 4
    return 0


def single_test(p, e, chi, mu):
    """Codes: 1 d forced 0, 2 singleton of block 0 forced 0, 5 singleton of another block forced 0, 0 survives."""
    occ = {}
    for key in residues(mu, p, e):
        occ[key] = occ.get(key, 0) + 1
    h = hfun(p, chi)
    rs = RowSpace()
    for k in range(p):
        if occ.get((0, k), 0) == 0:
            v = {'c': 1}
            if h[k]:
                v['d'] = h[k]
            rs.add(v)
    if rs.contains({'d': 1}):
        return 1
    for k in range(p):
        if occ.get((0, k), 0) == 1:
            v = {'c': 1}
            if h[k]:
                v['d'] = h[k]
            if rs.contains(v):
                return 2
    for c in {key[0] for key in occ if key[0] != 0}:
        cells = [occ.get((c, k), 0) for k in range(p)]
        if 0 in cells and 1 in cells:
            return 5
    return 0


if __name__ == "__main__":
    # a test of the module: the pair case must agree with the exact method of the pair sieve on two small cases
    print(pair_test(13, 1, 11, 1, 0, 0, 1, 1, (1, 2, 3, 4, 5, 6), (1,) * 6),
          pair_test(5, 1, 3, 1, 0, 1, 1, 0, (1,) * 6, (1,) * 6))
