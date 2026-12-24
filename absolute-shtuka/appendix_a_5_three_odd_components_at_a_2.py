#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(vii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(vii), for the triples (3, 7, 11) and (5, 7, 11): no closing level N with v2(N) = 2 has
the components 3, 7 and 11, or 5, 7 and 11. The program forms 9,600 and 307,200 configurations, of which 8,360 and 34,554
pass the three pairs of components; each of these is decided by the linear-algebra method and by elimination modulo
2^31 - 1, which agrees, and none passes.

The method. Three odd components at a = 2 are taken at once, (X, Y) = (11, 7) with Z = 3 or Z = 5; at a = 2 the binary
class adds nothing. The blocks are (cX, cY, cZ) and the cells (kX, kY, kZ). In a block other than the special one the
value is f(kY, kZ) + g(kX, kZ) + h(kX, kY); in the special block (0, 0, 0) it is that plus D hX hY hZ with D != 0. Codes,
in order: 1 (R1, D forced 0), 2 (R2, a singleton of the special block forced 0), 5 (R2', another singleton forced 0), 0
(survives). The configurations are the survivors at (11, 7) of Proposition A.5.5(ii) (work/cp_surv_11_7_U_<cX><cY>.txt,
written by appendix_a_5_the_component_pair_sieve.py) with every candidate at Z (work/single_cand_<Z>_chi<c>.txt); those
passing the pairs (11, Z) and (7, Z) in appendix_a_5_the_component_pair_sieve_kernel (mode X) are decided by dense
elimination modulo 2^31 - 1 (numpy) and by exact row reduction over Q (RowSpace of
appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra.py), and the exact method decides. The
functions exact and rd are imported by the programs for the triples (5, 7, 9), (3, 5, 11) and (3, 5, 13). A first line
checks that the 150 survivors at (11, 7) pass the pair test again; the program prints one line per Z and characters,
TOTAL U and L per triple, and the agreement of the methods. Run it after appendix_a_5_the_component_pair_sieve.py:
    python3 -B appendix_a_5_three_odd_components_at_a_2.py

The program prints its counts and does not assert them. Runtime about 68 minutes with 4 processes.
"""
import os, sys, subprocess
from itertools import product
from multiprocessing import Pool
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
from appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra import RowSpace, hfun
PK = os.path.join(HERE, "appendix_a_5_the_component_pair_sieve_kernel"); W = lambda f: os.path.join(HERE, "work", f)
SIGNS = list(product((1, -1), repeat=6)); PR = 2 ** 31 - 1
PE = {3: (3, 1), 5: (5, 1), 7: (7, 1), 11: (11, 1), 13: (13, 1), 9: (3, 2), 25: (5, 2), 27: (3, 3)}


def cells(mu, p, e):
    X, P1 = p ** e, p ** (e - 1); out = []
    for s in SIGNS:
        x = sum(a * b for a, b in zip(s, mu)) % X
        out.append((x % P1, x // P1))
    return out


def occupancy(p, e, q, f, r, g, muX, muY, muZ):
    occ = {}
    for (cx, kx), (cy, ky), (cz, kz) in zip(cells(muX, p, e), cells(muY, q, f), cells(muZ, r, g)):
        key = (cx, cy, cz, kx, ky, kz); occ[key] = occ.get(key, 0) + 1
    return occ


def exact(p, e, q, f, r, g, cX, cY, cZ, muX, muY, muZ):
    occ = occupancy(p, e, q, f, r, g, muX, muY, muZ); hX, hY, hZ = hfun(p, cX), hfun(q, cY), hfun(r, cZ)
    sp, D = (0, 0, 0), ('D',)

    def eq(b, kx, ky, kz):
        v = {('f', ky, kz): 1, ('g', kx, kz): 1, ('h', kx, ky): 1}
        if b == sp and hX[kx] * hY[ky] * hZ[kz] != 0: v[D] = hX[kx] * hY[ky] * hZ[kz]
        return v

    spaces = {}
    for b in sorted({k[:3] for k in occ} | {sp}):
        rs = RowSpace()
        for kx, ky, kz in product(range(p), range(q), range(r)):
            if occ.get(b + (kx, ky, kz), 0) == 0: rs.add(eq(b, kx, ky, kz))
        spaces[b] = rs
    if spaces[sp].contains({D: 1}): return 1
    for k, n in sorted(occ.items()):
        if n == 1 and k[:3] == sp and spaces[sp].contains(eq(sp, *k[3:])): return 2
    for k, n in sorted(occ.items()):
        if n == 1 and k[:3] != sp and spaces[k[:3]].contains(eq(k[:3], *k[3:])): return 5
    return 0


def _rref(M):
    M = M % PR; n, m = M.shape; piv = []; rank = 0
    for col in range(m):
        if rank == n: break
        nz = np.nonzero(M[rank:, col])[0]
        if len(nz) == 0: continue
        i = rank + int(nz[0])
        if i != rank: M[[rank, i]] = M[[i, rank]]
        M[rank] = (M[rank] * pow(int(M[rank, col]), PR - 2, PR)) % PR
        fac = M[:, col].copy(); fac[rank] = 0; nzr = np.nonzero(fac)[0]
        if len(nzr): M[nzr] = (M[nzr] - (fac[nzr, None] * M[rank][None, :]) % PR) % PR
        piv.append(col); rank += 1
    return M[:rank], piv


def _member(R, piv, v):
    v = v % PR
    for j, col in enumerate(piv):
        if v[col]: v = (v - v[col] * R[j]) % PR
    return not v.any()


def modular(p, e, q, f, r, g, cX, cY, cZ, muX, muY, muZ):
    occ = occupancy(p, e, q, f, r, g, muX, muY, muZ); hX, hY, hZ = hfun(p, cX), hfun(q, cY), hfun(r, cZ)
    nf, ng, nh = q * r, p * r, p * q; nu = nf + ng + nh + 1; iD = nu - 1; sp = (0, 0, 0)

    def vec(b, kx, ky, kz):
        v = np.zeros(nu, np.int64); v[ky * r + kz] = 1; v[nf + kx * r + kz] = 1; v[nf + ng + kx * q + ky] = 1
        if b == sp: v[iD] = (hX[kx] * hY[ky] * hZ[kz]) % PR
        return v

    ech = {}
    for b in sorted({k[:3] for k in occ} | {sp}):
        rows = [vec(b, kx, ky, kz) for kx, ky, kz in product(range(p), range(q), range(r)) if occ.get(b + (kx, ky, kz), 0) == 0]
        ech[b] = _rref(np.array(rows, dtype=np.int64)) if rows else (np.zeros((0, nu), np.int64), [])
    eD = np.zeros(nu, np.int64); eD[iD] = 1
    if _member(*ech[sp], eD): return 1
    for k, n in sorted(occ.items()):
        if n == 1 and k[:3] == sp and _member(*ech[sp], vec(sp, *k[3:])): return 2
    for k, n in sorted(occ.items()):
        if n == 1 and k[:3] != sp and _member(*ech[k[:3]], vec(k[:3], *k[3:])): return 5
    return 0


def both(args): return modular(*args), exact(*args)
def rd(fn): return [tuple(map(int, l.split())) for l in open(fn)]


def pairX(lines, tag):
    fi, fo = W("t3_in_%s.txt" % tag), W("t3_out_%s.txt" % tag)
    with open(fi, "w") as fh: fh.write("".join(lines))
    subprocess.run([PK, "X", fi, fo], check=True, capture_output=True)
    out = [int(x) for x in open(fo).read().split()]; os.remove(fi); os.remove(fo); return out


def main():
    j = lambda t: " ".join(map(str, t))
    R11 = {c: rd(W("single_reps_11_chi%d.txt" % c)) for c in (0, 1)}
    XY = {(cX, cY): [(R11[cX][t[0]], t[1:]) for t in rd(W("cp_surv_11_7_U_%d%d.txt" % (cX, cY)))] for cX in (0, 1) for cY in (0, 1)}
    lines = ["11 1 7 1 %d %d 0 0 %s %s\n" % (cX, cY, j(x), j(y)) for (cX, cY), L in sorted(XY.items()) for x, y in L]
    c = pairX(lines, "plumb")
    print("input check: (7,11) survivors of Proposition A.5.5(ii), setting U: %d; pass the pair test again: %s" % (len(c), all(v == 0 for v in c)), flush=True)
    res = {}; agree_all = True
    with Pool(4) as pool:
        for Z in (3, 5):
            (rz, gz) = PE[Z]
            for cX, cY, cZ in product((0, 1), (0, 1), (0, 1)):
                C = rd(W("single_cand_%d_chi%d.txt" % (Z, cZ))); cand = [(x, y, z) for x, y in XY[(cX, cY)] for z in C]
                a1 = pairX(["11 1 %d %d %d %d 0 0 %s %s\n" % (rz, gz, cX, cZ, j(x), j(z)) for x, y, z in cand], "xz%d" % Z) if cand else []
                a2 = pairX(["7 1 %d %d %d %d 0 0 %s %s\n" % (rz, gz, cY, cZ, j(y), j(z)) for x, y, z in cand], "yz%d" % Z) if cand else []
                kept = [t for t, u, v in zip(cand, a1, a2) if u == 0 and v == 0]
                codes = pool.map(both, [(11, 1, 7, 1, rz, gz, cX, cY, cZ, x, y, z) for x, y, z in kept], chunksize=4)
                ag = all(m == x for m, x in codes); agree_all &= ag
                ex = [x for m, x in codes]; surv = [t for t, x in zip(kept, ex) if x == 0]
                res[(Z, cX, cY, cZ)] = len(surv)
                print("Z %d chi(11:%d, 7:%d, %d:%d): candidates %d, passing the three pairs %d, odd-triple codes %s, survive %d, methods agree %s"
                      % (Z, cX, cY, Z, cZ, len(cand), len(kept), {k: ex.count(k) for k in sorted(set(ex))}, len(surv), ag), flush=True)
                if surv:
                    with open(W("t3_surv_%d_%d%d%d.txt" % (Z, cX, cY, cZ)), "w") as fh:
                        for x, y, z in surv: fh.write("%s | %s | %s\n" % (j(x), j(y), j(z)))
    for Z in (3, 5):
        U = sum(v for (z, cX, cY, cZ), v in res.items() if z == Z); L = sum(v for (z, cX, cY, cZ), v in res.items() if z == Z and cX == 0)
        print("triple (%d,7,11) at a = 2: TOTAL U %d, L %d" % (Z, U, L))
    print("ALL METHOD AGREEMENTS:", agree_all)


if __name__ == "__main__":
    main()
