#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(ii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(ii): no closing level N has both components of one of the 22 pairs (5, 81), (3, 49),
(7, 81), (5, 49), (11, 81), (13, 81), (9, 11), (9, 49), (9, 13), (7, 27), (7, 25), (9, 25), (25, 81), (11, 49), (13, 49),
(11, 27), (11, 25), (13, 27), (13, 25), (27, 49), (25, 49) and (25, 27). The 22 pairs carry 2,845,897,856 configurations
over their four choices of characters, 1,354,548,224 of them at (25, 27), and none passes; of the 37 pairs of components
of the base without 125, configurations pass only at (3, 5), (3, 7), (3, 11), (3, 13), (3, 25), (5, 7), (5, 9), (5, 11),
(5, 13), (5, 27), (7, 9) and (7, 11).

The method. The program reads the levels left after Proposition A.5.5(i) from data/remaining_levels_by_cost.txt and
collects every pair of odd components that occurs in them. For each pair it takes the orbit representatives at one
component and the candidates at the other (the tuples with first entry 1 that pass the single-component test there),
from work/single_reps_<X>_chi<c>.txt and work/single_cand_<Y>_chi<c>.txt written by
appendix_a_5_the_single_component_test_and_the_candidate_lists.py, choosing the orientation of least cost, and runs
appendix_a_5_the_component_pair_sieve_kernel (mode P) in two settings: setting U, every character and no further
requirement, which is the statement; setting L, the restrictions of the least closing level (trivial character at 11
and 13, the value B required not to vanish at a prime dividing N once with trivial character). The exact linear-algebra
method over Q of appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra.py decides a seeded sample
of 200 configurations of every run and every survivor (up to 5,000), and the program prints, for each pair and
setting, the survivors per character, TOTAL SURVIVING and the agreement of the two methods, and writes the levels
excluded in setting L to work/excluded_by_component_pairs_L.txt. Run it after
appendix_a_5_the_single_component_test_and_the_candidate_lists.py:
    python3 -B appendix_a_5_the_component_pair_sieve.py

The program prints its counts and does not assert them. Runtime about 2 hours 21 minutes with 5 processes, most of it at
the pair (25, 27).
"""
import os, random, subprocess, sys, zlib
from itertools import product
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
from appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra import pair_test
K = os.path.join(HERE, "appendix_a_5_the_component_pair_sieve_kernel")
PE = {3: (3, 1), 5: (5, 1), 7: (7, 1), 11: (11, 1), 13: (13, 1), 9: (3, 2), 27: (3, 3), 81: (3, 4), 25: (5, 2), 49: (7, 2)}
def rd(fn): return [tuple(map(int, l.split())) for l in open(fn)]
def nlines(fn): return sum(1 for _ in open(fn))
def fac(n):
    f = {}
    for p in (2, 3, 5, 7, 11, 13):
        while n % p == 0: f[p] = f.get(p, 0) + 1; n //= p
    return f
levels = [int(l.split()[0]) for l in open(os.path.join(HERE, "data", "remaining_levels_by_cost.txt"))]
need = {}
for N in levels:
    f = fac(N); comps = sorted(p ** f[p] for p in f if p > 2)
    for i in range(len(comps)):
        for j in range(i + 1, len(comps)):
            need.setdefault(tuple(sorted((comps[i], comps[j]))), []).append(N)
def orient(A, B):
    """choose (reps side X, cands side Y) of least cost; None if no candidate list exists"""
    best = None
    for X, Y in ((A, B), (B, A)):
        fy = os.path.join(HERE, "work", "single_cand_%d_chi0.txt" % Y)
        if not os.path.exists(fy) or X not in PE: continue
        cost = nlines(os.path.join(HERE, "work", "single_reps_%d_chi0.txt" % X)) * nlines(fy)
        if best is None or cost < best[2]: best = (X, Y, cost)
    return best
def m2(args): return pair_test(*args)
def main():
    results = {}
    pairs = sorted(need, key=lambda k: (orient(*k) or (0, 0, 10**18))[2])
    with Pool(5) as pool:
        for A, B in pairs:
            o = orient(A, B)
            if o is None or A not in PE or B not in PE:
                print("pair (%d, %d): no candidate list, skipped; levels %d" % (A, B, len(need[(A, B)])), flush=True); continue
            X, Y, cost = o; (p, e), (q, f) = PE[X], PE[Y]
            for setting in ("L", "U"):
                tot = 0; line = "pair (%3d, %3d) setting %s levels %3d:" % (A, B, setting, len(need[(A, B)]))
                for cX, cY in product((0, 1), (0, 1)):
                    if setting == "L" and ((p in (11, 13) and cX) or (q in (11, 13) and cY)): continue
                    bX = int(setting == "L" and e == 1 and cX == 0); bY = int(setting == "L" and f == 1 and cY == 0)
                    rf = os.path.join(HERE, "work", "single_reps_%d_chi%d.txt" % (X, cX)); cf = os.path.join(HERE, "work", "single_cand_%d_chi%d.txt" % (Y, cY))
                    sf = os.path.join(HERE, "work", "cp_surv_%d_%d_%s_%d%d.txt" % (X, Y, setting, cX, cY))
                    r = subprocess.run([K, "P", str(p), str(e), str(q), str(f), str(cX), str(cY), str(bX), str(bY), rf, cf, sf, "5000"],
                                       capture_output=True, text=True, check=True).stdout.split()
                    d = dict(zip(r[0::2], r[1::2])); ns = int(d["survive"]); tot += ns
                    R, C = rd(rf), rd(cf); rng = random.Random(zlib.crc32(('%d %d %s %d %d' % (X, Y, setting, cX, cY)).encode()))
                    samp = [(R[rng.randrange(len(R))], C[rng.randrange(len(C))]) for _ in range(200)] if R and C else []
                    sv = [(R[int(l.split()[0])], tuple(map(int, l.split()[1:]))) for l in open(sf)]
                    xin = os.path.join(HERE, "work", "cp_x_in_%d.txt" % os.getpid()); xout = os.path.join(HERE, "work", "cp_x_out_%d.txt" % os.getpid())
                    with open(xin, "w") as fh:
                        for a, b in samp + sv: fh.write("%d %d %d %d %d %d %d %d %s %s\n" % (p, e, q, f, cX, cY, bX, bY, " ".join(map(str, a)), " ".join(map(str, b))))
                    subprocess.run([K, "X", xin, xout], check=True, capture_output=True)
                    c1 = [int(x) for x in open(xout).read().split()]
                    c2 = pool.map(m2, [(p, e, q, f, cX, cY, bX, bY, a, b) for a, b in samp + sv], chunksize=20)
                    agree = c1 == c2 and all(c == 0 for c in c1[len(samp):])
                    line += " chi(%d,%d) %s of %s [R1 %s R2 %s R2p %s R3 %s R4 %s] m2-agree %s;" % (cX, cY, ns, d["tested"], d["R1"], d["R2"], d["R2p"], d["R3"], d["R4"], agree)
                results[(A, B, setting)] = tot
                print(line + " TOTAL SURVIVING %d" % tot, flush=True)
    excl = {"L": set(), "U": set()}
    for (A, B, s), tot in results.items():
        if tot == 0: excl[s].update(need[(A, B)])
    for s in ("L", "U"):
        print("setting %s: levels excluded by some component pair: %d of %d remaining" % (s, len(excl[s]), len(levels)))
    with open(os.path.join(HERE, "work", "excluded_by_component_pairs_L.txt"), "w") as fh:
        for N in sorted(excl["L"]): fh.write("%d\n" % N)
    left = sorted(set(levels) - excl["L"])
    print("left in setting L: %d; least 40: %s" % (len(left), left[:40]))


if __name__ == "__main__":
    main()
