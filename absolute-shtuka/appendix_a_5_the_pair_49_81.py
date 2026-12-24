#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(vi) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(vi): no closing level N has both components 49 and 81. Of the 42^5 = 130,691,232 tuples
(1, x2, ..., x6) of units modulo 49, 1,278,720 pass the test at 49 alone with h = [k != 0] and 1,255,680 with the
Legendre symbol, and none passes with the one representative modulo 81 that passes there.

The method. For each of the four pairs of characters the program runs appendix_a_5_the_pair_49_81_kernel (mode G) with
X = 81 (one representative per character, work/single_reps_81_chi<c>.txt) and Y = 49, the 42^5 tuples enumerated in six
chunks of i2 in 6 processes, and writes the survivors to work/pair_49_81_survivors_chi<cX><cY>.txt. The exact method of
appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra.py decides 2,000 seeded tuples at 49 per
character by the single test (against the kernel's mode S), 200 seeded pairs of a passing tuple with the representative
(against the kernel's mode X) and every survivor up to 5,000. Control: at (25, 81) the counts of the generator equal the
line counts of work/single_cand_25_chi<c>.txt and no configuration survives, as in Proposition A.5.5(ii). Run it after
appendix_a_5_the_single_component_test_and_the_candidate_lists.py:
    python3 -B appendix_a_5_the_pair_49_81.py

The program prints CONTROL HOLDS or FAILS, METHOD AGREEMENT and TOTAL SURVIVING and does not assert them. Runtime about
5 minutes with 6 processes.
"""
import os, random, subprocess, sys
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
from appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra import single_test, pair_test
GK, PK = os.path.join(HERE, "appendix_a_5_the_pair_49_81_kernel"), os.path.join(HERE, "appendix_a_5_the_component_pair_sieve_kernel")
W = lambda f: os.path.join(HERE, "work", f)
def rd(fn): return [tuple(map(int, l.split())) for l in open(fn)]
def nl(fn): return sum(1 for _ in open(fn))
def G(args):
    p, e, q, f, cX, cY, lo, hi, tag = args; sf = W("g_surv_%s.txt" % tag)
    r = subprocess.run([GK, "G", str(p), str(e), str(q), str(f), str(cX), str(cY), W("single_reps_81_chi%d.txt" % cX), sf, str(lo), str(hi)],
                       capture_output=True, text=True, check=True).stdout.split()[1:]
    return dict(zip(r[0::2], r[1::2])), sf
def gather(pool, p, e, q, f, cX, cY, chunks):
    nu = sum(1 for u in range(1, q ** f) if u % q); step = -(-nu // chunks)
    res = pool.map(G, [(p, e, q, f, cX, cY, lo, min(lo + step, nu), "%d_%d_%d%d_%d" % (p ** e, q ** f, cX, cY, lo)) for lo in range(0, nu, step)])
    tot = {k: sum(int(d[k]) for d, _ in res) for k in ("enumerated", "single", "tested", "survive", "R1", "R2", "R2p")}
    sv = []
    for _, sf in res: sv += [tuple(map(int, l.split())) for l in open(sf)]; os.remove(sf)
    return tot, sv
def m2s(args): return single_test(*args)
def m2p(args): return pair_test(*args)
def main():
    ok = True
    with Pool(6) as pool:
        for cX in (0, 1):
            for cY in (0, 1):
                tot, sv = gather(pool, 3, 4, 5, 2, cX, cY, 2)
                want = nl(W("single_cand_25_chi%d.txt" % cY)); good = tot["single"] == want and tot["tested"] == want and tot["survive"] == 0
                ok &= good
                print("control (25,81) chi(%d,%d): enumerated %d single %d (list %d) tested %d survive %d -> %s" % (cX, cY, tot["enumerated"], tot["single"], want, tot["tested"], tot["survive"], good), flush=True)
        units49 = [u for u in range(1, 49) if u % 7]; R81 = {c: rd(W("single_reps_81_chi%d.txt" % c)) for c in (0, 1)}
        total = 0; agree = True
        for cX in (0, 1):
            for cY in (0, 1):
                tot, sv = gather(pool, 3, 4, 7, 2, cX, cY, 6)
                with open(W("pair_49_81_survivors_chi%d%d.txt" % (cX, cY)), "w") as fh:
                    for t in sv: fh.write(" ".join(map(str, t[1:])) + "\n")
                rng = random.Random(4981 + 10 * cX + cY)
                samp = [(1,) + tuple(rng.choice(units49) for _ in range(5)) for _ in range(2000)]
                with open(W("g_s_in.txt"), "w") as fh:
                    for t in samp: fh.write(" ".join(map(str, t)) + "\n")
                subprocess.run([PK, "S", "7", "2", str(cY), W("g_s_in.txt"), W("g_s_out.txt")], check=True, capture_output=True)
                k1 = [int(x) for x in open(W("g_s_out.txt")).read().split()]
                k2 = pool.map(m2s, [(7, 2, cY, t) for t in samp], chunksize=50)
                passing = [t for t, c in zip(samp, k1) if c == 0][:200]
                with open(W("g_x_in.txt"), "w") as fh:
                    for t in passing: fh.write("3 4 7 2 %d %d 0 0 %s %s\n" % (cX, cY, " ".join(map(str, R81[cX][0])), " ".join(map(str, t))))
                subprocess.run([PK, "X", W("g_x_in.txt"), W("g_x_out.txt")], check=True, capture_output=True)
                p1 = [int(x) for x in open(W("g_x_out.txt")).read().split()]
                p2 = pool.map(m2p, [(3, 4, 7, 2, cX, cY, 0, 0, R81[cX][0], t) for t in passing], chunksize=10)
                s2 = pool.map(m2p, [(3, 4, 7, 2, cX, cY, 0, 0, R81[cX][t[0]], t[1:]) for t in sv[:5000]], chunksize=10)
                ag = k1 == k2 and p1 == p2 and all(c == 0 for c in s2); agree &= ag; total += tot["survive"]
                for fn in ("g_s_in.txt", "g_s_out.txt", "g_x_in.txt", "g_x_out.txt"): os.remove(W(fn))
                print("pair (49,81) chi(%d,%d): enumerated %d, passing the single test at 49 %d, tested %d, survive %d [R1 %d R2 %d R2p %d]; sample single %d (%d pass), pairs %d; m2-agree %s"
                      % (cX, cY, tot["enumerated"], tot["single"], tot["tested"], tot["survive"], tot["R1"], tot["R2"], tot["R2p"], len(samp), len(passing), len(p1), ag), flush=True)
    print("CONTROL", "HOLDS" if ok else "FAILS", "| METHOD AGREEMENT:", agree, "| pair (49,81) TOTAL SURVIVING %d (settings L and U coincide here)" % total)

if __name__ == "__main__":
    main()
