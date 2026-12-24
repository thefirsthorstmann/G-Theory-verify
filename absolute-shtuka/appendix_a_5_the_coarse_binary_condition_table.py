#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks the coarse binary table of class 3 of Table A.4 (68 divisors in the proof of Theorem A.5.7), of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Table A.4, class 3: of the 226 divisors above 120 that the class assigns, 46 rest on Lemma A.5.4, 112 on
the component 125 (Proposition A.5.5(iii)) and 68 on the coarse binary table. The coarse table tests the classes of s.m
modulo 2^(a-1), 3 <= a <= 6, each the union of two classes rho of Proposition A.5.1(B), with the special class 0, joined
to one odd component Y. Since N is not a power of 2, the test is implied by Proposition A.5.1(B), so every closing
six-tuple passes it, and a cell (a, Y) in which no configuration passes excludes every level N with 2^a exactly dividing
N and the component Y. The 24 cells that the coarse test rejects lie among the 37 of Proposition A.5.5(iv), and each of
the 68 divisors is also excluded by class 4.

The method. For a = 3 to 6 and every odd component Y of the base other than 125 (3, 5, 7, 9, 11, 13, 25, 27, 49 and
81), in setting U (every character, no further requirement) and in setting L (the restrictions of the least closing
level: at 11 and 13 the trivial character only, and at a prime component with the trivial character the value B at Y
required not to vanish), the program runs appendix_a_5_the_binary_joint_kernel (mode B) on the representatives that pass
the single binary test at a against the full list of tuples that pass the single-component test at Y, or on the
representatives at Y against the full list of binary tuples at a, whichever product is smaller. It reads
work/bin_reps_a<a>.txt and work/bin_cand_a<a>.txt, written by
appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py, and work/single_reps_<Y>_chi<c>.txt and
work/single_cand_<Y>_chi<c>.txt, written by appendix_a_5_the_single_component_test_and_the_candidate_lists.py. The exact
row reduction over Q of appendix_a_5_second_program_the_binary_joint_by_exact_linear_algebra.py decides 200 seeded
configurations of every run and every survivor up to 5,000, and its codes are compared with the kernel's on the same
configurations (mode X). The program prints one line per cell (a, Y, setting) with the number passing, the rejections by
code and the agreement of the methods; the cells with no survivor in each setting; and, of the 1,212 levels of
data/remaining_levels_by_cost.txt, the number excluded by the component 125, by 2^7 exactly with an odd prime (Lemma
A.5.4) or by a cell with no survivor, tested in that order. It writes the levels excluded in setting L, with the reason,
to work/excluded_by_binary_and_125_L.txt; in the recorded run the two settings have the same 24 cells with no survivor,
so the list is the same in setting U. The two programs that assign the divisors to the classes of Table A.4 read the
recorded copies, data/excluded_by_binary_and_125_L.txt and data/the_coarse_binary_condition_table.out.txt. Run it after
the two programs that write the lists it reads:
    python3 -B appendix_a_5_the_coarse_binary_condition_table.py

The program prints its counts and the agreement of the methods (ALL METHOD AGREEMENTS) and does not assert them.
Runtime 3 to 7 minutes with 4 processes, depending on the load of the machine.
"""
import os, random, subprocess, sys, zlib
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from appendix_a_5_the_binary_condition_at_every_single_odd_prime_level import rd, PE, BK, W
from appendix_a_5_second_program_the_binary_joint_by_exact_linear_algebra import bin_test
nl = lambda fn: sum(1 for _ in open(fn))

def job(args):
    a, Y, setting = args; q, f = PE[Y]; out = []; tot = 0; agree = True
    for chi in (0, 1):
        if setting == "L" and q in (11, 13) and chi: continue
        nb = int(setting == "L" and f == 1 and chi == 0)
        yr, yc = W("single_reps_%d_chi%d.txt" % (Y, chi)), W("single_cand_%d_chi%d.txt" % (Y, chi))
        br, bc = W("bin_reps_a%d.txt" % a), W("bin_cand_a%d.txt" % a)
        c1 = nl(yr) * nl(bc); c0 = nl(br) * nl(yc) if os.path.exists(yc) else 10 ** 18
        orient, reps, cand = (0, br, yc) if c0 <= c1 else (1, yr, bc)
        tag = "%d_%d_%s_%d" % (a, Y, setting, chi); sf = W("bt_surv_%s.txt" % tag)
        r = subprocess.run([BK, "B", str(a), str(q), str(f), str(chi), str(nb), reps, cand, str(orient), sf, "5000"], capture_output=True, text=True, check=True).stdout.split()
        d = dict(zip(r[0::2], r[1::2])); ns = int(d["survive"]); tot += ns
        RR, CC = rd(reps), rd(cand); rng = random.Random(zlib.crc32(tag.encode()))
        samp = [(RR[rng.randrange(len(RR))], CC[rng.randrange(len(CC))]) for _ in range(200)] if RR and CC else []
        sv = [(RR[int(l.split()[0])], tuple(map(int, l.split()[1:]))) for l in open(sf)]
        jobs = [((x, y) if orient == 0 else (y, x)) for x, y in samp + sv]
        xin, xout = W("bt_x_in_%s.txt" % tag), W("bt_x_out_%s.txt" % tag)
        with open(xin, "w") as fh:
            for b2, my in jobs: fh.write("%d %d %d %d %d %s %s\n" % (a, q, f, chi, nb, " ".join(map(str, b2)), " ".join(map(str, my))))
        subprocess.run([BK, "X", xin, xout], check=True, capture_output=True)
        k1 = [int(x) for x in open(xout).read().split()]; os.remove(xin); os.remove(xout)
        k2 = [bin_test(a, q, f, chi, nb, b2, my) for b2, my in jobs]
        ag = k1 == k2 and all(c == 0 for c in k1[len(samp):]); agree &= ag
        out.append("chi %d: %d of %s [R1 %s R2 %s R2p %s R4 %s] orient %d agree %s" % (chi, ns, d["tested"], d["R1"], d["R2"], d["R2p"], d["R4"], orient, ag))
    return (a, Y, setting, tot, agree, "; ".join(out))

def main():
    jobs = [(a, Y, s) for a in (3, 4, 5, 6) for Y in sorted(y for y in PE if y != 125) for s in ("L", "U")]
    table = {}; allagree = True
    with Pool(4) as pool:
        for a, Y, s, tot, ag, txt in pool.imap(job, jobs):
            table[(a, Y, s)] = tot; allagree &= ag
            print("a %d Y %3d setting %s: TOTAL %7d | %s" % (a, Y, s, tot, txt), flush=True)
    for s in ("L", "U"):
        print("setting %s, components with no survivor: %s" % (s, " ".join("(a%d,%d)" % (a, Y) for (a, Y, ss), t in sorted(table.items()) if ss == s and t == 0)))
    lev = [int(l.split()[0]) for l in open(os.path.join(HERE, "data", "remaining_levels_by_cost.txt"))]
    ex = {"L": [], "U": []}
    for N in lev:
        n, a = N, 0
        while n % 2 == 0: n //= 2; a += 1
        comps = [p ** e for p in (3, 5, 7, 11, 13) for e in range(1, 8) if n % p ** e == 0 and n % p ** (e + 1)]
        for s in ("L", "U"):
            why = None
            if 125 in comps: why = "125"
            elif a == 7 and comps: why = "a7"
            elif a >= 3 and any(table.get((a, Y, s), 1) == 0 for Y in comps): why = "table"
            if why: ex[s].append((N, why))
    for s in ("L", "U"):
        from collections import Counter
        print("setting %s: of %d remaining levels, excluded by the binary condition or by 125: %d %s" % (s, len(lev), len(ex[s]), dict(Counter(w for _, w in ex[s]))))
    with open(W("excluded_by_binary_and_125_L.txt"), "w") as fh:
        for N, w in ex["L"]: fh.write("%d %s\n" % (N, w))
    print("ALL METHOD AGREEMENTS:", allagree)

if __name__ == "__main__":
    main()
