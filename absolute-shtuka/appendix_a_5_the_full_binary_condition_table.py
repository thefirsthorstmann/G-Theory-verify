#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(iv) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(iv): with a from 0 to 6 and Y among the ten components 3, 9, 27, 81, 5, 25, 7, 49, 11
and 13, no closing level N with v2(N) = a and Y a component of N lies in one of the 37 cells listed there; no cell with
a = 2 is among them.

The method. For each a and Y the program takes the binary representatives and candidates at a (work/fbin_reps_a<a>.txt
and work/fbin_cand_a<a>.txt, the latter written by appendix_a_5_the_full_binary_joint_kernel in mode C) and the
representatives and candidates at Y (work/single_reps_<Y>_chi<c>.txt and work/single_cand_<Y>_chi<c>.txt, written by
appendix_a_5_the_single_component_test_and_the_candidate_lists.py), runs the kernel in mode B for both characters and
both values of eps, in setting U (every character, the statement) and setting L (the restrictions of the least closing
level), and decides by the exact method of appendix_a_5_second_program_the_full_binary_joint_by_exact_linear_algebra.py
a seeded sample of 200 configurations of every run and every survivor up to 5,000. It prints one line per cell and
setting and the cells with no survivor. Controls: (2) every closing six-tuple of the closing levels is tested at its own
odd components with its own eps and character, 134,400 tests, and must pass; (3) every cell empty in the coarse binary
table (data/the_coarse_binary_condition_table.out.txt) must be empty here. The levels excluded in setting L are written
to work/excluded_by_full_binary_L.txt. Run it after appendix_a_5_the_single_component_test_and_the_candidate_lists.py:
    python3 -B appendix_a_5_the_full_binary_condition_table.py

The program prints CONTROLS HOLD or FAIL and the agreement of the methods and does not assert them. Runtime about 12
minutes with 5 processes.
"""
import os, random, re, subprocess, sys, zlib
from itertools import combinations_with_replacement
from multiprocessing import Pool
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
from appendix_a_5_second_program_the_full_binary_joint_by_exact_linear_algebra import full_bin_test, full_classes, rstar
from appendix_a_5_the_closing_words_and_the_pair_sieve_at_60_and_84 import load, kappa_of, squarefree_part, case_at
FK = os.path.join(HERE, "appendix_a_5_the_full_binary_joint_kernel"); W = lambda f: os.path.join(HERE, "work", f)
PE = {3: (3, 1), 5: (5, 1), 7: (7, 1), 11: (11, 1), 13: (13, 1), 9: (3, 2), 27: (3, 3), 81: (3, 4), 25: (5, 2), 49: (7, 2)}
def rd(fn): return [tuple(map(int, l.split())) for l in open(fn)]
def wr(fn, ts):
    with open(fn, "w") as fh:
        for t in ts: fh.write(" ".join(map(str, t)) + "\n")
nl = lambda fn: sum(1 for _ in open(fn))

def control2():
    jobs = []
    for N in (3, 6, 7, 9, 12, 14, 18, 20, 28, 36, 44, 52, 60, 68, 84):
        a, n = 0, N
        while n % 2 == 0: n //= 2; a += 1
        comps = [p ** e for p in (3, 5, 7, 11, 13, 17) for e in range(1, 5) if n % p ** e == 0 and n % p ** (e + 1)]
        for m in load(N):
            d = squarefree_part(kappa_of(N, m)); eps = 1 if d % 4 == 3 else 0
            for Y in comps:
                q = [p for p in (3, 5, 7, 11, 13, 17) if Y % p == 0][0]; f = round(__import__("math").log(Y, q))
                chi = int(d % q == 0)
                nb = int(f == 1 and chi == 0 and case_at(N, m, q) == 'a')
                m2 = tuple(x % (2 ** max(a, 1)) for x in m) if a >= 2 else (1,) * 6
                jobs.append((a, q, f, chi, nb, eps, m2, tuple(x % Y for x in m)))
    with open(W("fb_c2_in.txt"), "w") as fh:
        for j in jobs: fh.write("%d %d %d %d %d %d %s %s\n" % (j[0], j[1], j[2], j[3], j[4], j[5], " ".join(map(str, j[6])), " ".join(map(str, j[7]))))
    subprocess.run([FK, "X", W("fb_c2_in.txt"), W("fb_c2_out.txt")], check=True, capture_output=True)
    k1 = [int(x) for x in open(W("fb_c2_out.txt")).read().split()]
    dist = {}
    for j in jobs:
        if j not in dist: dist[j] = full_bin_test(*j)
    k2 = [dist[j] for j in jobs]
    ok = all(c == 0 for c in k1) and k1 == k2
    print("(2) closing words at their odd components, own eps and character: %d tests; rejected by method 1 %d, by method 2 %d; agree %s" % (len(jobs), sum(c != 0 for c in k1), sum(c != 0 for c in k2), k1 == k2), flush=True)
    return ok

def reps_binary(a):
    M = 2 ** a; cls = sorted(u for u in range(1, M, 2) if u < M - u)
    c = lambda v: min(v % M, (-v) % M)
    out = []
    for rest in combinations_with_replacement(cls, 5):
        ms = (1,) + rest
        if min(tuple(sorted(c(x * y) for y in ms)) for x in cls) == ms: out.append(ms)
    return out

def rejected_by_single_full(mu2, a):
    rs, R = full_classes(mu2, a); cnt = Counter(rs)
    return all(any(cnt[r] == 1 for r in range(R) if r != rstar(a, e)) for e in (0, 1))

def job(args):
    a, Y, setting = args; q, f = PE[Y]; out = []; tot = 0; agree = True
    for chi in (0, 1):
        if setting == "L" and q in (11, 13) and chi: continue
        nb = int(setting == "L" and f == 1 and chi == 0)
        yr, yc = W("single_reps_%d_chi%d.txt" % (Y, chi)), W("single_cand_%d_chi%d.txt" % (Y, chi))
        br, bc = W("fbin_reps_a%d.txt" % a), W("fbin_cand_a%d.txt" % a)
        c1 = nl(yr) * nl(bc); c0 = nl(br) * nl(yc) if os.path.exists(yc) else 10 ** 18
        orient, reps, cand = (0, br, yc) if c0 <= c1 else (1, yr, bc)
        tag = "%d_%d_%s_%d" % (a, Y, setting, chi); sf = W("fb_surv_%s.txt" % tag)
        r = subprocess.run([FK, "B", str(a), str(q), str(f), str(chi), str(nb), "2", reps, cand, str(orient), sf, "5000"], capture_output=True, text=True, check=True).stdout.split()
        d = dict(zip(r[0::2], r[1::2])); ns = int(d["survive"]); tot += ns
        RR, CC = rd(reps), rd(cand); rng = random.Random(zlib.crc32(tag.encode()))
        samp = [(RR[rng.randrange(len(RR))], CC[rng.randrange(len(CC))]) for _ in range(200)] if RR and CC else []
        sv = [(RR[int(l.split()[0])], tuple(map(int, l.split()[1:]))) for l in open(sf)]
        jobs = [((x, y) if orient == 0 else (y, x)) for x, y in samp + sv]
        xin, xout = W("fb_x_in_%s.txt" % tag), W("fb_x_out_%s.txt" % tag)
        with open(xin, "w") as fh:
            for b2, my in jobs: fh.write("%d %d %d %d %d 2 %s %s\n" % (a, q, f, chi, nb, " ".join(map(str, b2)), " ".join(map(str, my))))
        subprocess.run([FK, "X", xin, xout], check=True, capture_output=True)
        k1 = [int(x) for x in open(xout).read().split()]; os.remove(xin); os.remove(xout)
        k2 = [full_bin_test(a, q, f, chi, nb, 2, b2, my) for b2, my in jobs]
        ag = k1 == k2 and all(c == 0 for c in k1[len(samp):]); agree &= ag
        out.append("chi %d: %d of %s [R1 %s R2 %s R2p %s R4 %s] orient %d agree %s" % (chi, ns, d["tested"], d["R1"], d["R2"], d["R2p"], d["R4"], orient, ag))
    return (a, Y, setting, tot, agree, "; ".join(out))

def main():
    ok = control2()
    for a in range(0, 7):
        allr = [(1,) * 6] if a <= 1 else reps_binary(a)
        R = [t for t in allr if not rejected_by_single_full(t, a)]
        wr(W("fbin_reps_a%d.txt" % a), R)
        r = subprocess.run([FK, "C", str(a), W("fbin_cand_a%d.txt" % a)], capture_output=True, text=True, check=True).stdout.strip()
        npass = int(r.split()[-1])
        if (npass == 0) != (len(R) == 0): ok = False; print("  INCONSISTENT: representatives and tuples disagree on emptiness at a = %d" % a)
        print("a %d: binary representatives %d, passing the full single test %d; %s" % (a, len(allr), len(R), r), flush=True)
    jobs = [(a, Y, s) for a in range(0, 7) for Y in sorted(PE) for s in ("L", "U")]
    table = {}; allagree = True
    with Pool(5) as pool:
        for a, Y, s, tot, ag, txt in pool.imap(job, jobs):
            table[(a, Y, s)] = tot; allagree &= ag
            print("a %d Y %3d setting %s: TOTAL %7d | %s" % (a, Y, s, tot, txt), flush=True)
    coarse = {}
    for l in open(os.path.join(HERE, "data", "the_coarse_binary_condition_table.out.txt")):
        m = re.match(r"a (\d) Y\s+(\d+) setting (\S): TOTAL\s+(\d+)", l)
        if m: coarse[(int(m.group(1)), int(m.group(2)), m.group(3))] = int(m.group(4))
    c3 = all(table[k] == 0 for k, v in coarse.items() if v == 0)
    print("(3) every component empty in the coarse binary table is empty here: %s" % c3)
    for s in ("L", "U"):
        print("setting %s, components with no survivor: %s" % (s, " ".join("(a%d,%d)" % (a, Y) for (a, Y, ss), t in sorted(table.items()) if ss == s and t == 0)))
    lev = [int(l.split()[0]) for l in open(os.path.join(HERE, "data", "remaining_levels_by_cost.txt"))]
    ex = []
    for N in lev:
        n, a = N, 0
        while n % 2 == 0: n //= 2; a += 1
        comps = [p ** e for p in (3, 5, 7, 11, 13) for e in range(1, 8) if n % p ** e == 0 and n % p ** (e + 1)]
        if a <= 6 and any(table.get((a, Y, "L"), 1) == 0 for Y in comps): ex.append(N)
    with open(W("excluded_by_full_binary_L.txt"), "w") as fh:
        for N in ex: fh.write("%d\n" % N)
    print("setting L: of %d remaining levels, excluded by the full binary table: %d" % (len(lev), len(ex)))
    print("CONTROLS", "HOLD" if ok and c3 else "FAIL", "| ALL METHOD AGREEMENTS:", allagree)

if __name__ == "__main__":
    main()
