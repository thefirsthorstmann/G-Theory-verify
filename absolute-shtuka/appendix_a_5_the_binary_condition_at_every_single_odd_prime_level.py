#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(iii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(iii): no closing level has the component 125. The 3,162,510 tuples (1, x2, ..., x6) of
units modulo 125, taken up to the order and the signs of x2, ..., x6, are tested at 125 and none passes for either
character.

The method. The program forms the 3,162,510 multisets of five classes {u, -u} of units modulo 125 with the class of 1
added (work/multisets_with_1_mod_125.txt), decides each by the single-component test at 125 in
appendix_a_5_the_component_pair_sieve_kernel (mode S, both characters), writes the codes to work/s125_codes_0.txt and
work/s125_codes_1.txt and the passing tuples to work/single_reps_125_chi<c>.txt, and prints the number passing for each
character. Besides, it runs the binary condition on the coarse classes of s.m modulo 2^(a-1) (a >= 3), joined to the odd
component, at every remaining level with a single odd prime, by appendix_a_5_the_binary_joint_kernel and, on samples and
survivors, the exact method of appendix_a_5_second_program_the_binary_joint_by_exact_linear_algebra.py, in setting U
(every character, no further requirement) and setting L (the restrictions of the least closing level), and prints the
levels excluded. Controls: (1) the coarse class sums of the closing six-tuples at 8; (2) with a = 2 the joint test
reproduces the single-component survivors recorded in
data/appendix_a_5_the_single_component_test_and_the_candidate_lists.out.txt; (3) the two methods agree on 200 seeded
configurations of every run and on every survivor. Control (1) prints False: the level 8
is a power of 2, which Section A.5 excludes throughout ("N is not a power of 2"), so neither Proposition A.5.1(B) nor
the coarse classes apply there. The last line therefore reads ALL CONTROLS FAIL on control (1) alone; control (2)
holds and the two methods agree (ALL METHOD AGREEMENTS: True). The test at 125 does not use the binary classes; the
binary condition of Proposition A.5.5(iv) uses the full classes of Proposition A.5.1(B)
(appendix_a_5_the_full_binary_condition_table.py), and the coarse table of class 3 of Table A.4, for every odd
component, is appendix_a_5_the_coarse_binary_condition_table.py, which reads the binary lists this program writes.
Run it after appendix_a_5_the_single_component_test_and_the_candidate_lists.py:
    python3 -B appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py

The program prints its counts and the agreement of the methods and does not assert them. Runtime about 24 minutes.
"""
import os, random, subprocess, sys, zlib
from itertools import combinations_with_replacement, product
from math import gcd
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
from appendix_a_5_second_program_the_binary_joint_by_exact_linear_algebra import bin_test, single_binary
from appendix_a_5_the_closing_words_and_the_pair_sieve_at_60_and_84 import load, kappa_of, SIGNS, K as KS
BK = os.path.join(HERE, "appendix_a_5_the_binary_joint_kernel"); CK = os.path.join(HERE, "appendix_a_5_the_component_pair_sieve_kernel")
W = lambda f: os.path.join(HERE, "work", f)
PE = {3: (3, 1), 5: (5, 1), 7: (7, 1), 11: (11, 1), 13: (13, 1), 9: (3, 2), 27: (3, 3), 81: (3, 4), 25: (5, 2), 49: (7, 2), 125: (5, 3)}
def rd(fn): return [tuple(map(int, l.split())) for l in open(fn)]
def wr(fn, ts):
    with open(fn, "w") as fh:
        for t in ts: fh.write(" ".join(map(str, t)) + "\n")
def m2(args): return bin_test(*args)

def control_at_8():
    ws = load(8); bad = 0
    for m in ws:
        sums = {}
        for s, k in zip(SIGNS, KS):
            E = (2 * sum(x * y for x, y in zip(s, m)) + 8 * k) % 32
            c, qq = E % 8, E // 8
            re, im = ((1, 0), (0, 1), (-1, 0), (0, -1))[qq]
            a0, b0 = sums.get(c, (0, 0)); sums[c] = (a0 + re, b0 + im)
        T = sums.get(0, (0, 0))
        off = any(v != (0, 0) for c, v in sums.items() if c != 0)
        if off or T[1] != 0 or T[0] ** 2 != kappa_of(8, m): bad += 1
    print("(1) closing words at 8: %d; the class sums vanish off class 0 and class 0 gives T with T^2 = kappa: %s" % (len(ws), bad == 0), flush=True)
    return bad == 0

def control_a2():
    import re as _re
    want = {}
    for line in open(os.path.join(HERE, "data", "appendix_a_5_the_single_component_test_and_the_candidate_lists.out.txt")):
        m = _re.match(r"X\s+(\d+) = .*?chi 0: reps surviving\s+(\d+).*?chi 1: reps surviving\s+(\d+)", line)
        if m: want[int(m.group(1))] = (int(m.group(2)), int(m.group(3)))
    wr(W("bin_a2_cand.txt"), [(1, 1, 1, 1, 1, 1)]); ok = True
    for Y, (q, f) in sorted(PE.items()):
        if Y not in want: continue
        for chi in (0, 1):
            r = subprocess.run([BK, "B", "2", str(q), str(f), str(chi), "0", W("reps_pe_%d.txt" % Y), W("bin_a2_cand.txt"), "1", W("bin_a2_surv.txt"), "0"],
                               capture_output=True, text=True, check=True).stdout.split()
            d = dict(zip(r[0::2], r[1::2]))
            if int(d["survive"]) != want[Y][chi]: ok = False; print("  MISMATCH", Y, chi, d["survive"], want[Y][chi])
    print("(2) with a = 2 the joint test reproduces the single-component survivors at %d components, both characters: %s" % (len(want), ok), flush=True)
    return ok

def reps_binary(a):
    M = 2 ** (a - 1); cls = sorted(u for u in range(1, M, 2) if u < M - u)
    c = lambda v: min(v % M, (-v) % M)
    out = []
    for rest in combinations_with_replacement(cls, 5):
        ms = (1,) + rest
        if min(tuple(sorted(c(x * y) for y in ms)) for x in cls) == ms: out.append(ms)
    return out

def reps_125():
    cls = sorted(u for u in range(1, 125) if u % 5 and u < 125 - u)
    fn = W("multisets_with_1_mod_125.txt")
    if not os.path.exists(fn): wr(fn, ((1,) + r for r in combinations_with_replacement(cls, 5)))
    for chi in (0, 1):
        out = W("single_reps_125_chi%d.txt" % chi)
        subprocess.run([CK, "S", "5", "3", str(chi), fn, W("s125_codes_%d.txt" % chi)], check=True, capture_output=True)
        codes = open(W("s125_codes_%d.txt" % chi)).read().split()
        with open(fn) as fi, open(out, "w") as fo:
            for line, cd in zip(fi, codes):
                if cd == "0": fo.write(line)
    n = [sum(1 for _ in open(W("single_reps_125_chi%d.txt" % chi))) for chi in (0, 1)]
    print("multisets containing 1 mod 125: %d; passing the single test: chi 0 %d, chi 1 %d" % (sum(1 for _ in open(fn)), n[0], n[1]), flush=True)

def main():
    ok = control_at_8() & control_a2()
    reps_125()
    lev = []
    for l in open(os.path.join(HERE, "data", "remaining_levels_by_cost.txt")):
        N = int(l.split()[0]); n, a = N, 0
        while n % 2 == 0: n //= 2; a += 1
        odd = [p for p in (3, 5, 7, 11, 13) if n % p == 0]
        if len(odd) == 1: lev.append((N, a, n))
    lev.sort()
    print("single-odd-prime levels: %d; with a >= 3: %d" % (len(lev), sum(1 for x in lev if x[1] >= 3)), flush=True)
    BR, BC = {}, {}
    for a in sorted({x[1] for x in lev if x[1] >= 3}):
        R = [t for t in reps_binary(a) if single_binary(t, a) == 0]; BR[a] = W("bin_reps_a%d.txt" % a); wr(BR[a], R)
        r = subprocess.run([BK, "C", str(a), W("bin_cand_a%d.txt" % a)], capture_output=True, text=True, check=True).stdout.strip()
        BC[a] = W("bin_cand_a%d.txt" % a)
        print("a %d: binary representatives passing the single test %d; %s" % (a, len(R), r), flush=True)
    nl = lambda fn: sum(1 for _ in open(fn))
    verdict = {"L": {}, "U": {}}; allagree = True
    with Pool(4) as pool:
        for N, a, Y in lev:
            if a < 3: continue
            q, f = PE[Y]
            for setting in ("L", "U"):
                tot = 0; line = "N %5d = 2^%d * %d^%d setting %s:" % (N, a, q, f, setting)
                for chi in (0, 1):
                    if setting == "L" and q in (11, 13) and chi: continue
                    nb = int(setting == "L" and f == 1 and chi == 0)
                    yr = W("single_reps_%d_chi%d.txt" % (Y, chi)); yc = W("single_cand_%d_chi%d.txt" % (Y, chi))
                    c1 = nl(yr) * nl(BC[a]); c0 = nl(BR[a]) * nl(yc) if os.path.exists(yc) else 10 ** 18
                    orient, reps, cand = (0, BR[a], yc) if c0 <= c1 else (1, yr, BC[a])
                    sf = W("bin_surv_%d_%s_%d.txt" % (N, setting, chi))
                    r = subprocess.run([BK, "B", str(a), str(q), str(f), str(chi), str(nb), reps, cand, str(orient), sf, "5000"],
                                       capture_output=True, text=True, check=True).stdout.split()
                    d = dict(zip(r[0::2], r[1::2])); ns = int(d["survive"]); tot += ns
                    RR, CC = rd(reps), rd(cand); rng = random.Random(zlib.crc32(("%d %s %d" % (N, setting, chi)).encode()))
                    samp = [(RR[rng.randrange(len(RR))], CC[rng.randrange(len(CC))]) for _ in range(200)] if RR and CC else []
                    sv = [(RR[int(l.split()[0])], tuple(map(int, l.split()[1:]))) for l in open(sf)]
                    jobs = [((x, y) if orient == 0 else (y, x)) for x, y in samp + sv]
                    xin, xout = W("bin_x_in.txt"), W("bin_x_out.txt")
                    with open(xin, "w") as fh:
                        for b2, my in jobs: fh.write("%d %d %d %d %d %s %s\n" % (a, q, f, chi, nb, " ".join(map(str, b2)), " ".join(map(str, my))))
                    subprocess.run([BK, "X", xin, xout], check=True, capture_output=True)
                    k1 = [int(x) for x in open(xout).read().split()]
                    k2 = pool.map(m2, [(a, q, f, chi, nb, b2, my) for b2, my in jobs], chunksize=20)
                    ag = k1 == k2 and all(c == 0 for c in k1[len(samp):]); allagree &= ag
                    line += " chi %d: %d of %s [R1 %s R2 %s R2p %s R4 %s] orient %d m2-agree %s;" % (chi, ns, d["tested"], d["R1"], d["R2"], d["R2p"], d["R4"], orient, ag)
                verdict[setting][N] = tot
                print(line + " TOTAL %d" % tot, flush=True)
    for s in ("L", "U"):
        ex = sorted(N for N, t in verdict[s].items() if t == 0); left = sorted(N for N, t in verdict[s].items() if t)
        print("setting %s: excluded %d of %d: %s" % (s, len(ex), len(verdict[s]), ex))
        print("setting %s: left %d: %s" % (s, len(left), left))
    print("ALL CONTROLS", "HOLD" if ok else "FAIL", "| ALL METHOD AGREEMENTS:", allagree)

if __name__ == "__main__":
    main()
