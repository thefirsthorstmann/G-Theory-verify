#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(v) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(v): no closing level N has v2(N) = a and both components of one of the twelve pairs at a
listed there; the configurations of the binary class of Proposition A.5.1(B) with two odd components are rejected. As a
control, the 25,344 closing six-tuples at 60 and 84 pass, with their own eps and characters.

The method. The program runs the levels left after Proposition A.5.5(ii) that are not decided otherwise (1155, 2310,
385, 770, 924, 1260, 1540, 4620, 616, 1320, 1560, 1848, 2520, 3080 and 9240) and, at each, every pair of odd components
at the level's exponent a of 2, with the representatives at the side of least cost, by
appendix_a_5_the_triple_join_kernel (mode T). It reads the binary lists work/fbin_reps_a<a>.txt and work/fbin_cand_a<a>.txt
(appendix_a_5_the_full_binary_condition_table.py) and the lists at the odd components (work/single_reps_<X>_chi<c>.txt,
work/single_cand_<Y>_chi<c>.txt, appendix_a_5_the_single_component_test_and_the_candidate_lists.py). The exact method of
appendix_a_5_second_program_the_triple_join_by_exact_linear_algebra.py decides 200 seeded configurations of every run and
every survivor up to 5,000. Controls: (1) every closing six-tuple at 60 = 4.3.5 and 84 = 4.3.7 passes the triple test
with its own eps and characters, by both methods; (2) the triple test collapsed to one class (a = -1) reproduces the
counts of Proposition A.5.5(ii) at (3, 5), (3, 7), (5, 7) and (7, 11), read from
data/appendix_a_5_the_component_pair_sieve.out.txt. It prints one line per pair and level, CONTROLS HOLD or FAIL, the
agreement of the methods, and the levels excluded in setting L (the restrictions of the least closing level, trivial
character at 11 and 13), which it writes to work/excluded_by_triple_join_L.txt. Setting U, every character, is the
statement. Run it after appendix_a_5_the_full_binary_condition_table.py:
    python3 -B appendix_a_5_the_triple_join.py

The program prints its counts and does not assert them. Runtime about 14 minutes with 6 processes.
"""
import os, random, re, subprocess, sys, zlib
from itertools import product
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
from appendix_a_5_second_program_the_triple_join_by_exact_linear_algebra import triple_test, triple_test1, decision
from appendix_a_5_the_closing_words_and_the_pair_sieve_at_60_and_84 import load, kappa_of, squarefree_part
TK = os.path.join(HERE, "appendix_a_5_the_triple_join_kernel"); W = lambda f: os.path.join(HERE, "work", f)
PE = {3: (3, 1), 5: (5, 1), 7: (7, 1), 11: (11, 1), 13: (13, 1), 9: (3, 2), 25: (5, 2), 27: (3, 3), 49: (7, 2), 81: (3, 4)}
LEVELS = [1155, 2310, 385, 770, 924, 1260, 1540, 4620, 616, 1320, 1560, 1848, 2520, 3080, 9240]
def rd(fn): return [tuple(map(int, l.split())) for l in open(fn)]
def nl(fn): return sum(1 for _ in open(fn))
def split(N):
    a, n = 0, N
    while n % 2 == 0: n //= 2; a += 1
    return a, sorted(p ** e for p in (3, 5, 7, 11, 13) for e in range(1, 6) if n % p ** e == 0 and n % p ** (e + 1))
def orient(A, B):
    best = None
    for X, Y in ((A, B), (B, A)):
        fy = W("single_cand_%d_chi0.txt" % Y)
        if not os.path.exists(fy): continue
        cost = nl(W("single_reps_%d_chi0.txt" % X)) * nl(fy)
        if best is None or cost < best[2]: best = (X, Y, cost)
    return best
def binlist(a): return rd(W("fbin_cand_a%d.txt" % a)) if a >= 2 else [(1,) * 6]
def kernelT(a, X, Y, cX, cY, tag):
    (p, e), (q, f) = PE[X], PE[Y]; sf = W("tj_surv_%s.txt" % tag)
    r = subprocess.run([TK, "T", str(a), str(p), str(e), str(q), str(f), str(cX), str(cY), W("single_reps_%d_chi%d.txt" % (X, cX)),
                        W("single_cand_%d_chi%d.txt" % (Y, cY)), W("fbin_cand_a%d.txt" % a) if a >= 2 else "-", "0", "1000000000", sf, "5000"],
                       capture_output=True, text=True, check=True).stdout.split()
    return dict(zip(r[0::2], r[1::2])), sf
def m2code(args): return triple_test(*args)
def m2dec(args): return decision(*args)

def control1(pool):
    jobs, own = [], []
    for N, q in ((60, 5), (84, 7)):
        for m in load(N):
            d = squarefree_part(kappa_of(N, m)); eps = 1 if d % 4 == 3 else 0
            jobs.append((2, 3, 1, q, 1, int(d % 3 == 0), int(d % q == 0), eps, tuple(x % 4 for x in m), tuple(x % 3 for x in m), tuple(x % q for x in m)))
    uniq = sorted(set(jobs))
    with open(W("tj_c1_in.txt"), "w") as fh:
        for j in uniq: fh.write("%d %d %d %d %d %d %d %d %s %s %s\n" % (j[:8] + tuple(" ".join(map(str, t)) for t in j[8:])))
    subprocess.run([TK, "X", W("tj_c1_in.txt"), W("tj_c1_out.txt")], check=True, capture_output=True)
    k1 = [int(x) for x in open(W("tj_c1_out.txt")).read().split()]
    k2 = pool.map(m2code, uniq, chunksize=20)
    dec = pool.map(m2dec, [(j[0], j[1], j[2], j[3], j[4], j[5], j[6], j[8], j[9], j[10]) for j in uniq], chunksize=20)
    ok = all(c == 0 for c in k1) and k1 == k2 and all(r and jt for r, jt in dec)
    print("(1) closing words at 60 and 84: %d words, %d distinct inputs; rejected by method 1 %d, by method 2 %d; agree %s; method 2 decision keeps all (the decision and the joint decision): %s"
          % (len(jobs), len(uniq), sum(c != 0 for c in k1), sum(c != 0 for c in k2), k1 == k2, all(r and jt for r, jt in dec)), flush=True)
    return ok

def control2():
    s4 = {}
    for l in open(os.path.join(HERE, "data", "appendix_a_5_the_component_pair_sieve.out.txt")):
        m = re.match(r"pair \(\s*(\d+),\s*(\d+)\) setting U", l)
        if m: s4[(int(m.group(1)), int(m.group(2)))] = {(int(a), int(b)): (int(c), int(d)) for a, b, c, d in re.findall(r"chi\((\d),(\d)\) (\d+) of (\d+)", l)}
    ok = True
    for A, B in ((3, 5), (3, 7), (5, 7), (7, 11)):
        X, Y, _ = orient(A, B); txt = []
        for cX, cY in product((0, 1), (0, 1)):
            d, sf = kernelT(-1, X, Y, cX, cY, "c2_%d_%d_%d%d" % (X, Y, cX, cY)); os.remove(sf)
            mine, theirs = (int(d["survive"]), int(d["total"])), s4[(A, B)][(cX, cY)]
            ok &= mine == theirs; txt.append("chi(%d,%d) %d of %d against Proposition A.5.5(ii) %d of %d" % (cX, cY, mine[0], mine[1], theirs[0], theirs[1]))
        print("(2) collapsed triple at (%d,%d), X %d: %s" % (A, B, X, "; ".join(txt)), flush=True)
    print("(2) reproduces the counts of Proposition A.5.5(ii): %s" % ok, flush=True)
    return ok

def run_pair(pool, a, A, B):
    X, Y, _ = orient(A, B); (p, e), (q, f) = PE[X], PE[Y]; tot = {"U": 0, "L": 0}; jt = {"U": 0, "L": 0}; agree = True; parts = []
    BL = binlist(a)
    for cX, cY in product((0, 1), (0, 1)):
        tag = "%d_%d_%d_%d%d" % (a, X, Y, cX, cY); d, sf = kernelT(a, X, Y, cX, cY, tag)
        ns, nj = int(d["survive"]), int(d["joint"]); inL = not ((p in (11, 13) and cX) or (q in (11, 13) and cY))
        tot["U"] += ns; jt["U"] += nj
        if inL: tot["L"] += ns; jt["L"] += nj
        R, C = rd(W("single_reps_%d_chi%d.txt" % (X, cX))), rd(W("single_cand_%d_chi%d.txt" % (Y, cY)))
        rng = random.Random(zlib.crc32(tag.encode()))
        samp = [(BL[rng.randrange(len(BL))], R[rng.randrange(len(R))], C[rng.randrange(len(C))]) for _ in range(200)] if R and C else []
        sv = [(BL[int(l.split()[0])], R[int(l.split()[1])], tuple(map(int, l.split()[2:]))) for l in open(sf)]
        xin, xout = W("tj_x_in_%s.txt" % tag), W("tj_x_out_%s.txt" % tag)
        with open(xin, "w") as fh:
            for b2, mx, my in samp: fh.write("%d %d %d %d %d %d %d 2 %s %s %s\n" % (a, p, e, q, f, cX, cY, " ".join(map(str, b2)), " ".join(map(str, mx)), " ".join(map(str, my))))
        subprocess.run([TK, "X", xin, xout], check=True, capture_output=True)
        k1 = [int(x) for x in open(xout).read().split()]; os.remove(xin); os.remove(xout)
        k2 = pool.map(m2code, [(a, p, e, q, f, cX, cY, 2, b2, mx, my) for b2, mx, my in samp], chunksize=10)
        dec = pool.map(m2dec, [(a, p, e, q, f, cX, cY, b2, mx, my) for b2, mx, my in sv], chunksize=10)
        full = ns <= 5000
        ag = k1 == k2 and all(r for r, _ in dec) and (not full or sum(j for _, j in dec) == nj); agree &= ag
        parts.append("chi(%d,%d) %d of %s [pfX %s pfY %s tested %s R1 %s R2 %s R2p %s] joint %d m2-agree %s"
                     % (cX, cY, ns, d["total"], d["prefilterX"], d["prefilterY"], d["tested"], d["R1"], d["R2"], d["R2p"], nj, ag))
    print("a %d pair (%2d,%2d) X %2d Y %2d: %s | TOTAL U %d L %d | joint U %d L %d" % (a, A, B, X, Y, "; ".join(parts), tot["U"], tot["L"], jt["U"], jt["L"]), flush=True)
    return tot, jt, agree

def main():
    with Pool(6) as pool:
        ok1 = control1(pool); ok2 = control2()
        need = {}
        for N in LEVELS:
            a, comps = split(N); ac = min(a, 0) if a <= 1 else a
            for i in range(len(comps)):
                for j in range(i + 1, len(comps)): need.setdefault((ac, comps[i], comps[j]), []).append(N)
        res = {}; allag = True
        for key in sorted(need, key=lambda k: (k[0] if k[0] >= 2 else 0, orient(k[1], k[2])[2])):
            tot, jt, ag = run_pair(pool, *key); res[key] = (tot, jt); allag &= ag
    print("CONTROLS", "HOLD" if ok1 and ok2 else "FAIL", "| ALL METHOD AGREEMENTS:", allag)
    exl = []
    for N in LEVELS:
        a, comps = split(N); ac = min(a, 0) if a <= 1 else a; row = []
        for s in ("U", "L"):
            empty = [(A, B) for (k, A, B), (tot, jt) in res.items() if k == ac and A in comps and B in comps and tot[s] == 0]
            emptyj = [(A, B) for (k, A, B), (tot, jt) in res.items() if k == ac and A in comps and B in comps and jt[s] == 0]
            row.append("%s: %s (joint: %s)" % (s, ("EXCLUDED by %s" % empty) if empty else "left", ("excluded by %s" % emptyj) if emptyj else "left"))
            if s == "L" and empty: exl.append(N)
        print("level %5d (a %d, %s): %s" % (N, a, ".".join(map(str, comps)), " | ".join(row)))
    with open(W("excluded_by_triple_join_L.txt"), "w") as fh:
        for N in exl: fh.write("%d\n" % N)
    print("setting L: excluded by the triple join (the decision): %d of %d: %s" % (len(exl), len(LEVELS), exl))

if __name__ == "__main__":
    main()
