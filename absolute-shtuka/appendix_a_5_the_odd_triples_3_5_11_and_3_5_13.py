#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(vii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(vii), for the triples (3, 5, 11) and (3, 5, 13): no closing level N with v2(N) = 2 has
these components (the levels 660 and 780). The component 5 is held at a representative and the tuples at 3 and at 11 or
13 that pass the pairs with it are joined: 12,011,670 and 3,749,880 configurations, of which 11,253,084 and 3,279,312
pass the third pair, and none passes; the linear-algebra method agrees on samples of 7,476 and 6,989 configurations.

The method. The roles are (X, Y, Z) = (5, Y, 3) with Y = 11 or 13. The lists come from
appendix_a_5_the_component_pair_sieve_kernel (mode P, no cap), and their totals at (5, 3) are checked against the pair
(3, 5) recorded in data/appendix_a_5_the_component_pair_sieve.out.txt; the join is made by appendix_a_5_the_odd_triples_kernel
(mode J, with the pair (3, Y) tested first); the exact method decides every survivor and every sampled triple (at least
5,000 per Y), and the codes are compared. Work files go to work/t9s3_tmp/. Run it after
appendix_a_5_the_component_pair_sieve.py:
    python3 -B appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.py

The program prints its counts, TOTAL U and the agreement of the methods and does not assert them. Runtime about 17
minutes.
"""
import os, re, sys, subprocess, time
from itertools import product
from multiprocessing import Pool
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from appendix_a_5_three_odd_components_at_a_2 import exact, rd, W
PK = os.path.join(HERE, "appendix_a_5_the_component_pair_sieve_kernel"); OK3 = os.path.join(HERE, "appendix_a_5_the_odd_triples_kernel")
j = lambda t: " ".join(map(str, t)); TMP = W("t9s3_tmp"); os.makedirs(TMP, exist_ok=True)
run = lambda a: subprocess.run(a, capture_output=True, text=True, check=True).stdout


def ex1(a): return exact(*a)


def lists_for(lab):
    L, tot = {}, []
    for c5, cy in product((0, 1), (0, 1)):
        fo = W("t9s3_surv_5_%d_U_%d%d.txt" % (lab, c5, cy))
        run([PK, "P", "5", "1", str(lab), "1", str(c5), str(cy), "0", "0", W("single_reps_5_chi%d.txt" % c5), W("single_cand_%d_chi%d.txt" % (lab, cy)), fo, "1000000000"])
        S = rd(fo); tot.append(len(S))
        for t in S: L.setdefault((c5, cy, t[0]), []).append(t[1:])
    return L, tot


def main():
    t0 = time.time(); reps = {c: rd(W("single_reps_5_chi%d.txt" % c)) for c in (0, 1)}
    S4 = open(os.path.join(HERE, "data", "appendix_a_5_the_component_pair_sieve.out.txt")).read()
    want = [int(x) for x in re.findall(r"chi\([01],[01]\) (\d+) of", [l for l in S4.splitlines() if re.match(r"pair \(\s*3,\s*5\) setting U", l)][0])]
    Z3, t3 = lists_for(3)
    print("control: (5,3) totals %s against the pair (3,5) of Proposition A.5.5(ii) %s: %s" % (t3, want, t3 == want), flush=True)
    verdict = []
    for Y in (11, 13):
        LY, tY = lists_for(Y); jobs = []
        for c5, cy, c3 in product((0, 1), (0, 1), (0, 1)):
            for ri, r in enumerate(reps[c5]):
                A, B = LY.get((c5, cy, ri), []), Z3.get((c5, c3, ri), [])
                if A and B: jobs.append((c5, cy, c3, ri, r, A, B))
        est = sum(len(J[5]) * len(J[6]) for J in jobs); stride = max(1, est // 8000)

        def job(J):
            c5, cy, c3, ri, r, A, B = J; tag = "%d_%d%d%d_%d" % (Y, c5, cy, c3, ri)
            fr, fy, fz, fs, fa = [os.path.join(TMP, "%s_%s.txt" % (n, tag)) for n in ("r", "y", "z", "s", "a")]
            open(fr, "w").write(j(r) + "\n"); open(fy, "w").write("".join(j(t) + "\n" for t in A)); open(fz, "w").write("".join(j(t) + "\n" for t in B))
            o = run([OK3, "J", "5", "1", str(Y), "1", "3", "1", str(c5), str(cy), str(c3), fr, fy, fz, str(stride), fs, fa])
            d = dict(zip(o.split()[1::2], map(int, o.split()[2::2])))
            sv = [tuple(map(int, l.split())) for l in open(fs)]; sa = [tuple(map(int, l.split())) for l in open(fa)]
            for f in (fr, fy, fz, fs, fa): os.remove(f)
            return J[:5], d, sv, sa
        with ThreadPoolExecutor(3) as tp: res = list(tp.map(job, jobs))
        surv = []; samp = []; tot = {}
        for (c5, cy, c3, ri, r), d, sv, sa in res:
            t = tot.setdefault((c5, cy, c3), [0, 0, 0, 0, 0, 0])
            for i, key in enumerate(("total", "pairpass", "codes1", "codes2", "codes5", "survive")): t[i] += d[key]
            surv += [(5, 1, Y, 1, 3, 1, c5, cy, c3, r, s[:6], s[6:]) for s in sv]; samp += [((5, 1, Y, 1, 3, 1, c5, cy, c3, r, s[1:7], s[7:]), s[0]) for s in sa]
        for k in sorted(tot):
            print("Y %d chi(5:%d, %d:%d, 3:%d): pairs %d, passing the pair %d, codes 1 %d, 2 %d, 5 %d, survive %d" % ((Y, k[0], Y, k[1], k[2]) + tuple(tot[k])), flush=True)
        with Pool(3) as pool: py = pool.map(ex1, surv + [a for a, c in samp], chunksize=16)
        ns = len(surv); okS = all(c == 0 for c in py[:ns]); okA = all(c == s[1] for c, s in zip(py[ns:], samp))
        U = sum(t[5] for t in tot.values())
        print("triple (3,5,%d) at a = 2: TOTAL U %d; exact on %d survivors all 0 %s, on %d samples codes equal %s; (5,%d) totals %s" % (Y, U, ns, okS, len(samp), okA, Y, tY), flush=True)
        verdict.append((Y, U, okS and okA, len(samp)))
    print("Proposition A.5.5(vii), (3,5,11) and (3,5,13): control %s | %s | %.0f s" % (t3 == want, "; ".join("(3,5,%d) TOTAL U %d agree %s samples %d" % v for v in verdict), time.time() - t0))


if __name__ == "__main__":
    main()
