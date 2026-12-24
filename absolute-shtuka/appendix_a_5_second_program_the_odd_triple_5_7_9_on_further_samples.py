#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(vii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(vii), for the triple (5, 7, 9): the linear-algebra method agrees with the kernel on a
sample of 20,779 configurations, of which 18,779 come from appendix_a_5_the_odd_triple_5_7_9.py and 2,000 from this
program.

The method. The program draws 2,000 further seeded configurations at (5, 7, 9), a = 2, setting U, that pass the pairs,
from the full survivor lists written by appendix_a_5_the_odd_triple_5_7_9.py (work/t9s2_surv_7_5_U_* and
work/t9s2_surv_7_9_U_*), and compares, code by code, appendix_a_5_the_odd_triples_kernel (mode T) with the exact method of
appendix_a_5_three_odd_components_at_a_2.py. Run it after appendix_a_5_the_odd_triple_5_7_9.py:
    python3 -B appendix_a_5_second_program_the_odd_triple_5_7_9_on_further_samples.py

The program prints the number compared, whether the codes are equal and the codes, and does not assert them. Runtime
about 4 minutes.
"""
import os, sys, random, subprocess
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from appendix_a_5_three_odd_components_at_a_2 import exact, rd, W
OK3 = os.path.join(HERE, "appendix_a_5_the_odd_triples_kernel"); j = lambda t: " ".join(map(str, t)); TMP = W("t9s2_tmp")


def ex1(a): return exact(*a)


def kern(mode, lines, extra=()):
    fi, fo = os.path.join(TMP, "further_samples_in.txt"), os.path.join(TMP, "further_samples_out.txt")
    open(fi, "w").write("".join(lines)); subprocess.run([OK3, mode] + list(extra) + [fi, fo], check=True, capture_output=True)
    out = [int(x) for x in open(fo).read().split()]; os.remove(fi); os.remove(fo); return out


def main():
    rng = random.Random(20261223 + 1); reps = {c: rd(W("single_reps_7_chi%d.txt" % c)) for c in (0, 1)}; L = {}
    for lab in (5, 9):
        for c7 in (0, 1):
            for cy in (0, 1):
                for t in rd(W("t9s2_surv_7_%d_U_%d%d.txt" % (lab, c7, cy))): L.setdefault((lab, c7, cy, t[0]), []).append(t[1:])
    picked = []
    while len(picked) < 2000:
        c7, c5, c9 = rng.randrange(2), rng.randrange(2), rng.randrange(2); ri = rng.randrange(len(reps[c7]))
        Y, Z = L.get((5, c7, c5, ri)), L.get((9, c7, c9, ri))
        if not Y or not Z: continue
        y, z = rng.choice(Y), rng.choice(Z)
        if kern("Q", ["3 2 5 1 %d %d %s %s\n" % (c9, c5, j(z), j(y))])[0] == 0: picked.append((7, 1, 5, 1, 3, 2, c7, c5, c9, reps[c7][ri], y, z))
    cc = [kern("T", ["%s %s %s\n" % (j(a[9]), j(a[10]), j(a[11]))], tuple(map(str, a[:9])))[0] for a in picked]
    with Pool(3) as pool: py = pool.map(ex1, picked, chunksize=8)
    print("Proposition A.5.5(vii), further samples: %d seeded pair-passing triples at (5,7,9); codes equal %s; exact codes %s; C survivors %d, exact survivors %d"
          % (len(picked), cc == py, {k: py.count(k) for k in sorted(set(py))}, cc.count(0), py.count(0)))


if __name__ == "__main__":
    main()
