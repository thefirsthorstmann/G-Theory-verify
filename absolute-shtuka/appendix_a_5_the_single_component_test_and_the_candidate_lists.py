#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks the single-component test of Definition A.5.3 at the odd components 3, 5, 7, 9, 11, 13, 25, 27, 49 and 81, and writes the lists used in the proof of Proposition A.5.5(ii) to (vii), of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. At one odd component X = p^e the single-component test of Definition A.5.3 decides whether a six-tuple of
units modulo X can occur in a closing six-tuple; it is invariant under the order of the entries, their signs and scaling
by a unit.

The method. For each component X the program computes the orbit representatives of six-tuples of units modulo X under
signs, order and scaling (work/reps_pe_<X>.txt), decides each by the kernel appendix_a_5_the_component_pair_sieve_kernel
(mode S) and by the exact method of appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra.py for
both characters, and writes the passing representatives (work/single_reps_<X>_chi<c>.txt). It then writes every tuple
(1, x2, ..., x6) of units modulo X that passes the test (work/single_cand_<X>_chi<c>.txt, by the kernel, with the exact
method on a seeded sample of 3,000). The lists are read by the programs of Proposition A.5.5(ii) to (vii); together they
take about 120 MB.
    python3 -B appendix_a_5_the_single_component_test_and_the_candidate_lists.py

The program prints the counts per component and the agreement of the two methods and does not assert them. Runtime
about 3 minutes.
"""
import os, random, subprocess, sys
from itertools import combinations_with_replacement, product
from math import gcd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
from appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra import single_test
K = os.path.join(HERE, "appendix_a_5_the_component_pair_sieve_kernel")
COMP = {3: (3, 1), 5: (5, 1), 7: (7, 1), 11: (11, 1), 13: (13, 1), 9: (3, 2), 27: (3, 3), 81: (3, 4), 25: (5, 2), 49: (7, 2)}
def reps(X):
    cls = sorted(u for u in range(1, X) if gcd(u, X) == 1 and u < X - u)
    c = lambda v: min(v % X, (-v) % X)
    out = []
    for rest in combinations_with_replacement(cls, 5):
        ms = (1,) + rest
        if min(tuple(sorted(c(a * x) for x in ms)) for a in cls) == ms: out.append(ms)
    return out
def mode_s(p, e, chi, tuples, tag):
    fi, fo = os.path.join(HERE, "work", "s_in_%s.txt" % tag), os.path.join(HERE, "work", "s_out_%s.txt" % tag)
    with open(fi, "w") as fh:
        for t in tuples: fh.write(" ".join(map(str, t)) + "\n")
    subprocess.run([K, "S", str(p), str(e), str(chi), fi, fo], check=True, capture_output=True)
    codes = [int(x) for x in open(fo).read().split()]
    os.remove(fi); os.remove(fo); return codes
rng = random.Random(20261222); allagree = True
for X, (p, e) in sorted(COMP.items()):
    R = reps(X)
    with open(os.path.join(HERE, "work", "reps_pe_%d.txt" % X), "w") as fh:
        for t in R: fh.write(" ".join(map(str, t)) + "\n")
    line = "X %3d = %d^%d: representatives %6d" % (X, p, e, len(R))
    for chi in (0, 1):
        c1 = mode_s(p, e, chi, R, "r%d_%d" % (X, chi))
        c2 = [single_test(p, e, chi, t) for t in R]
        allagree &= c1 == c2
        surv = [t for t, c in zip(R, c1) if c == 0]
        with open(os.path.join(HERE, "work", "single_reps_%d_chi%d.txt" % (X, chi)), "w") as fh:
            for t in surv: fh.write(" ".join(map(str, t)) + "\n")
        line += " | chi %d: reps surviving %6d (methods agree on all: %s)" % (chi, len(surv), c1 == c2)
    units = [u for u in range(1, X) if gcd(u, X) == 1]
    if len(units) ** 5 <= 4_000_000:
        C = [(1,) + t for t in product(units, repeat=5)]
        for chi in (0, 1):
            c1 = mode_s(p, e, chi, C, "c%d_%d" % (X, chi))
            surv = [t for t, c in zip(C, c1) if c == 0]
            with open(os.path.join(HERE, "work", "single_cand_%d_chi%d.txt" % (X, chi)), "w") as fh:
                for t in surv: fh.write(" ".join(map(str, t)) + "\n")
            idx = [rng.randrange(len(C)) for _ in range(3000)]
            ag = all(single_test(p, e, chi, C[i]) == c1[i] for i in idx); allagree &= ag
            line += " | cand chi %d: %d of %d (sample agrees: %s)" % (chi, len(surv), len(C), ag)
    print(line, flush=True)
print("ALL SINGLE-TEST AGREEMENTS:", allagree)
