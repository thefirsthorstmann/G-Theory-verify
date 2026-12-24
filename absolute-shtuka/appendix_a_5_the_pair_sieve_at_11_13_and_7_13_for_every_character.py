#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(i) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(i): no closing level N has 7 and 13, or 11 and 13, each dividing N exactly once. The
80 orbit representatives modulo 13 against the 10^5 tuples (1, m2, ..., m6) modulo 11 and the 6^5 modulo 7 give
8,000,000 and 622,080 configurations for each of the four choices of characters, and every one is rejected by (R1) or
(R2).

The method. The program runs appendix_a_5_the_pair_sieve_kernel at (13, 11) and (13, 7) in all four character
combinations, with the value B required nowhere (needBA = needBB = 0), on the representatives work/reps_13.txt written
by appendix_a_5_the_pair_sieve.py, and prints the kernel's line for each run (tested, survive, and the counts of R1 and
R2) and a verdict line. Run it after appendix_a_5_the_pair_sieve.py:
    python3 -B appendix_a_5_the_pair_sieve_at_11_13_and_7_13_for_every_character.py

The program prints its verdict and does not assert it. Runtime about 20 seconds.
"""
import os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
K = os.path.join(HERE, "appendix_a_5_the_pair_sieve_kernel")
ok = True
for (pA, pB) in ((13, 11), (13, 7)):
    for chiA in (0, 1):
        for chiB in (0, 1):
            sf = os.path.join(HERE, "work", "survivors_nobneed_%d_%d_%d_%d.txt" % (pA, pB, chiA, chiB))
            r = subprocess.run([K, str(pA), str(pB), str(chiA), str(chiB), "0", "0",
                                os.path.join(HERE, "work", "reps_%d.txt" % pA), sf, "100"],
                               capture_output=True, text=True, check=True)
            print(r.stdout.strip(), flush=True)
            f = r.stdout.split(); v = dict(zip(f[0::2], f[1::2]))
            ok &= v["survive"] == "0"
print("Proposition A.5.5(i), every character at (13, 11) and (13, 7):", "NOTHING SURVIVES" if ok else "SOMETHING SURVIVES")
