#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.6(i) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.6(i): no six-tuple of unit momenta closes at the 54 levels listed there; the controls give
the 1,440, 608 and 448 closing six-tuples with m1 = 1 at 36, 52 and 84.

The method. The program is appendix_a_5_every_word_at_the_54_levels.py applied to an explicit list of levels, read from
the first column of LISTFILE: the controls 36, 52 and 84, then each level of the list by
appendix_a_5_every_word_at_a_level_kernel, each survivor decided exactly by closes_exactly of
appendix_a_5_every_word_at_143_and_182.py. It appends one line per level to the output file. The recorded run took the
ten levels 300, 330, 312, 360, 390, 420, 324, 308, 462 and 315.
    python3 -B appendix_a_5_every_word_at_listed_levels.py THREADS LISTFILE OUTPUT

The program writes its lines and does not assert them. The runtime of the recorded run is not recorded.
"""
import os, subprocess, sys
from sympy import cyclotomic_poly, Poly, symbols
HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
sys.path.insert(0, HERE)
from appendix_a_5_every_word_at_143_and_182 import prime_and_root, closes_exactly
def main(threads, listfile, outpath):
    x = symbols('x')
    levels = [int(l.split()[0]) for l in open(listfile) if l.strip()]
    # The controls, then the levels of the list: the levels left after the sieves, cheapest first.
    plan = [(36, 1440), (52, 608), (84, 448)] + [(N, 0) for N in levels]
    with open(outpath, "a") as out:
        for N, want in plan:
            l, g = prime_and_root(4 * N)
            sf = os.path.join(HERE, "work", "every_word_survivors_at_each_level_%d.txt" % N)
            info = subprocess.run([os.path.join(HERE, "appendix_a_5_every_word_at_a_level_kernel"), str(N), str(threads), str(l),
                                   str(g), sf], capture_output=True, text=True, check=True).stdout.strip()
            surv = [tuple(map(int, line.split())) for line in open(sf)]
            phi = [int(c) for c in Poly(cyclotomic_poly(4 * N, x), x).all_coeffs()]
            closing, kap, words = 0, {}, []
            for m in surv:
                c, k = closes_exactly(N, m, phi)
                if c:
                    closing += 1; kap[k] = kap.get(k, 0) + 1
                    if len(words) < 5: words.append(m)
            os.remove(sf)
            flag = "as expected" if closing == want else "DIFFERS FROM EXPECTED %d" % want
            out.write("%s; closing %d %s; kappa %s; first words %s\n" % (info, closing, flag, dict(sorted(kap.items())), words))
            out.flush()
if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2], sys.argv[3])
