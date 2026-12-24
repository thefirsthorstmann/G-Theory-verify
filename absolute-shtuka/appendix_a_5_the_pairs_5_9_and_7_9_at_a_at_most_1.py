#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(v) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(v), at a <= 1: no closing level N with v2(N) <= 1 has both components 5 and 9, or both
components 7 and 9; in particular 630 = 2.9.5.7 is excluded.

The method. The program runs the pairs (5, 9) and (7, 9) at a = 0 and a = 1 in setting U (every character) by the
function run_pair of appendix_a_5_the_triple_join.py: the survivors of appendix_a_5_the_triple_join_kernel per character,
the exact method of appendix_a_5_second_program_the_triple_join_by_exact_linear_algebra.py on 200 seeded configurations
per character, and every survivor decided by the exact method. It prints, for each pair, TOTAL U and the agreement of the
two methods. Run it after appendix_a_5_the_single_component_test_and_the_candidate_lists.py:
    python3 -B appendix_a_5_the_pairs_5_9_and_7_9_at_a_at_most_1.py

The program prints its counts and does not assert them: the statement requires TOTAL U 0. Runtime about 5 seconds.
"""
import os, sys
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import appendix_a_5_the_triple_join as T


def main():
    with Pool(4) as pool:
        res = {}
        for A, B in ((5, 9), (7, 9)):
            tot, jt, ag = T.run_pair(pool, 0, A, B)
            res[(A, B)] = (tot["U"], ag)
    print("PAIRS AT a <= 1: " + "; ".join("(%d,%d) TOTAL U %d method agreement %s" % (A, B, u, ag) for (A, B), (u, ag) in res.items()))


if __name__ == "__main__":
    main()
