#!/usr/bin/env python3
"""Checks Proposition A.2.1 and Table A.1 at the levels 36, 44, 52, 60, 63, 68 and 84 of C. Horstmann, "The Absolute
Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. For 3 <= N <= 120 a six-tuple of unit momenta closes exactly when N is one of the seventeen levels of
Theorem 7.9, with the counts and the values of kappa of Table A.1 (Proposition A.2.1). This program, a second program
that shares no code with the first, decides every six-tuple with m_1 = 1 at 36, 44, 52, 60, 63, 68 and 84.

The method. Each value T is held by its integer coordinates on the power basis of Z[zeta_L], L = lcm(4, 2N), and decided
by Proposition A.1.3(i) (helper module appendix_a_2_second_program_library_the_exact_decision_by_galois_coordinates.py).
At each level the closing count with m_1 = 1 (1,440, 192, 608, 912, 0, 192 and 448), and the counts with an irrational
trace and with complement halves and the distribution of kappa, each times phi(N), are compared with the result files of
the first program (data/appendix_a_2_first_program_results/level_NNN.json).

Integer arithmetic throughout. Usage: python3 appendix_a_2_second_program_the_closing_levels_above_30_and_level_63.py.
It prints PASS or FAIL for each level and a last line ALL True when every level passes; the exit status is 0 in either
case. Runtime about 8.5 minutes, 5 of them at level 63.
"""
import json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import appendix_a_2_second_program_library_the_exact_decision_by_galois_coordinates as X

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "appendix_a_2_first_program_results")
res = []
def say(ok, text):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + text, flush=True)
def tally(N, total, chunk=1 << 15):
    nclose = nirr = nch = 0; hist = {}
    for a in range(0, total, chunk):
        w = X.words_with_first(N, 1, a, min(total, a + chunk))
        cl, ra = X.decide(N, w)
        if cl.any():
            wc = w[cl]; kap, whole = X.kappa_exact(N, wc); assert whole.all()
            for k in kap: hist[int(k)] = hist.get(int(k), 0) + 1
            nclose += int(cl.sum()); nirr += int((cl & ~ra).sum()); nch += int(X.complement_halves(N, wc).sum())
    return nclose, nirr, nch, hist
t0 = time.time()
for N in (36, 44, 52, 60, 63, 68, 84):
    d = json.load(open(os.path.join(RES, "level_%03d.json" % N))); f = len(X.units(N)); a = time.time()
    c, i, h, k = tally(N, f ** 5)
    got = (f * c, f * i, f * h, {kk: f * v for kk, v in k.items()})
    exp = (d["closing"], d["closing with an irrational trace"], d["with complement halves"], {int(kk): v for kk, v in d["kappa"].items()})
    say(got == exp, "level %2d: %d words with m_1 = 1, closing %d; times phi = %d: %s | file %s | %.1f s" % (N, f ** 5, c, f, got[:3], exp[:3], time.time() - a))
print("ALL", all(res), sum(res), "of", len(res), "| %.1f s" % (time.time() - t0))
