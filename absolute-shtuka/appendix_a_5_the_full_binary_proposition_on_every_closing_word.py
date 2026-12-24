#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.1(B), as the control in the proof of Proposition A.5.5(iv), of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.1(B) with t = 0: for a closing six-tuple at a level N with v2(N) = a, every binary class
other than the special class rho* has partial sum zero. The control verifies this on all 109,056 closing six-tuples at
the fifteen closing levels other than 4 and 8 (all with a <= 2); the largest modulus taken as zero is 3.8e-13.

The method. The closing six-tuples are read from data/closing_words/ through
appendix_a_5_the_closing_words_and_the_pair_sieve_at_60_and_84.py, which also gives kappa and its squarefree part d.
For each six-tuple, eps = 1 when d = 3 (mod 4) and 0 otherwise; the classes are rho(s) = kappa(s) for a <= 1 and
(s.m + 2^(a-1) kappa(s)) mod 2^a for a >= 2, with kappa(s) = k(s) mod 2, and rho* = eps 2^(A-1), A = max(a, 1). Each
class other than rho* must have partial sum zero: all its conjugates (t a unit modulo 4N), computed in numpy double
precision, have modulus below 1/2, since a nonzero algebraic integer has a conjugate of modulus at least 1. The program
prints, for each level, the six-tuples, the counts of eps, the number passing and the largest conjugate modulus among the
sums declared zero.
    python3 -B appendix_a_5_the_full_binary_proposition_on_every_closing_word.py

The program prints HOLDS or FAILS on its last line and does not assert it. Runtime about 80 seconds.
"""
import os, sys
import numpy as np
from math import gcd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from appendix_a_5_the_closing_words_and_the_pair_sieve_at_60_and_84 import load, kappa_of, squarefree_part, SIGNS, K as KS
S = np.array(SIGNS, dtype=np.int64); KK = np.array(KS, dtype=np.int64); kap = KK % 2
allok = True
for N in (3, 6, 7, 9, 12, 14, 18, 20, 28, 36, 44, 52, 60, 68, 84):
    a, n = 0, N
    while n % 2 == 0: n //= 2; a += 1
    A = max(a, 1); L = 4 * N
    ts = np.array([t for t in range(1, L) if gcd(t, L) == 1], dtype=np.int64)
    ws = load(N); good = 0; worst = 0.0; epsc = {0: 0, 1: 0}
    for m in ws:
        mm = np.array(m, dtype=np.int64)
        sm = S @ mm
        E = (2 * sm + N * KK) % L
        rho = kap.copy() if a <= 1 else (sm + (2 ** (a - 1)) * kap) % (2 ** a)
        d = squarefree_part(kappa_of(N, m)); eps = 1 if d % 4 == 3 else 0; epsc[eps] += 1
        rstar = eps * 2 ** (A - 1)
        Z = np.exp(2j * np.pi * np.outer(ts, E) / L)          # conjugates x 64
        ok = True
        for r in set(rho.tolist()):
            if r == rstar: continue
            v = np.abs(Z[:, rho == r].sum(axis=1)).max()
            worst = max(worst, v)
            if v >= 0.5: ok = False
        good += ok
    allok &= good == len(ws)
    print("N %3d (a %d): words %5d, eps 0/1: %5d/%5d; every class off rho* sums to zero: %5d of %5d; largest modulus declared zero %.1e" % (N, a, len(ws), epsc[0], epsc[1], good, len(ws), worst), flush=True)
print("Proposition A.5.1(B) on every closing six-tuple:", "HOLDS" if allok else "FAILS")
