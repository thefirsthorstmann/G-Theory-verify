#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(iii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(iii): no closing level has the component 125; no six-tuple of units modulo 125 passes
the single-component test at 125 for the trivial or for the Legendre character. The 24 tuples that satisfy the
condition of the blocks c != 0 (condition Q) fail at the block 0.

The method. The program is written from the statement and shares no code with
appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py. The cells are x = s.mu mod 125 with their counts
over the 64 sign vectors, the block c = x mod 25 and the coordinate k = x div 25. In a block c != 0 the five sub-class
sums are equal, so an empty sub-class and a singleton in one block fail; in the block 0 the value is al + de h(k) with
de != 0, h trivial or the Legendre symbol modulo 5, and the test fails when de or the value of a singleton is forced to
0. The test is invariant under permutation and sign change of entries and under scaling by a unit, so every tuple is
equivalent to one whose multiset of classes up to sign contains the class of 1: C(54, 5) = 3,162,510 multisets. Method
A tests all of them in numpy; method B decides, by the exact fraction reference
appendix_a_5_second_program_the_single_test_at_125_exact_reference.py, a seeded sample and every multiset that passes
condition Q; a direct check tests 2,000 seeded full tuples for both characters.
    python3 -B appendix_a_5_second_program_the_single_test_at_125.py

The program prints its counts and a verdict line and does not assert them. Runtime about 25 seconds.
"""
import os, sys, time, random
from itertools import combinations_with_replacement, product
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import appendix_a_5_second_program_the_single_test_at_125_exact_reference as jtest

t0 = time.time()
MOD = 125
classes = [r for r in range(1, 63) if r % 5]          # units mod 125 up to sign
assert len(classes) == 50
SIGNS = np.array(list(product((1, -1), repeat=6)), dtype=np.int64)   # 64 x 6

combos = np.array(list(combinations_with_replacement(range(50), 5)), dtype=np.int16)
cls = np.array(classes, dtype=np.int64)
print(f"multisets containing the class of 1: {len(combos)}  ({time.time() - t0:.1f} s)")
assert len(combos) == 3162510

passT = passL = passQ = 0
first_pass = []
CH = 100000
sq = [1, 4]; nsq = [2, 3]
for st in range(0, len(combos), CH):
    c = combos[st:st + CH]
    mu = np.concatenate([np.ones((len(c), 1), dtype=np.int64), cls[c]], axis=1)   # B x 6
    vals = (mu @ SIGNS.T) % MOD                                                     # B x 64
    B = len(c)
    flat = (vals + (np.arange(B)[:, None] * MOD)).ravel()
    n = np.bincount(flat, minlength=B * MOD).reshape(B, MOD)
    sub = n.reshape(B, 5, 25)          # sub[b, k, c] = n(c + 25 k)
    blk = sub[:, :, 1:]                # blocks c = 1..24
    blockfail = ((blk == 0).any(axis=1) & (blk == 1).any(axis=1)).any(axis=1)
    b0 = sub[:, :, 0]                  # n(25 k), k = 0..4
    E0 = b0[:, 0] == 0
    Enz = (b0[:, 1:] == 0).any(axis=1)
    Snz = (b0[:, 1:] == 1).any(axis=1)
    failT = (E0 & Enz) | (Enz & Snz)
    ES = (b0[:, sq] == 0).any(axis=1)
    EN = (b0[:, nsq] == 0).any(axis=1)
    SS = (b0[:, sq] == 1).any(axis=1)
    SN = (b0[:, nsq] == 1).any(axis=1)
    active = E0.astype(int) + ES.astype(int) + EN.astype(int)
    failL = (active >= 2) | (ES & SS) | (EN & SN)
    okQ = ~blockfail
    passQ += int(okQ.sum())
    pT = okQ & ~failT
    pL = okQ & ~failL
    passT += int(pT.sum())
    passL += int(pL.sum())
    for idx in np.nonzero(okQ)[0]:
        first_pass.append(tuple(int(v) for v in mu[idx]))
print(f"Proposition A.5.5(iii), method A: multisets passing the blocks c != 0 (condition Q): {passQ}; passing the whole test with the "
      f"trivial character: {passT}; with the Legendre character: {passL}  ({time.time() - t0:.1f} s)")

# method B: exact reference on the Q-passing multisets (all of them) and on a seeded sample of the rest
rng = random.Random(125)
bad = 0
nQ = 0
for mu in first_pass:
    for ch in 'TL':
        ok, why = jtest.run_test([('O', 5, 3)], [mu], [ch])
        if ok:
            bad += 1
    nQ += 1
sample = [tuple([1] + [classes[i] for i in combos[j]]) for j in rng.sample(range(len(combos)), 3000)]
agree = 0
for mu in sample:
    for ch in 'TL':
        ok, why = jtest.run_test([('O', 5, 3)], [mu], [ch])
        agree += (not ok)
print(f"Proposition A.5.5(iii), method B (exact Fractions): of the {nQ} Q-passing multisets, {bad} pass a character; "
      f"seeded sample of 3,000 multisets x 2 characters: {agree} of 6,000 fail, as method A says")

# direct check on seeded full tuples (no symmetry reduction): units mod 125, any signs, any order, any first entry
units = [u for u in range(125) if u % 5]
fails = 0
for _ in range(2000):
    mu = tuple(rng.choice(units) for _ in range(6))
    for ch in 'TL':
        ok, why = jtest.run_test([('O', 5, 3)], [mu], [ch])
        fails += (not ok)
print(f"Proposition A.5.5(iii), direct check: 2,000 seeded tuples of units mod 125 x 2 characters, failing: {fails} of 4,000")
print(f"Proposition A.5.5(iii), verdict: {'no tuple passes at 125' if passT == 0 and passL == 0 and bad == 0 else 'SOME TUPLE PASSES'}"
      f"  ({time.time() - t0:.1f} s)")
