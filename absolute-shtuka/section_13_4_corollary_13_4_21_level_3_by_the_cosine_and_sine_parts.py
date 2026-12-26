"""section_13_4_corollary_13_4_21_level_3_by_the_cosine_and_sine_parts.py -- level 3 by hand from Step 1 (24 December 2026).

Part of the question whether the seventeen descriptions are one family (Corollary 13.4.21).  Builds on
section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py.

Statement.  At N = 3 take the representatives m_j in {1, -1} (a change of representative changes the
sign of T only).  At an axis r either m_(r+3) = -m_r (a complement axis: theta+_r = 0 and
theta-_r = +-2 pi/3) or m_(r+3) = m_r (theta+_r = +-2 pi/3, theta-_r = 0).  Let k be the number of
complement axes.  The cosines are 1 and -1/2, never 0, and the sines 0 and +-sqrt(3)/2.  So
  C = 8 (a1 a2 b3 + a1 b2 a3 + b1 a2 a3 - b1 b2 b3) = -2, -5, 10, -11 for k = 0, 1, 2, 3   (never 0),
  S = 0 exactly when k is odd, and S^2 = 27 when k is even,
since each of the four sine products needs its three angles non-zero, which happens for k = 0 (the
first product) and for k = 2 (exactly one of the other three) and never for k odd.  By Lemma 13.4.19
(sigma_tau T = C - S at the levels with a <= 1) a closing word has C = 0 or S = 0, so the word closes
exactly when k is odd, with T = -5 or -11 up to sign (kappa 25 or 121), and k odd is
m_1 ... m_6 = (-1)^k = -1 (mod 3).

Pinned, all exact, on the 64 tuples: C = the value above for its k; S = 0 exactly for k odd and
S^2 = 27 for k even; the word closes exactly for k odd (32 tuples), with kappa 25 (k = 1, 24 tuples)
or 121 (k = 3, 8 tuples).
"""
import itertools
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates as X

N = 3
K = 4 * N
R = X.reduction_matrix(K)
HAND_C = {0: -2, 1: -5, 2: 10, 3: -11}
ok = True
kcount = {}
kappas = {}
closing = 0
for m in itertools.product([1, -1], repeat=6):
    M = np.array([m], dtype=np.int64)
    C = X.coords(M, N, part='C')[0]
    S = X.coords(M, N, part='S')[0]
    T = X.coords(M, N)[0]
    k = sum(1 for r in range(3) if m[r + 3] == -m[r])
    kcount[k] = kcount.get(k, 0) + 1
    ok &= list(C) == [HAND_C[k]] + [0] * (len(C) - 1)
    s_zero = not any(S)
    ok &= s_zero == (k % 2 == 1)
    # S^2 exactly: square the element via its exponent form
    if not s_zero:
        e = (N * X.IPOW[X.PART['S']] + 2 * (np.array(m) @ X.SGN[X.PART['S']].T)) % K
        sq = np.bincount(((e[:, None] + e[None, :]) % K).ravel(), minlength=K) @ R
        ok &= list(sq) == [27] + [0] * (len(sq) - 1)
    # closing: T^2 whole
    e = (N * X.IPOW + 2 * (np.array(m) @ X.SGN.T)) % K
    t2 = np.bincount(((e[:, None] + e[None, :]) % K).ravel(), minlength=K) @ R
    closes = not any(t2[1:])
    ok &= closes == (k % 2 == 1)
    if closes:
        closing += 1
        kappas.setdefault(k, set()).add(int(t2[0]))
        ok &= (np.prod(m) % 3) == 2
print("tuples by k:", dict(sorted(kcount.items())))
print("closing:", closing, " kappa by k:", {k: sorted(v) for k, v in sorted(kappas.items())})
ok &= closing == 32 and kappas == {1: {25}, 3: {121}}
print("ALL HOLD:", ok)
