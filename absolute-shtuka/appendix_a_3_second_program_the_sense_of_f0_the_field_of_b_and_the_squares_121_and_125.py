#!/usr/bin/env python3
"""Checks Proposition A.3.8 and Table A.2 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

The statement. A six-tuple mu of units modulo n is bad when no signing is zero-sum-free, that is, when for every s in
{+1, -1}^6 some non-empty set J of places has sum over j in J of s_j mu_j = 0 modulo n (Definition A.3.3). Bad
six-tuples exist modulo every prime from 3 to 31, modulo 2, 4, 8 and 16, and modulo 9, 27 and 25, in the numbers of
Table A.2; none exists modulo any prime from 37 to 211, nor modulo 32, 81, 125, 49, 121, 169, 289, 361, 529, 841 or 961
(Proposition A.3.8). This second program recomputes the numbers of Table A.2 with mu_1 = 1 at 11 and 25 by the criterion
of Lemma A.3.4(i), and finds no bad tuple modulo 121 or 125.

The method. Every bad tuple modulo 25 and 11 with mu_1 = 1 is found by the classes of s.mu; its canonical form is the
least, over the units a, of the sorted tuple of min(a x, -a x). Badness is unchanged by scaling, by the sign of each
entry and by the order of the entries, and a tuple bad modulo p^k reduces to one bad modulo p^(k-1) (Lemma A.3.4(ii)),
so the lifts of the canonical forms cover every case; every lift of every canonical bad tuple modulo 25 (and 11) is
shown to have a class {s : s.mu = c} with exactly one element. The program also computes two further facts, in exact
arithmetic. The sense of F0: with u = diag(-i, i) and u_j = F0^j u F0^-j, u_1 u_2 = eps u_3 with eps = -1 and u_(j+3) =
u_j, and the rule of Step 1 of the proof of Theorem 7.3 with eps = -1 gives gamma(s) = i^(P(s) - 1) (-1)^C(s) on all 64
sign vectors, while with eps = +1 it agrees on none of the 32 sign vectors with l even. The field of B: for n in {5, 7,
8, 9, 10, 12, 14, 16, 18} and 1 <= M <= 400, 2 cos(2 pi/n) lies in Q(zeta_4M) exactly when 5 | M (n = 5, 10), 7 | M (n =
7, 14), 9 | M (n = 9, 18), 3 | M (n = 12), 2 | M (n = 8) and 4 | M (n = 16), by the criterion that zeta_n + zeta_n^-1
lies in Q(zeta_K) exactly when every unit u modulo lcm(n, K) with u = 1 (mod K) has u = +-1 (mod n).

Usage: python3 appendix_a_3_second_program_the_sense_of_f0_the_field_of_b_and_the_squares_121_and_125.py. It prints PASS
or FAIL for each check and a last line ALL True when every check passes; the exit status is 0 in either case. Runtime
about 2 minutes.
"""
import itertools, math, time
import numpy as np
import sympy as sp

res = []
def say(ok, text):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + text, flush=True)
t0 = time.time()

# the sense of F0 and the rule of Step 1
I2 = sp.eye(2); sx = sp.Matrix([[0, 1], [1, 0]]); sy = sp.Matrix([[0, -sp.I], [sp.I, 0]]); sz = sp.Matrix([[1, 0], [0, -1]])
F0 = sp.Rational(1, 2) * (I2 + sp.I * sx + sp.I * sy + sp.I * sz)
u = sp.diag(-sp.I, sp.I)
uj = {j: sp.simplify(F0 ** j * u * F0.inv() ** j) for j in range(1, 7)}
eps = None
for e in (1, -1):
    if sp.simplify(uj[1] * uj[2] - e * uj[3]) == sp.zeros(2): eps = e
say(eps == -1 and all(sp.simplify(uj[j + 3] - uj[j]) == sp.zeros(2) for j in (1, 2, 3)), "u_1 u_2 = eps u_3 with eps = %s; u_(j+3) = u_j" % eps)
S = list(itertools.product((-1, 1), repeat=6))
def gamma(s):
    P = sum(1 for x in s if x == 1); C = sum(1 for j in range(6) if s[j - 1] == 1 and s[j] == 1)
    return sp.I ** (P - 1) * (-1) ** C
def rule(s, e):
    x = [s[r] * s[r + 3] for r in range(3)]; l = x.count(-1)
    tau = -1 if x == [-1, 1, -1] else 1
    if l == 1: return 1
    if l == 3: return -1
    return -e * sp.I * s[0] * s[1] * s[2] * tau
agree_minus = sum(1 for s in S if sp.simplify(rule(s, -1) - gamma(s)) == 0)
even = [s for s in S if [s[r] * s[r + 3] for r in range(3)].count(-1) in (0, 2)]
agree_plus_even = sum(1 for s in even if sp.simplify(rule(s, 1) - gamma(s)) == 0)
say(agree_minus == 64 and agree_plus_even == 0 and len(even) == 32, "the rule of Step 1 of the proof of Theorem 7.3 with eps = -1 equals gamma on %d of 64; with eps = +1 on %d of the %d with l even" % (agree_minus, agree_plus_even, len(even)))

# the field of B
def in_field(n, K):
    Lc = math.lcm(n, K)
    for v in range(1, Lc, K):          # v = 1 (mod K)
        if math.gcd(v, Lc) == 1 and v % n not in (1, n - 1): return False
    return True
cond = {5: 5, 10: 5, 7: 7, 14: 7, 9: 9, 18: 9, 12: 3, 8: 2, 16: 4}
bad = [(n, M) for n in cond for M in range(1, 401) if in_field(n, 4 * M) != (M % cond[n] == 0)]
say(not bad, "2 cos(2 pi/n) in Q(zeta_4M) exactly at the stated divisibility, n in %s, 1 <= M <= 400 (failures %s)" % (sorted(cond), bad[:5]))

# bad tuples modulo 25 and 11, canonical forms, and their lifts to 125 and 121
SM = np.array(S, dtype=np.int64)                                   # 64 x 6
def has_singleton(W, n):
    """W: B x 6 residues modulo n (n odd). True where some class s.mu = c holds exactly one s."""
    V = (W @ SM.T) % n                                             # B x 64
    B = V.shape[0]
    idx = (np.arange(B, dtype=np.int64)[:, None] * n + V).ravel()
    cnt = np.bincount(idx, minlength=B * n).reshape(B, n)
    return (np.take_along_axis(cnt, V, axis=1) == 1).any(axis=1)
def bad_with_first_one(n):
    U = [x for x in range(1, n) if math.gcd(x, n) == 1]
    out = []
    for rest in itertools.product(U, repeat=4):
        W = np.array([[1, *rest, y] for y in U], dtype=np.int64)
        good = has_singleton(W, n)
        out.extend(W[~good].tolist())
    return out
def canonical(mu, n):
    U = [a for a in range(1, n) if math.gcd(a, n) == 1]
    best = None
    for a in U:
        t = tuple(sorted(min((a * x) % n, (-a * x) % n) for x in mu))
        if best is None or t < best: best = t
    return best
for p, k_from, expect_first in ((5, 25, 495360), (11, 11, 93280)):
    n0 = k_from; n1 = k_from * p
    B0 = bad_with_first_one(n0)
    canon = sorted({canonical(mu, n0) for mu in B0})
    say(len(B0) == expect_first, "bad tuples modulo %d with mu_1 = 1: %d; canonical forms: %d" % (n0, len(B0), len(canon)))
    T = np.array(list(itertools.product(range(p), repeat=6)), dtype=np.int64)    # p^6 x 6
    nbad = 0; tried = 0
    for nu in canon:
        W = (np.array(nu, dtype=np.int64)[None, :] + n0 * T) % n1
        for a in range(0, len(W), 100000):
            chunk = W[a:a + 100000]
            nbad += int((~has_singleton(chunk, n1)).sum()); tried += len(chunk)
    say(nbad == 0, "modulus %d: none of the %d lifts of the %d canonical bad tuples modulo %d is bad | %.1f s" % (n1, tried, len(canon), n0, time.time() - t0))
print("ALL", all(res), sum(res), "of", len(res), "| %.1f s" % (time.time() - t0))
