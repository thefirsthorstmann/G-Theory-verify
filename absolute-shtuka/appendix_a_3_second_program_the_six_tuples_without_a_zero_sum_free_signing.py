#!/usr/bin/env python3
"""Checks Proposition A.3.8 and Table A.2 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

The statement. A six-tuple mu of units modulo n is bad when no signing is zero-sum-free, that is, when for every s in
{+1, -1}^6 some non-empty set J of places has sum over j in J of s_j mu_j = 0 modulo n (Definition A.3.3). Bad
six-tuples exist modulo every prime from 3 to 31, modulo 2, 4, 8 and 16, and modulo 9, 27 and 25, in the numbers of
Table A.2; none exists modulo any prime from 37 to 211, nor modulo 32, 81, 125, 49, 121, 169, 289, 361, 529, 841 or 961
(Proposition A.3.8). This second program recomputes the numbers of Table A.2 with mu_1 = 1, by the criterion of Lemma
A.3.4(i) at odd moduli and by the definition at the powers of 2, and finds no bad tuple modulo 32, 37, 49 or 81.

The method. Two tests are used. The definition: v in {-1, 0, 1}^6, v != 0, is a relation when v.mu = 0 (mod n); a
relation blocks s when v_j is 0 or s_j at every j; mu is bad exactly when every s is blocked. For odd n: mu is bad
exactly when no class {s : s.mu = c (mod n)} has exactly one element, since 2 is invertible (Lemma A.3.4(i)). Badness is
unchanged by scaling mu by a unit, which acts freely on mu_1, so the number of bad tuples is phi(n) times the number
with mu_1 = 1. A tuple bad modulo p^k reduces to one bad modulo p^(k-1) (Lemma A.3.4(ii)), so the bad tuples modulo 49
and 81 are sought among the lifts of the bad tuples modulo 7 and 27. The counts with mu_1 = 1, out of phi(n)^5, compared
with Table A.2: 2: 1; 4: 32; 8: 992; 16: 21,120; 32: 0 (definition); 3: 32; 5: 1,024; 7: 7,744; 11: 93,280; 13: 217,280;
17: 703,680; 19: 1,013,760; 23: 1,236,480; 29: 264,960; 31: 57,600; 37: 0; 9: 7,072; 25: 495,360; 27: 126,720 (classes);
49: 0 and 81: 0 (classes, over the lifts). The two tests are also compared at 3, 5, 7, 9, 11 and 13. Exact integer
arithmetic with numpy int64.

Usage: python3 appendix_a_3_second_program_the_six_tuples_without_a_zero_sum_free_signing.py. It prints PASS or FAIL for
each modulus and a last line ALL True when every check passes; the exit status is 0 in either case. Runtime about 6
minutes.
"""
import itertools, math, sys, time
import numpy as np

S = np.array(list(itertools.product((-1, 1), repeat=6)), dtype=np.int64)
V = np.array([v for v in itertools.product((-1, 0, 1), repeat=6) if any(v)], dtype=np.int64)
COV = np.array([[all(v[j] == 0 or v[j] == s[j] for j in range(6)) for v in V] for s in S], dtype=np.float32)
def units(n): return [u for u in range(1, n) if math.gcd(u, n) == 1] if n > 1 else [1]
def tuples_first_one(n, a, b):
    U = np.array(units(n), dtype=np.int64); f = len(U); idx = np.arange(a, b, dtype=np.int64); cols = []
    for _ in range(5): cols.append(U[idx % f]); idx //= f
    return np.column_stack([np.ones(b - a, dtype=np.int64)] + cols[::-1])
def bad_by_definition(n, mu):
    z = ((V @ mu.T) % n == 0).astype(np.float32)
    return ((COV @ z) > 0).all(0)
def bad_by_classes(n, mu):
    vals = (mu @ S.T) % n; B = len(mu)
    cnt = np.bincount((vals + n * np.arange(B, dtype=np.int64)[:, None]).ravel(), minlength=B * n).reshape(B, n)
    return ~(cnt == 1).any(1)
def count(n, test, chunk=1 << 16, keep=False):
    f = len(units(n)); tot = f ** 5; c = 0; kept = []
    for a in range(0, tot, chunk):
        mu = tuples_first_one(n, a, min(tot, a + chunk)); b = test(n, mu); c += int(b.sum())
        if keep and b.any(): kept.append(mu[b])
    return c, (np.vstack(kept) if kept else np.zeros((0, 6), dtype=np.int64))
def lifts(n_low, p, bad_low, test):
    n = n_low * p; c = 0
    steps = np.array(list(itertools.product(range(p), repeat=5)), dtype=np.int64) * n_low   # p^5 lifts of mu_2..mu_6
    chunk = max(1, 65536 // len(steps))
    for a in range(0, len(bad_low), chunk):
        base = bad_low[a:a + chunk]
        mu = np.repeat(base, len(steps), axis=0)
        mu[:, 1:] += np.tile(steps, (len(base), 1))
        c += int(test(n, mu % n).sum())
    return c, len(bad_low) * len(steps)

res = []
def say(ok, text):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + text, flush=True)
t0 = time.time()
EXPECT_DEF = {2: 1, 4: 32, 8: 992, 16: 21120, 32: 0}
for n, e in EXPECT_DEF.items():
    a = time.time(); c, _ = count(n, bad_by_definition)
    say(c == e, "modulus %3d (definition): %d bad of %d with mu_1 = 1; times phi = %d | %.1f s" % (n, c, len(units(n)) ** 5, c * len(units(n)), time.time() - a))
EXPECT_CL = {3: 32, 5: 1024, 7: 7744, 11: 93280, 13: 217280, 17: 703680, 19: 1013760, 23: 1236480, 29: 264960, 31: 57600, 37: 0, 9: 7072, 25: 495360, 27: 126720}
lists = {}
for n, e in EXPECT_CL.items():
    a = time.time(); c, kept = count(n, bad_by_classes, keep=n in (7, 27)); lists[n] = kept
    say(c == e, "modulus %3d (classes): %d bad of %d with mu_1 = 1; times phi = %d | %.1f s" % (n, c, len(units(n)) ** 5, c * len(units(n)), time.time() - a))
for n in (3, 5, 7, 9, 11, 13):
    c1, _ = count(n, bad_by_definition); c2, _ = count(n, bad_by_classes)
    say(c1 == c2, "modulus %2d: the definition and the classes agree (%d)" % (n, c1))
for n_low, p in ((7, 7), (27, 3)):
    a = time.time(); c, tested = lifts(n_low, p, lists[n_low], bad_by_classes)
    say(c == 0, "modulus %d: none of the %d lifts of the %d bad tuples modulo %d is bad | %.1f s" % (n_low * p, tested, len(lists[n_low]), n_low, time.time() - a))
print("ALL", all(res), sum(res), "of", len(res), "| %.1f s" % (time.time() - t0))
