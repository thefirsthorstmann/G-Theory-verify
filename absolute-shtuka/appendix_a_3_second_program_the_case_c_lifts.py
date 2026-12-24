#!/usr/bin/env python3
"""Checks Theorem A.3.19 and Proposition A.4.5 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version
7, doi:10.5281/zenodo.25584453.

The statement. For p in {23, 29, 31} and M one of the seventeen levels of Theorem 7.9, no six-tuple closes at pM in case
(c) at p (Theorem A.3.19). For p in {17, 19} and M one of those levels with p not dividing M, M not a power of 2 and pM
> 120, the 24 pairs (p, M), no six-tuple closes at pM in case (c) at p (Proposition A.4.5). By Lemmas A.3.18 and
A.3.4(iii) each is the finite question whether a bad mu modulo p with mu_1 = 1 (Definition A.3.3, Table A.2) and a
closing six-tuple m' at M (Table A.1) can have A_c = 0 for every c != 0 (mod p), A_c being the sum of the terms
zeta_4M^(f(s)), f(s) = 2 s.m' + M k(s) mod 4M, over the sign vectors s with s.mu = c (mod p).

The method. The kernel appendix_a_3_second_program_the_case_c_lifts_kernel.c, compiled beside this program as
appendix_a_3_second_program_the_case_c_lifts_kernel (the compile line is in its opening comment), maps each nonzero
class sum by two Z-linear functionals modulo 2^64 and writes out every pair whose images all vanish. Every such
candidate pair is decided here exactly: each nonzero class sum is the sum of the rows of x^f(s) modulo Phi_4M (exact
integers), and the pair is accepted when every such sum is the zero vector. For the positive controls each accepted pair
is rebuilt as a six-tuple at pM by the Chinese remainder theorem (m = mu mod p, m = p m' mod M; Lemma A.3.18(iii)) and
tested exactly at pM. The closing six-tuples and the hash tables are read from
data/appendix_a_3_the_closing_six_tuples_of_table_a_1_and_hash_tables/, written by
appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly.py, whose functions this
program imports.

Parts, named on the command line: - C: the controls. The accepted pairs at (3, 20), (5, 12) and (7, 12) number 3,072,
1,920 and 384 and rebuild the 6,144, 7,680 and 2,304 case-(c) six-tuples of Remark A.3.21 at 60, 60 and 84; none is
accepted at (3, 4), (5, 4), (7, 4), (11, 4), (13, 4), (17, 4) and (3, 28). Runtime about 7 seconds. - G: Theorem A.3.19,
the 51 pairs (p, M) with p in {23, 29, 31}: 172,118,016,000 pairs, none accepted. Runtime about 27 minutes with 6
threads. - E: every odd prime p from 3 to 19 and every level M of Theorem 7.9 with p not dividing M, M not a power of 2
and pM > 120. At p = 17 and 19 these are the 24 pairs of Proposition A.4.5, with 182,830,033,920 pairs, none accepted.
Runtime about 28 minutes with 6 threads.

Usage: python3 appendix_a_3_second_program_the_case_c_lifts.py PART THREADS. One line per pair (p, M) and a last line
HOLDS or FAILS for the parts G and E; the exit status is 0 in every case. The kernel runs at the lowest priority but one
(nice -n 10). Candidate files are written to work/, which the program creates, and removed when no pair is accepted.
"""
import sys, os, subprocess, time, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly import (
    reduction_table, SIGNS, KS, kappa_exact, LEVELS)

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data", "appendix_a_3_the_closing_six_tuples_of_table_a_1_and_hash_tables")
WORK = os.path.join(HERE, "work")
os.makedirs(WORK, exist_ok=True)
KERNEL = os.path.join(HERE, "appendix_a_3_second_program_the_case_c_lifts_kernel")


def words_at(M):
    return [tuple(map(int, l.split())) for l in open(os.path.join(DATA, f"closing_words_at_{M:03d}.txt"))]


def exact_accept(p, M, mu, w, R):
    L = 4 * M
    f = [(2 * sum(s[j] * w[j] for j in range(6)) + M * KS[i]) % L for i, s in enumerate(SIGNS)]
    acc = {}
    for i, s in enumerate(SIGNS):
        c = sum(s[j] * mu[j] for j in range(6)) % p
        if c:
            acc.setdefault(c, np.zeros(R.shape[1], dtype=np.int64))
            acc[c] = acc[c] + R[f[i]]
    return all(not v.any() for v in acc.values())


def run_pair(p, M, threads, rebuild=False):
    cand = os.path.join(WORK, f"candidates_p{p:02d}_M{M:03d}.txt")
    t0 = time.time()
    out = subprocess.run(["nice", "-n", "10", KERNEL, str(p), str(M),
                          os.path.join(DATA, f"closing_words_at_{M:03d}.txt"),
                          os.path.join(DATA, f"hash_tables_at_{M:03d}.txt"), str(threads), cand],
                         capture_output=True, text=True, check=True).stdout.strip()
    secs = time.time() - t0
    fields = out.split()
    info = {fields[i]: int(fields[i + 1]) for i in range(0, len(fields), 2)}
    W = words_at(M)
    R, _ = reduction_table(4 * M)
    accepted = []
    for line in open(cand):
        a = list(map(int, line.split()))
        mu, w = a[:6], W[a[6]]
        if exact_accept(p, M, mu, w, R):
            accepted.append((tuple(mu), w))
    os.remove(cand) if not accepted else None
    rebuilt = None
    if rebuild and accepted:
        N = p * M
        words = set()
        for mu, w in accepted:
            for a in range(1, p):
                mm = [(a * x) % p for x in mu]
                words.add(tuple((x + p * ((((p * y) - x) * pow(p, -1, M)) % M)) % N
                                for x, y in zip(mm, w)))
        words = sorted(words)
        assert all(math.gcd(x, N) == 1 for wd in words for x in wd)
        RN, _ = reduction_table(4 * N)
        ks = kappa_exact(words, N, RN)
        rebuilt = (len(words), sum(1 for k in ks if k is None))
    return info, len(accepted), secs, rebuilt


def main(part, threads):
    print(f"part {part}, {threads} threads")
    if part == "C":
        for (p, M, exp_pairs, exp_words) in [(3, 20, 3072, 6144), (5, 12, 1920, 7680), (7, 12, 384, 2304)]:
            info, acc, secs, rebuilt = run_pair(p, M, threads, rebuild=True)
            ok = acc == exp_pairs and rebuilt == (exp_words, 0)
            print(f"Theorem A.3.19, control (p {p}, M {M}) -> {p * M}: {info}, accepted {acc} (expected {exp_pairs}); rebuilt words "
                  f"{rebuilt[0]} not closing {rebuilt[1]} (expected {exp_words}, 0); {secs:.1f} s "
                  f"{'HOLDS' if ok else 'FAILS'}")
        for (p, M) in [(3, 4), (5, 4), (7, 4), (11, 4), (13, 4), (17, 4), (3, 28)]:
            info, acc, secs, _ = run_pair(p, M, threads)
            print(f"Theorem A.3.19, negative control (p {p}, M {M}) -> {p * M}: {info}, accepted {acc} {'HOLDS' if acc == 0 else 'FAILS'}")
    elif part == "G":
        tot = 0
        for p in (23, 29, 31):
            for M in LEVELS:
                info, acc, secs, _ = run_pair(p, M, threads)
                tot += acc
                print(f"Theorem A.3.19 (p {p}, M {M:3d}) -> {p * M:5d}: bad mu {info['bad_mu']}, pairs {info['pairs']}, "
                      f"candidates {info['candidates']}, accepted {acc}, {secs:.1f} s", flush=True)
        print("Theorem A.3.19:", "HOLDS" if tot == 0 else f"FAILS ({tot} accepted pairs)")
    elif part == "E":
        tot = 0
        for p in (3, 5, 7, 11, 13, 17, 19):
            for M in LEVELS:
                if M % p == 0 or (M & (M - 1)) == 0 or p * M <= 120:
                    continue
                info, acc, secs, _ = run_pair(p, M, threads)
                tot += acc
                print(f"Proposition A.4.5 and the odd primes to 13 (p {p}, M {M:3d}) -> {p * M:5d}: bad mu {info['bad_mu']}, pairs {info['pairs']}, "
                      f"candidates {info['candidates']}, accepted {acc}, {secs:.1f} s", flush=True)
        print("Proposition A.4.5 and the odd primes to 13:", "HOLDS" if tot == 0 else f"FAILS ({tot} accepted pairs)")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))
