#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(i) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(i): no closing level N has 7 and 13, or 11 and 13, each dividing N exactly once; the
configurations at two such primes are decided by the occupancy test of Definition A.5.3 (rejections R1 and R2).

The method. The program computes the orbit representatives of six-tuples of units modulo p under signs, order of the
entries and scaling, for p = 3, 5, 7, 11 and 13 (80 at 13), and writes them to work/reps_<p>.txt. For every pair of
primes p < q from {3, 5, 7, 11, 13} it runs appendix_a_5_the_pair_sieve_kernel (compiled from its .c file beside this
program) with the representatives at q against every tuple with first entry 1 at p. In this run the characters are
those allowed at the least closing level above 120 (trivial at 11 and 13), and at a prime with trivial character the
value B at that prime is required not to vanish (codes 3 and 4 of the kernel); the statement in every character
combination, without that requirement, is run by
appendix_a_5_the_pair_sieve_at_11_13_and_7_13_for_every_character.py. The exact linear-algebra method over Q of
appendix_a_5_second_program_the_pair_sieve_by_exact_linear_algebra.py then decides a seeded sample of 400
configurations of every run, and every survivor when there are at most 5,000, and the program prints whether the two
methods agree.
    python3 -B appendix_a_5_the_pair_sieve.py

The program prints its counts and the agreement of the two methods and does not assert them. Runtime about 90 seconds.
"""
import os
import random
import subprocess
import sys
from itertools import combinations, combinations_with_replacement, product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from appendix_a_5_second_program_the_pair_sieve_by_exact_linear_algebra import test_exact  # noqa: E402

KERNEL = os.path.join(HERE, "appendix_a_5_the_pair_sieve_kernel")
PRIMES = (3, 5, 7, 11, 13)


def reps(p):
    """Representatives of six-tuples of units mod p under signs, order of entries and scaling."""
    half = list(range(1, (p - 1) // 2 + 1))

    def cls(x):
        x %= p
        return min(x, p - x)
    out = []
    for ms in combinations_with_replacement(half, 6):
        canon = min(tuple(sorted(cls(a * x) for x in ms)) for a in range(1, p))
        if canon == ms:
            out.append(ms)
    return out


def run_kernel(pA, pB, chiA, chiB, tag, maxw=5000):
    rf = os.path.join(HERE, "work", "reps_%d.txt" % pA)
    sf = os.path.join(HERE, "work", "survivors_%s.txt" % tag)
    nbA, nbB = int(chiA == 0), int(chiB == 0)
    r = subprocess.run([KERNEL, str(pA), str(pB), str(chiA), str(chiB), str(nbA), str(nbB), rf, sf, str(maxw)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    f = r.stdout.split()
    vals = dict(zip(f[0::2], f[1::2]))
    surv = []
    with open(sf) as fh:
        for line in fh:
            x = [int(t) for t in line.split()]
            surv.append((x[0], tuple(x[1:])))
    return vals, surv


def main():
    os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
    R = {}
    for p in PRIMES:
        R[p] = reps(p)
        with open(os.path.join(HERE, "work", "reps_%d.txt" % p), "w") as fh:
            for t in R[p]:
                fh.write(" ".join(map(str, t)) + "\n")
        print("representatives mod %d: %d" % (p, len(R[p])))
    rng = random.Random(20261222)
    summary = []
    for q, p in combinations(PRIMES, 2):          # q < p; rows = p (larger), columns = q (smaller)
        for chiA, chiB in product((0, 1), (0, 1)):
            if chiA and p in (11, 13):
                continue
            if chiB and q in (11, 13):
                continue
            tag = "%d_%d_%d_%d" % (p, q, chiA, chiB)
            vals, surv = run_kernel(p, q, chiA, chiB, tag)
            tested, ns = int(vals["tested"]), int(vals["survive"])
            # method 2 on a seeded sample and on the survivors (when at most 5,000)
            sample = []
            for _ in range(400):
                ri = rng.randrange(len(R[p]))
                mu2 = (1,) + tuple(rng.randrange(1, q) for _ in range(5))
                sample.append((ri, mu2))
            if ns <= 5000:
                sample += surv
            nbA, nbB = int(chiA == 0), int(chiB == 0)
            mode_in = os.path.join(HERE, "work", "x_%s.txt" % tag)
            mode_out = os.path.join(HERE, "work", "x_%s.out" % tag)
            with open(mode_in, "w") as fh:
                for ri, mu2 in sample:
                    fh.write("%d %d %d %d %d %d %s %s\n" % (p, q, chiA, chiB, nbA, nbB,
                                                            " ".join(map(str, R[p][ri])), " ".join(map(str, mu2))))
            subprocess.run([KERNEL, "X", mode_in, mode_out], capture_output=True, text=True, check=True)
            with open(mode_out) as fh:
                c1 = [int(t) for t in fh.read().split()]
            c2 = [test_exact(p, q, chiA, chiB, nbA, nbB, R[p][ri], mu2) for ri, mu2 in sample]
            agree = c1 == c2
            surv_ok = all(c == 0 for c in c1[400:]) if ns <= 5000 else None
            line = ("rows %2d cols %2d chi (%s, %s): tested %10d survive %9d | R1 %s R2 %s R3 %s R4 %s | method 2 on %d pairs agrees: %s%s"
                    % (p, q, "L" if chiA else "1", "L" if chiB else "1", tested, ns, vals["R1"], vals["R2"],
                       vals["R3"], vals["R4"], len(sample), agree,
                       "" if surv_ok is None else "; survivors re-tested by method 2 survive: %s" % surv_ok))
            print(line, flush=True)
            summary.append((p, q, chiA, chiB, tested, ns, agree, surv_ok))
    print("ALL METHOD AGREEMENTS:", all(s[6] for s in summary))


if __name__ == "__main__":
    main()
