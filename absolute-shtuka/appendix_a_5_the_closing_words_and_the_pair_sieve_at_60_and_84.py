#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks the occupancy test of Definition A.5.3 at two primes, the test of Proposition A.5.5(i), on the closing six-tuples at 60 and 84, of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. A closing six-tuple passes the occupancy test at every pair of primes dividing its level once, with its
own characters: the Legendre symbol at p exactly when p divides the squarefree part of its kappa, the trivial character
otherwise, and the value B required not to vanish only where it does not vanish.

The method. The module reads the closing six-tuples of the levels of Table A.1 from data/closing_words/ (load), computes
k(s) = (P - 1 + 2C) mod 4 for the 64 sign vectors (kofs, K), kappa of a six-tuple from its 64-term form in double
precision (kappa_of), the squarefree part of kappa, and, at a prime with trivial character, whether the value B
vanishes, decided from all its conjugates (a nonzero algebraic integer has a conjugate of modulus at least 1). Its main
tests every closing six-tuple at 60 (primes 3 and 5) and 84 (primes 3 and 7) at its own residues by
appendix_a_5_the_pair_sieve_kernel (mode X) and by the exact method of
appendix_a_5_second_program_the_pair_sieve_by_exact_linear_algebra.py; both must let every six-tuple pass. The functions
are imported by appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py,
appendix_a_5_the_full_binary_condition_table.py, appendix_a_5_the_full_binary_proposition_on_every_closing_word.py and
appendix_a_5_the_triple_join.py. The input and output files of mode X go to work/.
    python3 -B appendix_a_5_the_closing_words_and_the_pair_sieve_at_60_and_84.py

The program prints CONTROL HOLDS or FAILS and does not assert it. Runtime about 25 seconds.
"""
import cmath
import math
import os
import subprocess
import sys
from itertools import product
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
sys.path.insert(0, HERE)
from appendix_a_5_second_program_the_pair_sieve_by_exact_linear_algebra import test_exact  # noqa: E402

DATA = os.path.join(HERE, "data", "closing_words")
SIGNS = list(product((1, -1), repeat=6))


def kofs(s):
    P = sum(1 for x in s if x == 1)
    C = sum(1 for j in range(6) if s[j - 1] == 1 and s[j] == 1)
    return (P - 1 + 2 * C) % 4


K = [kofs(s) for s in SIGNS]


def squarefree_part(n):
    d, f = 1, 2
    while f * f <= n:
        e = 0
        while n % f == 0:
            n //= f
            e += 1
        if e % 2:
            d *= f
        f += 1
    return d * n


def kappa_of(N, m):
    L = 4 * N
    T = sum(cmath.exp(2j * math.pi * ((2 * sum(a * b for a, b in zip(s, m)) + N * k) % L) / L)
            for s, k in zip(SIGNS, K))
    k2 = (T * T).real
    kap = round(k2)
    assert abs(T.imag) < 1e-9 and abs(k2 - kap) < 1e-6, (N, m, T)
    return kap


def case_at(N, m, p):
    """'c' if B = 0, else 'a' (only called with trivial character)."""
    M = N // p
    L4M = 4 * M
    v0 = pow(p, -1, L4M)
    cls = []
    for s, k in zip(SIGNS, K):
        sm = sum(a * b for a, b in zip(s, m))
        e = (2 * sm + N * k) % (4 * N)
        cls.append((sm % p, (v0 * e) % L4M))
    units = [a for a in range(1, L4M) if math.gcd(a, L4M) == 1]
    big = 0.0
    for a in units:
        B = sum(cmath.exp(2j * math.pi * a * f / L4M) for c, f in cls if c == 1)
        big = max(big, abs(B))
    return 'c' if big < 0.5 else 'a'


def load(N):
    with open(os.path.join(DATA, "closing_words_at_%03d.txt" % N)) as fh:
        return [tuple(int(x) for x in line.split()) for line in fh if line.strip()]


def main():
    jobs = []
    report = []
    expected = {60: {('a', 'b'): 3840, ('a', 'c'): 1536, ('b', 'c'): 3072, ('c', 'a'): 3072, ('c', 'c'): 3072},
                84: {('a', 'a'): 3840, ('a', 'b'): 4608, ('a', 'c'): 2304}}
    for N, (p, q) in ((60, (3, 5)), (84, (3, 7))):
        words = load(N)
        pairs = Counter()
        kap_count = Counter()
        for m in words:
            kap = kappa_of(N, m)
            kap_count[kap] += 1
            d = squarefree_part(kap)
            cases = []
            for pr in (p, q):
                cases.append('b' if d % pr == 0 else case_at(N, m, pr))
            pairs[tuple(cases)] += 1
            chi1, chi2 = int(cases[0] == 'b'), int(cases[1] == 'b')
            nb1, nb2 = int(cases[0] == 'a'), int(cases[1] == 'a')
            mu1 = tuple(x % p for x in m)
            mu2 = tuple(x % q for x in m)
            jobs.append((N, p, q, chi1, chi2, nb1, nb2, mu1, mu2))
        ok = dict(pairs) == expected[N]
        report.append("level %d: %d words, kappa %s; case pairs %s; equal to the joint tables: %s"
                      % (N, len(words), dict(sorted(kap_count.items())), dict(sorted(pairs.items())), ok))
    for r in report:
        print(r)
    # method 1, mode X
    inp = os.path.join(HERE, "work", "control_mode_x_input.txt")
    out = os.path.join(HERE, "work", "control_mode_x_output.txt")
    with open(inp, "w") as fh:
        for (N, p, q, c1, c2, b1, b2, mu1, mu2) in jobs:
            fh.write("%d %d %d %d %d %d %s %s\n" % (p, q, c1, c2, b1, b2, " ".join(map(str, mu1)), " ".join(map(str, mu2))))
    r = subprocess.run([os.path.join(HERE, "appendix_a_5_the_pair_sieve_kernel"), "X", inp, out], capture_output=True, text=True)
    print("method 1:", r.stdout.strip(), "exit", r.returncode)
    with open(out) as fh:
        codes1 = [int(x) for x in fh.read().split()]
    # method 2 on every distinct input
    distinct = {}
    for j in jobs:
        key = j[1:]
        if key not in distinct:
            N, p, q, c1, c2, b1, b2, mu1, mu2 = j
            distinct[key] = test_exact(p, q, c1, c2, b1, b2, mu1, mu2)
    codes2 = [distinct[j[1:]] for j in jobs]
    rej1 = sum(1 for c in codes1 if c != 0)
    rej2 = sum(1 for c in codes2 if c != 0)
    agree = codes1 == codes2
    print("words tested %d; rejected by method 1: %d; by method 2: %d (distinct inputs %d); methods agree: %s"
          % (len(jobs), rej1, rej2, len(distinct), agree))
    print("CONTROL", "HOLDS" if (rej1 == 0 and rej2 == 0 and agree and all(
        "equal to the joint tables: True" in r for r in report)) else "FAILS")


if __name__ == "__main__":
    main()
