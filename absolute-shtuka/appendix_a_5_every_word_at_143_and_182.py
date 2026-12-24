#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(i) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. In the proof of Proposition A.5.5(i): no six-tuple (1, m2, ..., m6) of units closes at 143 or at 182;
there are 120^5 = 24,883,200,000 and 72^5 = 1,934,917,632 of them.

The method. For each level N the program takes a prime l = 1 (mod 4N) near 2^56 and an element g of order 4N modulo l,
and runs appendix_a_5_every_word_at_a_level_kernel (compiled from its .c file beside this program), which maps the
trace T of every six-tuple to F_l and writes out the six-tuples with t^2 mod l <= 256; any other six-tuple does not
close (exact). Each survivor is then decided exactly: T is a sum of 64 powers of zeta_4N, T^2 is reduced modulo the
4N-th cyclotomic polynomial in integer arithmetic (sympy), and the six-tuple closes exactly when the remainder is a
constant, which is kappa. The controls 36, 52 and 84 must give 1,440, 608 and 448 closing six-tuples with first entry
1. The functions prime_and_root and closes_exactly are imported by appendix_a_5_every_word_at_the_54_levels.py,
appendix_a_5_every_word_at_listed_levels.py and appendix_a_5_every_word_at_540_660_780_and_1260.py. Survivor files go
to work/.
    python3 -B appendix_a_5_every_word_at_143_and_182.py THREADS

The program prints one line per level and a verdict line and does not assert them. Runtime about 6 minutes with 15
threads.
"""
import os, subprocess, sys, random
from itertools import product
from sympy import isprime, cyclotomic_poly, Poly, symbols
HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
SIGNS = list(product((1, -1), repeat=6))
def kofs(s):
    P = sum(1 for x in s if x == 1); C = sum(1 for j in range(6) if s[j-1] == 1 and s[j] == 1)
    return (P - 1 + 2 * C) % 4
KS = [kofs(s) for s in SIGNS]
def prime_and_root(n):
    l = (2**56 // n) * n + 1
    while not isprime(l): l += n
    fac = [q for q in range(2, n + 1) if n % q == 0 and isprime(q)]
    rng = random.Random(n)
    while True:
        h = rng.randrange(2, l - 1); g = pow(h, (l - 1) // n, l)
        if all(pow(g, n // q, l) != 1 for q in fac): return l, g
def closes_exactly(N, m, phi):
    L = 4 * N
    hist = [0] * L
    for s, k in zip(SIGNS, KS):
        hist[(2 * sum(a * b for a, b in zip(s, m)) + N * k) % L] += 1
    sq = [0] * L
    nz = [(e, c) for e, c in enumerate(hist) if c]
    for e1, c1 in nz:
        for e2, c2 in nz: sq[(e1 + e2) % L] += c1 * c2
    x = symbols('x')
    r = Poly(list(reversed(sq)), x).rem(Poly(phi, x))
    cs = r.all_coeffs()
    return all(c == 0 for c in cs[:-1]), int(cs[-1]) if cs else 0
def main(threads):
    x = symbols('x'); ok = True
    for N, want in ((36, 1440), (52, 608), (84, 448), (182, 0), (143, 0)):
        l, g = prime_and_root(4 * N)
        out = os.path.join(HERE, "work", "every_word_survivors_%d.txt" % N)
        info = subprocess.run([os.path.join(HERE, "appendix_a_5_every_word_at_a_level_kernel"), str(N), str(threads), str(l),
                               str(g), out], capture_output=True, text=True, check=True).stdout.strip()
        surv = [tuple(map(int, line.split())) for line in open(out)]
        phi = [int(c) for c in Poly(cyclotomic_poly(4 * N, x), x).all_coeffs()]
        closing = 0; kap = {}
        for m in surv:
            c, k = closes_exactly(N, m, phi)
            if c: closing += 1; kap[k] = kap.get(k, 0) + 1
        ok &= closing == want
        print("%s; survivors decided exactly: closing %d (kappa %s); expected %d" % (info, closing, dict(sorted(kap.items())), want), flush=True)
    print("Proposition A.5.5(i), no closing six-tuple at 143 and 182:", "HOLDS" if ok else "FAILS")
if __name__ == "__main__":
    main(int(sys.argv[1]))
