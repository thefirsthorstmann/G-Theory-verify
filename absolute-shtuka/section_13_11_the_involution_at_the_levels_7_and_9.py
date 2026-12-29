#!/usr/bin/env python3
"""section_13_11_the_involution_at_the_levels_7_and_9 (28 December 2026): integer facts on complex conjugation at the levels 7 and 9.
For each pair (N, b): the powers of the letter b that equal -1 modulo N; the powers of 2 that equal -1; the degrees
k in -6..6 with b^k = 2 modulo N; and whether the reduction x -> x^-1 of complex conjugation on F_2[zeta_N] preserves
the factor of F_2[zeta_N] containing zeta (the orbit of 1 under doubling).

Statement of the paper: Proposition 13.11.17f.
"""
for N, b in [(7, 3), (7, 5), (9, 2), (9, 5)]:
    units = [a for a in range(1, N) if (a % 3 if N == 9 else 1)]
    orbit1, x = [], 1
    while x not in orbit1: orbit1.append(x); x = 2*x % N
    inv = lambda a: next(y for y in units if a*y % N == 1)
    kb = [k for k in range(1, 7) if pow(b, k, N) == N - 1]
    k2 = [k for k in range(1, 7) if pow(2, k, N) == N - 1]
    deg = [k for k in range(-6, 7) if k != 0 and (pow(b, k, N) if k > 0 else pow(inv(b), -k, N)) == 2]
    print("pair", (N, b), "| b^k = -1 for k in", kb, "| 2^k = -1 for k in", k2, "| b^k = 2 for k in", deg,
          "| conjugation preserves the factor of zeta:", (N - 1) in orbit1)
