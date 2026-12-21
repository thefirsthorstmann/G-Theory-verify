#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Theorem 7.1 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 2, doi:10.5281/zenodo.25237675.

The paper states its Theorems 7.5 and 7.6 for the step V of a word with complement halves, a product of twelve
matrices in SU(2):

    V = F E(m1) F E(m2) F E(m3) F E(-m1) F E(-m2) F E(-m3),

where E(m) is the rotation about z by the angle 2 pi m / N and F is a third turn, a unit quaternion
(+-1 +- i +- j +- k)/2. The proofs of Theorems 7.5 and 7.6, and their proof in Lean 4, concern the sum T = 4 e1 - e3 of
the periods t_j = 2 cos(2 pi m_j / N). The link is Theorem 7.1: 8 tr V = 4 e1 - e3. This program checks the link on the
matrices themselves.

Checked, all exact:
  O1  for each of the sixteen elements of SU(2) over the eight third turns, tr V = k1 + k2 + k3 - k1 k2 k3 with k_j = cos(theta_j), as a polynomial
      identity in the half-angle cosines and sines modulo c^2 + s^2 = 1 (sympy, exact);
  O2  at the eleven closing levels and at 13, for every triple of units and every third turn, 8 tr V computed from
      the twelve matrices modulo a prime l = 1 (mod lcm(4, 2N)) equals 4 e1 - e3 modulo l, and at the closing words
      (8 tr V)^2 is the whole number of the theorem;
  O3  control: with the second half equal to the first, not its complement, the identity fails.

Run: python3 section_7_second_program_the_trace_formula_on_the_step_matrices.py (python3 with sympy; no arguments).
Exit status 0 when every check holds.
"""
import sys
import time
from itertools import product
from math import gcd

import sympy as sp

T0 = time.time()
results = []


def claim(name, text, ok, detail=""):
    results.append((name, bool(ok)))
    print(f"[{'HOLDS' if ok else 'FAILS'}] {name}: {text}")
    if detail:
        print(f"        {detail}")


# ---------------------------------------------------------------------------------------------- O1 and O3, symbolic
I = sp.I
c1, c2, c3, s1, s2, s3 = sp.symbols("c1 c2 c3 s1 s2 s3")
C, S = (c1, c2, c3), (s1, s2, s3)
half = sp.Rational(1, 2)


def quat(a, b, c, d):
    """The quaternion a + b i + c j + d k as a matrix of SU(2)."""
    return sp.Matrix([[a + b * I, c + d * I], [-c + d * I, a - b * I]])


def E(j, sign):
    """The rotation about z by sign * theta_j: half-angle cosine c_j and sine s_j."""
    return sp.diag(C[j] - sign * I * S[j], C[j] + sign * I * S[j])


def reduce_mod_circle(expr):
    """Reduce a polynomial in c_j, s_j modulo c_j^2 + s_j^2 = 1, to degree at most 1 in each s_j."""
    expr = sp.expand(expr)
    for cj, sj in zip(C, S):
        poly = sp.Poly(expr, sj)
        out = 0
        for (deg,), coeff in poly.terms():
            out += coeff * (1 - cj ** 2) ** (deg // 2) * sj ** (deg % 2)
        expr = sp.expand(out)
    return expr


K = [c ** 2 - s ** 2 for c, s in zip(C, S)]
TARGET = K[0] + K[1] + K[2] - K[0] * K[1] * K[2]
FRAMES = [quat(*[half * e for e in signs]) for signs in product((1, -1), repeat=4)]


def word_trace(F, second_half_signs):
    V = sp.eye(2)
    for j in range(3):
        V = V * F * E(j, 1)
    for j in range(3):
        V = V * F * E(j, second_half_signs[j])
    return sp.expand(V.trace())


orders = []
for F in FRAMES:
    P, n = F, 1
    while P != sp.eye(2):
        P, n = sp.simplify(P * F), n + 1
    orders.append(n)
rem = [reduce_mod_circle(word_trace(F, (-1, -1, -1)) - TARGET) for F in FRAMES]
claim("O1", "for each of the sixteen elements of SU(2) over the eight third turns F, tr V = k1 + k2 + k3 - k1 k2 k3 identically in the angles, that "
      "is 8 tr V = 4 e1 - e3, for the word V = F E(m1) F E(m2) F E(m3) F E(-m1) F E(-m2) F E(-m3)",
      all(r == 0 for r in rem) and len(FRAMES) == 16,
      f"frames: {len(FRAMES)}; orders of the frames: {sorted(orders)}; nonzero remainders: "
      f"{sum(1 for r in rem if r != 0)}; determinants all 1: {all(sp.simplify(F.det()) == 1 for F in FRAMES)}")

rem_c = [reduce_mod_circle(word_trace(F, (1, -1, -1)) - TARGET) for F in FRAMES]
claim("O3 (control)", "with m4 = m1 in place of -m1 the identity fails", any(r != 0 for r in rem_c),
      f"frames with a nonzero remainder: {sum(1 for r in rem_c if r != 0)} of 16")


# ---------------------------------------------------------------------------------------------- O2, on the matrices
def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, r = n - 1, 0
    while d % 2 == 0:
        d, r = d // 2, r + 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def prime_factors(n):
    out, q = set(), 2
    while q * q <= n:
        while n % q == 0:
            out.add(q)
            n //= q
        q += 1
    if n > 1:
        out.add(n)
    return out


def prime_and_root(L):
    """The least prime l = k L + 1 above 2^30 and an element of order exactly L modulo l."""
    l = (2 ** 30 // L + 1) * L + 1
    while not is_prime(l):
        l += L
    pf = prime_factors(L)
    x = 2
    while True:
        g = pow(x, (l - 1) // L, l)
        if all(pow(g, L // q, l) != 1 for q in pf):
            return l, g
        x += 1


def mat_mul(A, B, l):
    return [[(A[0][0] * B[0][0] + A[0][1] * B[1][0]) % l, (A[0][0] * B[0][1] + A[0][1] * B[1][1]) % l],
            [(A[1][0] * B[0][0] + A[1][1] * B[1][0]) % l, (A[1][0] * B[0][1] + A[1][1] * B[1][1]) % l]]


EXPECT = {3: {121}, 4: {0}, 6: {121}, 7: {25}, 9: {1}, 14: {25}, 18: {1}, 8: {200, 72}, 12: {243, 147},
          28: {175}, 36: {3}}
ok_eq, ok_val, n_words, seen_values = True, True, 0, {}
for N in (3, 4, 6, 7, 8, 9, 12, 13, 14, 18, 28, 36):
    L = 2 * N if (2 * N) % 4 == 0 else 4 * N
    l, g = prime_and_root(L)
    im = pow(g, L // 4, l)                       # a square root of -1
    h = pow(g, L // (2 * N), l)                  # of order 2N: the half-angle of one step
    inv2 = pow(2, -1, l)
    frames = []
    for signs in product((1, -1), repeat=4):
        a, b, c, d = [e * inv2 for e in signs]
        frames.append([[(a + b * im) % l, (c + d * im) % l], [(-c + d * im) % l, (a - b * im) % l]])
    units = [m for m in range(1, N) if gcd(m, N) == 1]
    zN = h * h % l                               # of order N

    def t(m):
        return (pow(zN, m % N, l) + pow(zN, (-m) % N, l)) % l

    def letter(m):
        return [[pow(h, (-m) % (2 * N), l), 0], [0, pow(h, m % (2 * N), l)]]

    values = set()
    for a_, b_, c_ in product(units, repeat=3):
        Tf = (4 * (t(a_) + t(b_) + t(c_)) - t(a_) * t(b_) * t(c_)) % l
        for F in frames:
            V = [[1, 0], [0, 1]]
            for m in (a_, b_, c_, -a_, -b_, -c_):
                V = mat_mul(mat_mul(V, F, l), letter(m), l)
            ok_eq &= (8 * (V[0][0] + V[1][1])) % l == Tf
        n_words += 1
        sq = Tf * Tf % l
        if sq <= 1024:
            values.add(sq)
    seen_values[N] = sorted(values)
    if N in EXPECT:
        ok_val &= EXPECT[N] <= values
claim("O2", "at the eleven closing levels and at 13, for every triple of units and every third turn, 8 tr V from "
      "the twelve matrices modulo a prime l = 1 (mod lcm(4, 2N)) equals 4 e1 - e3; and the whole numbers of the "
      "theorem occur as (8 tr V)^2 at the closing levels", ok_eq and ok_val,
      f"{n_words:,} triples of units, sixteen frames each; squares at most 1024 seen modulo l, by level: {seen_values}")

failed = [n for n, ok in results if not ok]
print(f"{len(results) - len(failed)} of {len(results)} checks hold; failing: {failed}; runtime {time.time() - T0:.1f} s")
sys.exit(0 if not failed else 1)
