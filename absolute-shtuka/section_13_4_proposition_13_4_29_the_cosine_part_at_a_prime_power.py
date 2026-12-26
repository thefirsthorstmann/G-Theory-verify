"""The cosine part never vanishes when the odd part of the level is a power of one prime
(25 December 2026; Proposition 13.4.29: a uniform reason why S = 0 rather than C = 0 at 7 and 9).

Builds on Step 2 of the proof of Theorem 7.3: at a level N = N' or 2N' with N'
odd, the cosine part is C = +- sum_c K(c) zeta_(N')^(v c), where K counts the terms with l odd by the residue c of
their exponent, with weight +1 for l = 1 and -1 for l = 3, so that sum_c K(c) = 24 - 8 = 16.  When N' = q^e, the
only rational relations among the N'-th roots of unity are the sums over the cosets of the subgroup of order q,
so C = 0 would make K constant on those cosets and q would divide 16.

Pinned, all exact (coordinates in Z[zeta_4N] by section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py):
- the weights with l odd sum to 16 for the turning unit F0 (24 terms of weight +-1 with l = 1 and 8 with l = 3,
  the weight read from the exponent of i in section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py);
- for N' = 3, 5, 7, 9 the relations among the N'-th roots of unity form a space of dimension N'/q spanned by the
  coset sums, each with q terms (exact rank of the reduction matrix);
- C(m) != 0 for every six-tuple of units at the levels 3, 5, 6, 7, 9, 10, 14 and 18 (64, 4,096, 64, 46,656,
  46,656, 4,096, 46,656 and 46,656 tuples);
- at the levels 15 and 21, whose odd parts have two prime factors, C(m) = 0 for some tuples (counts printed), so
  the hypothesis on the odd part cannot be dropped from the argument.
(Corrected 25 December 2026, in the archive: C(m) = 0 occurs at 15, on 3,072 tuples, and at 21 on none.  The program
expects some tuples at both levels, so it prints ALL HOLD: False; the output is kept as printed.  The level 15
alone shows that the hypothesis cannot be dropped, as the paragraph after Proposition 13.4.29 states.)
"""
import itertools
import numpy as np
import sympy
from section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates import coords, units, IPOW, ELL, reduction_matrix

ok = True
# the weights with l odd: zeta_K^(N IPOW) = i^IPOW
w = [(1j) ** int(IPOW[c] % 4) for c in range(64)]
tot_odd = sum(w[c] for c in range(64) if ELL[c] % 2 == 1)
n1 = sum(1 for c in range(64) if ELL[c] == 1)
n3 = sum(1 for c in range(64) if ELL[c] == 3)
real_unit = all(abs(abs(w[c]) - 1) < 1e-12 and abs(w[c].imag) < 1e-12 for c in range(64) if ELL[c] % 2 == 1)
good = (n1, n3) == (24, 8) and real_unit and abs(abs(tot_odd) - 16) < 1e-12
ok &= good
print(f"terms with l = 1: {n1}, with l = 3: {n3}; their weights are +-1: {real_unit}; |sum of the weights| = {abs(tot_odd):.0f}")

# relations among the N'-th roots of unity for prime powers
for Np, q in ((3, 3), (5, 5), (7, 7), (9, 3)):
    R = reduction_matrix(Np)                      # Np x phi(Np): row c = coordinates of zeta^c
    Rs = sympy.Matrix(R.tolist())
    ker = Rs.T.nullspace()                        # vectors f with sum_c f(c) zeta^c = 0
    dim = len(ker)
    cosets = []
    step = Np // q
    for a in range(step):
        v = [1 if (c - a) % step == 0 else 0 for c in range(Np)]
        cosets.append(v)
    span_ok = sympy.Matrix(cosets).rank() == dim and sympy.Matrix(cosets + [list(k) for k in ker]).rank() == dim
    good = dim == Np // q and span_ok
    ok &= good
    print(f"N' = {Np}: relations of dimension {dim} = N'/q, spanned by the {len(cosets)} coset sums of {q} terms each: {span_ok}")

# C != 0 at the prime-power levels, and C = 0 somewhere at 15 and 21
for N in (3, 5, 6, 7, 9, 10, 14, 18, 15, 21):
    U = units(N)
    zero = 0
    total = 0
    batch = []

    def flush(batch):
        Mb = np.array(batch, dtype=np.int64)
        Cc = coords(Mb, N, part='C')
        return int(np.sum(np.all(Cc == 0, axis=1)))

    for m in itertools.product(U, repeat=6):
        batch.append(m)
        if len(batch) == 20000:
            zero += flush(batch)
            total += len(batch)
            batch = []
    if batch:
        zero += flush(batch)
        total += len(batch)
    oddpart = N if N % 2 else N // 2
    prime_power = len(sympy.factorint(oddpart)) == 1
    good = (zero == 0) if prime_power else (zero > 0)
    ok &= good
    print(f"N = {N:2d} (odd part {oddpart}, {'a prime power' if prime_power else 'two primes'}): tuples {total}, with C = 0: {zero}")
print("ALL HOLD:", ok)
