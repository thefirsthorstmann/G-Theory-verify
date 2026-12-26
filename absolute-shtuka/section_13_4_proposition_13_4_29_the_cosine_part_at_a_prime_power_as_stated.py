"""Proposition 13.4.29 and the paragraph after it, checked in the form the paper states them
(25 December 2026; a corrected version of section_13_4_proposition_13_4_29_the_cosine_part_at_a_prime_power.py,
which expected six-tuples with C = 0 at both 15 and 21, and read the weights in floating point).

At a level N = n or 2n with n odd, the cosine part is C = +- sum_c K(c) zeta_n^(v c), where K(c) is the sum of the
weights w(s) with l odd and s.m = c (mod n).  When n = q^e, the rational relations among the n-th roots of unity are
spanned by the sums over the cosets of the subgroup of order q, so C = 0 would make c -> K(c/v) constant on those
cosets and q would divide 16.

Pinned, all exact (integer weights read from the exponent of i; coordinates in Z[zeta_4N] by
section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py):
- the proof of Proposition 13.4.29: the weight is 1 for l = 1, on 24 sign vectors, and -1 for l = 3, on 8, so the
  weights with l odd sum to 16;
- for n = 3, 5, 7 and 9 the rational relations among the n-th roots of unity form a space of dimension n/q, spanned
  by the sums over the cosets of the subgroup of order q (exact rank);
- the paragraph after the proposition: C != 0 on every six-tuple of units at 3, 5, 6, 7, 9, 10, 14 and 18 (64, 4,096,
  64, 46,656, 46,656, 4,096, 46,656 and 46,656 six-tuples); at 15 the cosine part vanishes on 3,072 of the 262,144
  six-tuples of units, and at 21 on none of the 2,985,984.
"""
import itertools
import numpy as np
import sympy
from section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates import coords, units, IPOW, ELL, reduction_matrix

ok = True
# the weights with l odd, exactly: i^IPOW is real +-1 when l is odd
re_w = [[1, 0, -1, 0][int(IPOW[c] % 4)] for c in range(64)]
im_w = [[0, 1, 0, -1][int(IPOW[c] % 4)] for c in range(64)]
l1 = [c for c in range(64) if ELL[c] == 1]
l3 = [c for c in range(64) if ELL[c] == 3]
good = (len(l1), len(l3)) == (24, 8) and all(re_w[c] == 1 and im_w[c] == 0 for c in l1) \
    and all(re_w[c] == -1 and im_w[c] == 0 for c in l3) and sum(re_w[c] for c in l1 + l3) == 16
ok &= good
print(f"weight 1 on the {len(l1)} terms with l = 1 and -1 on the {len(l3)} with l = 3, sum 16: {good}")

# relations among the n-th roots of unity for prime powers
for n, q in ((3, 3), (5, 5), (7, 7), (9, 3)):
    R = reduction_matrix(n)
    Rs = sympy.Matrix(R.tolist())
    ker = Rs.T.nullspace()
    dim = len(ker)
    step = n // q
    cosets = [[1 if (c - a) % step == 0 else 0 for c in range(n)] for a in range(step)]
    span_ok = sympy.Matrix(cosets).rank() == dim and sympy.Matrix(cosets + [list(k) for k in ker]).rank() == dim
    good = dim == n // q and span_ok
    ok &= good
    print(f"n = {n}: relations of dimension {dim} = n/q, spanned by the {len(cosets)} coset sums of {q} terms each: {good}")

EXPECT = {3: (64, 0), 5: (4096, 0), 6: (64, 0), 7: (46656, 0), 9: (46656, 0), 10: (4096, 0), 14: (46656, 0),
          18: (46656, 0), 15: (262144, 3072), 21: (2985984, 0)}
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
    good = (total, zero) == EXPECT[N]
    ok &= good
    oddpart = N if N % 2 else N // 2
    print(f"N = {N:2d} (odd part {oddpart}): six-tuples {total}, with C = 0: {zero} (stated {EXPECT[N][1]} of {EXPECT[N][0]}): {good}")
print("ALL HOLD:", ok)
