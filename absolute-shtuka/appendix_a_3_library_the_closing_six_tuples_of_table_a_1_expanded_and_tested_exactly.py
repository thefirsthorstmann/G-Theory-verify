#!/usr/bin/env python3
"""Checks no statement by itself; it is the helper module of appendix_a_3_second_program_the_case_c_lifts.py, the second
program of Theorem A.3.19 and Proposition A.4.5 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version
7, doi:10.5281/zenodo.25584453, and of appendix_a_4_the_lifts_that_satisfy_q.py and
appendix_a_4_the_prime_power_cases_flags_retested.py; run as a program, it writes the closing six-tuples and the hash
tables that appendix_a_3_second_program_the_case_c_lifts.py reads.

The statement. The closing six-tuples at the seventeen levels of Theorem 7.9, with the counts and the values of kappa of
Table A.1.

The method. The object, in the letter of the text: E_z(m) = diag(zeta_2N^(-m), zeta_2N^m), the frame F0 = (1/2)(I + i sx
+ i sy + i sz), T = 8 tr F0 E_z(m_1) ... F0 E_z(m_6), closing when kappa = T^2 is a whole number. This file uses its own
statement of the 64-term form of Lemma A.1.1: T = sum over s in {+1,-1}^6 of zeta_4N^(2 s.m + N k(s)), with k(s) = P(s)
- 1 + 2 C(s) modulo 4, P(s) the number of +1 entries, C(s) the number of cyclically adjacent pairs of +1 entries. The
form is first compared with the matrix product in floating point on seeded words, a check of the transcription; the
identity itself is Lemma A.1.1.

1. The result files of the first program of Proposition A.2.1 (data/appendix_a_2_first_program_results/) list the
closing six-tuples with first momentum 1 (and N - 1 when 4 divides N) and name the group used: the units u modulo N with
a lift prime to L = lcm(2N, 4) and equal to 1 modulo 4 (all units when N is odd or twice odd; the units equal to 1
modulo 4 when 4 divides N). This file expands the lists under that group by its own code and compares the counts with
Table A.1.

2. Every expanded six-tuple is tested exactly: T^2 is computed as a sum of 4096 powers of zeta_4N, reduced modulo the
4N-th cyclotomic polynomial on the power basis, and is rational exactly when every coordinate but the first is zero.
kappa is read off and compared with the result files by value.

3. For the lift program the six-tuples are written out, one per line, with two 64-bit linear functionals of the reduced
power basis at level M (the hash tables used for exact rejection), drawn from a seeded generator.

Usage: python3 appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly.py
OUTPUT_FOLDER. One line per level and a last line HOLDS or FAILS; exit status 0 when every level holds and 1 otherwise.
Runtime about 1 minute. The folder data/appendix_a_3_the_closing_six_tuples_of_table_a_1_and_hash_tables/ holds the
files of a run.
"""
import sys, os, json, math, random
from collections import Counter
import numpy as np
from sympy import cyclotomic_poly, Symbol, Poly, totient

AUDIT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data",
                     "appendix_a_2_first_program_results")
LEVELS = [3, 4, 6, 7, 8, 9, 12, 14, 18, 20, 28, 36, 44, 52, 60, 68, 84]
STATED = {3: 32, 4: 64, 6: 32, 7: 48, 8: 1280, 9: 48, 12: 4096, 14: 48, 18: 48, 20: 19072, 28: 18432,
          36: 17280, 44: 3840, 52: 14592, 60: 14592, 68: 6144, 84: 10752}

SIGNS = [tuple(1 if (b >> j) & 1 else -1 for j in range(6)) for b in range(64)]


def k_of(s):
    P = sum(1 for v in s if v == 1)
    C = sum(1 for j in range(6) if s[j - 1] == 1 and s[j] == 1)
    return (P - 1 + 2 * C) % 4


KS = [k_of(s) for s in SIGNS]


def reduction_table(n):
    """Row e = coordinates of x^e modulo Phi_n on 1, x, ..., x^(phi-1), exact integers."""
    x = Symbol("x")
    phi = int(totient(n))
    coeffs = [int(c) for c in Poly(cyclotomic_poly(n, x), x).all_coeffs()[::-1]]  # a_0..a_phi
    assert len(coeffs) == phi + 1 and coeffs[-1] == 1
    R = np.zeros((n, phi), dtype=object)
    cur = [0] * phi
    for e in range(n):
        if e < phi:
            cur = [0] * phi
            cur[e] = 1
        else:
            top = cur[-1]
            nxt = [0] + cur[:-1]
            for i in range(phi):
                nxt[i] -= top * coeffs[i]
            cur = nxt
        R[e, :] = cur
    return R.astype(np.int64), phi


def exponents(m, N):
    n = 4 * N
    return [(2 * sum(s[j] * m[j] for j in range(6)) + N * KS[i]) % n for i, s in enumerate(SIGNS)]


def kappa_exact(words, N, R):
    """Exact T^2 for each word; returns list of kappa (int) or None when T^2 is not rational."""
    n = 4 * N
    out = []
    W = np.array([exponents(m, N) for m in words], dtype=np.int64)  # words x 64
    for start in range(0, len(W), 2000):
        blk = W[start:start + 2000]
        sq = (blk[:, :, None] + blk[:, None, :]).reshape(len(blk), -1) % n
        cnt = np.zeros((len(blk), n), dtype=np.int64)
        rows = np.repeat(np.arange(len(blk)), sq.shape[1])
        np.add.at(cnt, (rows, sq.ravel()), 1)
        red = cnt @ R
        for r in red:
            out.append(int(r[0]) if not r[1:].any() else None)
    return out


def matrix_trace(m, N):
    z = np.exp(1j * np.pi / N)
    F0 = 0.5 * np.array([[1 + 1j, 1 + 1j], [-1 + 1j, 1 - 1j]])
    W = np.eye(2, dtype=complex)
    for mj in m:
        W = W @ F0 @ np.diag([z ** (-mj), z ** mj])
    return 8 * np.trace(W)


def form_value(m, N):
    zz = np.exp(2j * np.pi / (4 * N))
    return sum(zz ** e for e in exponents(m, N))


def group_of(N):
    return [u for u in range(1, N) if math.gcd(u, N) == 1 and (N % 4 != 0 or u % 4 == 1)]


def main(out):
    os.makedirs(out, exist_ok=True)
    rng = random.Random(20261221)
    worst = 0.0
    for N in (3, 7, 12, 20, 60, 84, 128, 340):
        units = [u for u in range(1, 2 * N) if math.gcd(u, N) == 1]
        for _ in range(30):
            m = [rng.choice(units) for _ in range(6)]
            worst = max(worst, abs(matrix_trace(m, N) - form_value(m, N)))
    print(f"64-term form against the matrix product, 240 seeded words at 8 levels: largest difference {worst:.2e}")
    assert worst < 1e-9
    hashes = [[rng.getrandbits(64) for _ in range(400)] for _ in range(2)]
    allok = True
    for N in LEVELS:
        d = json.load(open(os.path.join(AUDIT, f"level_{N:03d}.json")))
        reps = [tuple(w) for w in d["closing words with the first momentum on its representatives"]]
        G = group_of(N)
        words = sorted({tuple((u * x) % N for x in m) for m in reps for u in G})
        R, phi = reduction_table(4 * N)
        ks = kappa_exact(words, N, R)
        notclosing = sum(1 for k in ks if k is None)
        kc = Counter(k for k in ks if k is not None)
        audit_k = {int(a): b for a, b in d["kappa"].items()}
        ok = (len(words) == STATED[N] == d["closing"]) and notclosing == 0 and dict(kc) == audit_k
        allok &= ok
        print(f"level {N:3d}: {len(reps):5d} representatives, expanded {len(words):6d} (stated {STATED[N]}), "
              f"not closing {notclosing}, kappa {dict(sorted(kc.items()))} {'HOLDS' if ok else 'FAILS'}")
        with open(os.path.join(out, f"closing_words_at_{N:03d}.txt"), "w") as f:
            for w in words:
                f.write(" ".join(map(str, w)) + "\n")
        n = 4 * N
        with open(os.path.join(out, f"hash_tables_at_{N:03d}.txt"), "w") as f:
            for h in hashes:
                vals = [int(sum(int(R[e, i]) * h[i] for i in range(phi)) % (1 << 64)) for e in range(n)]
                f.write(" ".join(map(str, vals)) + "\n")
    print("Table A.1, the closing six-tuples expanded and tested exactly:", "HOLDS" if allok else "FAILS")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
