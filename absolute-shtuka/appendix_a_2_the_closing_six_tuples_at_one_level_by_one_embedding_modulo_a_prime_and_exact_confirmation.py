#!/usr/bin/env python3
"""Checks Propositions A.2.1 and A.2.2 and Table A.1 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026),
version 7, doi:10.5281/zenodo.25584453.

The statement. With the frame F0 and T = 8 tr W, W = F0 E_z(m_1) ... F0 E_z(m_6), a six-tuple of unit momenta closes
when kappa = T^2 is a whole number. For 3 <= N <= 120 this happens exactly at the seventeen levels of Theorem 7.9, with
the numbers of closing six-tuples and the values of kappa of Table A.1 (Proposition A.2.1); no six-tuple closes at 124,
128, 148, 164, 172, 188, 212, 236 or 244 (Proposition A.2.2).

The method. zeta is a primitive L-th root of unity, L = lcm(2N, 4); z = zeta^(L/2N) and i = zeta^(L/4). The letter of
the momentum m is 2 F0 E_z(m) = [[(1+i) z^-m, (1+i) z^m], [(-1+i) z^-m, (1-i) z^m]]; the product of six letters is 64 W,
so its trace is 8 T, and the square of that trace is 64 kappa. Rejection (Proposition A.1.3(ii)): a prime p = 1 modulo L
between 2^29 and 2^30 and an element g of order L modulo p give a ring homomorphism from Z[zeta] to the integers modulo
p; since a whole kappa lies between 0 and 256, a word whose image of (8 T)^2 is not one of 0, 64, ..., 16384 does not
close. Entries stay below 2^30, each product below 2^60 and each sum of four below 2^62, so 64-bit integers do not
overflow. Exact decision (Proposition A.1.3(i)): every word not rejected is decided in exact integers; the six letters
are multiplied in the group ring of the cyclic group of order L, the trace is reduced modulo the L-th cyclotomic
polynomial to its coordinates on the power basis, squared and reduced again, and the word closes when the square is a
whole multiple of 64. Representatives (Lemma A.1.5(i)): the first momentum runs over 1, and over 1 and N - 1 when 4
divides N; the units u with a lift equal to 1 modulo 4 act freely on the first momentum and preserve closing, kappa, the
rationality of T and complement halves, so every count is the count over the representatives times the order of that
group.

Usage: python3
appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py LEVEL FOLDER.
The program prints one line for the level and writes FOLDER/level_NNN.json: the prime and its element of order L, the
words screened and not rejected, the closing count, the counts with an irrational trace and with complement halves, the
values of kappa with their multiplicities, and the closing words with the first momentum on its representatives. It
prints and writes; it does not compare with Table A.1, which the second programs do with the files it writes
(data/appendix_a_2_first_program_results/). Runtime from under a second at the small levels to about 30 minutes at 244;
the levels from 3 to 120 take about 21 minutes in four processes.
"""
import sys, os, math, time, json
import numpy as np
from sympy import isprime, factorint, cyclotomic_poly, Symbol, Poly

x = Symbol("x")


def the_field_modulo_a_prime(N):
    L = math.lcm(2 * N, 4)
    k = (2 ** 30 - 2) // L
    while not isprime(k * L + 1): k -= 1
    p = k * L + 1
    assert 2 ** 29 < p < 2 ** 30 and (p - 1) % L == 0
    a = 2
    while True:
        g = pow(a, (p - 1) // L, p)
        if all(pow(g, L // r, p) != 1 for r in factorint(L)): break
        a += 1
    assert pow(g, L, p) == 1
    return L, p, g


def the_letters_modulo_p(N, L, p, g, U):
    z, i = pow(g, L // (2 * N), p), pow(g, L // 4, p)
    assert (i * i) % p == p - 1 and pow(z, N, p) == p - 1
    LT = np.zeros((len(U), 2, 2), dtype=np.int64)
    for k, m in enumerate(U):
        em, ep = pow(z, (-m) % (2 * N), p), pow(z, m, p)
        LT[k] = [[(1 + i) * em % p, (1 + i) * ep % p], [(i - 1) * em % p, (1 - i) * ep % p]]
    return LT


def the_reduction_by_the_cyclotomic_polynomial(L):
    c = [int(v) for v in Poly(cyclotomic_poly(L, x), x).all_coeffs()][::-1]
    n = len(c) - 1
    assert c[n] == 1
    low = np.array(c[:n], dtype=np.int64)
    R = np.zeros((n, L), dtype=np.int64); v = np.zeros(n, dtype=np.int64); v[0] = 1
    for k in range(L):
        R[:, k] = v
        top = int(v[n - 1]); v = np.roll(v, 1); v[0] = 0
        v = v - top * low
    assert v[0] == 1 and not v[1:].any()                   # zeta^L = 1
    return n, R


def decide_exactly(N, L, R, m):
    """The word's fate in exact integers: (closes, kappa, T is irrational)."""
    step, quarter = L // (2 * N), L // 4
    zero = np.zeros(L, dtype=np.int64); one = zero.copy(); one[0] = 1
    M = [[one.copy(), zero.copy()], [zero.copy(), one.copy()]]
    for mk in m:
        new = []
        for A, B in M:
            iA, iB = np.roll(A, quarter), np.roll(B, quarter)
            new.append([np.roll(A + iA - B + iB, -mk * step), np.roll(A + iA + B - iB, mk * step)])
        M = new
    t = R @ (M[0][0] + M[1][1])                              # coordinates of 8 T
    conv = np.convolve(t, t)
    assert conv.size <= L and np.abs(conv).max() < 2 ** 40
    sq = R[:, :conv.size] @ conv                             # coordinates of 64 T^2
    closes = (not sq[1:].any()) and int(sq[0]) % 64 == 0
    return closes, (int(sq[0]) // 64 if closes else None), bool(t[1:].any())


def run(N):
    t0 = time.time()
    U = [u for u in range(1, N) if math.gcd(u, N) == 1]; q = len(U)
    if N % 4 == 0: group, reps = [u for u in U if u % 4 == 1], [1, N - 1]
    else: group, reps = U, [1]
    assert len(group) * len(reps) == q
    L, p, g = the_field_modulo_a_prime(N)
    LT = the_letters_modulo_p(N, L, p, g, U)
    pair = np.matmul(LT[:, None], LT[None]) % p
    trip = (np.matmul(pair[:, :, None], LT[None, None]) % p).reshape(-1, 2, 2)      # index (a q + b) q + c
    Q00, Q01 = np.ascontiguousarray(trip[:, 0, 0]), np.ascontiguousarray(trip[:, 0, 1])
    Q10, Q11 = np.ascontiguousarray(trip[:, 1, 0]), np.ascontiguousarray(trip[:, 1, 1])
    buf, tmp = np.empty(q ** 3, dtype=np.int64), np.empty(q ** 3, dtype=np.int64)
    candidates = []
    for r in reps:
        base = U.index(r) * q * q
        for pi in range(base, base + q * q):
            a, b, c, d = int(Q00[pi]), int(Q01[pi]), int(Q10[pi]), int(Q11[pi])    # the prefix P
            np.multiply(Q00, a, out=buf)                                             # tr(P Q) = sum of P_ij Q_ji
            np.multiply(Q10, b, out=tmp); buf += tmp
            np.multiply(Q01, c, out=tmp); buf += tmp
            np.multiply(Q11, d, out=tmp); buf += tmp
            buf %= p
            buf *= buf
            buf %= p
            for h in np.nonzero(buf <= 16384)[0]:
                if int(buf[h]) % 64 == 0: candidates.append((pi, int(h)))
    screened = len(reps) * q ** 5
    n, R = the_reduction_by_the_cyclotomic_polynomial(L)
    def word(pi, h):
        idx = []
        for v in (pi, h):
            idx += [v // (q * q), (v // q) % q, v % q]
        return tuple(U[k] for k in idx)
    closing = with_halves = irrational = 0; hist = {}; closers = []
    for pi, h in candidates:
        m = word(pi, h)
        closes, kappa, irr = decide_exactly(N, L, R, m)
        if not closes: continue
        closers.append(m); closing += 1; irrational += irr
        with_halves += all((m[k] + m[k + 3]) % N == 0 for k in range(3))
        hist[kappa] = hist.get(kappa, 0) + 1
    w = len(group)
    return {"level": N, "units": q, "L": L, "p": p, "g": g, "order of the symmetry group": w,
            "representatives of the first momentum": reps, "words screened": screened,
            "words not rejected by step 1": len(candidates), "closing": closing * w,
            "with complement halves": with_halves * w, "closing with an irrational trace": irrational * w,
            "kappa": {str(k): v * w for k, v in sorted(hist.items())},
            "closing words with the first momentum on its representatives": closers,
            "seconds": round(time.time() - t0, 1)}


if __name__ == "__main__":
    N, out = int(sys.argv[1]), sys.argv[2]
    res = run(N)
    with open(os.path.join(out, f"level_{N:03d}.json"), "w") as f: json.dump(res, f)
    print(f"level {N:3d}: units {res['units']:3d} | screened {res['words screened']:.3e} | not rejected {res['words not rejected by step 1']:6d} | "
          f"closing {res['closing']:6d} | with complement halves {res['with complement halves']:3d} | irrational {res['closing with an irrational trace']:6d} | "
          f"kappa {res['kappa']} | {res['seconds']} s", flush=True)
