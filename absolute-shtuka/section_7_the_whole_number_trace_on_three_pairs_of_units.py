"""Checks Theorem 7.5 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

The statement: for N >= 3 and units a, b, c in three distinct pairs, F = 4(t_a + t_b + t_c) - t_a t_b t_c, which is 8 tr V,
is rational exactly when N is 7, 9, 14 or 18. The lemmas of the case analysis in Section 7 (splitting; N/rad(N) is 1, 2,
3, 4 or 6; no prime from 11 on divides N) leave 42 candidate levels, the largest 1260.

Computed exactly, with whole-number coordinates modulo the cyclotomic polynomial:
- C0: the candidates are 42 levels, from 3 to 1260.
- C1: over the 42 candidates, 805,080 triples of distinct pairs of units (487,344 at level 1260, which has 144 pairs);
  F is rational only at 7, 9, 14 and 18, one triple each: (1, 2, 3) -5; (1, 2, 4) +1; (1, 3, 5) +5; (1, 5, 7) -1.
- C2: every level from 3 to 200, 2,774,761 triples, independently of the lemmas; rational only at 7, 9, 14 and 18.
- C3: at levels 9 and 18 the part of F on exponents prime to 3 is zero and the part on multiples of 3 is +1 and -1, the
  splitting lemma seen on the two solutions with a repeated prime.

The exact sweep of every level from 3 to 2000 and the computation at 2520 that Section 14 names are not part of this
program; see README.md. Exit status 0 when every check holds. Runtime about 10 seconds.
"""
import math, sys, time
import numpy as np, sympy as sp

OUT, TAGS = [], []
def claim(tag, text, ok):
    OUT.append(bool(ok)); TAGS.append(tag); print(f"{'HOLDS' if ok else 'FAILS'}  [{tag}] {text}")

X = sp.Symbol('x')
def units(N): return [u for u in range(1, N) if math.gcd(u, N) == 1]
def tables(N):
    """R[g] = x^g modulo the N-th cyclotomic polynomial, as whole-number coordinates on 1, x, ..., x^(d-1)."""
    ph = np.array([int(c) for c in sp.Poly(sp.cyclotomic_poly(N, X), X).all_coeffs()[::-1]], np.int64)
    d = len(ph) - 1
    R = np.zeros((N, d), np.int64); R[0, 0] = 1
    for g in range(1, N):
        v = np.zeros(d, np.int64); v[1:] = R[g - 1, :-1]
        top = R[g - 1, d - 1]
        if top: v -= top * ph[:d]
        R[g] = v
    return R, d
def rational_triples(N):
    """Every triple of distinct pairs of units a < b < c; F = 4(t_a + t_b + t_c) - (the four periods of the signed sums)."""
    R, d = tables(N); T = R + R[(-np.arange(N)) % N]
    reps = np.array([u for u in units(N) if u < N - u], np.int64); n = len(reps); out = []; tested = 0
    for i in range(n - 2):
        a = int(reps[i])
        for j in range(i + 1, n - 1):
            b = int(reps[j]); c = reps[j + 1:]
            v = 4 * (T[a] + T[b])[None, :] + 4 * T[c] - T[(a + b + c) % N] - T[(a + b - c) % N] - T[(a - b + c) % N] - T[(b + c - a) % N]
            tested += len(c)
            for k in np.nonzero(~v[:, 1:].any(axis=1))[0]: out.append((a, b, int(c[k]), int(v[k, 0])))
    return n, tested, out

rad = lambda N: math.prod(sp.primefactors(N))
cands = [N for N in range(3, 1261) if set(sp.primefactors(N)) <= {2, 3, 5, 7} and N // rad(N) in (1, 2, 3, 4, 6)]
print("       candidates:", cands)
claim("C0", "the levels from 3 on with prime factors among 2, 3, 5, 7 and N / rad(N) among 1, 2, 3, 4, 6 are 42, the largest 1260",
      len(cands) == 42 and max(cands) == 1260)

t0 = time.time(); res1 = {N: rational_triples(N) for N in cands}
hit1 = {N: r[2] for N, r in res1.items() if r[2]}
print(f"       C1: triples tested over the 42 candidates {sum(r[1] for r in res1.values())}; largest level 1260 has {res1[1260][0]} pairs, "
      f"{res1[1260][1]} triples; rational at {hit1}; {time.time() - t0:.0f} s")
claim("C1", "blind: over the 42 candidate levels the trace on three distinct pairs of units is rational only at 7, 9, 14, 18, one triple "
      "each, with values -5, 1, 5, -1",
      hit1 == {7: [(1, 2, 3, -5)], 9: [(1, 2, 4, 1)], 14: [(1, 3, 5, 5)], 18: [(1, 5, 7, -1)]})

t0 = time.time(); res2 = {N: rational_triples(N) for N in range(3, 201)}
hit2 = {N: r[2] for N, r in res2.items() if r[2]}
outside = [N for N in res2 if N not in cands and res2[N][0] >= 3]
print(f"       C2: levels 3..200: triples tested {sum(r[1] for r in res2.values())}; levels with three pairs or more outside the candidates "
      f"{len(outside)}, their triples {sum(res2[N][1] for N in outside)}; rational at {sorted(hit2)}; {time.time() - t0:.0f} s")
claim("C2", "blind: over every level from 3 to 200 the trace on three distinct pairs of units is rational only at 7, 9, 14, 18; no level "
      "outside the candidates shows one, as the lemmas predict",
      sorted(hit2) == [7, 9, 14, 18] and all(hit2[N] == hit1[N] for N in hit2))

ok3 = True
for N, (a, b, c) in ((9, (1, 7, 4)), (18, (1, 13, 7))):                # signs chosen so that a = b = c modulo 3
    R, d = tables(N)
    terms = [(4, g) for g in (a, -a, b, -b, c, -c)] + [(-1, sg * s) for s in (a + b + c, a + b - c, a - b + c, b + c - a) for sg in (1, -1)]
    part = lambda keep: sum(w * R[g % N] for w, g in terms if keep(g % 3))
    off, on = part(lambda r: r != 0), part(lambda r: r == 0)
    ok3 &= not off.any() and not on[1:].any() and int(on[0]) == {9: 1, 18: -1}[N] and len({a % 3, b % 3, c % 3}) == 1
claim("C3", "at levels 9 and 18 the part of the trace on exponents prime to 3 is zero and the part on multiples of 3 is the whole "
      "number, +1 and -1: the splitting lemma seen on the two solutions with a repeated prime", ok3)

failed = [tg for tg, ok in zip(TAGS, OUT) if not ok]
print(f"\n{sum(OUT)} of {len(OUT)} claims hold; failing: {failed}"); sys.exit(0 if all(OUT) else 1)
