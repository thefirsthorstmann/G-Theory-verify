#!/usr/bin/env python3
"""Checks Proposition A.2.1 and Table A.1 at the levels from 3 to 30 of C. Horstmann, "The Absolute Shtuka on Discrete
Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. For 3 <= N <= 120 a six-tuple of unit momenta closes exactly when N is one of the seventeen levels of
Theorem 7.9, and the numbers of closing six-tuples, of those with an irrational trace and of those with complement
halves, and the values of kappa with their multiplicities, are those of Table A.1 (Proposition A.2.1). This program, a
second program that shares no code with the first, decides every six-tuple with m_1 = 1 at every level from 3 to 30, and
every six-tuple at the levels to 30 with phi(N) <= 12.

The method. Each value T is held by its integer coordinates on the power basis of Z[zeta_L], L = lcm(4, 2N), and decided
by Proposition A.1.3(i) (helper module appendix_a_2_second_program_library_the_exact_decision_by_galois_coordinates.py).
At each level from 3 to 30 the six-tuples with m_1 = 1 are decided; the closing count, the count with an irrational
trace, the count with complement halves and the distribution of kappa, each times phi(N), are compared with the result
files of the first program (data/appendix_a_2_first_program_results/level_NNN.json). At every level to 30 with phi(N)^6
<= 3,000,000 every six-tuple is decided with no symmetry used, and each total is compared with phi(N) times the count
with m_1 = 1. The program also tests, at 20 and 28, the images of the closing six-tuples with m_1 = 1 under every unit
modulo N; at every level 4 | N <= 30, the sign change e = (-1, -1, 1, -1, -1, 1), which carries the closing six-tuples
with m_1 = 1 onto those with m_1 = N - 1; and, on 40 seeded words at each of 7, 12, 20, 36, 44, 60 and 84, the
conjugates sigma_u(T(m)) = T(u m) for u = 1 modulo 4 and T(-u m) for u = 3 modulo 4, coordinate by coordinate at every
unit u modulo L, with T(e m) = T(m) and, for even N, T(-m) = T(m + (N/2)(1, ..., 1)).

Integer arithmetic throughout. Usage: python3
appendix_a_2_second_program_every_word_to_30_the_first_momentum_and_the_conjugates.py. It prints PASS or FAIL for each
check and a last line ALL True when every check passes; the exit status is 0 in either case. Runtime about 2 minutes.
"""
import json, math, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import appendix_a_2_second_program_library_the_exact_decision_by_galois_coordinates as X

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "appendix_a_2_first_program_results")
res = []
def say(ok, text):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + text, flush=True)

def tally(N, gen, total, chunk=1 << 15):
    """Decide every word produced by gen(start, stop) for 0 <= start < total; return counts and the closing words."""
    nclose = nirr = nch = 0; hist = {}; closing = []
    for a in range(0, total, chunk):
        w = gen(a, min(total, a + chunk))
        cl, ra = X.decide(N, w)
        if cl.any():
            wc = w[cl]; closing.append(wc)
            kap, whole = X.kappa_exact(N, wc)
            assert whole.all()
            for k in kap: hist[int(k)] = hist.get(int(k), 0) + 1
            nclose += int(cl.sum()); nirr += int((cl & ~ra).sum()); nch += int(X.complement_halves(N, wc).sum())
    closing = np.vstack(closing) if closing else np.zeros((0, 6), dtype=np.int64)
    return nclose, nirr, nch, hist, closing

t0 = time.time()
first_lists = {}
for N in range(3, 31):
    d = json.load(open(os.path.join(RES, "level_%03d.json" % N)))
    f = len(X.units(N))
    a = time.time()
    c1, i1, h1, k1, W1 = tally(N, lambda s, e: X.words_with_first(N, 1, s, e), f ** 5)
    first_lists[N] = W1
    exp = (d["closing"], d["closing with an irrational trace"], d["with complement halves"], {int(k): v for k, v in d["kappa"].items()})
    got = (f * c1, f * i1, f * h1, {k: f * v for k, v in k1.items()})
    say(got == exp, "level %2d: m_1 = 1 words %9d, closing %5d; times phi = %d: closing %d, irrational %d, complement halves %d, kappa %s | file %s | %.1f s"
        % (N, f ** 5, c1, f, got[0], got[1], got[2], got[3], exp[:3], time.time() - a))
    if f ** 6 <= 3_000_000:
        a = time.time()
        c, i, h, k, W = tally(N, lambda s, e: X.all_words(N, s, e), f ** 6)
        say((c, i, h, k) == exp and (c, i, h, k) == got, "level %2d: every one of the %d six-tuples, no symmetry: closing %d, irrational %d, complement halves %d | %.1f s"
            % (N, f ** 6, c, i, h, time.time() - a))

# the unit multipliers and the sign change at 20 and 28
for N, expect in ((20, (2384, 720)), (28, (1536, 1152))):
    W = first_lists[N]
    kap0, _ = X.kappa_exact(N, W)
    line = []
    ok = len(W) == expect[0]
    for u in X.units(N):
        img = (u * W) % N
        cl, _ = X.decide(N, img)
        if u % 4 == 1:
            kap, whole = X.kappa_exact(N, img)
            ok &= bool(cl.all()) and bool((kap == kap0).all())
        else:
            ok &= int((~cl).sum()) == expect[1]
        line.append("%d:%d" % (u, int((~cl).sum())))
    say(ok, "level %d: %d closing words with m_1 = 1; non-closing images under each unit (u:count) %s" % (N, len(W), " ".join(line)))

E = np.array([-1, -1, 1, -1, -1, 1], dtype=np.int64)
for N in range(4, 31, 4):
    W = first_lists[N]
    f = len(X.units(N))
    cN, iN, hN, kN, WN = tally(N, lambda s, e: X.words_with_first(N, N - 1, s, e), f ** 5)
    img = (W * E) % N
    same_set = set(map(tuple, img.tolist())) == set(map(tuple, (WN % N).tolist()))
    ok = same_set
    if len(W):
        c1, r1 = X.decide(N, W); c2, r2 = X.decide(N, img)
        k1, _ = X.kappa_exact(N, W); k2, _ = X.kappa_exact(N, img)
        ok &= bool(c2.all()) and bool((r1 == r2).all()) and bool((k1 == k2).all()) and bool((X.complement_halves(N, W) == X.complement_halves(N, img)).all())
    say(ok, "level %2d: the sign change carries the %d closing words with m_1 = 1 onto the %d with m_1 = N - 1, kappa, rationality and complement halves kept" % (N, len(W), len(WN)))

# the conjugate formula, the sign change on words, and T(-m) = T(m + N/2) at even N
rng = np.random.default_rng(20261223)
for N in (7, 12, 20, 36, 44, 60, 84):
    U = np.array(X.units(N)); L = math.lcm(4, 2 * N)
    W = U[rng.integers(0, len(U), size=(40, 6))]
    base = X.coordinates(N, W)
    ok = True
    for u in X.units(L):
        lhs = X.sigma_coordinates(N, W, u)
        rhs = X.coordinates(N, (u * W) if u % 4 == 1 else (-u * W))
        ok &= bool((lhs == rhs).all())
    ok_e = bool((X.coordinates(N, W * E) == base).all())
    ok_h = True
    if N % 2 == 0:
        ok_h = bool((X.coordinates(N, -W) == X.coordinates(N, W + N // 2)).all())
    say(ok and ok_e and ok_h, "level %2d: sigma_u(T(m)) = T(+-u m) at all %d units modulo %d; T(e m) = T(m); %s on 40 seeded words"
        % (N, len(X.units(L)), L, "T(-m) = T(m + N/2)" if N % 2 == 0 else "(N odd)"))
print("ALL", all(res), sum(res), "of", len(res), "| %.1f s" % (time.time() - t0))
