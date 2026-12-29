"""28 December 2026 (UTC). The test at the level of words, run after the predictions were registered.
For N = 36, 60, 84 and EVERY six-tuple m of unit momenta modulo N (12^6, 16^6, 24^6 words):
 (1) W = F0 E(m_1) ... F0 E(m_6) is formed from the matrices of the definition, F0 = (1/2)(1 + i)[[1, 1], [i, -i]] and
     E(m) = diag(eta^-m, eta^m), eta = exp(i pi / N), in double precision; T = 8 tr W and kappa = T^2. A word whose
     kappa lies farther than 1e-6 from every whole number does not close (the rounding error of 64 terms of modulus
     1 is below 1e-11). The least such distance among the rejected words is printed.
 (2) every word not rejected is decided exactly: T = -i tr(prod_j A E(m_j)) with A = [[1, 1], [i, -i]] is expanded
     over the 64 index sequences into 64 roots of unity of order dividing 4N, T^2 is formed as a polynomial with
     whole coefficients modulo x^(4N) - 1 and reduced modulo the cyclotomic polynomial Phi_4N; the word closes
     exactly when only the constant coordinate is left, which is kappa. The expansion is compared with (1).
 (3) the numbers of closing words by kappa are compared with 64 times the numbers of closing pairs by |F^2| of
     section_13_4_the_octave_product_the_levels_36_60_and_84_every_pair_on_unit_classes_at_9_15_and_21 (the file given as the first argument), and with the data of
     20 December, typed in below."""
import sys, cmath
from itertools import product
from collections import Counter
from math import gcd, isqrt
import numpy as np
def polydiv_exact(a, b):
    a = a[:]; q = [0] * (len(a) - len(b) + 1)
    for i in range(len(a) - len(b), -1, -1):
        q[i] = a[i + len(b) - 1]
        for j, c in enumerate(b): a[i + j] -= q[i] * c
    assert not any(a)
    return q
def cyclotomic(n, memo={}):
    if n not in memo:
        p = [-1] + [0] * (n - 1) + [1]
        for dv in range(1, n):
            if n % dv == 0: p = polydiv_exact(p, cyclotomic(dv))
        memo[n] = p
    return memo[n]
def reduction_matrix(n):
    phi = cyclotomic(n); deg = len(phi) - 1; rows = []; cur = [1] + [0] * (deg - 1)
    for r in range(n):
        rows.append(cur[:]); top = cur[-1]; cur = [0] + cur[:-1]
        for j in range(deg): cur[j] -= top * phi[j]
    return np.array(rows, dtype=np.int64)
LAB = {36: (17280, 10368, [1, 3, 9, 25, 27, 75, 147, 169, 225]), 60: (14592, 6912, [1, 3, 5, 25, 45, 81]),
       84: (10752, 4608, {1: 2304, 9: 768, 25: 3072, 63: 4608})}
pairs = {9: Counter(), 15: Counter(), 21: Counter()}
for line in open(sys.argv[1]):
    if not line.startswith("#"):
        f = line.split(); pairs[int(f[0])][abs(int(f[9]))] += 1
SEQ = list(product((0, 1), repeat=6))
for N in (36, 60, 84):
    L = 4 * N; U = [u for u in range(1, N) if gcd(u, N) == 1]; nu = len(U)
    eta = cmath.exp(1j * cmath.pi / N); F0 = 0.5 * (1 + 1j) * np.array([[1, 1], [1j, -1j]])
    letter = {m: F0 @ np.diag([eta ** (-m), eta ** m]) for m in U}
    triples = list(product(U, repeat=3)); P3 = np.array([letter[a] @ letter[b] @ letter[c] for a, b, c in triples])
    X = P3.reshape(-1, 4); Y = P3.transpose(0, 2, 1).reshape(-1, 4).T.copy()
    cand = []; mindist = 9.0; maxim = 0.0; step = 256
    for lo in range(0, len(triples), step):
        Tm = 8 * (X[lo:lo + step] @ Y); maxim = max(maxim, float(np.abs(Tm.imag).max()))
        kap = Tm.real ** 2; dist = np.abs(kap - np.rint(kap)); near = dist < 1e-6
        if (~near).any(): mindist = min(mindist, float(dist[~near].min()))
        for r, c in zip(*np.nonzero(near)): cand.append((triples[lo + r] + triples[c], float(Tm.real[r, c])))
    print("\nlevel %d: %d units, %d words; largest |Im T|: %.1e; not rejected: %d; least distance of kappa from a whole number among the rejected: %.3e" % (N, nu, nu ** 6, maxim, len(cand), mindist))
    RED = reduction_matrix(L); deg = RED.shape[1]
    expA = [[0, 0], [N, 3 * N]]; base = []; sign = []
    for b in SEQ:
        base.append((3 * N + sum(expA[b[j - 1]][b[j]] for j in range(6))) % L); sign.append([2 * x - 1 for x in b])
    base = np.array(base, dtype=np.int64); sign = np.array(sign, dtype=np.int64)
    roots = np.exp(2j * np.pi * np.arange(L) / L); kappa = Counter(); notclosing = 0; worst = 0.0; cache = {}
    for m, Tfloat in cand:
        e = (base + 2 * (sign @ np.array(m, dtype=np.int64))) % L; c = np.bincount(e, minlength=L).astype(np.int64)
        worst = max(worst, abs(complex(c @ roots) - Tfloat)); key = c.tobytes()
        if key not in cache:
            sq = np.convolve(c, c); fold = sq[:L].copy(); fold[:L - 1] += sq[L:]; co = fold @ RED
            cache[key] = int(co[0]) if not co[1:].any() else None
        if cache[key] is None: notclosing += 1
        else: kappa[cache[key]] += 1
    closing = sum(kappa.values()); irr = sum(v for k, v in kappa.items() if isqrt(k) ** 2 != k)
    print("  decided exactly: %d close, %d do not; largest difference between the exact expansion and the matrix product: %.1e" % (closing, notclosing, worst))
    print("  closing words by kappa:", dict(sorted(kappa.items())), "| with kappa not a square (irrational trace):", irr)
    want = {k: 64 * v for k, v in sorted(pairs[N // 4].items())}
    print("  64 x the closing pairs by |F^2| (section_13_4_the_octave_product_the_levels_36_60_and_84_every_pair_on_unit_classes_at_9_15_and_21):", want, "| equal:", want == dict(sorted(kappa.items())))
    lab = LAB[N]
    labk = lab[2] if isinstance(lab[2], list) else sorted(lab[2])
    print("  the data of 20 December: closing %d, irrational %d, values of kappa %s | equal: %s" % (lab[0], lab[1], labk, (closing, irr, sorted(kappa)) == (lab[0], lab[1], labk)))
    if isinstance(lab[2], dict): print("  the numbers of words of 20 December by kappa at this level:", lab[2], "| equal:", lab[2] == dict(kappa))
