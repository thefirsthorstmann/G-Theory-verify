"""Checks Lemma 6.6 and Theorem 7.3 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

Exact arithmetic in Z[zeta_L], L = lcm(2N, 4), at the four admitted levels.
- Theorem 7.3 (output label T4.3): at each of the levels 7, 9, 14 and 18, with the turning unit F0 = (I + i sx + i sy +
  i sz)/2 as frame, exactly 48 of the 6^6 = 46,656 six-tuples of unit momenta give a word whose invariant kappa = (8 tr V)^2
  is a whole number; they are the tuples with complement halves and one momentum from each complement pair, and kappa is
  25, 1, 25, 1.
- Lemma 6.6 (output label L3.6): for every admitted (N, b), every third turn F and every unit a, the sixth power of the
  twist equals +V at levels 7 and 9 and -V at 14 and 18, where V is the step written with exact negatives.

Method: elements of Z[zeta_L] are integer vectors in Z[x]/(x^L - 1); products are cyclic convolutions; comparisons and
rationality are decided after exact reduction modulo the cyclotomic polynomial Phi_L. The letters are doubled, 2 F Ez(m),
so every entry is integral. The step V of the paper is written U in the output. Exit status 0 when every check holds.
Runtime about 10 seconds.
"""
import itertools, math, sys, time
import numpy as np
import sympy as sp

ADM = {7: (3, 5), 9: (2, 5), 14: (3, 5), 18: (5, 11)}
KAPPA = {7: 25, 9: 1, 14: 25, 18: 1}
OK = True


def claim(tag, text, ok):
    global OK
    OK &= bool(ok)
    print(("HOLDS " if ok else "FAILS ") + f"[{tag}] {text}")


def reduction_matrix(L):
    """Row k: the coefficients of x^k modulo Phi_L, in the basis 1, x, ..., x^(d-1)."""
    x = sp.symbols('x')
    phi = [int(c) for c in sp.Poly(sp.cyclotomic_poly(L, x), x).all_coeffs()[::-1]]
    d = len(phi) - 1
    R = np.zeros((L, d), dtype=np.int64)
    cur = [1] + [0] * (d - 1)
    for k in range(L):
        R[k] = cur
        top = cur[-1]
        cur = [0] + cur[:-1]
        for i in range(d):
            cur[i] -= top * phi[i]
    return R


def el(L, terms):
    a = np.zeros(L, dtype=np.int64)
    for c, e in terms:
        a[e % L] += c
    return a


def circ(a):
    L = len(a)
    return np.stack([np.roll(a, k) for k in range(L)])      # p @ circ(a) = p * a in Z[x]/(x^L - 1)


def third_turns():
    """The eight third turns (+-1 +- i sx +- i sy +- i sz)/2 up to sign, doubled: entries as (coef, power of i) pairs."""
    out = []
    for sx, sy, sz in itertools.product((1, -1), repeat=3):
        # 2F = I + i(sx X + sy Y + sz Z) = [[1 + i sz, i sx + sy], [i sx - sy, 1 - i sz]]
        out.append(((sx, sy, sz), [[[(1, 0), (sz, 1)], [(sx, 1), (sy, 0)]],
                                   [[(sx, 1), (-sy, 0)], [(1, 0), (-sz, 1)]]]))
    return out


def letter(L, N, F2, m):
    """2 F Ez(m) with Ez(m) = diag(zeta_2N^-m, zeta_2N^m), as a 2 x 2 array of elements of Z[x]/(x^L - 1)."""
    s, q = L // (2 * N), L // 4                             # zeta_2N = zeta_L^s, i = zeta_L^q
    M = np.zeros((2, 2, L), dtype=np.int64)
    for r in range(2):
        for c in range(2):
            e = -m * s if c == 0 else m * s
            M[r, c] = el(L, [(coef, ip * q + e) for coef, ip in F2[r][c]])
    return M


def mat_mul(P, M):
    """Batch product P (n, 2, 2, L) times one matrix M (2, 2, L)."""
    C = [[circ(M[j, k]) for k in range(2)] for j in range(2)]
    out = np.zeros_like(P)
    for i in range(2):
        for k in range(2):
            out[:, i, k] = P[:, i, 0] @ C[0][k] + P[:, i, 1] @ C[1][k]
    return out


def square_cyclic(t):
    L = t.shape[1]
    sq = np.zeros_like(t)
    for k in range(L):
        sq += t[:, k:k + 1] * np.roll(t, k, axis=1)
    return sq


t0 = time.time()
F0 = third_turns()[0][1]                                    # (1, 1, 1): the turning unit (I + i sx + i sy + i sz)/2

# ------------------------------------------------------------------ Theorem 4.3: all 46,656 six-tuples, exact
for N in (7, 9, 14, 18):
    L = (2 * N * 4) // math.gcd(2 * N, 4)
    R = reduction_matrix(L)
    units = [u for u in range(1, N) if math.gcd(u, N) == 1]
    assert len(units) == 6
    LET = {m: letter(L, N, F0, m) for m in units}
    P = np.zeros((1, 2, 2, L), dtype=np.int64)
    P[0, 0, 0, 0] = P[0, 1, 1, 0] = 1
    tuples = [()]
    for depth in range(6):
        P = np.concatenate([mat_mul(P, LET[m]) for m in units])
        tuples = [t + (m,) for m in units for t in tuples]
    assert P.shape[0] == 6 ** 6 == 46656 and len(tuples) == 46656
    tr = P[:, 0, 0] + P[:, 1, 1]                            # the trace of 64 x the word
    red = square_cyclic(tr) @ R                             # (tr of 64 x word)^2, reduced modulo Phi_L
    closes = (red[:, 1:] == 0).all(axis=1) & (red[:, 0] % 64 == 0)
    kap = red[:, 0] // 64                                   # kappa = (8 tr word)^2 = (tr of 64 x word)^2 / 64
    pair = lambda v: min(v % N, (-v) % N)
    expected = {t for t in tuples
                if all((t[j + 3] + t[j]) % N == 0 for j in range(3)) and len({pair(v) for v in t[:3]}) == 3}
    found = {tuples[k] for k in np.flatnonzero(closes)}
    kappas = {int(kap[k]) for k in np.flatnonzero(closes)}
    claim(f"T4.3 N={N}", f"{int(closes.sum())} of 46,656 six-tuples close; they are the {len(expected)} with complement "
          f"halves and one momentum from each pair; kappa = {sorted(kappas)}",
          len(found) == 48 and found == expected and kappas == {KAPPA[N]})

# ------------------------------------------------------------------ Lemma 3.6: the sixth power of the twist, exact
for N, bs in ADM.items():
    L = (2 * N * 4) // math.gcd(2 * N, 4)
    R = reduction_matrix(L)
    signs = set()
    good = True
    for b in bs:
        bb = next(x for x in range(L) if x % N == b % N and x % 4 == 1)
        for (sg, F2) in third_turns():
            for a in (u for u in range(1, N) if math.gcd(u, N) == 1):
                n = [(pow(bb, j, 2 * N) * a) % (2 * N) for j in range(6)]
                r = [(a * pow(b, j, N)) % N for j in range(3)]
                mU = r + [-x for x in r]                    # exact negatives in the second half
                W = np.zeros((1, 2, 2, L), dtype=np.int64); W[0, 0, 0, 0] = W[0, 1, 1, 0] = 1
                V = W.copy()
                for j in range(6):
                    W = mat_mul(W, letter(L, N, F2, n[j]))
                    V = mat_mul(V, letter(L, N, F2, mU[j]))
                Wr = W.reshape(4, L) @ R
                Vr = V.reshape(4, L) @ R
                if (Wr == Vr).all():
                    signs.add(1)
                elif (Wr == -Vr).all():
                    signs.add(-1)
                else:
                    good = False
    want = {1} if N % 2 else {-1}
    claim(f"L3.6 N={N}", f"Phi^6 = {'+' if signs == {1} else '-' if signs == {-1} else '?'}U for both generators, "
          f"all eight third turns and every unit a", good and signs == want)

print(f"({time.time() - t0:.1f} s)")
print("ALL HOLD" if OK else "SOMETHING FAILS")
sys.exit(0 if OK else 1)
