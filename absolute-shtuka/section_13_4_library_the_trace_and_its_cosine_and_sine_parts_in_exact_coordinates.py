"""section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py -- batch exact arithmetic for the question whether the seventeen descriptions of subsection
13.4 are cases of one family (24 December 2026, 23:20 UTC).

Helper module for section_13_4_lemma_13_4_18_the_half_turns.py and section_13_4_propositions_13_4_19_to_13_4_25_the_inversion_and_the_characters.py, and for the programs of
Corollary 13.4.21 and Propositions 13.4.22, 13.4.29 and 13.4.35.

T(m) = 8 tr W(m), W(m) = F0 E(m_1) ... F0 E(m_6), F0 = (1+i)/2 [[1, 1], [i, -i]],
E(m) = diag(eta^-m, eta^m), eta = exp(i pi/N).  As in the function exponents of section_13_4_library_the_exact_decision_of_closing_in_cyclotomic_integers.py, expanding the trace over the
64 index sequences b = (b_0, ..., b_5) gives T(m) = sum_b zeta_K^(e_b(m)), K = 4N, with
e_b(m) = N (3 + sum_j A[b_(j-1)][b_j]) + 2 sum_j (2 b_j - 1) m_j  (mod K),  A = [[0, 0], [1, 3]].
The sign vector of the paper's Step 1 is s_j = 2 b_j - 1.  The cosine part C(m) is the sum over the
sequences with l odd, l = #{r : s_r != s_(r+3)}, and the sine part S(m) the sum over l even (Step 1 of
the proof of Theorem 7.3: the weights are +-1 for l odd and +-i for l even).

Exactness: an element sum_c f(c) zeta_K^c is reduced to its coordinates on 1, zeta, ..., zeta^(phi-1)
by an integer matrix R (row c = the coordinates of zeta^c, computed with Python integers from the
coefficients of Phi_K).  All products are int64 with entries far below 2^62 (asserted).  Two
elements are equal exactly when their coordinate vectors are equal.  The Galois automorphism
sigma_u : zeta_K -> zeta_K^u multiplies every exponent by u.
"""
from math import gcd
import numpy as np
import sympy

CODES = []
for code in range(64):
    b = [(code >> j) & 1 for j in range(6)]
    A = [[0, 0], [1, 3]]
    ipow = 3 + sum(A[b[j - 1]][b[j]] for j in range(6))
    s = [2 * bj - 1 for bj in b]
    ell = sum(1 for r in range(3) if s[r] != s[r + 3])
    CODES.append((code, ipow, s, ell))
SGN = np.array([c[2] for c in CODES], dtype=np.int64)          # 64 x 6
IPOW = np.array([c[1] for c in CODES], dtype=np.int64)         # 64
ELL = np.array([c[3] for c in CODES], dtype=np.int64)          # 64
PART = {'T': np.ones(64, dtype=bool), 'C': ELL % 2 == 1, 'S': ELL % 2 == 0}

_R = {}


def reduction_matrix(K):
    """K x phi(K) integer matrix: row c holds the coordinates of zeta_K^c (exact, Python ints)."""
    if K in _R:
        return _R[K]
    x = sympy.Symbol('x')
    coeffs = [int(a) for a in reversed(sympy.Poly(sympy.cyclotomic_poly(K, x), x).all_coeffs())]
    d = len(coeffs) - 1
    rows = []
    cur = [0] * d
    cur[0] = 1
    for c in range(K):
        rows.append(list(cur))
        # multiply by x and reduce modulo Phi_K (monic)
        top = cur[-1]
        nxt = [0] + cur[:-1]
        if top:
            for k in range(d):
                nxt[k] -= top * coeffs[k]
        cur = nxt
    R = np.array(rows, dtype=object)
    assert max(abs(int(v)) for v in R.ravel()) < 2 ** 20
    R = R.astype(np.int64)
    _R[K] = R
    return R


def units(N):
    return [m for m in range(1, N) if gcd(m, N) == 1]


def coords(M, N, u=1, part='T'):
    """Exact coordinates of sigma_u(X(m)) for every row m of the int array M (B x 6), X = T, C or S."""
    K = 4 * N
    R = reduction_matrix(K)
    M = np.asarray(M, dtype=np.int64)
    B = M.shape[0]
    E = (N * IPOW[None, :] + 2 * (M @ SGN.T)) % K                  # B x 64
    E = (u * E) % K
    counts = np.zeros((B, K), dtype=np.int64)
    rows = np.arange(B)
    for code in np.nonzero(PART[part])[0]:
        np.add.at(counts, (rows, E[:, code]), 1)
    out = counts @ R
    assert np.abs(out).max(initial=0) < 2 ** 40
    return out


def generators(K):
    """A generating set of (Z/K)^x, found greedily (exact)."""
    U = [u for u in range(1, K) if gcd(u, K) == 1]
    H = {1}
    gens = []
    for u in U:
        if u in H:
            continue
        gens.append(u)
        frontier = set(H)
        H = set(H)
        changed = True
        while changed:
            changed = False
            for h in list(H):
                for g in gens:
                    v = h * g % K
                    if v not in H:
                        H.add(v)
                        changed = True
        if len(H) == len(U):
            break
    assert len(H) == len(U)
    return gens


def crt_unit(K, n, mod_two_part, val_two, val_odd):
    """The unit u modulo K with u = val_two modulo mod_two_part and u = val_odd modulo n."""
    for u in range(1, K):
        if gcd(u, K) == 1 and u % mod_two_part == val_two % mod_two_part and u % n == val_odd % n:
            return u
    raise ValueError


def kron(d, u):
    """Kronecker symbol (d/u) for odd positive u (equal to the Jacobi symbol)."""
    assert u % 2 == 1 and u > 0
    return int(sympy.jacobi_symbol(d % u, u)) if u > 1 else 1


def squarefree(D):
    return all(e == 1 for e in sympy.factorint(D).values())


def fundamental_discriminant(D):
    return D if D % 4 == 1 else 4 * D


def read_list(path):
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                rows.append([int(x) for x in line.split()])
    return np.array(rows, dtype=np.int64)
