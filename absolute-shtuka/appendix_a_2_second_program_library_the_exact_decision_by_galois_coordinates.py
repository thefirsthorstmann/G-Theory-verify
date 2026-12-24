"""Checks nothing by itself; it is the helper module of
appendix_a_2_second_program_every_word_to_30_the_first_momentum_and_the_conjugates.py,
appendix_a_2_second_program_the_closing_levels_above_30_and_level_63.py and
appendix_a_2_second_program_the_closing_words_from_3_to_120_and_the_nine_further_levels_redecided.py, part of the
programs of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

It decides closing exactly, by Proposition A.1.3(i), and no floating-point value decides anything. By Lemma A.1.1, T = 8
tr F0 E_z(m_1) ... F0 E_z(m_6) = sum over s of gamma(s) eta^(s.m), with gamma(s) = i^K(s), K(s) = P(s) - 1 + 2 C(s)
modulo 4 and eta = zeta_2N. With L = lcm(4, 2N) the term of s is zeta_L^(a_s), a_s = (L/4) K(s) + (L/2N) s.m modulo L.
An element sum_j c_j zeta_L^j is held by its integer coordinates on the power basis 1, zeta_L, ..., zeta_L^(phi(L)-1),
obtained with the matrix R whose row j is x^j reduced modulo the L-th cyclotomic polynomial (integer entries). The
automorphism sigma_u (zeta_L -> zeta_L^u) acts by j -> u j on exponents. kappa = T^2 is a whole number exactly when
sigma_u(T) = +-T at every u of a generating set of the units modulo L, and T is a whole number exactly when sigma_u(T) =
T there, since the u with sigma_u(T) = +-T, and those with sigma_u(T) = T, form subgroups. The coordinate products use
float64 matrix products of integers far below 2^53, which is asserted, so they are exact. It is imported, not run.
"""
import itertools, math
import numpy as np
import sympy as sp

S = np.array(list(itertools.product((-1, 1), repeat=6)), dtype=np.int64)          # the 64 sign vectors
P = (S == 1).sum(1)
C = sum(((S[:, j - 1] == 1) & (S[:, j] == 1)).astype(np.int64) for j in range(6))
K = (P - 1 + 2 * C) % 4                                                           # gamma(s) = i^K(s)

_cache = {}

def units(n):
    return [u for u in range(1, n) if math.gcd(u, n) == 1] if n > 1 else [0]

def reduction_matrix(L):
    x = sp.symbols('x')
    phi = sp.Poly(sp.cyclotomic_poly(L, x), x)
    d = phi.degree()
    co = [int(c) for c in phi.all_coeffs()[::-1]]                                  # c_0, ..., c_d (monic)
    R = np.zeros((L, d), dtype=np.int64)
    cur = [0] * d; cur[0] = 1
    for j in range(L):
        R[j] = cur
        top = cur[-1]
        nxt = [0] + cur[:-1]
        if top:
            for t in range(d): nxt[t] -= top * co[t]
        cur = nxt
    assert np.abs(R).max() < 2 ** 20
    return R

def unit_generators(L):
    gens, H = [], {1 % L}
    for u in units(L):
        if u in H: continue
        gens.append(u)
        frontier = set(H)
        while frontier:
            new = set()
            for h in frontier:
                for g in gens:
                    v = (h * g) % L
                    if v not in H: H.add(v); new.add(v)
            frontier = new
    assert len(H) == len(units(L))
    return gens

def setup(N):
    if N in _cache: return _cache[N]
    L = math.lcm(4, 2 * N)
    R = reduction_matrix(L)
    gens = unit_generators(L)
    Rf = R.astype(np.float64)
    perms = {u: Rf[(u * np.arange(L)) % L] for u in gens}
    _cache[N] = (L, R, Rf, gens, perms)
    return _cache[N]

def exponents(N, words):
    """words: B x 6 integer array; returns B x 64 exponents a_s modulo L."""
    L = math.lcm(4, 2 * N)
    sm = words @ S.T
    return ((L // 4) * K[None, :] + (L // (2 * N)) * sm) % L

def counts(a, L):
    B = a.shape[0]
    idx = a + L * np.arange(B, dtype=np.int64)[:, None]
    return np.bincount(idx.ravel(), minlength=B * L).reshape(B, L)

def coordinates(N, words):
    L, R, Rf, gens, perms = setup(N)
    c = counts(exponents(N, words), L).astype(np.float64)
    return c @ Rf

def decide(N, words):
    """Returns (closes, rational) boolean arrays, decided exactly."""
    L, R, Rf, gens, perms = setup(N)
    c = counts(exponents(N, words), L).astype(np.float64)
    T = c @ Rf
    assert np.abs(T).max() < 2 ** 40
    closes = np.ones(len(words), bool); rational = np.ones(len(words), bool)
    for u in gens:
        Tu = c @ perms[u]
        eq = (Tu == T).all(1); ng = (Tu == -T).all(1)
        closes &= eq | ng; rational &= eq
    return closes, rational

def sigma_coordinates(N, words, u):
    """Coordinates of sigma_u(T(m)) for a unit u modulo L."""
    L, R, Rf, gens, perms = setup(N)
    c = counts(exponents(N, words), L).astype(np.float64)
    return c @ Rf[(u * np.arange(L)) % L]

def kappa_exact(N, words):
    """kappa = T^2 computed exactly as an element of Z[zeta_L]; returns (values, is_whole) with the first coordinate."""
    L, R, Rf, gens, perms = setup(N)
    a = exponents(N, words)                                                        # B x 64
    aa = (a[:, :, None] + a[:, None, :]).reshape(len(words), 64 * 64) % L
    c = counts(aa, L).astype(np.float64)
    T2 = c @ Rf
    assert np.abs(T2).max() < 2 ** 40
    whole = (T2[:, 1:] == 0).all(1)
    return T2[:, 0].astype(np.int64), whole

def words_with_first(N, first, start, stop):
    """Words (first, U[d2], ..., U[d6]) for mixed-radix indices start..stop-1 over the units U modulo N."""
    U = np.array(units(N), dtype=np.int64); f = len(U)
    idx = np.arange(start, stop, dtype=np.int64)
    cols = []
    for _ in range(5):
        cols.append(U[idx % f]); idx //= f
    cols = cols[::-1]
    return np.column_stack([np.full(stop - start, first, dtype=np.int64)] + cols)

def all_words(N, start, stop):
    U = np.array(units(N), dtype=np.int64); f = len(U)
    idx = np.arange(start, stop, dtype=np.int64)
    cols = []
    for _ in range(6):
        cols.append(U[idx % f]); idx //= f
    return np.column_stack(cols[::-1])

def complement_halves(N, words):
    w = words % N
    return ((w[:, 3] + w[:, 0]) % N == 0) & ((w[:, 4] + w[:, 1]) % N == 0) & ((w[:, 5] + w[:, 2]) % N == 0)
