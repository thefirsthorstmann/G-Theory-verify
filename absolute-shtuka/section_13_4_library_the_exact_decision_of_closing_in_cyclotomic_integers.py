"""section_13_4_library_the_exact_decision_of_closing_in_cyclotomic_integers.py -- exact arithmetic for Open problem 4 (the closing six-tuples by hand).

Written 23 December 2026 for the work on Open problem 4 of "The Absolute Shtuka on
Discrete Terms", version 7.  Independent of the archive's programs: nothing is imported from them.

The word is W(m) = F0 E(m1) F0 E(m2) ... F0 E(m6), with F0 = (1+i)/2 [[1, 1], [i, -i]] (the turning
unit of the paper), E(m) = diag(eta^-m, eta^m), eta = exp(i pi / N).  T(m) = 8 tr W(m), and the word
closes when kappa = T(m)^2 is a whole number.

Exact representation: T(m) is a sum of 64 roots of unity of order dividing K = 4N, each with
coefficient 1 (expansion of the trace over the 64 cyclic index sequences; derived here from the
matrix entries, not copied from the paper).  An element of Z[zeta_K] is held as an integer vector
on the basis 1, zeta, ..., zeta^(phi(K)-1), after reduction modulo the cyclotomic polynomial Phi_K.

Decisions are exact:
  * closes(m, N)    : kappa = T^2 is computed exactly in Z[zeta_K] (product of the two exponent
                      multisets, reduced modulo Phi_K); the word closes iff every coordinate
                      but the constant one vanishes.
  * the modular method (images under the phi(K) embeddings zeta_K -> g^u modulo a prime
    p = 1 mod K) is used only to SCREEN in bulk; a word it accepts or rejects is accepted or
    rejected only by the exact rule stated in the function's docstring.
"""
from math import gcd
import numpy as np
import sympy

# ----------------------------------------------------------------------------- basics

def units(N):
    return [m for m in range(1, N) if gcd(m, N) == 1]


def phi(n):
    return int(sympy.totient(n))


_PHI_CACHE = {}


def cyclotomic_coeffs(K):
    """Integer coefficients of Phi_K, lowest degree first (exact, sympy)."""
    if K not in _PHI_CACHE:
        x = sympy.Symbol('x')
        poly = sympy.Poly(sympy.cyclotomic_poly(K, x), x)
        c = [int(a) for a in reversed(poly.all_coeffs())]
        _PHI_CACHE[K] = np.array(c, dtype=object)
    return _PHI_CACHE[K]


# ----------------------------------------------------------------------------- the matrices

F0_ENTRIES = [[1, 1], [1j, -1j]]          # F0 = (1+i)/2 * A,  A = [[1, 1], [i, -i]]


def T_float(m, N):
    """8 tr W(m) from the 2x2 complex matrix product (floating point; screening only)."""
    F0 = 0.5 * (1 + 1j) * np.array(F0_ENTRIES, dtype=complex)
    W = np.eye(2, dtype=complex)
    for mj in m:
        e = np.exp(1j * np.pi * mj / N)
        W = W @ F0 @ np.diag([1 / e, e])
    return 8 * np.trace(W)


# A[a][b] as a power of i:  A[0][0] = 1 = i^0, A[0][1] = 1 = i^0, A[1][0] = i = i^1, A[1][1] = -i = i^3
_A_IPOW = [[0, 0], [1, 3]]


def exponents(m, N):
    """The 64 exponents e (mod K = 4N) with T(m) = sum_e zeta_K^e, from the matrix entries.

    tr W = sum over (b0..b5), b6 = b0, of prod_j F0[b_{j-1}, b_j] * E(m_j)[b_j, b_j].
    F0[a, b] = (1+i)/2 * i^{A_IPOW[a][b]};  ((1+i)/2)^6 = -i/8 = i^3 / 8;
    E(m)[b, b] = eta^{(2b-1) m}, eta = zeta_K^2, i = zeta_K^N.
    So 8 tr W = sum_b zeta_K^{ N*(3 + sum_j A_IPOW[b_{j-1}][b_j]) + 2*sum_j (2 b_j - 1) m_j }.
    """
    K = 4 * N
    out = []
    for code in range(64):
        b = [(code >> j) & 1 for j in range(6)]      # b[j] is the index after letter j+1
        ipow = 3
        e2 = 0
        for j in range(6):
            prev = b[j - 1]                          # b_{j-1}, cyclic (b[-1] = b[5] = b_0 role)
            ipow += _A_IPOW[prev][b[j]]
            e2 += (2 * b[j] - 1) * m[j]
        out.append((N * ipow + 2 * e2) % K)
    return out


def reduce_mod_cyclotomic(vec, K):
    """Reduce a length-K integer vector (element of Z[x]/(x^K - 1)) modulo Phi_K.

    Returns a list of length phi(K): the coordinates on 1, zeta, ..., zeta^(phi-1)."""
    c = cyclotomic_coeffs(K)
    d = len(c) - 1
    v = [int(a) for a in vec]
    for deg in range(len(v) - 1, d - 1, -1):
        a = v[deg]
        if a:
            for k in range(d + 1):
                v[deg - d + k] -= a * int(c[k])
    return v[:d]


def T_coords(m, N):
    K = 4 * N
    vec = [0] * K
    for e in exponents(m, N):
        vec[e] += 1
    return reduce_mod_cyclotomic(vec, K)


def kappa_exact(m, N):
    """Exact: returns the whole number kappa = T(m)^2 if it is one, else None.

    T^2 = sum over pairs of the 64 terms of zeta_K^(e + e'), reduced modulo Phi_K.  T^2 is
    rational exactly when every coordinate but the constant vanishes (the powers below phi(K)
    are a basis), and a rational algebraic integer is whole."""
    K = 4 * N
    e = np.array(exponents(m, N), dtype=np.int64)
    s = (e[:, None] + e[None, :]) % K
    vec = np.bincount(s.ravel(), minlength=K)
    r = reduce_mod_cyclotomic(vec, K)
    if any(r[1:]):
        return None
    return r[0]


def T_rational_exact(m, N):
    """Exact: returns T(m) as an integer if it is rational (then whole), else None."""
    r = T_coords(m, N)
    if any(r[1:]):
        return None
    return r[0]


# ----------------------------------------------------------------------------- the axis-pair form

def axis_pairs(m, N):
    """A_r = m_r + m_{r+3}, B_r = m_r - m_{r+3} (r = 1, 2, 3), as integers mod 2N."""
    return [((m[r] + m[r + 3]) % (2 * N), (m[r] - m[r + 3]) % (2 * N)) for r in range(3)]


def T_axis_form_float(m, N):
    """T from the trilinear form in the axis pairs (floating point, for the identity check):
    T = L(A1,A2,B3) + L(A1,B2,A3) + L(B1,A2,A3) - L(B1,B2,B3)
        + i [ L-(A1,A2,A3) + L-(A1,B2,B3) - L-(B1,A2,B3) + L-(B1,B2,A3) ],
    L(d) = prod_r (eta^d_r + eta^-d_r),  L-(d) = prod_r (eta^d_r - eta^-d_r)."""
    eta = np.exp(1j * np.pi / N)
    P = lambda x: eta ** x + eta ** (-x)
    Q = lambda x: eta ** x - eta ** (-x)
    (A1, B1), (A2, B2), (A3, B3) = [(m[r] + m[r + 3], m[r] - m[r + 3]) for r in range(3)]
    L = lambda a, b, c: P(a) * P(b) * P(c)
    Lm = lambda a, b, c: Q(a) * Q(b) * Q(c)
    return (L(A1, A2, B3) + L(A1, B2, A3) + L(B1, A2, A3) - L(B1, B2, B3)
            + 1j * (Lm(A1, A2, A3) + Lm(A1, B2, B3) - Lm(B1, A2, B3) + Lm(B1, B2, A3)))


# ----------------------------------------------------------------------------- modular images

def split_prime(K, lo=2 ** 30):
    """Least prime p = 1 (mod K) with p > lo, and an element g of order exactly K modulo p."""
    p = lo + (1 - lo) % K
    if p <= lo:
        p += K
    while not sympy.isprime(p):
        p += K
    h = 2
    while True:
        g = pow(h, (p - 1) // K, p)
        if all(pow(g, K // q, p) != 1 for q in sympy.primefactors(K)):
            return p, g
        h += 1


def images_of_T(ms, N, p, g, us):
    """Images of T(m) under zeta_K -> g^u (mod p), for every row m of the int array ms and every
    u in us.  Returns an int64 array of shape (len(ms), len(us)).  Exact modular arithmetic."""
    K = 4 * N
    ms = np.asarray(ms, dtype=np.int64)
    n = ms.shape[0]
    out = np.zeros((n, len(us)), dtype=np.int64)
    # powers table: pw[u_index, e] = g^(u e) mod p
    for ui, u in enumerate(us):
        gu = pow(g, u, p)
        pw = np.empty(K, dtype=np.int64)
        acc = 1
        for e in range(K):
            pw[e] = acc
            acc = acc * gu % p
        tot = np.zeros(n, dtype=np.int64)
        for code in range(64):
            b = [(code >> j) & 1 for j in range(6)]
            ipow = 3
            for j in range(6):
                ipow += _A_IPOW[b[j - 1]][b[j]]
            const = (N * ipow) % K
            e = np.full(n, const, dtype=np.int64)
            for j in range(6):
                e = e + 2 * (2 * b[j] - 1) * ms[:, j]
            e %= K
            tot = (tot + pw[e]) % p
        out[:, ui] = tot
    return out
