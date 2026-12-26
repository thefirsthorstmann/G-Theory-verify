"""section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights.py -- exact arithmetic for the two-axis words at odd level n (24 December 2026).

Written for Open problem 4 of version 7 at the levels 84, 36, 60, 20, that is n = 21, 9, 15, 5 (subsection 13.4).
Independent of the programs that enumerated the closing sets: nothing is imported from them, and the enumerated
sets are only read as data files for comparison.

The two-axis word (Proposition 13.4.3) is
    V_G(beta) = X(beta1) Z(beta2) X(beta3) Z(beta4) X(beta5) Z(beta6) . G,
    Z(b) = diag(zeta^-b, zeta^b),  X(b) = H Z(b) H  (H the Hadamard matrix),  zeta = exp(2 pi i / n),
    G in {I, Ga = -i sigma_x, Gb = -i sigma_z, Gc = -i sigma_y},
and T_G(beta) = 8 tr V_G(beta).  It closes when T_G(beta)^2 is a whole number.

Closed form of the weights (Lemma 13.4.4, proved by hand, and checked here against
the direct symbolic expansion of the matrix product): with j in {0,1}^6, sigma_k = 2 j_k - 1 and the
cycle form q(j) = j1 j2 + j2 j3 + j3 j4 + j4 j5 + j5 j6 + j6 j1 (mod 2),
    T_G(beta) = sum_j w_G(j) zeta^(sigma . beta),
    w_I = (-1)^q,  w_Ga = -i (-1)^(q + j1),  w_Gb = -i (-1)^(q + j6),  w_Gc = -(-1)^(q + j1 + j6).

Exact decision: T is held as a vector of integers on the basis 1, x, ..., x^(phi(K)-1) of Z[zeta_K],
K = 4n (a weight i^k is zeta_K^(n k), zeta_n^x = zeta_K^(4x)), after reduction modulo Phi_K.
"""
import sys
sys.dont_write_bytecode = True
import itertools
from math import gcd
from functools import lru_cache
import sympy

TAILS = ('I', 'Ga', 'Gb', 'Gc')


def units(n):
    return [u for u in range(1, n) if gcd(u, n) == 1]


# ----------------------------------------------------------------------------- weights

def cycle_q(j):
    return sum(j[k] * j[(k + 1) % 6] for k in range(6)) % 2


def weight_formula(tail, j):
    """The closed form, as a Gaussian integer (re, im)."""
    q = cycle_q(j)
    if tail == 'I':
        s = (-1) ** q
        return (s, 0)
    if tail == 'Ga':
        s = (-1) ** (q + j[0])
        return (0, -s)
    if tail == 'Gb':
        s = (-1) ** (q + j[5])
        return (0, -s)
    if tail == 'Gc':
        s = (-1) ** (q + j[0] + j[5])
        return (-s, 0)
    raise ValueError(tail)


def weights_matrix(tail):
    """Direct symbolic expansion of 8 tr(X Z X Z X Z G); returns {j: (re, im)}."""
    zs = sympy.symbols('z1:7')
    I = sympy.I
    h = sympy.Rational(1, 2)

    def Zm(z):
        return sympy.Matrix([[1 / z, 0], [0, z]])

    def Xm(z):
        return sympy.Matrix([[h * (z + 1 / z), h * (1 / z - z)], [h * (1 / z - z), h * (z + 1 / z)]])

    G = {'I': sympy.eye(2),
         'Ga': sympy.Matrix([[0, -I], [-I, 0]]),
         'Gb': sympy.Matrix([[-I, 0], [0, I]]),
         'Gc': sympy.Matrix([[0, -1], [1, 0]])}[tail]
    M = sympy.eye(2)
    for k in range(6):
        M = M * (Xm(zs[k]) if k % 2 == 0 else Zm(zs[k]))
    M = M * G
    expr = sympy.expand(8 * M.trace() * sympy.prod([z for z in zs]))   # clear denominators: exponents 0 or 2
    poly = sympy.Poly(expr, *zs)
    out = {}
    for mon, c in poly.terms():
        j = tuple(e // 2 for e in mon)
        assert all(e in (0, 2) for e in mon), mon
        c = sympy.nsimplify(c)
        out[j] = (int(sympy.re(c)), int(sympy.im(c)))
    for j in itertools.product((0, 1), repeat=6):
        out.setdefault(j, (0, 0))
    return out


@lru_cache(maxsize=None)
def weight_table(tail):
    return {j: weight_formula(tail, j) for j in itertools.product((0, 1), repeat=6)}


# ----------------------------------------------------------------------------- exact T

@lru_cache(maxsize=None)
def cyclotomic_coeffs(K):
    x = sympy.Symbol('x')
    p = sympy.Poly(sympy.cyclotomic_poly(K, x), x)
    return tuple(int(a) for a in reversed(p.all_coeffs()))


def reduce_mod_phi(vec, K):
    c = cyclotomic_coeffs(K)
    d = len(c) - 1
    v = list(vec)
    for deg in range(len(v) - 1, d - 1, -1):
        a = v[deg]
        if a:
            for k in range(d + 1):
                v[deg - d + k] -= a * c[k]
    return v[:d]


_IPOW = {(1, 0): 0, (0, 1): 1, (-1, 0): 2, (0, -1): 3}


def T_exponents(beta, n, tail):
    """Multiset of exponents e mod K = 4n with T_G(beta) = sum zeta_K^e (each weight a unit of Z[i])."""
    K = 4 * n
    out = []
    for j, w in weight_table(tail).items():
        if w == (0, 0):
            continue
        k = _IPOW[w]
        e = sum((2 * j[t] - 1) * beta[t] for t in range(6))
        out.append((n * k + 4 * e) % K)
    return out


def T_vector(beta, n, tail):
    K = 4 * n
    v = [0] * K
    for e in T_exponents(beta, n, tail):
        v[e] += 1
    return reduce_mod_phi(v, K)


def kappa(beta, n, tail):
    """The whole number T^2 if T^2 is rational, else None (exact, modulo Phi_4n)."""
    K = 4 * n
    ex = T_exponents(beta, n, tail)
    v = [0] * K
    for a in ex:
        for b in ex:
            v[(a + b) % K] += 1
    r = reduce_mod_phi(v, K)
    if any(r[1:]):
        return None
    return r[0]


def T_float(beta, n, tail):
    import cmath
    tot = 0
    for j, (a, b) in weight_table(tail).items():
        e = sum((2 * j[t] - 1) * beta[t] for t in range(6))
        tot += complex(a, b) * cmath.exp(2j * cmath.pi * e / n)
    return tot


def T_matrix_float(beta, n, tail):
    """8 tr V_G(beta) from the 2x2 product, floating point (an independent check of the weights)."""
    import numpy as np
    z = lambda b: np.exp(2j * np.pi * b / n)
    H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    G = {'I': np.eye(2), 'Ga': np.array([[0, -1j], [-1j, 0]]), 'Gb': np.array([[-1j, 0], [0, 1j]]),
         'Gc': np.array([[0, -1], [1, 0]])}[tail]
    M = np.eye(2, dtype=complex)
    for k, b in enumerate(beta):
        D = np.diag([1 / z(b), z(b)])
        M = M @ (H @ D @ H if k % 2 == 0 else D)
    return 8 * np.trace(M @ G)
