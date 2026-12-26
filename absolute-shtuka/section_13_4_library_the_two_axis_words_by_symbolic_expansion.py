"""section_13_4_library_the_two_axis_words_by_symbolic_expansion.py -- two-axis words at an odd level n, and the reduction of level 4n to them.

Written 23 December 2026 (Open problem 4).

A two-axis word at odd level n with tail G is
    V_G(beta) = X(beta_1) Z(beta_2) X(beta_3) Z(beta_4) X(beta_5) Z(beta_6) . G ,
with Z(b) = diag(zeta^-b, zeta^b), X(b) = H Z(b) H^-1 the same rotation about the x axis
(X(b) = 1/2 [[zeta^b + zeta^-b, zeta^-b - zeta^b], [zeta^-b - zeta^b, zeta^b + zeta^-b]]), zeta = zeta_n,
and G one of  I = identity,  Ga = -i sigma_x (half-turn about the X axis),  Gb = -i sigma_z
(half-turn about the Z axis),  Gc = -i sigma_y (half-turn about the third axis).
Its trace times 8 is a sum over the 64 sign vectors sigma of omega_G(sigma) zeta^(sigma . beta),
with omega_G(sigma) in {0, +-1, +-i}; the weights are computed here by exact symbolic expansion
(each zeta^(beta_k) a formal variable), not copied from anywhere.

Reduction (Proposition 13.4.3): at N = 4n every word W(m) equals, up to sign and up to
conjugation by an element of the binary octahedral group, V_G(beta) with
    beta_k = (sign of the k-th walk axis) * m_k * 8^-1 (mod n)
and G determined by the residues m mod 4 (section_13_4_library_the_axis_walk_at_level_4n.py.walk).
"""
import itertools
import sympy

ZS = sympy.symbols('z1:7')
I = sympy.I


def _Z(z):
    return sympy.Matrix([[1 / z, 0], [0, z]])


def _X(z):
    h = sympy.Rational(1, 2)
    return sympy.Matrix([[h * (z + 1 / z), h * (1 / z - z)], [h * (1 / z - z), h * (z + 1 / z)]])


TAILS = {
    'I': sympy.eye(2),
    'Ga': sympy.Matrix([[0, -I], [-I, 0]]),     # -i sigma_x
    'Gb': sympy.Matrix([[-I, 0], [0, I]]),      # -i sigma_z
    'Gc': sympy.Matrix([[0, -1], [1, 0]]),      # -i sigma_y
}


def weights(tail):
    """omega_G as a dict {sigma (tuple of +-1): Gaussian integer (sympy)}: exact expansion."""
    M = sympy.eye(2)
    for k in range(6):
        M = M * (_X(ZS[k]) if k % 2 == 0 else _Z(ZS[k]))
    M = M * TAILS[tail]
    expr = sympy.expand(8 * M.trace())
    out = {}
    for term in sympy.Add.make_args(expr):
        coeff, mono = term.as_coeff_Mul()
        powers = sympy.Poly(mono * sympy.prod([z ** 6 for z in ZS]), *ZS).monoms()
        assert len(powers) == 1
        sig = tuple(e - 6 for e in powers[0])
        # each exponent must be +-1
        assert all(s in (1, -1) for s in sig), sig
        c = sympy.nsimplify(coeff) * (mono / sympy.prod([z ** s for z, s in zip(ZS, sig)]))
        out[sig] = out.get(sig, 0) + sympy.simplify(c)
    return {k: v for k, v in out.items() if v != 0}


_W_CACHE = {}


def weight_table(tail):
    if tail not in _W_CACHE:
        w = weights(tail)
        tab = {}
        for sig in itertools.product([1, -1], repeat=6):
            v = complex(w.get(sig, 0))
            tab[sig] = (int(round(v.real)), int(round(v.imag)))
        _W_CACHE[tail] = tab
    return _W_CACHE[tail]


# ----------------------------------------------------------------------------- reduction from 4n

def reduce_to_two_axis(m, N):
    """(tail, beta) for a six-tuple m of units modulo N = 4n, n odd (section_13_4_library_the_axis_walk_at_level_4n.py gives the walk)."""
    from section_13_4_library_the_axis_walk_at_level_4n import walk
    n = N // 4
    cs, g = walk(m, N)
    a_axis, b_axis = cs[0][1], cs[1][1]
    inv8 = pow(8, -1, n)
    beta = []
    for k, (mk, c) in enumerate(zip(m, cs)):
        assert c[1] == (a_axis if k % 2 == 0 else b_axis)
        sgn = 1 if c[0] == '+' else -1
        beta.append((sgn * mk * inv8) % n)
    t = g[1]
    if t == '1':
        tail = 'I'
    elif t.lower() == a_axis:
        tail = 'Ga'
    elif t.lower() == b_axis:
        tail = 'Gb'
    else:
        tail = 'Gc'
    return tail, tuple(beta)


def T_two_axis_float(beta, n, tail):
    import cmath
    tab = weight_table(tail)
    tot = 0
    for sig, (a, b) in tab.items():
        if a or b:
            e = sum(s * x for s, x in zip(sig, beta))
            tot += complex(a, b) * cmath.exp(2j * cmath.pi * e / n)
    return tot


def T_two_axis_exponents(beta, n, tail):
    """Exact: list of (exponent of zeta_{4n} , coefficient 1) with T_G(beta) = sum zeta_{4n}^e.
    A weight i^k contributes zeta_{4n}^(n k); zeta_n^x = zeta_{4n}^(4x)."""
    tab = weight_table(tail)
    K = 4 * n
    out = []
    for sig, (a, b) in tab.items():
        if (a, b) == (0, 0):
            continue
        k = {(1, 0): 0, (0, 1): 1, (-1, 0): 2, (0, -1): 3}[(a, b)]
        e = sum(s * x for s, x in zip(sig, beta))
        out.append((n * k + 4 * e) % K)
    return out


def kappa_two_axis_exact(beta, n, tail):
    """Exact: the whole number T_G(beta)^2 if it is one, else None (reduction modulo Phi_{4n})."""
    import numpy as np
    from section_13_4_library_the_exact_decision_of_closing_in_cyclotomic_integers import reduce_mod_cyclotomic
    K = 4 * n
    e = np.array(T_two_axis_exponents(beta, n, tail), dtype=np.int64)
    s = (e[:, None] + e[None, :]) % K
    vec = np.bincount(s.ravel(), minlength=K)
    r = reduce_mod_cyclotomic(vec, K)
    if any(r[1:]):
        return None
    return r[0]
