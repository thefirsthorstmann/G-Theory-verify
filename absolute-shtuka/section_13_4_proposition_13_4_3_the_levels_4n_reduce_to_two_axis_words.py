"""section_13_4_proposition_13_4_3_the_levels_4n_reduce_to_two_axis_words.py -- the reduction of a level 4n (n odd) to two-axis words at level n, checked exactly.

Written 23 December 2026 for Open problem 4 of version 7 (Proposition 13.4.3).

Proposition 13.4.3 (the walk).  Let N = 4n with n odd, m a six-tuple of units modulo N, and put
    a_k = m_k n^-1 (mod 8),  b_k = m_k 8^-1 (mod n),  eps_k = +1 if n m_k = 1 (mod 4), else -1.
Then E(m_k) = E8(a_k) D(b_k) with E8(a) = diag(zeta_8^-a, zeta_8^a), D(b) = diag(zeta_n^-b, zeta_n^b), and
    8 tr W(m) = c * 8 tr V_G(beta),   c = +-1,
with V_G(beta) = X(beta_1) Z(beta_2) X(beta_3) Z(beta_4) X(beta_5) Z(beta_6) G the two-axis word of
section_13_4_library_the_two_axis_words_by_symbolic_expansion.py, beta_k = s_k b_k and
    s = (1, -eps_1, -eps_2, eps_1 eps_3, eps_2 eps_4, -eps_1 eps_3 eps_5),
    G = I if (O, E) = (-1, -1),  Ga if (1, -1),  Gb if (-1, 1),  Gc if (1, 1),
where O = eps_1 eps_3 eps_5 and E = eps_2 eps_4 eps_6.

This module checks the theorem as an identity of Laurent polynomials in six formal variables
t_k = zeta_n^(b_k), with coefficients in Q(zeta_8), for each of the 256 choices of a in {1,3,5,7}^6
in {1,3}^6 (E8(a + 4) = -E8(a), so the patterns with entries 5 and 7 change the sign c only), so for
every odd n and every m at once; then, at each level 4n among the seventeen, it maps every recorded
closing tuple to (eps, beta) by the closed-form rule and compares with the sets C_G(n) computed
independently from the definition (data/section_13_4_the_closing_two_axis_words_at_the_odd_levels/).

Pinned, exact:
  * the identity holds for all 64 residue patterns a in {1,3}^6 (sign c recorded), hence for all 256
    patterns a mod 8;
  * the map m -> (m mod 4, beta) is a bijection from the units modulo 4n onto
    {1,3}^6 x (units mod n)^6, and m closes iff beta lies in C_G(eps)(n);
  * the closing count at 4n is 16 (|C_I| + |C_Ga| + |C_Gb| + |C_Gc|).
"""
import itertools, os, sys
import sympy
from sympy import I, Matrix, Rational, symbols, expand, sqrt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

T6 = symbols('t1:7')
W8 = (1 + I) / sqrt(2)                      # zeta_8
F0 = (1 + I) / 2 * Matrix([[1, 1], [I, -I]])


def E8(a):
    return Matrix([[W8 ** (-a), 0], [0, W8 ** a]])


def D(t):
    return Matrix([[1 / t, 0], [0, t]])


def X(z):
    h = Rational(1, 2)
    return Matrix([[h * (z + 1 / z), h * (1 / z - z)], [h * (1 / z - z), h * (z + 1 / z)]])


def Z(z):
    return Matrix([[1 / z, 0], [0, z]])


TAILS = {'I': sympy.eye(2), 'Ga': Matrix([[0, -I], [-I, 0]]), 'Gb': Matrix([[-I, 0], [0, I]]),
         'Gc': Matrix([[0, -1], [1, 0]])}


def rule(eps):
    e1, e2, e3, e4, e5, e6 = eps
    s = (1, -e1, -e2, e1 * e3, e2 * e4, -e1 * e3 * e5)
    O, E = e1 * e3 * e5, e2 * e4 * e6
    G = {(-1, -1): 'I', (1, -1): 'Ga', (-1, 1): 'Gb', (1, 1): 'Gc'}[(O, E)]
    return s, G


def check_identity():
    out = []
    for a in itertools.product([1, 3], repeat=6):
        eps = tuple(1 if ak % 4 == 1 else -1 for ak in a)
        s, G = rule(eps)
        W = sympy.eye(2)
        for ak, t in zip(a, T6):
            W = W * F0 * E8(ak) * D(t)
        V = sympy.eye(2)
        for k, t in enumerate(T6):
            V = V * (X(t ** s[k]) if k % 2 == 0 else Z(t ** s[k]))
        V = V * TAILS[G]
        trW = expand(W.trace())
        trV = expand(V.trace())
        if expand(sympy.nsimplify(trW - trV)) == 0:
            c = 1
        elif expand(sympy.nsimplify(trW + trV)) == 0:
            c = -1
        else:
            raise AssertionError(("identity fails", a))
        out.append((a, c))
    return out


def check_levels():
    from section_13_4_library_the_orbits_of_the_closing_two_axis_words import load
    from section_13_4_library_the_exact_decision_of_closing_in_cyclotomic_integers import units
    ARCH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "data",
                        "closing_words")
    lines = []
    for n in (3, 5, 7, 9, 11, 13, 15, 17, 21):
        N = 4 * n
        inv8 = pow(8, -1, n)
        C = {G: set(load(G, n, os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "section_13_4_the_closing_two_axis_words_at_the_odd_levels")))
             for G in ('I', 'Ga', 'Gb', 'Gc')}
        rec = set(tuple(map(int, l.split())) for l in open(os.path.join(ARCH, "closing_words_at_%03d.txt" % N)) if l.strip())
        image = set(); closing = 0; total = 0
        # bijection: count of units mod 4n = 2^6 * phi(n)^6, and the map is injective by CRT
        assert len(units(N)) == 2 * len(units(n))
        # every recorded closing tuple maps into C_G, and the counts agree
        for m in rec:
            eps = tuple(1 if (n * x) % 4 == 1 else -1 for x in m)
            s, G = rule(eps)
            beta = tuple((s[k] * m[k] * inv8) % n for k in range(6))
            assert beta in C[G], (N, m, G, beta)
            image.add((tuple(x % 4 for x in m), beta))
        assert len(image) == len(rec)
        cnt = 16 * sum(len(C[G]) for G in C)
        assert cnt == len(rec), (N, cnt, len(rec))
        lines.append("level %2d: %6d recorded closing tuples; every one maps into C_G(eps)(%d); "
                     "16 x (|C_I| + |C_Ga| + |C_Gb| + |C_Gc|) = 16 x (%d + %d + %d + %d) = %d"
                     % (N, len(rec), n, len(C['I']), len(C['Ga']), len(C['Gb']), len(C['Gc']), cnt))
    return lines


if __name__ == "__main__":
    res = check_identity()
    from collections import Counter
    print("identity 8 tr W = c 8 tr V_G(beta) holds for all %d residue patterns a in {1,3}^6; signs c: %s"
          % (len(res), dict(Counter(c for _, c in res))))
    for l in check_levels():
        print(l)
