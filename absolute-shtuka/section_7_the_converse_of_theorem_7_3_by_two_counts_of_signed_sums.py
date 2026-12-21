"""Checks the proof of Theorem 7.3 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 6,
doi:10.5281/zenodo.25237675 (the identifier of all versions).

The statement. At each of the levels N = 7, 9, 14 and 18, with a third turn F as frame, any of the sixteen matrices
(+-I +- i sx +- i sy +- i sz)/2, exactly 48 of the 46,656 six-tuples (m1, ..., m6) of unit momenta give a word
W = F Ez(m1) ... F Ez(m6), with Ez(m) = diag(eta^-m, eta^m) and eta = exp(i pi/N), that closes, that is whose
T = 8 tr W has a whole square: the tuples with complement halves, m(j+3) = -m(j), and one momentum from each pair.

The proof's notation. N' is 7 at the levels 7 and 14 and 9 at 9 and 18; mu_j is m_j modulo N'; A_r = mu_r + mu_(r+3)
and B_r = mu_r - mu_(r+3) for r = 1, 2, 3. For a triple d of residues modulo N', P_d(c) is the number of the eight
signs sigma with sigma.d = c, and Pm_d(c) the same count with each sign weighted by sigma1 sigma2 sigma3.
K  = P(B1,A2,A3) + P(A1,B2,A3) + P(A1,A2,B3) - P(B1,B2,B3),
Km = Pm(A1,A2,A3) + Pm(A1,B2,B3) - Pm(B1,A2,B3) + Pm(B1,B2,A3).
The criterion (C7): K constant on the residues other than 0 and Km = 0. The criterion (C9): K constant on the six
units, Km constant on {1, 4, 7}, and Km(3) = 0.

What is checked, in the order of the proof.
Step 1: for each of the sixteen matrices, the 64 weights w(s) = 8 F[s6,s1] F[s1,s2] ... F[s5,s6], read from the
    entries with the index -1 for the entry eta^-m and +1 for eta^m, are fourth roots of unity and equal the closed
    form: 1 when exactly one axis r has s_r != s_(r+3), -1 when all three do, -eps i s1 s2 s3 tau when none or two do,
    tau = -1 exactly for the pattern (s1 s4, s2 s5, s3 s6) = (-1, 1, -1); eps is defined by u1 u2 = eps u3 with
    u_j = F^j u F^-j and u = -i sz; and the trace formula of Step 1, for each of the sixteen matrices, as an identity
    of Laurent polynomials in six variables against the product of the matrices.
Step 2: for each matrix and level and every one of the 46,656 tuples, T from the weights equals
    +- sum_c [K(c) -+ eps i Km(c)] zeta^(v c), zeta = exp(2 pi i/N'), with v the inverse of 2 at the odd levels and of
    4 at the even levels modulo N', the inner sign - at the odd levels and + at the even ones, and the outer sign
    fixed by the representatives; Phi_7 and Phi_9 irreducible over Q(i); the relations among the powers of zeta,
    the constants at 7 and the three classes modulo 3 at 9; the criteria unchanged by c -> v c; the square roots of
    -7 and -3 as sums of powers of zeta and the three quadratic subfields of Q(zeta_28) and Q(zeta_36); 7 does not
    divide 16 and 6 k1 + 3 k0 = 16 has no whole solution.
Step 3 (N' = 7) and Step 4 (N' = 9): each part on every case it treats, as listed in the test names.
The conclusion: among the 6^6 tuples of units modulo 7, and modulo 9, the criterion holds for exactly the 48.

Exact arithmetic throughout: integers modulo N' for the counts, Gaussian integers for the weights and the sums of
roots of unity, sympy for the Laurent identities and the fields. The second program,
section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py, decides every word at the
four levels for each of the sixteen matrices by its images modulo a prime and shares no code with this one.

Runs under pytest, or on its own, printing HOLDS or FAILS for each check. Exit status 0 when every check holds.
Runtime about a minute.
"""
import itertools
from functools import lru_cache
from math import gcd

import numpy as np
import sympy as sp

LEVELS = (7, 9, 14, 18)
SIGNS3 = list(itertools.product((1, -1), repeat=3))
SIGNS6 = list(itertools.product((1, -1), repeat=6))


def reduced_level(N):
    return 7 if N in (7, 14) else 9


def units(n):
    return [m for m in range(1, n) if gcd(m, n) == 1]


# ---------------------------------------------------------------- Gaussian rationals as pairs (re, im) of integers / 2^k
def gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def sixteen_matrices():
    """(a, b, c, d) -> F = (a I + i (b sx + c sy + d sz))/2, entries doubled: 2F, indexed by signs (-1 first)."""
    out = {}
    for a, b, c, d in itertools.product((1, -1), repeat=4):
        two_f = {(-1, -1): (a, d), (-1, 1): (c, b), (1, -1): (-c, b), (1, 1): (a, -d)}
        out[(a, b, c, d)] = two_f
    return out


def weight(two_f, s):
    """w(s) = 8 prod_j F[s_(j-1), s_j], s_0 = s_6; with 2F the product is 2^6 = 64 times the product of F's entries."""
    prod = (1, 0)
    prev = s[5]
    for sj in s:
        prod = gmul(prod, two_f[(prev, sj)])
        prev = sj
    assert prod[0] % 8 == 0 and prod[1] % 8 == 0
    return (prod[0] // 8, prod[1] // 8)


@lru_cache(maxsize=None)
def sense(abcd):
    """eps with u1 u2 = eps u3, u_j = F^j u F^-j, u = -i sz, in exact sympy matrices."""
    a, b, c, d = abcd
    I = sp.I
    sx, sy, sz = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.Matrix([[1, 0], [0, -1]])
    F = (a * sp.eye(2) + I * (b * sx + c * sy + d * sz)) / 2
    Finv = F.H
    u = -I * sz
    uj = [sp.simplify(F**j * u * Finv**j) for j in (1, 2, 3)]
    p = sp.simplify(uj[0] * uj[1])
    if p == uj[2]:
        return 1
    if p == -uj[2]:
        return -1
    raise AssertionError("u1 u2 is not +-u3")


def closed_form(s, eps):
    x = (s[0] * s[3], s[1] * s[4], s[2] * s[5])
    ell = sum(1 for t in x if t == -1)
    if ell == 1:
        return (1, 0)
    if ell == 3:
        return (-1, 0)
    tau = -1 if x == (-1, 1, -1) else 1
    return (0, -eps * s[0] * s[1] * s[2] * tau)


# ---------------------------------------------------------------- the two counts
def P(d, Np):
    out = [0] * Np
    for sg in SIGNS3:
        out[(sg[0] * d[0] + sg[1] * d[1] + sg[2] * d[2]) % Np] += 1
    return out


def Pm(d, Np):
    out = [0] * Np
    for sg in SIGNS3:
        out[(sg[0] * d[0] + sg[1] * d[1] + sg[2] * d[2]) % Np] += sg[0] * sg[1] * sg[2]
    return out


def counts(mu, Np):
    """K and Km of one tuple of residues mu (length 6) modulo Np, with A and B."""
    A = [(mu[r] + mu[r + 3]) % Np for r in range(3)]
    B = [(mu[r] - mu[r + 3]) % Np for r in range(3)]
    K = [0] * Np
    for coef, d in ((1, (B[0], A[1], A[2])), (1, (A[0], B[1], A[2])), (1, (A[0], A[1], B[2])), (-1, (B[0], B[1], B[2]))):
        for c, v in enumerate(P(d, Np)):
            K[c] += coef * v
    Km = [0] * Np
    for coef, d in ((1, (A[0], A[1], A[2])), (1, (A[0], B[1], B[2])), (-1, (B[0], A[1], B[2])), (1, (B[0], B[1], A[2]))):
        for c, v in enumerate(Pm(d, Np)):
            Km[c] += coef * v
    return A, B, K, Km


@lru_cache(maxsize=None)
def all_tuples(Np):
    """Every tuple of six units modulo Np with A, B, K and Km."""
    return [(mu,) + counts(mu, Np) for mu in itertools.product(units(Np), repeat=6)]


def C7(K, Km):
    return len(set(K[1:])) == 1 and all(v == 0 for v in Km)


def C9(K, Km):
    return (len({K[c] for c in units(9)}) == 1 and len({Km[1], Km[4], Km[7]}) == 1 and Km[3] == 0)


def the_48(mu, Np):
    """Complement halves and one momentum from each pair."""
    comp = all((mu[r] + mu[r + 3]) % Np == 0 for r in range(3))
    pairs = {min(m % Np, (-m) % Np) for m in mu[:3]}
    return comp and len(pairs) == 3


def delta(x, Np):
    out = [0] * Np
    out[x % Np] += 1
    return out


# ---------------------------------------------------------------- Step 1
def test_step_1_the_weights_are_fourth_roots_of_unity_given_by_the_closed_form_for_the_sixteen_matrices():
    senses = []
    for abcd, two_f in sixteen_matrices().items():
        eps = sense(abcd)
        senses.append(eps)
        for s in SIGNS6:
            w = weight(two_f, s)
            assert w in ((1, 0), (-1, 0), (0, 1), (0, -1))
            assert w == closed_form(s, eps), (abcd, s, w, closed_form(s, eps))
    assert sorted(senses) == [-1] * 8 + [1] * 8


def test_step_1_the_trace_formula_is_an_identity_of_laurent_polynomials_for_the_sixteen_matrices():
    z = sp.symbols("z1:7")
    I = sp.I
    sx, sy, sz = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.Matrix([[1, 0], [0, -1]])
    cp = [(z[r] * z[r + 3] + 1 / (z[r] * z[r + 3])) / 2 for r in range(3)]
    cm = [(z[r] / z[r + 3] + z[r + 3] / z[r]) / 2 for r in range(3)]
    sp_ = [(z[r] * z[r + 3] - 1 / (z[r] * z[r + 3])) / (2 * I) for r in range(3)]
    sm = [(z[r] / z[r + 3] - z[r + 3] / z[r]) / (2 * I) for r in range(3)]
    first = cp[0] * cp[1] * cm[2] + cp[0] * cm[1] * cp[2] + cm[0] * cp[1] * cp[2] - cm[0] * cm[1] * cm[2]
    second = sp_[0] * sp_[1] * sp_[2] + sp_[0] * sm[1] * sm[2] - sm[0] * sp_[1] * sm[2] + sm[0] * sm[1] * sp_[2]
    for abcd in sixteen_matrices():
        a, b, c, d = abcd
        F = (a * sp.eye(2) + I * (b * sx + c * sy + d * sz)) / 2
        W = sp.eye(2)
        for j in range(6):
            W = W * F * sp.diag(1 / z[j], z[j])
        lhs = sp.expand(W.trace())
        rhs = sp.expand(first - sense(abcd) * second)
        assert sp.expand(lhs - rhs) == 0, abcd


# ---------------------------------------------------------------- Step 2
def folded(exponent, N):
    """eta^k with eta^N = -1, as (sign, k mod N)."""
    k = exponent % (2 * N)
    return (-1, k - N) if k >= N else (1, k)


def test_step_2_the_trace_is_the_collected_sum_of_the_two_counts_for_every_tuple_matrix_and_level():
    S = np.array(SIGNS6)
    for N in LEVELS:
        Np = reduced_level(N)
        U = units(N)
        M = np.array(list(itertools.product(U, repeat=6)))
        T = len(M)
        E = (M @ S.T) % (2 * N)                       # exponents of eta, tuples x signs
        sgnE = np.where(E >= N, -1, 1)
        kE = np.where(E >= N, E - N, E)
        odd = N % 2 == 1
        v = pow(2 if odd else 4, -1, Np)
        mult = 2 if odd else 4                        # zeta_N' = eta^mult
        mu = M % Np
        KK = np.zeros((T, Np), dtype=np.int64)
        KM = np.zeros((T, Np), dtype=np.int64)
        for t in range(T):
            _, _, K, Km = counts(tuple(mu[t]), Np)
            KK[t] = K
            KM[t] = Km
        if odd:
            outer = np.where(M.sum(axis=1) % 2 == 0, 1, -1)
        else:
            outer = -np.where((M.sum(axis=1) // 2) % 2 == 0, 1, -1)
        rows = np.repeat(np.arange(T), Np)
        cs = np.tile(np.arange(Np), T)
        eK = (mult * v * cs) % (2 * N)
        sgnK = np.where(eK >= N, -1, 1)
        kK = np.where(eK >= N, eK - N, eK)
        for abcd, two_f in sixteen_matrices().items():
            eps = sense(abcd)
            w = [weight(two_f, s) for s in SIGNS6]
            wre = np.array([x[0] for x in w])
            wim = np.array([x[1] for x in w])
            idx = (np.arange(T)[:, None] * N + kE).ravel()
            lhs_re = np.bincount(idx, weights=(sgnE * wre[None, :]).ravel(), minlength=T * N)
            lhs_im = np.bincount(idx, weights=(sgnE * wim[None, :]).ravel(), minlength=T * N)
            inner = -eps if odd else eps
            idx2 = rows * N + kK
            rhs_re = np.bincount(idx2, weights=outer[rows] * sgnK * KK.ravel(), minlength=T * N)
            rhs_im = np.bincount(idx2, weights=outer[rows] * sgnK * inner * KM.ravel(), minlength=T * N)
            # the weights are whole numbers of size at most 64, exact in double precision
            assert np.array_equal(lhs_re, rhs_re) and np.array_equal(lhs_im, rhs_im), (N, abcd)


def test_step_2_phi_7_and_phi_9_stay_irreducible_over_q_of_i():
    x = sp.symbols("x")
    for n in (7, 9):
        fl = sp.factor_list(sp.cyclotomic_poly(n, x), extension=sp.I)[1]
        assert len(fl) == 1 and fl[0][1] == 1 and sp.degree(fl[0][0], x) == 6


def test_step_2_the_relations_among_the_powers_are_the_constants_at_7_and_the_classes_mod_3_at_9():
    x = sp.symbols("x")
    for n in (7, 9):
        phi = sp.Poly(sp.cyclotomic_poly(n, x), x)
        cols = []
        for c in range(n):
            r = sp.Poly(x**c, x).rem(phi)
            cols.append([r.coeff_monomial(x**k) for k in range(6)])
        Mx = sp.Matrix(cols).T                         # 6 x n
        null = Mx.nullspace()
        if n == 7:
            assert len(null) == 1 and len(set(null[0])) == 1
        else:
            assert len(null) == 3
            target = [sp.Matrix([1 if c % 3 == a else 0 for c in range(9)]) for a in range(3)]
            assert sp.Matrix.hstack(*null).rank() == 3
            assert sp.Matrix.hstack(*(null + target)).rank() == 3


def test_step_2_the_criteria_are_unchanged_when_the_residue_is_multiplied_by_a_unit():
    for Np, crit in ((7, C7), (9, C9)):
        for row in all_tuples(Np)[::7]:
            K, Km = row[3], row[4]
            for v in units(Np):
                K2 = [K[(c * pow(v, -1, Np)) % Np] for c in range(Np)]
                Km2 = [Km[(c * pow(v, -1, Np)) % Np] for c in range(Np)]
                assert crit(K2, Km2) == crit(K, Km)


def test_step_2_the_square_roots_and_the_quadratic_subfields():
    x = sp.symbols("x")
    phi7 = sp.Poly(sp.cyclotomic_poly(7, x), x)
    g7 = sum(sp.legendre_symbol(c, 7) * x**c for c in range(1, 7))
    assert sp.Poly(sp.expand(g7**2 + 7), x).rem(phi7).is_zero          # (sum (c/7) zeta^c)^2 = -7
    phi9 = sp.Poly(sp.cyclotomic_poly(9, x), x)
    assert sp.Poly(sp.expand((x**3 - x**6) ** 2 + 3), x).rem(phi9).is_zero  # (zeta^3 - zeta^6)^2 = -3
    for L in (28, 36):
        G = units(L)
        # homomorphisms to {+-1}: a character of order dividing 2 is fixed by its values on generators;
        # count them as the index-two subgroups: subgroups H with |H| = |G|/2 containing all squares
        squares = {(g * g) % L for g in G}
        assert len(G) // len(squares) == 4                 # G / G^2 has order 4: three quadratic subfields
    assert 16 % 7 != 0 and 16 % 3 != 0


# ---------------------------------------------------------------- Step 3, N' = 7
def test_step_3a_the_second_moment_and_the_three_squares():
    Np = 7
    for d in itertools.product(range(Np), repeat=3):
        assert sum(v * c * c for c, v in enumerate(P(d, Np))) % Np == 8 * sum(t * t for t in d) % Np
    assert 91 % 7 == 0 and sum(c * c for c in range(1, 7)) == 91
    for t3 in itertools.product(range(Np), repeat=3):
        sq = sorted(t * t % Np for t in t3)
        zero = sum(sq) % Np == 0
        assert zero == (sq == [0, 0, 0] or sq == [1, 2, 4])
        if sq == [1, 2, 4]:
            assert len({min(t, Np - t) for t in t3}) == 3 and 0 not in t3
    for mu, A, B, K, Km in all_tuples(Np):
        assert sum(v * c * c for c, v in enumerate(K)) % Np == 16 * sum(a * a for a in A) % Np


def test_step_3b_with_every_a_zero_the_criterion_gives_the_48():
    Np = 7
    for d in itertools.product(range(1, Np), repeat=3):
        assert P(d, Np)[0] in (0, 2)
    found = 0
    for mu, A, B, K, Km in all_tuples(Np):
        if A != [0, 0, 0]:
            continue
        assert all(b != 0 for b in B)
        PB = P(B, Np)
        expect = [4 * sum(delta(b, Np)[c] + delta(-b, Np)[c] for b in B) - PB[c] for c in range(Np)]
        assert K == expect
        assert sum(K[1:]) == 16 + PB[0]
        if len(set(K[1:])) == 1:
            n = K[1]
            assert n == 3 and PB[0] == 2
            h = [sum(1 for b in B for x in (b, -b) if x % Np == c) for c in range(Np)]
            assert all(PB[c] == 4 * h[c] - 3 for c in range(1, Np)) and all(h[c] == 1 for c in range(1, Np))
            assert the_48(mu, Np)
            found += 1
    assert found == 48


def parity_lemma(Np):
    for f in itertools.product((0, 1), repeat=Np):
        for a in units(Np):
            if all((f[(c - a) % Np] + f[(c + a) % Np]) % 2 == 0 for c in range(Np)):
                assert len(set(f)) == 1
    return True


def test_step_3c_parity_the_count_of_all_64_signs_is_odd_somewhere_and_n_is_odd():
    for Np in (7, 9):
        assert parity_lemma(Np)
        for mu, A, B, K, Km in all_tuples(Np):
            R = [0] * Np
            for s in SIGNS6:
                R[sum(si * m for si, m in zip(s, mu)) % Np] += 1
            assert any(r % 2 for r in R)
            assert all((K[c] + Km[c] - R[c]) % 2 == 0 for c in range(Np))
            if Np == 7 and C7(K, Km):
                assert K[1] % 2 == 1


def F2(A, Np=7):
    return 0 not in A and len({min(a, Np - a) for a in A}) == 3


def test_step_3d_with_nonzero_a_the_count_at_0_is_at_most_6_and_n_is_3():
    Np = 7
    for mu, A, B, K, Km in all_tuples(Np):
        if not F2(A):
            continue
        for r in range(3):
            d = [A[0], A[1], A[2]]
            d[r] = B[r]
            p0 = P(d, Np)[0]
            assert p0 <= 2 and (B[r] != 0 or p0 == 0)
        assert -8 <= K[0] <= 6
        if C7(K, Km):
            raise AssertionError("a tuple with nonzero A meets (C7)")


def test_step_3e_the_mass_off_0_leaves_types_i_and_ii():
    Np = 7
    for mu, A, B, K, Km in all_tuples(Np):
        if not F2(A):
            continue
        for r in range(3):
            o = [A[t] for t in range(3) if t != r]
            sums = sorted((s1 * o[0] + s2 * o[1]) % Np for s1 in (1, -1) for s2 in (1, -1))
            assert sums == sorted({A[r] % Np, -A[r] % Np, 2 * A[r] % Np, -2 * A[r] % Np})
        PB = P(B, Np)
        hB = [sum(1 for r in range(3) for sg in (1, -1) if (sg * B[r]) % Np == c) for c in range(Np)]
        h3 = [sum(1 for r in range(3) for sg in (1, -1) for sg2 in (1, -1) if (sg * B[r] + sg2 * 3 * A[r]) % Np == c)
              for c in range(Np)]
        assert all(K[c] == 6 - hB[c] - h3[c] - PB[c] for c in range(Np))
        z0 = sum(1 for b in B if b == 0)
        z3 = sum(1 for r in range(3) if B[r] in (3 * A[r] % Np, -3 * A[r] % Np))
        assert z0 + z3 <= 3
        assert sum(K[1:]) == 10 + 2 * z0 + 2 * z3 + PB[0]
        if z0 == 3:
            assert PB[0] == 8
        elif z0 == 2:
            assert PB[0] == 0
        elif z0 == 1:
            nz = [b for b in B if b != 0]
            assert PB[0] == (4 if nz[0] in (nz[1], (-nz[1]) % Np) else 0)
        else:
            assert PB[0] in (0, 2)
        typ_i = z0 == 0 and z3 == 3
        nz = [b for b in B if b != 0]
        typ_ii = z0 == 1 and z3 == 1 and nz[0] in (nz[1], (-nz[1]) % Np)
        assert (sum(K[1:]) == 18) == (typ_i or typ_ii)
        if typ_i:
            assert PB[0] == 2


def test_step_3f_type_i_has_a_nonzero_cubic_moment():
    Np = 7
    for d in itertools.product(range(Np), repeat=3):
        assert sum(v * c**3 for c, v in enumerate(Pm(d, Np))) % Np == 48 * d[0] * d[1] * d[2] % Np
    for rho in itertools.product((1, -1), repeat=3):
        assert rho[1] * rho[2] - rho[0] * rho[2] + rho[0] * rho[1] in (1, -3)
    seen = 0
    for mu, A, B, K, Km in all_tuples(Np):
        if not F2(A) or not all(B[r] in (3 * A[r] % Np, -3 * A[r] % Np) for r in range(3)):
            continue
        seen += 1
        br = (A[0] * A[1] * A[2] + A[0] * B[1] * B[2] - B[0] * A[1] * B[2] + B[0] * B[1] * A[2]) % Np
        a3 = A[0] * A[1] * A[2] % Np
        assert br in (3 * a3 % Np, 2 * a3 % Np) and br != 0
        assert sum(v * c**3 for c, v in enumerate(Km)) % Np == 48 * br % Np
        assert any(Km)
    assert seen > 0


def test_step_3g_type_ii_is_excluded_by_the_quadratic_character_and_s():
    Np = 7
    chi = [0] + [int(sp.legendre_symbol(c, 7)) for c in range(1, 7)]
    for d in itertools.product(range(Np), repeat=3):
        if 0 in d:
            assert all(v == 0 for v in Pm(d, Np))
    for A in itertools.product(range(1, Np), repeat=3):
        if F2(A):
            pm = Pm(A, Np)
            assert pm == chi or pm == [-v for v in chi]
    for a in range(1, Np):
        for b in range(1, Np):
            for sg in (1, -1):
                pm = Pm((a, b, sg * b), Np)
                S = [delta(a + 2 * b, Np)[c] + delta(a - 2 * b, Np)[c] - 2 * delta(a, Np)[c]
                     - delta(-a + 2 * b, Np)[c] - delta(-a - 2 * b, Np)[c] + 2 * delta(-a, Np)[c] for c in range(Np)]
                assert pm == S or pm == [-v for v in S]
                assert max(abs(v) for v in S) >= 2
    seen = 0
    for mu, A, B, K, Km in all_tuples(Np):
        nz = [b for b in B if b != 0]
        if F2(A) and len(nz) == 2 and nz[0] in (nz[1], (-nz[1]) % Np):
            seen += 1
            assert any(Km)
    assert seen > 0


def test_step_3_the_criterion_at_7_holds_for_the_48_alone():
    hits = [mu for mu, A, B, K, Km in all_tuples(7) if C7(K, Km)]
    assert len(hits) == 48 and all(the_48(mu, 7) for mu in hits)


# ---------------------------------------------------------------- Step 4, N' = 9
def kinds(A, B):
    return ["first" if a % 3 == 0 else "second" for a in A]


def test_step_4_at_each_axis_one_of_a_and_b_is_divisible_by_3():
    for m1 in units(9):
        for m2 in units(9):
            a, b = (m1 + m2) % 9, (m1 - m2) % 9
            assert (a % 3 == 0) != (b % 3 == 0)
            assert gcd(a if b % 3 == 0 else b, 9) == 1


def test_step_4a_the_second_moment_makes_the_three_axes_of_one_kind():
    Np = 9
    assert sum(c * c for c in units(9)) == 159 and 159 % 9 == 6
    for mu, A, B, K, Km in all_tuples(Np):
        mom = sum(v * c * c for c, v in enumerate(K)) % Np
        assert mom == 16 * sum(a * a for a in A) % Np
        assert (16 * sum(a * a for a in A)) % 3 == kinds(A, B).count("second") % 3
        if C9(K, Km):
            assert mom == 6 * K[1] % Np
            assert len(set(kinds(A, B))) == 1


def test_step_4b_all_of_the_second_kind_fails_at_the_residue_3():
    Np = 9
    seen = 0
    for mu, A, B, K, Km in all_tuples(Np):
        if kinds(A, B) != ["second"] * 3:
            continue
        seen += 1
        assert sum(K[c] for c in units(9)) == 12
        a = [1 if t % 3 == 1 else -1 for t in A]
        x = [(a[r] * A[r]) % 9 for r in range(3)]
        assert all(t % 3 == 1 for t in x)
        j = [(t - 1) // 3 for t in x]
        X = sum(x) % 9
        assert X == (3 + 3 * sum(j)) % 9
        assert Km[3] == a[0] * a[1] * a[2] * ((1 if X == 3 else 0) - (1 if X == 6 else 0))
        assert sum(t * t for t in A) % 9 == (3 + 6 * sum(j)) % 9
        assert not C9(K, Km)
    assert seen > 0


def nu(alpha_others):
    nz = sum(1 for t in alpha_others if t != 0)
    return {0: [4, 0, 0], 1: [0, 2, 2], 2: [2, 1, 1]}[nz]


def test_step_4c_all_of_the_first_kind_the_count_k_by_the_number_of_nonzero_alpha():
    Np = 9
    for mu, A, B, K, Km in all_tuples(Np):
        if kinds(A, B) != ["first"] * 3:
            continue
        assert sum(K[c] for c in units(9)) == 18
        alpha = [{0: 0, 3: 1, 6: -1}[a] for a in A]
        b = [1 if t % 3 == 1 else -1 for t in B]
        y = [(b[r] * B[r]) % 9 for r in range(3)]
        j = [(t - 1) // 3 for t in y]
        Q = [sum(1 for e in ((j[0] + j[1] - j[2]), (j[0] - j[1] + j[2]), (-j[0] + j[1] + j[2])) if e % 3 == jj)
             for jj in range(3)]
        for jj in range(3):
            first3 = sum(nu([alpha[t] for t in range(3) if t != r])[(jj - j[r]) % 3] for r in range(3))
            assert K[1 + 3 * jj] == first3 - Q[jj]
        k = sum(1 for t in alpha if t != 0)
        kpart = len({K[c] for c in units(9)}) == 1
        if k == 0:
            assert kpart == (len(set(j)) == 3)
            if kpart:
                assert the_48(mu, Np)
        elif k in (1, 2):
            assert not kpart
        else:
            assert kpart == (len(set(j)) in (1, 3))


def test_step_4d_with_three_nonzero_alpha_the_odd_count_at_3_does_not_vanish():
    Np = 9
    g = {0: 2, 1: -1, 2: -1}
    for mu, A, B, K, Km in all_tuples(Np):
        if kinds(A, B) != ["first"] * 3:
            continue
        al = [{0: 0, 3: 1, 6: -1}[a] for a in A]
        b = [1 if t % 3 == 1 else -1 for t in B]
        j = [((b[r] * B[r]) % 9 - 1) // 3 for r in range(3)]
        formula = (-3 * al[0] * al[1] * al[2] - al[0] * b[1] * b[2] * g[(j[1] - j[2]) % 3]
                   + al[1] * b[0] * b[2] * g[(j[0] - j[2]) % 3] - al[2] * b[0] * b[1] * g[(j[0] - j[1]) % 3])
        assert Km[3] == formula
        if 0 not in al and len(set(j)) in (1, 3):
            assert Km[3] != 0


def test_step_4_the_criterion_at_9_holds_for_the_48_alone():
    hits = [mu for mu, A, B, K, Km in all_tuples(9) if C9(K, Km)]
    assert len(hits) == 48 and all(the_48(mu, 9) for mu in hits)


if __name__ == "__main__":
    import sys
    tests = [(k, v) for k, v in list(globals().items()) if k.startswith("test_") and callable(v)]
    failed = 0
    for name, f in tests:
        try:
            f()
            print("HOLDS", name)
        except AssertionError as err:
            failed += 1
            print("FAILS", name, err)
    print(f"{len(tests) - failed} of {len(tests)} hold")
    sys.exit(1 if failed else 0)
