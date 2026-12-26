"""
Helper module of section_13_1_the_third_case_over_f2_the_first_order_coefficient_of_the_determinant_for_any_omega.py,
which imports it (26 December 2026). Exact arithmetic over GF(2) only.

Two arithmetics:
  - a sympy polynomial ring over GF(2) for symbolic identities (images under psi taken as independent variables);
  - polynomials in s1 over GF(2) as Python integers (bit i = coefficient of s1^i) for exhaustive and order-by-order work.
Conventions (named): N0 = [[0, 1], [0, 0]]; psi = psi^(1): s1 -> s1^2; the line s2 = 0; characteristic 2, so every sign
is +; the frame g = I + gamma N0, with g^2 = I.
"""
from sympy.polys.rings import ring
from sympy.polys.domains import GF
from sympy.polys.matrices import DomainMatrix

F2 = GF(2)


# ------------------------------------------------------------------ 2 x 2 matrices over any commutative ring
def make_ops(Rz):
    O = Rz(0)

    def M2(e11, e12, e21, e22):
        return [[Rz(e11), Rz(e12)], [Rz(e21), Rz(e22)]]

    def mm(A, B):
        return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]

    def ma(*Ms):
        out = [[O, O], [O, O]]
        for A in Ms:
            out = [[out[i][j] + A[i][j] for j in range(2)] for i in range(2)]
        return out

    def ms(s, A):
        return [[s * A[i][j] for j in range(2)] for i in range(2)]

    def T_(A):
        return [[A[0][0], A[1][0]], [A[0][1], A[1][1]]]

    def tr(A):
        return A[0][0] + A[1][1]

    def det(A):
        return A[0][0] * A[1][1] + A[0][1] * A[1][0]

    def iszero(A):
        return all(A[i][j] == 0 for i in range(2) for j in range(2))

    return O, M2, mm, ma, ms, T_, tr, det, iszero


def Mmat(ops, X_, Xp_, Y_, Yp_, D):
    """The 6 x 6 matrix of Theorem 13.1.28 in characteristic 2."""
    O, M2, mm, ma, ms, T_, tr, det, iszero = ops
    I2 = M2(1, 0, 0, 1)
    blocks = [[ma(ms(D, I2), X_, Y_), I2, I2],
              [ma(Xp_, Yp_), ma(ms(D, I2), Y_), ma(ms(D, I2), X_)],
              [ms(D, Xp_), ma(ms(D * D, I2), ms(D, Y_), Yp_), Xp_]]
    return [[blocks[bi][bj][i][j] for bj in range(3) for j in range(2)] for bi in range(3) for i in range(2)]


def det6(Rz, rows):
    DOM = Rz.to_domain()
    return Rz(DomainMatrix([[DOM.convert(e) for e in row] for row in rows], (6, 6), DOM).det())


def ddet(Rz, base, direc):
    """the coefficient of eps in det(base + eps direc), as a sum over replaced columns"""
    tot = Rz(0)
    for j in range(6):
        tot += det6(Rz, [[(direc[i][jj] if jj == j else base[i][jj]) for jj in range(6)] for i in range(6)])
    return tot


# ------------------------------------------------------------------ polynomials in s1 over GF(2) as integers
def pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def ppsi(a):
    r, i = 0, 0
    while a:
        if a & 1:
            r |= 1 << (2 * i)
        a >>= 1
        i += 1
    return r


def pdeg(a):
    return a.bit_length() - 1


def pstr(a):
    if a == 0:
        return '0'
    ts = []
    for i in range(a.bit_length()):
        if (a >> i) & 1:
            ts.append('1' if i == 0 else ('s1' if i == 1 else 's1^%d' % i))
    return ' + '.join(ts)


def in_C(h):
    """True exactly when h = s1^2 (kappa^2 + kappa) for a polynomial kappa over GF(2): s1^2 divides h, and h / s1^2 has
    no constant term and, for each odd m, an even number of non-zero coefficients at s1^m, s1^(2m), s1^(4m), ..."""
    if h & 0b11:
        return False
    hp = h >> 2
    if hp & 1:
        return False
    dg = pdeg(hp)
    for m0 in range(1, dg + 1, 2):
        par, m = 0, m0
        while m <= dg:
            par ^= (hp >> m) & 1
            m *= 2
        if par:
            return False
    return True


def AS_inverse(hp):
    """kappa with kappa(0) = 0 and kappa^2 + kappa = hp, when hp lies in the image of the Artin-Schreier map
    (cumulative sums along each chain m, 2m, 4m, ... for m odd); linear in hp"""
    dg = pdeg(hp)
    k = 0
    for m0 in range(1, dg + 1, 2):
        run, m = 0, m0
        while m <= dg:
            run ^= (hp >> m) & 1
            if run:
                k |= 1 << m
            m *= 2
    return k
