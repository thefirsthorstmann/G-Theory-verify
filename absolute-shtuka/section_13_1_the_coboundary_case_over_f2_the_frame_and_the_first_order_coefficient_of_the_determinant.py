#!/usr/bin/env python3
"""
The coboundary case over F2: the frame and the first-order coefficient of the determinant (26 December 2026). It
prints the truth value of each identity and each coefficient it computes, and asserts nothing.

Over F2, third case of the line with omega = s1^2 (gamma + psi(gamma)), frame g = I + gamma N0.
(a) Checks that the first-order system, with y = g zeta g, y' = g zeta' g, is the frame system
      X = zeta u + u zeta^,  W = zeta' u + u zeta'^ + phi Delta(zeta) + y0 X N0,
      E3 = s1^2 (zeta + zeta^) + phi Delta(zeta') + y0 W N0 + y0' X N0,
      E4 = s1^2 (zeta' + zeta'^) + y0' W N0,
    with u = g g^, Delta(z) = z N0 + N0 z^, and the images under psi taken as independent variables.
(b) Prints the first-order coefficient of det M - delta^8 (Theorem 13.1.28) along the family
    zeta = [[a, b], [c, a]], zeta' = [[p, q], [0, p + c]] (a, b, c, p, q constants), y0 = 1, y0' = 0,
    in both forms (M from X, X', Y, Y' and from the transposes of the images).
Exact arithmetic in GF(2)[...]; no file is read.
"""
import time
from sympy.polys.rings import ring
from sympy.polys.domains import GF
from sympy.polys.matrices import DomainMatrix

t0 = time.time()
F2 = GF(2)
R, s1, T, gam, gh, phi, y0, yp0, a, b, c, d, p, q, r, t, ah, bh, ch, dh, ph, qh, rh, th, dd = ring(
    's1 T gam gh phi y0 yp0 a b c d p q r t ah bh ch dh ph qh rh th dd', F2)
O, ONE = R(0), R(1)


def M2(e11, e12, e21, e22):
    return [[R(e11), R(e12)], [R(e21), R(e22)]]


I2 = M2(1, 0, 0, 1)
N0 = M2(0, 1, 0, 0)
Z2 = M2(0, 0, 0, 0)


def mm(A, B):
    return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]


def ma(*Ms):
    out = [[O, O], [O, O]]
    for A in Ms:
        out = [[out[i][j] + A[i][j] for j in range(2)] for i in range(2)]
    return out


def ms(s, A):
    return [[s * A[i][j] for j in range(2)] for i in range(2)]


def tr(A):
    return A[0][0] + A[1][1]


def T_(A):
    return [[A[0][0], A[1][0]], [A[0][1], A[1][1]]]


def iszero(A):
    return all(A[i][j] == 0 for i in range(2) for j in range(2))


g = ma(I2, ms(gam, N0))
gh_ = ma(I2, ms(gh, N0))
u = mm(g, gh_)
sig = gam + gh
om = s1**2 * sig
A0 = ma(ms(s1**2, I2), ms(om, N0))
B0 = ms(phi, N0)


def Delta(z, zh):
    return ma(mm(z, N0), mm(N0, zh))


# ---------------------------------------------------------------------------------------------- (a)
zeta = M2(a, b, c, d)
zetah = M2(ah, bh, ch, dh)
zp = M2(p, q, r, t)
zph = M2(ph, qh, rh, th)
y = mm(mm(g, zeta), g)
psiy = mm(mm(gh_, zetah), gh_)
yp = mm(mm(g, zp), g)
psiyp = mm(mm(gh_, zph), gh_)
x = ma(y, psiy)
w = ma(psiyp, yp, mm(B0, psiy), mm(y, B0), ms(y0, mm(x, N0)))
xp = ma(w, ms(s1, x))
# the four T-coefficients of a0 psi(b_k) + a_k b0 + b_k a0, with b_k = T y + y', a_k = (T + s1) x + x'
# computed from the matrices with T as a variable
a0 = ma(ms(T**2, I2), ms(T, B0), A0)
b0 = ma(ms(T**2, I2), ms(y0 * T, N0), ms(yp0, N0))
bk = ma(ms(T, y), yp)
psibk = ma(ms(T, psiy), psiyp)
ak = ma(ms(T + s1, x), xp)
S = ma(mm(a0, psibk), mm(ak, b0), mm(bk, a0))


def coeffT(A, j):
    out = [[O, O], [O, O]]
    for i in range(2):
        for k in range(2):
            e = A[i][k]
            out[i][k] = R({m: cf for m, cf in e.items() if m[1] == j}) if e != 0 else O
            # divide out T^j
            out[i][k] = R({tuple(mm_ if idx != 1 else 0 for idx, mm_ in enumerate(m)): cf
                           for m, cf in out[i][k].items()}) if out[i][k] != 0 else O
    return out


C3, C2, C1, C0 = coeffT(S, 3), coeffT(S, 2), coeffT(S, 1), coeffT(S, 0)
print('(a) T^3 coefficient zero:', iszero(C3), '; T^2 coefficient zero:', iszero(C2))
X = ma(mm(zeta, u), mm(u, zetah))
W = ma(mm(zp, u), mm(u, zph), ms(phi, Delta(zeta, zetah)), ms(y0, mm(X, N0)))
E3 = ma(ms(s1**2, ma(zeta, zetah)), ms(phi, Delta(zp, zph)), ms(y0, mm(W, N0)), ms(yp0, mm(X, N0)))
E4 = ma(ms(s1**2, ma(zp, zph)), ms(yp0, mm(W, N0)))
print('(a) g x g^ = X:', iszero(ma(mm(mm(g, x), gh_), X)))
print('(a) g w g^ = W:', iszero(ma(mm(mm(g, w), gh_), W)))
print('(a) g C1 g^ = E3:', iszero(ma(mm(mm(g, C1), gh_), E3)))
print('(a) g C0 g^ = E4:', iszero(ma(mm(mm(g, C0), gh_), E4)))
for nm, E in (('E3', E3), ('E4', E4), ('X', X), ('W', W)):
    print('   ', nm, [[str(E[i][j]) for j in range(2)] for i in range(2)])


# ---------------------------------------------------------------------------------------------- (b)
def Mmat(X_, Xp_, Y_, Yp_, D):
    I = I2
    rows = []
    blocks = [[ma(ms(D, I), X_, Y_), I, I],
              [ma(Xp_, Yp_), ma(ms(D, I), Y_), ma(ms(D, I), X_)],
              [ms(D, Xp_), ma(ms(D * D, I), ms(D, Y_), Yp_), Xp_]]
    for bi in range(3):
        for i in range(2):
            rows.append([blocks[bi][bj][i][j] for bj in range(3) for j in range(2)])
    return rows


def det6(rows):
    return DomainMatrix([[R.to_domain().convert(e) for e in row] for row in rows], (6, 6), R.to_domain()).det()


def ddet(base, direc):
    """first-order coefficient of det(base + eps*direc): sum over columns replaced"""
    tot = O
    for j in range(6):
        rows = [[(direc[i][jj] if jj == j else base[i][jj]) for jj in range(6)] for i in range(6)]
        tot += det6(rows)
    return tot


# the family: zeta = [[a, b], [c, a]], zeta' = [[p, q], [0, p + c]] with a, b, c, p, q constant,
# so that psi(zeta) = zeta, psi(zeta') = zeta'
zetaF = M2(a, b, c, a)
zpF = M2(p, q, 0, p + c)
for (Y0v, Yp0v) in ((1, 0),):
    yF = mm(mm(g, zetaF), g)
    psiyF = mm(mm(gh_, zetaF), gh_)
    ypF = mm(mm(g, zpF), g)
    psiypF = mm(mm(gh_, zpF), gh_)
    xF = ma(yF, psiyF)
    wF = ma(psiypF, ypF, mm(B0, psiyF), mm(yF, B0), ms(R(Y0v), mm(xF, N0)))
    xpF = ma(wF, ms(s1, xF))
    php = s1 * phi + om
    X0, Xp0, Y0, Yp0 = ms(phi, N0), ms(php, N0), ms(R(Y0v), N0), ms(R(Yp0v), N0)
    base = Mmat(X0, Xp0, Y0, Yp0, dd)
    print('(b) det M at the restriction, with d free:', det6(base))
    # direction: M is affine-linear in (X, X', Y, Y') for fixed d, except the d*X' and d*Y entries which are linear too
    full = Mmat(xF, xpF, yF, ypF, dd)
    lin0 = Mmat(Z2, Z2, Z2, Z2, dd)
    direc = [[full[i][j] + lin0[i][j] for j in range(6)] for i in range(6)]
    D1 = ddet(base, direc)
    D1s = R(D1).compose(dd, s1)
    print('(b) first-order coefficient of det M - delta^8 (d = s1):', D1s)
    # transposed form: base = transposes of the restriction; direction = (0, 0, psi(y)^T, psi(y')^T)
    baseT = Mmat(T_(X0), T_(Xp0), T_(Y0), T_(Yp0), dd)
    fullT = Mmat(Z2, Z2, T_(psiyF), T_(psiypF), dd)
    direcT = [[fullT[i][j] + lin0[i][j] for j in range(6)] for i in range(6)]
    D2 = R(ddet(baseT, direcT)).compose(dd, s1)
    print('(b) first-order coefficient, transposed form (d = s1):', D2)
print('%.1f s' % (time.time() - t0))
