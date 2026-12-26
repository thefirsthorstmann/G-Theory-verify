#!/usr/bin/env python3
"""
The coboundary case over F2: the first-order coefficient of det M - delta^8 in a general direction, and the series
check (26 December 2026). It prints the truth value of each identity and each coefficient it computes, and asserts
nothing.

(a) The first-order coefficient of det M - delta^8 at the restriction (d = s1), in the direction (x, x', y, y') built
    from general zeta, zeta' in the frame (images under psi independent), over GF(2), y0 and y0' symbolic.
    Both forms (M from X, X', Y, Y'; and from the transposes of the images).
(b) Series check: with lower coefficients Y_j = al_j I + be_j N0, Y'_j = alp_j I + bep_j N0 (1 <= j < k, al_j = alp_j = 0
    for 2j < k), and order-k coefficients from the family, the coefficient of s2^k of det M - delta^8 (delta = s2 + s1)
    equals the derivative of (a), for k = 1..5. Exact, GF(2).
"""
import time
from sympy.polys.rings import ring
from sympy.polys.domains import GF
from sympy.polys.matrices import DomainMatrix

t0 = time.time()
F2 = GF(2)
names = ('s1 s2 gam gh phi y0 yp0 a b c d p q r t ah bh ch dh ph qh rh th dd '
         + ' '.join('al%d be%d alp%d bep%d' % (j, j, j, j) for j in range(1, 5)))
R, *gens = ring(names, F2)
G = dict(zip(names.split(), gens))
s1, s2, gam, gh, phi, y0, yp0, dd = (G[n] for n in 's1 s2 gam gh phi y0 yp0 dd'.split())
O = R(0)


def M2(e11, e12, e21, e22):
    return [[R(e11), R(e12)], [R(e21), R(e22)]]


I2, N0, Z2 = M2(1, 0, 0, 1), M2(0, 1, 0, 0), M2(0, 0, 0, 0)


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


g = ma(I2, ms(gam, N0))
gh_ = ma(I2, ms(gh, N0))
sig = gam + gh
om = s1**2 * sig
B0 = ms(phi, N0)
php = s1 * phi + om


def direction(zeta, zetah, zp, zph):
    y = mm(mm(g, zeta), g)
    psiy = mm(mm(gh_, zetah), gh_)
    yp = mm(mm(g, zp), g)
    psiyp = mm(mm(gh_, zph), gh_)
    x = ma(y, psiy)
    w = ma(psiyp, yp, mm(B0, psiy), mm(y, B0), ms(y0, mm(x, N0)))
    xp = ma(w, ms(s1, x))
    return x, xp, y, yp, psiy, psiyp


def Mmat(X_, Xp_, Y_, Yp_, D):
    blocks = [[ma(ms(D, I2), X_, Y_), I2, I2],
              [ma(Xp_, Yp_), ma(ms(D, I2), Y_), ma(ms(D, I2), X_)],
              [ms(D, Xp_), ma(ms(D * D, I2), ms(D, Y_), Yp_), Xp_]]
    return [[blocks[bi][bj][i][j] for bj in range(3) for j in range(2)] for bi in range(3) for i in range(2)]


DOM = R.to_domain()


def det6(rows):
    return DomainMatrix([[DOM.convert(e) for e in row] for row in rows], (6, 6), DOM).det()


def ddet(base, direc):
    tot = O
    for j in range(6):
        tot += det6([[(direc[i][jj] if jj == j else base[i][jj]) for jj in range(6)] for i in range(6)])
    return tot


lin0 = Mmat(Z2, Z2, Z2, Z2, dd)
X0, Xp0, Y0, Yp0 = ms(phi, N0), ms(php, N0), ms(y0, N0), ms(yp0, N0)
base = Mmat(X0, Xp0, Y0, Yp0, dd)
baseT = Mmat(T_(X0), T_(Xp0), T_(Y0), T_(Yp0), dd)
print('det M at the restriction (d free) = d^8:', det6(base) == dd**8, '; transposed:', det6(baseT) == dd**8)

# (a) general zeta, zeta'
zeta = M2(G['a'], G['b'], G['c'], G['d'])
zetah = M2(G['ah'], G['bh'], G['ch'], G['dh'])
zp = M2(G['p'], G['q'], G['r'], G['t'])
zph = M2(G['ph'], G['qh'], G['rh'], G['th'])
x, xp, y, yp, psiy, psiyp = direction(zeta, zetah, zp, zph)
full = Mmat(x, xp, y, yp, dd)
D1 = R(ddet(base, [[full[i][j] + lin0[i][j] for j in range(6)] for i in range(6)])).compose(dd, s1)
fullT = Mmat(Z2, Z2, T_(psiy), T_(psiyp), dd)
D2 = R(ddet(baseT, [[fullT[i][j] + lin0[i][j] for j in range(6)] for i in range(6)])).compose(dd, s1)
print('(a) general direction, form 1:', D1)
print('(a) general direction, form 2:', D2)


# (b) series check along the family zeta = [[a, b], [c, a]], zeta' = [[p, q], [0, p + c + al_{k/2}]] (constants)
def trunc(e, K):
    return R({m: cf for m, cf in e.items() if m[1] < K}) if e != 0 else O


def mtrunc(A, K):
    return [[trunc(A[i][j], K) for j in range(2)] for i in range(2)]


def det6_trunc(rows, K):
    # Berkowitz-free: exact det then truncate (sizes are small)
    return trunc(R(det6(rows)), K)


for k in range(1, 6):
    al = {j: (G['al%d' % j] if 2 * j >= k else O) for j in range(1, k)}
    alp = {j: (G['alp%d' % j] if 2 * j >= k else O) for j in range(1, k)}
    Yser = ma(Y0, *[ms(s2**j, ma(ms(al[j], I2), ms(G['be%d' % j], N0))) for j in range(1, k)])
    Ypser = ma(Yp0, *[ms(s2**j, ma(ms(alp[j], I2), ms(G['bep%d' % j], N0))) for j in range(1, k)])
    ext = al.get(k // 2, O) if k % 2 == 0 else O
    zF = M2(G['a'], G['b'], G['c'], G['a'])
    zpF = M2(G['p'], G['q'], 0, G['p'] + G['c'] + ext)
    x, xp, y, yp, psiy, psiyp = direction(zF, zF, zpF, zpF)
    Xs = ma(X0, ms(s2**k, x))
    Xps = ma(Xp0, ms(s2**k, xp))
    Ys = ma(Yser, ms(s2**k, y))
    Yps = ma(Ypser, ms(s2**k, yp))
    delta = s2 + s1
    K = k + 1
    v1 = det6_trunc(Mmat(Xs, Xps, Ys, Yps, delta), K) + trunc(delta**8, K)
    # transposed form: X~ = X0 mod s2^(k+1), Y~ = Yser + s2^k psi(y)
    v2 = det6_trunc(Mmat(T_(X0), T_(Xp0), T_(ma(Yser, ms(s2**k, psiy))), T_(ma(Ypser, ms(s2**k, psiyp))), delta), K) \
        + trunc(delta**8, K)
    c1 = R({m: cf for m, cf in v1.items() if m[1] == k}) if v1 != 0 else O
    c2 = R({m: cf for m, cf in v2.items() if m[1] == k}) if v2 != 0 else O
    low1 = trunc(v1, k)
    low2 = trunc(v2, k)
    print('(b) k = %d: below s2^k zero: %s %s; coefficient of s2^k: %s | %s  (%.1f s)'
          % (k, low1 == 0, low2 == 0, c1, c2, time.time() - t0))
print('%.1f s' % (time.time() - t0))
