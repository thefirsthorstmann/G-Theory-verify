#!/usr/bin/env python3
"""
The third case over GF(2) with phi and phi' independent (any omega): the first-order coefficient of det M - delta^8
at a restriction, in the direction (x, x', y, y') with y, y' general, psi-images independent, x = y + psi(y), x' from
the coefficient of T^2, in both forms (26 December 2026). No file is read. The program prints each coefficient it
computes and asserts nothing.
"""
import time
import section_13_1_library_matrices_and_polynomials_over_f2_for_the_third_case as C
from sympy.polys.rings import ring

t0 = time.time()
R, s1, phi, php, y0, yp0, dd, *E = ring('s1 phi php y0 yp0 dd a b c d p q r t ah bh ch dh ph qh rh th', C.F2)
a, b, c, d, p, q, r, t, ah, bh, ch, dh, ph, qh, rh, th = E
ops = C.make_ops(R)
O, M2, mm, ma, ms, T_, tr, det, iszero = ops
I2, N0, Z2 = M2(1, 0, 0, 1), M2(0, 1, 0, 0), M2(0, 0, 0, 0)
B0 = ms(phi, N0)
y, psiy = M2(a, b, c, d), M2(ah, bh, ch, dh)
yp, psiyp = M2(p, q, r, t), M2(ph, qh, rh, th)
x = ma(y, psiy)
xp = ma(psiyp, yp, mm(B0, psiy), mm(y, B0), ms(y0, mm(x, N0)), ms(s1, x))
X0, Xp0, Y0, Yp0 = ms(phi, N0), ms(php, N0), ms(y0, N0), ms(yp0, N0)
lin0 = C.Mmat(ops, Z2, Z2, Z2, Z2, dd)
base = C.Mmat(ops, X0, Xp0, Y0, Yp0, dd)
full = C.Mmat(ops, x, xp, y, yp, dd)
D1 = C.ddet(R, base, [[full[i][j] + lin0[i][j] for j in range(6)] for i in range(6)]).compose(dd, s1)
baseT = C.Mmat(ops, T_(X0), T_(Xp0), T_(Y0), T_(Yp0), dd)
fullT = C.Mmat(ops, Z2, Z2, T_(psiy), T_(psiyp), dd)
D2 = C.ddet(R, baseT, [[fullT[i][j] + lin0[i][j] for j in range(6)] for i in range(6)]).compose(dd, s1)
print('det at restriction:', C.det6(R, base), '|', C.det6(R, baseT))
print('form 1:', D1)
print('form 2:', D2)
print('%.1f s' % (time.time() - t0))
