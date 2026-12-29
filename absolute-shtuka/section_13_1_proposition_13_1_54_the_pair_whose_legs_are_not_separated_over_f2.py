#!/usr/bin/env python3
"""
the program of Proposition 13.1.54 (26 December 2026): exploratory check of a candidate commuting pair over GF(2)[s1, s2] whose legs are not
separated, in the third case of the line with phi = 0, omega = s1^2 (gamma + psi(gamma)), (y0, y0') = (1, 0).

Construction (characteristic 2): Theta = T^2 N0 + T s2 I + s2^2 N0^T (square-zero);
  b* = (T + s2)^2 I + (T + s2) Y* + Y'*,  Y* = [[0, 1 + s2], [s2 + s2^2, 0]],
  Y'* = [[s2^2 + s2^3, s2 + s2^2], [s2^2 + s2^3, s2 + s2^2]];
  a* = (T + s1)^2 I + sigma Theta, sigma = gamma + psi(gamma);  a = g a* g^,  b = g b* g,  g = I + gamma N0.
Checks, all exact: Theta b* = b* Theta(s2 -> s2^2); the general identity a psi1(b) = b psi2(a) with gamma, gamma^
independent; then for gamma = s1, s1^2, s1 + s1^3 with psi1 the substitution s1 -> s1^2: the commutation, the
determinant conditions, the restriction to s2 = 0, non-separation, the equations (L), (E1)-(E3), det M = delta^8 in
both forms, and A1 A2 != A2 A1. No file is read.
"""
import time
import section_13_1_library_matrices_and_polynomials_over_f2_with_symbols_and_with_integers as C
from sympy.polys.rings import ring

t0 = time.time()
R, T, U, s1, s2, gam, gh = ring('T U s1 s2 gam gh', C.F2)
ops = C.make_ops(R)
O, M2, mm, ma, ms, T_, tr, det, iszero = ops
I2, N0, N0T = M2(1, 0, 0, 1), M2(0, 1, 0, 0), M2(0, 0, 1, 0)


def msub(A, var, val):
    return [[R(A[i][j]).compose(var, val) for j in range(2)] for i in range(2)]


Theta = ma(ms(T**2, N0), ms(T * s2, I2), ms(s2**2, N0T))
Ys = M2(0, 1 + s2, s2 + s2**2, 0)
Yps = M2(s2**2 + s2**3, s2 + s2**2, s2**2 + s2**3, s2 + s2**2)
bs = ma(ms((T + s2)**2, I2), ms(T + s2, Ys), Yps)
print('Theta square-zero:', iszero(mm(Theta, Theta)), '; Theta at s2 = 0 is T^2 N0:', iszero(ma(msub(Theta, s2, 0), ms(T**2, N0))))
print('det b* = (T + s2)^4:', det(bs) == (T + s2)**4)
print('Theta b* = b* Theta(s2^2):', iszero(ma(mm(Theta, bs), mm(bs, msub(Theta, s2, s2**2)))))
sig = gam + gh
g = ma(I2, ms(gam, N0))
ghat = ma(I2, ms(gh, N0))
a_s = ma(ms((T + s1)**2, I2), ms(sig, Theta))
a = mm(mm(g, a_s), ghat)
b = mm(mm(g, bs), g)
psi1b = mm(mm(ghat, bs), ghat)          # psi1(g) = g^, and b* has no s1
psi2a = msub(a, s2, s2**2)
print('general identity a psi1(b) = b psi2(a) (gamma, gamma^ independent):', iszero(ma(mm(a, psi1b), mm(b, psi2a))))
print('det a = (T + s1)^4 (general):', det(a) == (T + s1)**4, '; det b = (T + s2)^4:', det(b) == (T + s2)**4)


def coeffs_in(A, var_shift, base):
    """A as a polynomial in U = T + base: returns the matrices of U^2, U^1, U^0"""
    As = msub(A, T, U + base)
    out = []
    for k in (2, 1, 0):
        out.append([[R({m[:1] + (0,) + m[2:]: cf for m, cf in As[i][j].items() if m[1] == k}) if As[i][j] != 0 else O
                     for j in range(2)] for i in range(2)])
    return out


for gname, gpoly in (('s1', s1), ('s1^2', s1**2), ('s1 + s1^3', s1 + s1**3)):
    sub = lambda A: [[R(A[i][j]).compose(gam, gpoly).compose(gh, gpoly.compose(s1, s1**2)) for j in range(2)] for i in range(2)]
    aa, bb = sub(a), sub(b)
    lhs = mm(aa, msub(bb, s1, s1**2))
    rhs = mm(bb, msub(aa, s2, s2**2))
    comm_ok = iszero(ma(lhs, rhs))
    lead_a, X, Xp = coeffs_in(aa, None, s1)
    lead_b, Y, Yp = coeffs_in(bb, None, s2)
    lead_ok = iszero(ma(lead_a, I2)) and iszero(ma(lead_b, I2))
    dets_ok = all(e == 0 for e in [tr(X), tr(Xp) + det(X), tr(mm(X, Xp)), det(Xp), tr(Y), tr(Yp) + det(Y), tr(mm(Y, Yp)), det(Yp)])
    om = R(s1**2 * (gpoly + gpoly.compose(s1, s1**2)))
    restr = (iszero(msub(X, s2, 0)) and iszero(ma(msub(Xp, s2, 0), ms(om, N0))) and iszero(ma(msub(Y, s2, 0), N0))
             and iszero(msub(Yp, s2, 0)))
    X_has_s2 = any(R(X[i][j]).degree(s2) > 0 for i in range(2) for j in range(2))
    Y_has_s1 = any(R(Y[i][j]).degree(s1) > 0 for i in range(2) for j in range(2))
    # (L), (E1)-(E3) of Proposition 13.1.24(a), characteristic 2, delta = s2 + s1
    de = s2 + s1
    Xt, Xpt = msub(X, s2, s2**2), msub(Xp, s2, s2**2)
    Yt, Ypt = msub(Y, s1, s1**2), msub(Yp, s1, s1**2)
    D, D1, D2 = ma(Xt, X), ma(Xpt, Xp), ma(Ypt, Yp)
    L = ma(D, Yt, Y)
    E1 = ma(mm(X, Yt), mm(Y, Xt), ms(de, D), D1, D2)
    E2 = ma(mm(X, Ypt), mm(Yp, Xt), mm(Xp, Yt), mm(Y, Xpt), ms(de, ma(D1, D2)))
    E3 = ma(mm(Xp, Ypt), mm(Yp, Xpt), ms(de**2, D1), ms(de, ma(mm(Xp, Yt), mm(Y, Xpt))))
    eqs_ok = all(iszero(E) for E in (L, E1, E2, E3))
    dm1 = C.det6(R, C.Mmat(ops, X, Xp, Y, Yp, de)) == de**8
    dm2 = C.det6(R, C.Mmat(ops, T_(Xt), T_(Xpt), T_(Yt), T_(Ypt), de)) == de**8
    honest = iszero(ma(mm(X, Y), mm(Y, X))) and iszero(ma(mm(X, Yp), mm(Yp, X), mm(Xp, Y), mm(Y, Xp)))
    print('gamma = %s: commute %s; I at infinity %s; det conditions %s; restriction (0, omega N0, N0, 0) %s; X has s2 %s; '
          'Y has s1 %s; (L),(E1)-(E3) %s; det M = delta^8: %s %s; [X,Y] = 0 and second relation: %s  (%.1f s)'
          % (gname, comm_ok, lead_ok, dets_ok, restr, X_has_s2, Y_has_s1, eqs_ok, dm1, dm2, honest, time.time() - t0))
    if gname == 's1':
        for nm, Mx in (('X', X), ('X\'', Xp), ('Y', Y), ('Y\'', Yp)):
            print('    %s = %s' % (nm, [[str(Mx[i][j]) for j in range(2)] for i in range(2)]))
print('%.1f s' % (time.time() - t0))
