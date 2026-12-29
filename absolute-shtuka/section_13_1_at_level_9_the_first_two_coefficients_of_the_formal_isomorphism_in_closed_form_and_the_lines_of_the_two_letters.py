"""27 December 2026. At levels 9 and 18, the first two coefficients of the formal
isomorphism of Proposition 13.1.115 in closed form, and the lines of the two letters.

For a crossing Y = F*E_z(m): e+-(2) are the projectors of the step (Y*sigma_2)^6 and e+-(5) those of (Y*sigma_5)^6,
for the square root of -255 congruent to -1 modulo 128; sigma_2 is the letter 2 at level 9 and the letter 11 at
level 18.  X2(u) = (lam/pi) e+(2) Y + (pi/lam) e-(2) Y and X5(u) the same with e+-(5); lam = pi - u.

Statements, each in all 96 crossing matrices of each level:
 M1  Y*sigma_2(e+-(2)) = e+-(2)*Y and Y*sigma_5(e+-(5)) = e+-(5)*Y: each letter's lines are stable under its twist.
 M2  Y*sigma_2(e+(5)) = e+(5)*Y fails and Y*sigma_5(e+(2)) = e+(2)*Y fails: neither is stable under the other.
 M3  D = e+(2) - e+(5) has least valuation 0 at the place over 2 (the lines differ modulo pi); e+(5) is not e-(2).
 M4  The closed forms  Q_1 = pibar*D  and  Q_2 = D/pi^2 + pibar*Y*sigma_2(D)*Y^-1 - (pibar/pi)*D*(1 - 2 e+(2))
     satisfy the equation Q*X2 = X5*sigma~(Q) in the coefficients of u and u^2:
        Q_1*X2_0 + X2_1 = X5_1 ,      Q_2*X2_0 + Q_1*X2_1 + X2_2 = X5_2 + X5_0*sigma_2(Q_1) ,
     with X_0 = Y, X_1 = (e- - e+)Y/pi, X_2 = e-Y/pi^2 (the expansion of lam/pi = 1 - u/pi and pi/lam).
 M5  Q_1 has least valuation 1; Q_2 has least valuation -2; Q_2 - D/pi^2 has least valuation at least -1.
 M6  The coefficients X_1, X_2 used in M4 are those of the definition: (pi - u)*X(u) = pi*Y + (-2 e+ Y)*u
     + (e+ Y/pi)*u^2 exactly, a polynomial with entries integral at 2.
"""
import os
import sys
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_1_library_exact_arithmetic_in_q_zeta_28_and_q_zeta_36_with_a_2_adic_square_root import Field

L, D255, r0, t8, e2, e5 = 36, 255, -1, 1, 29, 5
K = Field(L, D255)
K.setroot(r0)
h, mm, aut, sc, plus = K.q(1, 2), K.mmul, K.maut, K.msc, K.madd
minus = lambda A, B: plus(A, sc(K.q(-1), B))
piv = K.mul(K.pibar, h)                                             # 1/pi
piv2 = K.mul(piv, piv)
winv, zeroM = K.mul(K.w, K.q(-1, D255)), (K.zero,) * 4
lin = lambda p, q: K.mul(h, K.add(K.q(p), K.mul(K.q(q), K.i)))
FR = [(lin(a[0], a[3]), lin(a[2], a[1]), lin(-a[2], a[1]), lin(a[0], -a[3])) for a in product((1, -1), repeat=4)]
BAD = 0


def projectors(Y, e):
    V = K.prod([aut(Y, pow(e, j, L)) for j in range(6)])
    assert K.tr(V) == K.q(t8, 8)
    S = sc(winv, plus(sc(K.q(16), V), sc(K.q(-t8), K.I)))
    return sc(h, plus(K.I, S)), sc(h, minus(K.I, S))


def report(tag, text, n, total):
    global BAD
    ok = n == total
    BAD += not ok
    print("  %s  %s  %s  [%d of %d]" % ("PASS" if ok else "FAIL", tag, text, n, total))


for N in (9, 18):
    st = L // (2 * N)
    MOM = [m for m in range(2 * N) if m % 3 and (N % 2 or m % 2)]
    Ys = sorted({mm(F, (K.z(-st * m), K.zero, K.zero, K.z(st * m))) for F in FR for m in MOM})
    c = dict.fromkeys(("M1", "M2", "M3", "M4", "M5", "M6"), 0)
    for Y in Ys:
        Yi = K.adj(Y)
        ep2, em2 = projectors(Y, e2)
        ep5, em5 = projectors(Y, e5)
        c["M1"] += (mm(Y, aut(ep2, e2)) == mm(ep2, Y) and mm(Y, aut(em2, e2)) == mm(em2, Y)
                    and mm(Y, aut(ep5, e5)) == mm(ep5, Y) and mm(Y, aut(em5, e5)) == mm(em5, Y))
        c["M2"] += mm(Y, aut(ep5, e2)) != mm(ep5, Y) and mm(Y, aut(ep2, e5)) != mm(ep2, Y)
        Dm = minus(ep2, ep5)
        c["M3"] += Dm != zeroM and K.mvals(Dm)[0] == 0 and ep5 != em2 and ep5 != ep2
        X2 = [Y, sc(piv, mm(minus(em2, ep2), Y)), sc(piv2, mm(em2, Y))]
        X5 = [Y, sc(piv, mm(minus(em5, ep5), Y)), sc(piv2, mm(em5, Y))]
        Q1 = sc(K.pibar, Dm)
        Q2 = plus(plus(sc(piv2, Dm), sc(K.pibar, mm(mm(Y, aut(Dm, e2)), Yi))),
                  sc(K.q(-1), sc(K.mul(K.pibar, piv), mm(Dm, minus(K.I, sc(K.q(2), ep2))))))
        eq1 = plus(mm(Q1, X2[0]), X2[1]) == X5[1]
        eq2 = plus(plus(mm(Q2, X2[0]), mm(Q1, X2[1])), X2[2]) == plus(X5[2], mm(X5[0], aut(Q1, e2)))
        c["M4"] += eq1 and eq2
        c["M5"] += (K.mvals(Q1)[0] == 1 and K.mvals(Q2)[0] == -2
                    and (minus(Q2, sc(piv2, Dm)) == zeroM or K.mvals(minus(Q2, sc(piv2, Dm)))[0] >= -1))
        ok6 = True
        for X, ep in ((X2, ep2), (X5, ep5)):
            # (pi - u)*(X_0 + X_1 u + X_2 u^2 + X_3 u^3 + ...) with X_k = e-Y/pi^k for k >= 2: the coefficients of
            # u^0, u^1, u^2 are pi*X_0, pi*X_1 - X_0, pi*X_2 - X_1, and pi*X_(k+1) - X_k = 0 for k >= 2.
            c0, c1, c2 = sc(K.pi, X[0]), minus(sc(K.pi, X[1]), X[0]), minus(sc(K.pi, X[2]), X[1])
            ok6 = ok6 and c0 == sc(K.pi, Y) and c1 == sc(K.q(-2), mm(ep, Y)) and c2 == sc(piv, mm(ep, Y))
            ok6 = ok6 and K.integral(c0) and K.integral(c1) and K.integral(c2)
        c["M6"] += ok6
    T = len(Ys)
    print("level %d: %d crossing matrices" % (N, T))
    report("M1", "each letter's two lines are stable under its own twist", c["M1"], T)
    report("M2", "the lines of the letter 5 are not stable under Y*sigma_2, nor those of sigma_2 under Y*sigma_5", c["M2"], T)
    report("M3", "e+(2) - e+(5) has least valuation 0 at the place over 2; e+(5) is neither e+(2) nor e-(2)", c["M3"], T)
    report("M4", "the closed forms of Q_1 and Q_2 satisfy the equation in the coefficients of u and u^2", c["M4"], T)
    report("M5", "Q_1 has least valuation 1, Q_2 has least valuation -2, Q_2 - D/pi^2 has valuation at least -1", c["M5"], T)
    report("M6", "(pi - u)*X(u) = pi*Y - 2 e+Y u + (e+Y/pi) u^2, integral at 2, for both lifts", c["M6"], T)
print("\nFAILS: %d" % BAD)
sys.exit(1 if BAD else 0)
