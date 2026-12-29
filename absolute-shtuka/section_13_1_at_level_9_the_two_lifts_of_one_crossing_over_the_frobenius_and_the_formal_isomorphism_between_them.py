"""27 December 2026. At levels 9 and 18, the two lifts of one crossing over the Frobenius
at 2, and the formal isomorphism between them.

For a crossing Y = F*E_z(m), the letter sigma_2 (2 at level 9, 11 at level 18) has the step V2 = (Y*sigma_2)^6 and
the letter 5 has the step V5 = (Y*sigma_5)^6, with projectors e+-(2) and e+-(5).  Both
    X2(u) = (lam/pi)*e+(2)*Y + (pi/lam)*e-(2)*Y     and     X5(u) = (lam/pi)*e+(5)*Y + (pi/lam)*e-(5)*Y,   lam = pi - u,
are integral at 2 after multiplication by lam, have determinant 1 and the value Y at u = 0.  Followed by the
Frobenius (sigma_2 on coefficients, u -> u^2), both are lifts of the twist Y*sigma_2 with the leg lam.  X2 is the
canonical lift of that twist; X5 is what the recipe gives when it is applied to the crossing of the letter 5.

A matrix series Q(u) = 1 + Q_1 u + Q_2 u^2 + ... with  Q(u)*X2(u) = X5(u)*sigma_2(Q)(u^2)  exists and is unique
over the field (the coefficient of u^k determines Q_k from the lower ones, as in the proof of Theorem 9.25).
This program computes Q_1, ..., Q_KMAX exactly in every crossing and reports the least valuation of the entries
of each Q_k at the place over 2, in units of pi.  A coefficient of negative valuation shows that the two lifts are
not isomorphic over O_2[[u]] by an isomorphism that is the identity at u = 0.
Control: with X5 replaced by g*X2*sigma~(g)^-1 for the integral g = 1 + u*E12, the recursion returns Q = g.
"""
import os
import sys
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_1_library_exact_arithmetic_in_q_zeta_28_and_q_zeta_36_with_a_2_adic_square_root import Field

KMAX = 8
BAD = 0
L, D, r0, t8, e2 = 36, 255, -1, 1, 29
K = Field(L, D)
K.setroot(r0)
h, mm, aut = K.q(1, 2), K.mmul, K.maut
piv = K.mul(K.pibar, h)                                             # 1/pi
winv, zeroM = K.mul(K.w, K.q(-1, D)), (K.zero,) * 4
lin = lambda p, q: K.mul(h, K.add(K.q(p), K.mul(K.q(q), K.i)))
FR = [(lin(a[0], a[3]), lin(a[2], a[1]), lin(-a[2], a[1]), lin(a[0], -a[3])) for a in product((1, -1), repeat=4)]


def projectors(Y, e):
    V = K.prod([aut(Y, pow(e, j, L)) for j in range(6)])
    assert K.tr(V) == K.q(t8, 8)
    S = K.msc(winv, K.madd(K.msc(K.q(16), V), K.msc(K.q(-t8), K.I)))
    return K.msc(h, K.madd(K.I, S)), K.msc(h, K.madd(K.I, K.msc(K.q(-1), S)))


def lift(Y, ep, em):
    """the coefficients X_0..X_KMAX of (lam/pi) e+ Y + (pi/lam) e- Y in powers of u"""
    eY = mm(em, Y)
    X = [Y, K.msc(piv, K.madd(eY, K.msc(K.q(-1), mm(ep, Y))))]
    c = piv
    for k in range(2, KMAX + 1):
        c = K.mul(c, piv)
        X.append(K.msc(c, eY))
    return X


def gauge(XA, XB, Y):
    """Q_0..Q_KMAX with Q*XA = XB*sigma~(Q), Q_0 = 1"""
    Yi, Q = K.adj(Y), [K.I]
    for k in range(1, KMAX + 1):
        acc = zeroM
        for j in range(0, k // 2 + 1):
            acc = K.madd(acc, mm(XB[k - 2 * j], aut(Q[j], e2)))
        for j in range(k):
            acc = K.madd(acc, K.msc(K.q(-1), mm(Q[j], XA[k - j])))
        Q.append(mm(acc, Yi))
    return Q


for N in (9, 18):
    st = L // (2 * N)
    MOM = [m for m in range(2 * N) if m % 3 and (N % 2 or m % 2)]
    Ys = sorted({mm(F, (K.z(-st * m), K.zero, K.zero, K.z(st * m))) for F in FR for m in MOM})
    vals = {k: {} for k in range(1, KMAX + 1)}
    ctrl = lam_ok = 0
    for Y in Ys:
        ep2, em2 = projectors(Y, e2)
        ep5, em5 = projectors(Y, 5)
        X2, X5 = lift(Y, ep2, em2), lift(Y, ep5, em5)
        # lam*X integral at 2: lam*X = (pi - u)*X has the coefficients pi*X_k - X_(k-1)
        lam_ok += all(K.integral(K.madd(K.msc(K.pi, X[k]), K.msc(K.q(-1), X[k - 1])))
                      for X in (X2, X5) for k in range(1, KMAX + 1)) and K.integral(K.msc(K.pi, Y))
        Q = gauge(X2, X5, Y)
        for k in range(1, KMAX + 1):
            v = None if Q[k] == zeroM else K.mvals(Q[k])[0]
            vals[k][v] = vals[k].get(v, 0) + 1
        # control: XB = g*X2*sigma~(g)^-1 with g = 1 + u*E12, so sigma~(g)^-1 = 1 - u^2*E12
        E = (K.zero, K.one, K.zero, K.zero)
        gX = [K.madd(X2[k], mm(E, X2[k - 1])) if k else X2[0] for k in range(KMAX + 1)]
        XB = [K.madd(gX[k], K.msc(K.q(-1), mm(gX[k - 2], E))) if k >= 2 else gX[k] for k in range(KMAX + 1)]
        Qc = gauge(X2, XB, Y)
        ctrl += Qc[1] == E and all(Qc[k] == zeroM for k in range(2, KMAX + 1))
    print("level %d: %d crossing matrices; orders 1 to %d" % (N, len(Ys), KMAX))
    ok1 = lam_ok == len(Ys)
    ok2 = ctrl == len(Ys)
    BAD += (not ok1) + (not ok2)
    print("  %s  lam*X2 and lam*X5 are integral at 2 through order %d  [%d of %d]" % ("PASS" if ok1 else "FAIL", KMAX, lam_ok, len(Ys)))
    print("  %s  control: the recursion returns g = 1 + u*E12 for the gauge transform of X2 by g  [%d of %d]"
          % ("PASS" if ok2 else "FAIL", ctrl, len(Ys)))
    for k in range(1, KMAX + 1):
        row = ", ".join("%s in %d" % ("zero" if v is None else "valuation %d" % v, c)
                        for v, c in sorted(vals[k].items(), key=lambda p: (p[0] is None, p[0])))
        print("  Q_%d: least valuation of the entries, in units of pi: %s" % (k, row))
    first = [k for k in range(1, KMAX + 1) if any(v is not None and v < 0 for v in vals[k])]
    allneg = [k for k in range(1, KMAX + 1) if all(v is not None and v < 0 for v in vals[k])]
    print("  orders at which some crossing has a coefficient not integral at 2: %s" % (first or "none"))
    print("  orders at which every crossing has a coefficient not integral at 2: %s" % (allneg or "none"))
print("\nFAILS: %d" % BAD)
sys.exit(1 if BAD else 0)
