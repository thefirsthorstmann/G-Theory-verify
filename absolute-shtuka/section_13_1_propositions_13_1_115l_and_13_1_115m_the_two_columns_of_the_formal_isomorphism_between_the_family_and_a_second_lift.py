"""27 December 2026. The formal isomorphism between the family and a second bounded lift,
read in a basis of eigenvectors of the family.          Usage: python3 -B <this file> N      (N = 9, 18, 7 or 14)

Setting (Lemma 13.1.111, Proposition 13.1.112): Y a crossing matrix, tau the first letter (sigma_2 at levels 9, 18,
with n = 1; sigma_3 at levels 7, 14, with n = 2), e+- the projectors of (Y*tau)^6, X(u) = (lam/pi) e+ Y + (pi/lam) e- Y,
lam = pi - u.  The family on the diagonal u_1 = ... = u_n = u is Z0(u) = X(u) tau(X)(u) ... , followed by the
Frobenius (sigma_2 on coefficients, u -> u^2).  The second lift ZW(u) is the same product formed with the projectors
of (Y*sigma_5)^6 in place of e+-; at levels 9 and 18 it is X(5) of Proposition 13.1.115.

There is exactly one series Q = 1 + Q_1 u + ... over the field with Q*Z0 = ZW*phi(Q).  Let n+ and n- span e+ and e-
over O_2 and B = (n+ | n-).  The paper (Proposition 13.1.115g, Theorem 13.1.115h) predicts: the column of B^-1 Q_k B on n- is
integral at 2 for every k (the line that carries the pole deforms integrally), and the second lift is split over
O_2[[u]] exactly when the column on n+ is integral too.  The program reports the least valuation of each column,
in units of pi, at each place over 2, in every crossing matrix.
Checks T0 (setting), T1 (n- column integral), T2 (n+ column not integral at some order), and two controls:
C1 the recursion returns a known integral gauge; C2 for the explicit lift Z0*(1 - u*sigma_2(N')), N' = det(B)*N,
Q_k kills n- and maps n+ into the line of n-, with Q_1 of valuation -2n on n+.
All arithmetic is exact (library beside this file, a copy of the library of the gluing).
"""
import os
import sys
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_1_library_exact_arithmetic_in_q_zeta_28_and_q_zeta_36_with_a_2_adic_square_root import Field

N = int(sys.argv[1])
KMAX = 8
L = 28 if N in (7, 14) else 36
D, r0, t8, e2 = (231, 5, -5, 9) if L == 28 else (255, -1, 1, 29)
n = 2 if L == 28 else 1
b1 = 3 if L == 28 else (2 if N == 9 else 11)                      # the first letter; the second letter is 5
K = Field(L, D)
K.setroot(r0)
et = [e for e in range(L) if e % N == b1 % N and e % 4 == 1][0]    # tau
e5 = [e for e in range(L) if e % N == 5 % N and e % 4 == 1][0]     # sigma_5
assert pow(et, n, L) == e2 and pow(et, 6, L) == 1 and pow(e5, 6, L) == 1
h, mm, aut = K.q(1, 2), K.mmul, K.maut
piv = K.mul(K.pibar, h)                                            # 1/pi
winv, zeroM = K.mul(K.w, K.q(-1, D)), (K.zero,) * 4
lin = lambda p, q: K.mul(h, K.add(K.q(p), K.mul(K.q(q), K.i)))
FR = [(lin(a[0], a[3]), lin(a[2], a[1]), lin(-a[2], a[1]), lin(a[0], -a[3])) for a in product((1, -1), repeat=4)]
st = L // (2 * N)
MOM = [m for m in range(2 * N) if all(m % p for p in (3, 7) if N % p == 0) and (N % 2 or m % 2)]
Ys = sorted({mm(F, (K.z(-st * m), K.zero, K.zero, K.z(st * m))) for F in FR for m in MOM})
neg = lambda A: K.msc(K.q(-1), A)


def projectors(Y, e):
    V = K.prod([aut(Y, pow(e, j, L)) for j in range(6)])
    assert K.tr(V) == K.q(t8, 8) and K.det(V) == K.one
    S = K.msc(winv, K.madd(K.msc(K.q(16), V), K.msc(K.q(-t8), K.I)))
    return K.msc(h, K.madd(K.I, S)), K.msc(h, K.madd(K.I, neg(S)))


def lift(Y, ep, em):                       # coefficients in u of (lam/pi) e+ Y + (pi/lam) e- Y
    eY = mm(em, Y)
    X, c = [Y, K.msc(piv, K.madd(eY, neg(mm(ep, Y))))], piv
    for k in range(2, KMAX + 1):
        c = K.mul(c, piv)
        X.append(K.msc(c, eY))
    return X


def smul(A, Bs):                           # product of two matrix series, truncated at KMAX
    out = []
    for k in range(KMAX + 1):
        acc = zeroM
        for j in range(k + 1):
            acc = K.madd(acc, mm(A[j], Bs[k - j]))
        out.append(acc)
    return out


def diagonal(X):                           # X(u) tau(X)(u) ... tau^(n-1)(X)(u)
    Z = X
    for j in range(1, n):
        Z = smul(Z, [aut(M, pow(et, j, L)) for M in X])
    return Z


def gauge(XA, XB):                         # Q_0..Q_KMAX with Q*XA = XB*phi(Q), Q_0 = 1; XA_0 has determinant 1
    Ai, Q = K.adj(XA[0]), [K.I]
    for k in range(1, KMAX + 1):
        acc = zeroM
        for j in range(0, k // 2 + 1):
            acc = K.madd(acc, mm(XB[k - 2 * j], aut(Q[j], e2)))
        for j in range(k):
            acc = K.madd(acc, neg(mm(Q[j], XA[k - j])))
        Q.append(mm(acc, Ai))
    return Q


def unitcol(E):                            # a vector of the image of E with a unit entry at every place over 2
    c1, c2 = (E[0], E[2]), (E[1], E[3])
    cands = [c1, c2] + [tuple(K.add(x, K.mul(K.z(j), y)) for x, y in zip(c1, c2)) for j in range(L)]
    for c in cands:
        if any(x != K.zero for x in c) and \
                all(min(v for v in (K.vplace(x, p) for x in c) if v is not None) == 0 for p in K.places):
            return c
    raise AssertionError("no primitive vector")


def colvals(M, j):                         # least valuation of column j of M at each place; None for a zero column
    c = (M[j], M[2 + j])
    if all(x == K.zero for x in c):
        return None
    return tuple(min(v for v in (K.vplace(x, p) for x in c) if v is not None) for p in K.places)


RES, TAB = {}, {}
rec = lambda lab, ok: RES.setdefault(lab, []).append(bool(ok))
lamX = lambda S: all(K.integral(K.madd(K.msc(K.pi, S[k]), neg(S[k - 1]))) for k in range(1, KMAX + 1))
for Y in Ys:
    ep, em = projectors(Y, et)
    fp, fm = projectors(Y, e5)
    X, XW = lift(Y, ep, em), lift(Y, fp, fm)
    rec("T0a lam*X and lam*X(5) are integral at 2 through order %d, and pi*Y is" % KMAX,
        lamX(X) and lamX(XW) and K.integral(K.msc(K.pi, Y)))
    Z0, ZW = diagonal(X), diagonal(XW)
    rec("T0b the two lifts have the same value at u = 0, of determinant 1, and differ at order 1",
        Z0[0] == ZW[0] and K.det(Z0[0]) == K.one and Z0[1] != ZW[1])
    np_, nm = unitcol(ep), unitcol(em)
    B = (np_[0], nm[0], np_[1], nm[1])
    Ba = K.adj(B)
    rec("T0c B = (n+ | n-) is integral with unit determinant, e+ n+ = n+, e- n- = n-",
        K.integral(B) and all(K.vplace(K.det(B), p) == 0 for p in K.places)
        and mm(ep, B) == (B[0], K.zero, B[2], K.zero) and mm(em, B) == (K.zero, B[1], K.zero, B[3]))
    Q = gauge(Z0, ZW)
    ok1, first = True, None
    for k in range(1, KMAX + 1):
        C = mm(mm(Ba, Q[k]), B)
        vp, vm = colvals(C, 0), colvals(C, 1)
        TAB.setdefault(k, {}).setdefault((vp, vm), 0)
        TAB[k][(vp, vm)] += 1
        ok1 = ok1 and (vm is None or min(vm) >= 0)
        if first is None and vp is not None and min(vp) < 0:
            first = k
    rec("T1  the column of B^-1 Q_k B on n- is integral at 2 for k = 1..%d" % KMAX, ok1)
    rec("T2  the column on n+ is not integral at 2 at some order k <= %d" % KMAX, first is not None)
    TAB.setdefault("first", {}).setdefault(first, 0)
    TAB["first"][first] += 1
    E = (K.zero, K.one, K.zero, K.zero)    # control C1: XB = g*Z0*phi(g)^-1 with g = 1 + u*E12
    gX = [K.madd(Z0[k], mm(E, Z0[k - 1])) if k else Z0[0] for k in range(KMAX + 1)]
    XB = [K.madd(gX[k], neg(mm(gX[k - 2], E))) if k >= 2 else gX[k] for k in range(KMAX + 1)]
    Qc = gauge(Z0, XB)
    rec("C1  control: the recursion returns g = 1 + u*E12", Qc[1] == E and all(M == zeroM for M in Qc[2:]))
    Np = (K.mul(nm[0], Ba[0]), K.mul(nm[0], Ba[1]), K.mul(nm[1], Ba[0]), K.mul(nm[1], Ba[1]))   # det(B)*N
    sN = aut(Np, e2)
    ZB = [K.madd(Z0[k], neg(mm(Z0[k - 1], sN))) if k else Z0[0] for k in range(KMAX + 1)]      # Z0*(1 - u*sigma_2(N'))
    Qb = gauge(Z0, ZB)
    Cb = [mm(mm(Ba, M), B) for M in Qb[1:]]
    rec("C2  explicit lift: Q_k kills n-, maps n+ into the line of n-, and Q_1 has valuation -2n on n+",
        all(M[0] == K.zero and M[1] == K.zero and M[3] == K.zero for M in Cb)
        and colvals(Cb[0], 0) == tuple(-2 * n for _ in K.places))
print("level %d: %d crossing matrices; first letter %d (tau = z -> z^%d), second letter 5 (z -> z^%d); n = %d; "
      "orders 1 to %d; places %s" % (N, len(Ys), b1, et, e5, n, KMAX, [p[0] for p in K.places]))
BAD = 0
for lab in sorted(RES):
    good = sum(RES[lab])
    BAD += good != len(Ys)
    print("  %s  %s  [%d of %d]" % ("PASS" if good == len(Ys) else "FAIL", lab, good, len(Ys)))
for k in range(1, KMAX + 1):
    print("  Q_%d: (least valuation on n+, on n-) at each place, in units of pi: %s"
          % (k, "; ".join("%s in %d" % (key, c) for key, c in sorted(TAB[k].items(), key=str))))
print("  first order at which the column on n+ is not integral: %s" % sorted(TAB["first"].items(), key=str))
print("FAILS: %d" % BAD)
sys.exit(1 if BAD else 0)
