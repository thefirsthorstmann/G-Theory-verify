"""27 December 2026. Bounded lifts of the form Z0*U, U an integral matrix series with
U(0) = 1, tested against Proposition 13.1.115g and Theorem 13.1.115h.        Usage: python3 -B <this file> N   (N = 9, 18, 7, 14)

Setting as in section_13_1_propositions_13_1_115l_and_13_1_115m_the_two_columns_of_the_formal_isomorphism_between_the_family_and_a_second_lift: Y a crossing matrix, tau the first letter, e+- the projectors of (Y*tau)^6, n+ and n-
spanning e+ and e- over O_2, B = (n+ | n-), Z0(u) the family on the diagonal, followed by the Frobenius (sigma_2 on
coefficients, u -> u^2), Q the unique series with Q(0) = 1 and Q*Z0 = (Z0*U)*phi(Q).

R1  For U = 1 + u*M with M one of three fixed integral matrices, the column of B^-1 Q_k B on n- is integral for
    k = 1..KMAX (Proposition 13.1.115g: the line that carries the pole deforms integrally in every bounded lift).
R2  For U = 1 - u*sigma_2(N''), N'' = det(B) * (the matrix with n- -> n+, n+ -> 0): the lift keeps the line of n+,
    on which the Frobenius is gamma+ * P.  Prediction (Lemma 13.1.115b(iii)): it is split, Q = 1 + s*N with
    s = kappa*(phi(s) - beta) integral; so B^-1 Q_k B is zero outside the entry (n+, n-), that entry is integral for
    every k, and at k = 1 it has valuation 2n.
R3  For U = 1 - u*sigma_2(N'), N' = det(B) * (the matrix with n+ -> n-, n- -> 0), the opposite direction: Q_1 has
    valuation -2n on n+ (not split over O_2[[u]]); this repeats control C2 of that program.
The count of lifts in R1 whose column on n+ is not integral at some order is reported, not asserted.
All arithmetic is exact (library beside this file).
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
b1 = 3 if L == 28 else (2 if N == 9 else 11)
K = Field(L, D)
K.setroot(r0)
et = [e for e in range(L) if e % N == b1 % N and e % 4 == 1][0]
assert pow(et, n, L) == e2 and pow(et, 6, L) == 1
h, mm, aut = K.q(1, 2), K.mmul, K.maut
piv = K.mul(K.pibar, h)
winv, zeroM = K.mul(K.w, K.q(-1, D)), (K.zero,) * 4
lin = lambda p, q: K.mul(h, K.add(K.q(p), K.mul(K.q(q), K.i)))
FR = [(lin(a[0], a[3]), lin(a[2], a[1]), lin(-a[2], a[1]), lin(a[0], -a[3])) for a in product((1, -1), repeat=4)]
st = L // (2 * N)
MOM = [m for m in range(2 * N) if all(m % p for p in (3, 7) if N % p == 0) and (N % 2 or m % 2)]
Ys = sorted({mm(F, (K.z(-st * m), K.zero, K.zero, K.z(st * m))) for F in FR for m in MOM})
neg = lambda A: K.msc(K.q(-1), A)
MS = [(K.zero, K.one, K.zero, K.zero), (K.zero, K.zero, K.one, K.zero), (K.z(1), K.one, K.i, K.neg(K.z(1)))]


def projectors(Y, e):
    V = K.prod([aut(Y, pow(e, j, L)) for j in range(6)])
    assert K.tr(V) == K.q(t8, 8) and K.det(V) == K.one
    S = K.msc(winv, K.madd(K.msc(K.q(16), V), K.msc(K.q(-t8), K.I)))
    return K.msc(h, K.madd(K.I, S)), K.msc(h, K.madd(K.I, neg(S)))


def lift(Y, ep, em):
    eY = mm(em, Y)
    X, c = [Y, K.msc(piv, K.madd(eY, neg(mm(ep, Y))))], piv
    for k in range(2, KMAX + 1):
        c = K.mul(c, piv)
        X.append(K.msc(c, eY))
    return X


def diagonal(X):
    Z = X
    for j in range(1, n):
        T = [aut(M, pow(et, j, L)) for M in X]
        Z = [_conv(Z, T, k) for k in range(KMAX + 1)]
    return Z


def _conv(A, Bs, k):
    acc = zeroM
    for j in range(k + 1):
        acc = K.madd(acc, mm(A[j], Bs[k - j]))
    return acc


def gauge(XA, XB):
    Ai, Q = K.adj(XA[0]), [K.I]
    for k in range(1, KMAX + 1):
        acc = zeroM
        for j in range(0, k // 2 + 1):
            acc = K.madd(acc, mm(XB[k - 2 * j], aut(Q[j], e2)))
        for j in range(k):
            acc = K.madd(acc, neg(mm(Q[j], XA[k - j])))
        Q.append(mm(acc, Ai))
    return Q


def unitcol(E):
    c1, c2 = (E[0], E[2]), (E[1], E[3])
    cands = [c1, c2] + [tuple(K.add(x, K.mul(K.z(j), y)) for x, y in zip(c1, c2)) for j in range(L)]
    for c in cands:
        if any(x != K.zero for x in c) and \
                all(min(v for v in (K.vplace(x, p) for x in c) if v is not None) == 0 for p in K.places):
            return c
    raise AssertionError("no primitive vector")


def colvals(M, j):
    c = (M[j], M[2 + j])
    if all(x == K.zero for x in c):
        return None
    return tuple(min(v for v in (K.vplace(x, p) for x in c) if v is not None) for p in K.places)


timesU = lambda Z0, M: [K.madd(Z0[k], mm(Z0[k - 1], M)) if k else Z0[0] for k in range(KMAX + 1)]   # Z0*(1 + u*M)
RES, nonsplit, s1 = {}, 0, {}
rec = lambda lab, ok: RES.setdefault(lab, []).append(bool(ok))
for Y in Ys:
    ep, em = projectors(Y, et)
    Z0 = diagonal(lift(Y, ep, em))
    np_, nm = unitcol(ep), unitcol(em)
    B = (np_[0], nm[0], np_[1], nm[1])
    Ba = K.adj(B)
    assert K.integral(B) and all(K.vplace(K.det(B), p) == 0 for p in K.places)
    ok = True
    for M in MS:
        Q = gauge(Z0, timesU(Z0, M))
        C = [mm(mm(Ba, Qk), B) for Qk in Q[1:]]
        ok = ok and all(colvals(Ck, 1) is None or min(colvals(Ck, 1)) >= 0 for Ck in C)
        nonsplit += any(colvals(Ck, 0) is not None and min(colvals(Ck, 0)) < 0 for Ck in C)
    rec("R1  for the three lifts Z0*(1 + u*M) the column on n- is integral for k = 1..%d" % KMAX, ok)
    N2 = (K.mul(np_[0], Ba[2]), K.mul(np_[0], Ba[3]), K.mul(np_[1], Ba[2]), K.mul(np_[1], Ba[3]))   # det(B): n- -> n+
    C = [mm(mm(Ba, Qk), B) for Qk in gauge(Z0, timesU(Z0, neg(aut(N2, e2))))[1:]]
    rec("R2  the lift that keeps the line of n+: Q_k is zero outside the entry (n+, n-), integral for k = 1..%d, "
        "of valuation 2n at k = 1" % KMAX,
        all(Ck[0] == K.zero and Ck[2] == K.zero and Ck[3] == K.zero and
            (colvals(Ck, 1) is None or min(colvals(Ck, 1)) >= 0) for Ck in C)
        and colvals(C[0], 1) == tuple(2 * n for _ in K.places))
    for k, Ck in enumerate(C, 1):
        s1.setdefault(k, {}).setdefault(colvals(Ck, 1), 0)
        s1[k][colvals(Ck, 1)] += 1
    N1 = (K.mul(nm[0], Ba[0]), K.mul(nm[0], Ba[1]), K.mul(nm[1], Ba[0]), K.mul(nm[1], Ba[1]))   # det(B): n+ -> n-
    C = [mm(mm(Ba, Qk), B) for Qk in gauge(Z0, timesU(Z0, neg(aut(N1, e2))))[1:]]
    rec("R3  the opposite direction: Q_k is zero outside the entry (n-, n+), and Q_1 has valuation -2n there",
        all(Ck[0] == K.zero and Ck[1] == K.zero and Ck[3] == K.zero for Ck in C)
        and colvals(C[0], 0) == tuple(-2 * n for _ in K.places))
print("level %d: %d crossing matrices; first letter %d; n = %d; orders 1 to %d" % (N, len(Ys), b1, n, KMAX))
BAD = 0
for lab in sorted(RES):
    good = sum(RES[lab])
    BAD += good != len(Ys)
    print("  %s  %s  [%d of %d]" % ("PASS" if good == len(Ys) else "FAIL", lab, good, len(Ys)))
print("  R1, reported: lifts Z0*(1 + u*M) whose column on n+ is not integral at some order: %d of %d"
      % (nonsplit, 3 * len(Ys)))
for k in sorted(s1):
    print("  R2, valuation of the entry (n+, n-) of Q_%d at each place: %s"
          % (k, "; ".join("%s in %d" % kv for kv in sorted(s1[k].items(), key=str))))
print("FAILS: %d" % BAD)
sys.exit(1 if BAD else 0)
