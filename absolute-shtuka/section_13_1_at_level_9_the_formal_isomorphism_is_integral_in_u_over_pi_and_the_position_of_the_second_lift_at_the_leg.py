"""27 December 2026. At levels 9 and 18, the formal isomorphism Q of Proposition 13.1.115 in the
variable s = u/pi, and the position of the second lift at the leg.

Notation as in section_13_1_at_level_9_the_two_lifts_of_one_crossing_over_the_frobenius_and_the_formal_isomorphism_between_them and section_13_1_at_level_9_the_first_two_coefficients_of_the_formal_isomorphism_in_closed_form_and_the_lines_of_the_two_letters: Y = F*E_z(m); e+-(2), e+-(5) the projectors of the steps of sigma_2 and sigma_5;
X_b = (1 - s) e+(b) Y + (1 - s)^-1 e-(b) Y with s = u/pi; Q(u) = sum Q_k u^k = sum q_k s^k, q_k = pi^k Q_k, the
unique series with Q*X_2 = X_5*sigma~(Q), Q(0) = 1.  In the variable s the equation reads, coefficient by
coefficient, with E_0 = 1, E_1 = e- - e+, E_k = e- (k >= 2) for each letter:

    q_k = sum_{0 <= 2j <= k} pi^j * E5_(k-2j) * Y * sigma_2(q_j) * Y^-1  -  sum_{j < k} q_j * E2_(k-j).

Statements, each in all 96 crossing matrices of each level:
 N1  q_1, ..., q_KMAX have entries in O_2 (so pi^k Q_k is integral: Q converges for |u| < |pi|); the table of
     the least valuations of q_k is printed (the table of section_13_1_at_level_9_the_two_lifts_of_one_crossing_over_the_frobenius_and_the_formal_isomorphism_between_them is these minus k, for k <= 8).
 N2  q_1 = 2*(e+(2) - e+(5)), and q_2 - (e+(2) - e+(5)) has least valuation at least 1.
 N3  e+(2) and e+(5) both annihilate the vector (1, 1) modulo pi (their kernels agree modulo pi), and
     e+(2)*e+(5) has least valuation 0.
 N4  With G = sum_{k <= KMAX} sigma_2(q_k) pi^k, the value at u = pi of sigma_2(Q)(u^2) up to pi^(KMAX+1):
     det G has valuation 0, and  e+(2) * Y * adj(G) * Y^-1 * e+(5)  has least valuation 0.
     The terms left out have valuation at least KMAX + 1, and Y, Y^-1 lower a valuation by 1 each, so the least
     valuation 0 holds for the full series as well: e+(2) * N^-1 * e+(5) is not zero, N = Y*sigma_2(Q)(pi^2)*Y^-1.
"""
import os
import sys
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_1_library_exact_arithmetic_in_q_zeta_28_and_q_zeta_36_with_a_2_adic_square_root import Field

KMAX = 10
L, D255, r0, t8, e2, e5 = 36, 255, -1, 1, 29, 5
K = Field(L, D255)
K.setroot(r0)
h, mm, aut, sc, plus = K.q(1, 2), K.mmul, K.maut, K.msc, K.madd
minus = lambda A, B: plus(A, sc(K.q(-1), B))
winv, zeroM = K.mul(K.w, K.q(-1, D255)), (K.zero,) * 4
lin = lambda p, q: K.mul(h, K.add(K.q(p), K.mul(K.q(q), K.i)))
FR = [(lin(a[0], a[3]), lin(a[2], a[1]), lin(-a[2], a[1]), lin(a[0], -a[3])) for a in product((1, -1), repeat=4)]
val = lambda A: None if A == zeroM else K.mvals(A)[0]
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


pipow = [K.one]
for k in range(KMAX + 1):
    pipow.append(K.mul(pipow[-1], K.pi))
for N in (9, 18):
    st = L // (2 * N)
    MOM = [m for m in range(2 * N) if m % 3 and (N % 2 or m % 2)]
    Ys = sorted({mm(F, (K.z(-st * m), K.zero, K.zero, K.z(st * m))) for F in FR for m in MOM})
    c = dict.fromkeys(("N1", "N2", "N3", "N4"), 0)
    table = {k: {} for k in range(1, KMAX + 1)}
    for Y in Ys:
        Yi = K.adj(Y)
        ep2, em2 = projectors(Y, e2)
        ep5, em5 = projectors(Y, e5)
        E2 = lambda k: K.I if k == 0 else (minus(em2, ep2) if k == 1 else em2)
        E5 = lambda k: K.I if k == 0 else (minus(em5, ep5) if k == 1 else em5)
        q = [K.I]
        for k in range(1, KMAX + 1):
            acc = zeroM
            for j in range(0, k // 2 + 1):
                acc = plus(acc, sc(pipow[j], mm(E5(k - 2 * j), mm(mm(Y, aut(q[j], e2)), Yi))))
            for j in range(k):
                acc = minus(acc, mm(q[j], E2(k - j)))
            q.append(acc)
        c["N1"] += all(K.integral(q[k]) for k in range(1, KMAX + 1))
        for k in range(1, KMAX + 1):
            v = val(q[k])
            table[k][v] = table[k].get(v, 0) + 1
        Dm = minus(ep2, ep5)
        r2 = minus(q[2], Dm)
        c["N2"] += q[1] == sc(K.q(2), Dm) and (r2 == zeroM or val(r2) >= 1)
        ones = (K.one, K.one, K.one, K.one)                      # the matrix with both columns (1, 1)
        k2, k5 = mm(ep2, ones), mm(ep5, ones)
        c["N3"] += ((k2 == zeroM or val(k2) >= 1) and (k5 == zeroM or val(k5) >= 1) and val(mm(ep2, ep5)) == 0)
        G = zeroM
        for k in range(KMAX + 1):
            G = plus(G, sc(pipow[k], aut(q[k], e2)))
        dG = K.det(G)
        T = mm(mm(mm(mm(ep2, Y), K.adj(G)), Yi), ep5)
        c["N4"] += val((dG, K.zero, K.zero, dG)) == 0 and val(T) == 0
    T_ = len(Ys)
    print("level %d: %d crossing matrices; orders 1 to %d" % (N, T_, KMAX))
    report("N1", "q_1, ..., q_%d have entries in O_2" % KMAX, c["N1"], T_)
    report("N2", "q_1 = 2*(e+(2) - e+(5)); q_2 = e+(2) - e+(5) modulo pi", c["N2"], T_)
    report("N3", "e+(2) and e+(5) annihilate (1, 1) modulo pi; e+(2)*e+(5) has least valuation 0", c["N3"], T_)
    report("N4", "det G is a unit and e+(2)*Y*adj(G)*Y^-1*e+(5) has least valuation 0", c["N4"], T_)
    for k in range(1, KMAX + 1):
        row = ", ".join("%s in %d" % ("zero" if v is None else "valuation %d" % v, n)
                        for v, n in sorted(table[k].items(), key=lambda p: (p[0] is None, p[0])))
        print("  q_%d = pi^%d Q_%d: least valuation %s" % (k, k, k, row))
print("\nFAILS: %d" % BAD)
sys.exit(1 if BAD else 0)
