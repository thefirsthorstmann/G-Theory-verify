"""27 December 2026. The step at which the route of Propositions 13.1.58, 13.1.59 and 13.1.61
stops for the letter 5 when the letter's own crossing Y is used with the Frobenius phi_A, at levels 7, 14, 9 and 18.

With tau = sigma_5 and n = 2 (levels 7, 14) or n = 1 (levels 9, 18), put W = Y*sigma_5(Y)*...*sigma_5^(n-1)(Y),
V = (Y*sigma_5)^6, e+- as in section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.  The matrix (c*e+ + c^-1*e-)*W is a family at 2 over the disc(s), and it
glues at the infinity end (checks L1, L2).  Followed by phi_A it restricts on the closed part to W*sigma_2.
Pinned, exact, in every walk:
- L3: sigma_5^n is not sigma_2 (it is sigma_2^-1 at levels 7 and 14, and sigma_2^5 = sigma_2^-1 at levels 9 and 18);
- L4: W*sigma_5^n(e+-) = e+-*W holds, and W*sigma_2(e+-) = e+-*W fails: phi_A does not keep the two lines;
- L5 at levels 7 and 14: with x = 8*tr (W*sigma_2)^3 + 5, x^2 = 28; the trace (-5 + x)/8 is not rational, while
  every structure Phi^k of the datum at 2, of either letter and of any walk, has (Phi^k)^3 = (Phi^6)^(k/2) of
  rational trace; so (K^2, W*sigma_2) is isomorphic to none of them;
- L5 at levels 9 and 18: (Y*sigma_2)^6 has the trace of the step, because Y*sigma_2 is the twist of the same pair
  (F, m) with the other letter (2 at level 9, 11 at level 18); its two lines are not the two lines of the letter 5;
- L6: W is neither Q0 of the least lift (that program, k = -n) nor that of the positive lift (k = 6 - n);
- L7: the rotation identity of the first leg (check F2 of that program) fails for these crossings with phi_A;
- L8: sigma_2(W)^-1 is the matrix of Phi^-n, and it carries sigma_2(e+-) to e+-: the inverse of the family of the
  letter's own crossings, which is a structure for the inverse Frobenius, is the family of the inverse twist.
This is the second version.  The first version claimed
at all four levels that the trace of (W*sigma_2)^(6/n) is not a trace of a power of the step; the run showed that
claim false at levels 9 and 18 (0 of 96), where the trace is 1/8 for the reason stated in L5 above.
"""
import os
import sys
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_1_library_exact_arithmetic_in_q_zeta_28_and_q_zeta_36_with_a_2_adic_square_root import Field

BAD = 0
for N in (7, 14, 9, 18):
    L = 28 if N in (7, 14) else 36
    D, r0, t8, e2 = (231, 5, -5, 9) if L == 28 else (255, -1, 1, 29)
    n = 2 if L == 28 else 1
    K = Field(L, D)
    K.setroot(r0)
    eb, st = 5, L // (2 * N)
    ei = pow(eb, -1, L)                                   # sigma_5^-1
    h, mm, aut = K.q(1, 2), K.mmul, K.maut
    lin = lambda p, q: K.mul(h, K.add(K.q(p), K.mul(K.q(q), K.i)))
    FR = [(lin(a[0], a[3]), lin(a[2], a[1]), lin(-a[2], a[1]), lin(a[0], -a[3])) for a in product((1, -1), repeat=4)]
    MOM = [m for m in range(2 * N) if all(m % p for p in (3, 7) if N % p == 0) and (N % 2 or m % 2)]
    Ys = sorted({mm(F, (K.z(-st * m), K.zero, K.zero, K.z(st * m))) for F in FR for m in MOM})
    pin, pinv = K.power(K.pi, n), K.power(K.mul(K.pibar, h), n)
    zeroM, winv = (K.zero,) * 4, K.mul(K.w, K.q(-1, D))
    RES, traces = {}, {}

    def rec(label, cond):
        RES.setdefault(label, []).append(bool(cond))

    # the traces of V^j, j = -6..6, from t_0 = 2, t_1 = t8/8, t_(j+1) = t_1*t_j - t_(j-1); they are even in j
    t = [K.q(2), K.q(t8, 8)]
    for j in range(2, 7):
        t.append(K.sub(K.mul(t[1], t[j - 1]), t[j - 2]))
    step_traces = set(t)
    for Y in Ys:
        W = K.prod([aut(Y, pow(eb, j, L)) for j in range(n)])
        V = K.prod([aut(Y, pow(eb, j, L)) for j in range(6)])
        T = K.madd(K.msc(K.q(16), V), K.msc(K.q(-t8), K.I))
        S = K.msc(winv, T)
        ep = K.msc(h, K.madd(K.I, S))
        em = K.msc(h, K.madd(K.I, K.msc(K.q(-1), S)))
        Wi = K.adj(W)
        fourW = [K.msc(pinv, mm(ep, W)), K.msc(pin, mm(em, W)), K.msc(pin, mm(Wi, ep)), K.msc(pinv, mm(Wi, em))]
        rec("L1  e+W/pi^n, pi^n*e-W, pi^n*W^-1e+, W^-1e-/pi^n have entries in O_2: the family at 2 of the letter's own "
            "crossings exists", K.tr(V) == K.q(t8, 8) and all(K.integral(A) for A in fourW))
        rec("L2  pi^n*W and pi^n*W^-1 have entries in Z[zeta_L]: it glues at the infinity end, with value W",
            all(x[1] == 1 and not any(x[0][12:]) for A in (K.msc(pin, W), K.msc(pin, Wi)) for x in A))
        sn = pow(eb, n, L)
        rec("L3  sigma_5^n is not sigma_2; sigma_5^n*sigma_2 = 1", sn != e2 and sn * e2 % L == 1)
        rec("L4a W*sigma_5^n(e+-) = e+-*W", all(mm(W, aut(e, sn)) == mm(e, W) for e in (ep, em)))
        rec("L4b W*sigma_2(e+) = e+*W FAILS (phi_A does not keep the two lines of the letter 5)",
            mm(W, aut(ep, e2)) != mm(ep, W))
        U = K.prod([aut(W, pow(e2, j, L)) for j in range(6 // n)])            # (W*sigma_2)^(6/n), linear
        trU = K.tr(U)
        traces[trU] = traces.get(trU, 0) + 1
        if n == 2:
            x = K.add(K.mul(K.q(8), trU), K.q(5))
            rec("L5  levels 7, 14: (8*tr (W*sigma_2)^3 + 5)^2 = 28, so the trace is not rational and is no tr V^j: "
                "W*sigma_2 is no Phi^k of the datum, of either letter", K.det(U) == K.one and K.mul(x, x) == K.q(28)
                and trU not in step_traces and any(trU[0][1:]))
        else:
            S2 = K.msc(winv, K.madd(K.msc(K.q(16), U), K.msc(K.q(-t8), K.I)))
            ep2 = K.msc(h, K.madd(K.I, S2))
            em2 = K.msc(h, K.madd(K.I, K.msc(K.q(-1), S2)))
            rec("L5  levels 9, 18: (Y*sigma_2)^6 has trace %d/8: Y*sigma_2 is the twist of the same (F, m) with the "
                "other letter; its lines are not those of the letter 5" % t8, K.det(U) == K.one and trU == K.q(t8, 8)
                and mm(ep2, ep2) == ep2 and ep2 not in (ep, em) and em2 not in (ep, em) and U != V and U != K.adj(V))
        Y0 = K.adj(aut(Y, ei))                                               # the crossing of the inverse twist
        Qm = K.prod([aut(Y0, pow(ei, j, L)) for j in range(n)])              # Phi^-n = Qm*sigma_2
        Qp = K.prod([aut(Y, pow(eb, j, L)) for j in range(6 - n)])           # Phi^(6-n) = Qp*sigma_2
        rec("L6  W is not the matrix of Phi^-n, nor of Phi^(6-n); and V*Qm = Qp", W != Qm and W != Qp and mm(V, Qm) == Qp)
        eY = {1: mm(ep, Y), -1: mm(em, Y)}
        eW = {1: mm(ep, W), -1: mm(em, W)}
        okrot = True                       # the rotation identity, as check F2 of the program of the gluing, with tau = sigma_5
        for sg in product((1, -1), repeat=n):
            P2 = K.prod([aut(eY[sg[j]], pow(eb, j, L)) for j in range(1, n)] + [aut(eY[sg[0]], e2)])
            okrot = okrot and P2 == (aut(eW[sg[0]], eb) if len(set(sg)) == 1 else zeroM)
        rec("L7  the rotation identity of the first leg FAILS for the letter's own crossings with phi_A", not okrot)
        rec("L8  Qm = sigma_2(W)^-1 and Qm*sigma_2(e+-) = e+-*Qm: the inverse of the family is the family of the inverse twist",
            Qm == K.adj(aut(W, e2)) and all(mm(Qm, aut(e, e2)) == mm(e, Qm) for e in (ep, em)))
    print("level %d, letter 5, n = %d: %d distinct crossing matrices; sigma_5 = z -> z^5, sigma_2 = z -> z^%d"
          % (N, n, len(Ys), e2))
    for label in sorted(RES):
        r = RES[label]
        BAD += r.count(False)
        print("  %s  %s  [%d of %d]" % ("PASS" if all(r) else "FAIL", label, r.count(True), len(r)))
    show = lambda x: "(%s)/%d" % (" + ".join("%d*z^%d" % (c, j) for j, c in enumerate(x[0][:12]) if c) or "0", x[1])
    print("  traces of (W*sigma_2)^(6/n), with the number of matrices: " +
          "; ".join("%s in %d" % (show(x), c) for x, c in sorted(traces.items(), key=lambda p: -p[1])[:6])
          + (" ... (%d distinct values)" % len(traces)))
    print("  traces of V^j for j = 0..6: " + ", ".join("%d/%d" % (x[0][0], x[1]) for x in t))
print("\nFAILS: %d" % BAD)
sys.exit(1 if BAD else 0)
