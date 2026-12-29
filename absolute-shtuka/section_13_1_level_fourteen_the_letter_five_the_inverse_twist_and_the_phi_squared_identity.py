"""Level 14, the letter 5: Propositions 13.1.68 to 13.1.71 and Remark 13.1.72 in all 192
walks, with level 7 (96 walks) as the control (27 December 2026).

The statements are printed for the letter 5 at level 7; the paper carries them to level 14 in the paragraph on level 14
of Section 13.1.
Definitions from version 8 as in the letter-3 program; the letter 5 is sigma_5 (fixes i), the letter 3 sigma_17,
sigma_2 = sigma_9, sigma_2^-1 = sigma_25 = sigma_5^2.  At level 14 the conjugating rotation of Proposition 13.1.69 is G = E_z(-17m)
and the image walk (F^-1, -9m mod 28), the level-7 formulas (E_z(-3m), -9m mod 14) read with 17 = 3 mod 14 and m mod 28.
Checked per level and walk:
(p)  Y' s3(Y) = 1 for Y' = s3(Y)^-1; Q' = Y' s3(Y') = s2(W)^-1; Q4 = Y s5(Y) s5^2(Y) s5^3(Y) = V Q';
(q)(i)  det Y = det W = 1, denominators powers of 2, pi Y, 2W, 2W^-1 integral at P+-, Y and pi W not integral at 2;
(q)(ii) V = W s2^-1(W) s2(W), tr V = -5/8, det 1, Y s5(V) = V Y, Y s5(e+-) = e+- Y, the eight matrices (W for Q)
        integral with rho, not all with -rho;
(q)(iii) V' = (Y' s3)^6 = V^-1, S' = -S, Y' s3(e'+-) = e'+- Y', Q' s2(e'+-) = e'+- Q', det Q' = 1, pi Y', 2Q', 2Q'^-1
        integral, Y' and pi Q' not integral at 2, the eight matrices for (Y', Q', e'+-) integral with rho, e'+- integral;
(p') Y' = E_z(-17m) F^-1 and Y' is none of the crossing matrices; Y' = G Y'' s3(G)^-1; Q' = G Q'' s2(G)^-1;
     V' = G V'' G^-1; e'+- = G e''+- G^-1; at level 14 the 192 index pairs (F, m) give 96 distinct crossing matrices, each from
     exactly the two pairs (F, m) and (-F, m + 14), and the map (F, m) -> (F^-1, -9m mod 28) is well defined on the
     96 matrices and a bijection of them;
(r)  Z'(u1,u2) = X'(u1) s3(X')(u2) = closed form, X'1^-1 Z' phi_A(X'1) = s3(Z'(a2, a1^2)), identically in L1, L2, L3;
(s)  Z5 = X(u1) s5(X)(u2) = closed form, X1^-1 Z5 phi_A^2(X1) = s5(Z5(a2, a1^4)), identically in L1, L2, L3.
Exit status 0 only when every check holds."""
import sys, time
from fractions import Fraction as Fr
sys.path.insert(0, __import__("os").path.dirname(__file__))
from section_13_1_library_the_field_q_zeta_28_with_a_square_root_of_minus_231_and_laurent_matrices import *
from section_13_1_library_the_two_places_of_q_zeta_28_over_2_and_the_valuation_there import mval
t0 = time.time(); FAILS = []
def check(ok, label):
    print(("PASS " if ok else "FAIL ") + label); sys.stdout.flush(); (None if ok else FAILS.append(label))
B5, B3, S2, S2I = 5, 17, 9, 25
check(pow(5, 2, 28) == 25 and 9 * 25 % 28 == 1 and pow(5, 4, 28) == 9 and 5 * 17 % 28 == 1 and pow(5, 3, 28) == 13,
      "5^2 = 25 = 9^-1, 5^4 = 9, 5^-1 = 17, 5^3 = 13 modulo 28")
W_INV = W * k_rat(Fr(-1, 231)); HALF = k_rat(Fr(1, 2)); PI2, PI2_INV = PI * PI, PI_INV * PI_INV; PL = ("P+", "P-")
def step(Y, t):
    V = ONE; s = 1
    for _ in range(6): V = mm(V, msig(Y, s)); s = (s * t) % 28
    return V
def idem(V):
    S = msc(madd(msc(V, k_rat(16)), msc(ONE, k_rat(5))), W_INV)
    return S, msc(madd(ONE, S), HALF), msc(madd(ONE, msc(S, k_rat(-1))), HALF)
def tpd(M): return all((c.denominator & (c.denominator - 1)) == 0 for r in M for e in r for c in e.a + e.b)
def key(M): return tuple(c for r in M for e in r for c in e.a + e.b)
def Xsym(ep, em, Y, var):
    up = tuple(1 if j == var else 0 for j in range(3)); dn = tuple(-x for x in up)
    return lm_add(lm_from(msc(mm(ep, Y), PI_INV), up), lm_from(msc(mm(em, Y), PI), dn))
def Zsym(ep, em, Qm, va, vb):
    up = tuple(1 if j in (va, vb) else 0 for j in range(3)); dn = tuple(-x for x in up)
    return lm_add(lm_from(msc(mm(ep, Qm), PI2_INV), up), lm_from(msc(mm(em, Qm), PI2), dn))
def eight(Y, Qm, ep, em):
    Yi, Qi = madj(Y), madj(Qm)
    return [msc(mm(ep, Y), PI_INV), msc(mm(em, Y), PI), msc(mm(Yi, ep), PI), msc(mm(Yi, em), PI_INV),
            msc(mm(ep, Qm), PI2_INV), msc(mm(em, Qm), PI2), msc(mm(Qi, ep), PI2), msc(mm(Qi, em), PI2_INV)]
def integral_block(Y, Qm, ep, em):     # the integrality statements shared by (q)(i)-(iii)
    ok = mdet(Y) == k_rat(1) and mdet(Qm) == k_rat(1) and tpd(Y) and tpd(Qm)
    ok = ok and all(mval(msc(Y, PI), p) >= 0 and mval(Qm, p) >= -2 and mval(madj(Qm), p) >= -2 for p in PL)
    ok = ok and min(mval(Y, p) for p in PL) < 0 and min(mval(msc(Qm, PI), p) for p in PL) < 0
    E8 = eight(Y, Qm, ep, em)
    ok = ok and all(mval(M, p) >= 0 for M in E8 for p in PL) and all(mval(ep, p) >= 0 for p in PL)
    return ok, all(mval(M, p, -1) >= 0 for M in E8 for p in PL)
def ident(X1, Xa, Xb, Zab, Zbc, t, tphi):  # Z = X(u1) t(X)(u2) and X1^-1 Z phi(X1) = t(Z(a2, phi a1))
    return lm_eq(lm_mul(X1, lm_adj(X1)), lm_from(ONE, (0, 0, 0))) and lm_eq(Zab, lm_mul(X1, lm_sig(Xa, t))) \
        and lm_eq(lm_mul(lm_mul(lm_adj(X1), Zab), lm_sig(Xb, tphi)), lm_sig(Zbc, t))
for level, ee, moms in ((7, 2, (1, 3, 5, 9, 11, 13)), (14, 1, (1, 3, 5, 9, 11, 13, 15, 17, 19, 23, 25, 27))):
    n2 = 2 * level; fr = frames(); allY = {key(mm(F, Ez(m, ee))) for (_, F) in fr for m in moms}
    names = "p qi qii qiii pp r s".split(); ok = {k: True for k in names}; first = None; images = set()
    pre = {}                               # crossing matrix -> the index pairs (frame index, m) that give it
    for i, (_, F) in enumerate(fr):
        for m in moms:
            pre.setdefault(key(mm(F, Ez(m, ee))), []).append((i, m))
    neg = {i: [j for j, (_, G) in enumerate(fr) if key(G) == key(msc(F, k_rat(-1)))] for i, (_, F) in enumerate(fr)}
    img = {}                               # crossing matrix -> the matrices F^-1 E_z(-9m) of its index pairs
    for (sig, F) in fr:
        Fi = madj(F)
        for m in moms:
            Y = mm(F, Ez(m, ee)); Wm = mm(Y, msig(Y, B5)); V = step(Y, B5); S, ep, em = idem(V)
            Yp = msig(madj(Y), B3); Qp = mm(Yp, msig(Yp, B3)); Vp = step(Yp, B3); Sp, epp, emp = idem(Vp)
            Q4 = mm(mm(mm(Y, msig(Y, B5)), msig(Y, 25)), msig(Y, 13))
            r = {}
            r["p"] = meq(mm(Yp, msig(Y, B3)), ONE) and meq(Qp, msig(madj(Wm), S2)) and meq(Q4, mm(V, Qp))
            a, nonint = integral_block(Y, Wm, ep, em)
            r["qi"] = a
            r["qii"] = meq(V, mm(mm(Wm, msig(Wm, S2I)), msig(Wm, S2))) and mtr(V) == k_rat(Fr(-5, 8)) \
                and mdet(V) == k_rat(1) and meq(mm(Y, msig(V, B5)), mm(V, Y)) and meq(mm(S, S), ONE) \
                and all(meq(mm(Y, msig(e, B5)), mm(e, Y)) for e in (ep, em)) and not nonint
            a, nonint = integral_block(Yp, Qp, epp, emp)
            r["qiii"] = a and not nonint and meq(Vp, madj(V)) and meq(Sp, msc(S, k_rat(-1))) \
                and all(meq(mm(Yp, msig(e, B3)), mm(e, Yp)) and meq(mm(Qp, msig(e, S2)), mm(e, Qp)) for e in (epp, emp))
            G = Ez(-17 * m, ee); Gi = madj(G); m2 = (-9 * m) % n2
            Y2 = mm(Fi, Ez(m2, ee)); Q2 = mm(Y2, msig(Y2, B3)); V2 = step(Y2, B3); S2_, ep2, em2 = idem(V2)
            images.add(key(Y2)); img.setdefault(key(Y), set()).add(key(Y2))
            r["pp"] = meq(Yp, mm(G, Fi)) and key(Yp) not in allY and key(Y2) in allY \
                and meq(Yp, mm(mm(G, Y2), msig(Gi, B3))) and meq(Qp, mm(mm(G, Q2), msig(Gi, S2))) \
                and meq(Vp, mm(mm(G, V2), Gi)) and meq(epp, mm(mm(G, ep2), Gi)) and meq(emp, mm(mm(G, em2), Gi))
            r["r"] = ident(Xsym(epp, emp, Yp, 0), Xsym(epp, emp, Yp, 1), Xsym(epp, emp, Yp, 2),
                           Zsym(epp, emp, Qp, 0, 1), Zsym(epp, emp, Qp, 1, 2), B3, S2)
            r["s"] = ident(Xsym(ep, em, Y, 0), Xsym(ep, em, Y, 1), Xsym(ep, em, Y, 2),
                           Zsym(ep, em, Wm, 0, 1), Zsym(ep, em, Wm, 1, 2), B5, (S2 * S2) % 28)
            for k in names:
                if not r[k] and ok[k]: ok[k] = False; first = first or (k, sig, m)
    nw = 16 * len(moms); tag = "level %d, letter 5, %d walks: " % (level, nw)
    npairs = len(fr) * len(moms)
    if level == 7:                         # control: each matrix from one index pair
        each = all(len(v) == 1 for v in pre.values()); nexp = npairs; how = "one index pair"
    else:                                  # the paper: each matrix from (F, m) and (-F, m + 14), and from no other pair
        each = all(len(v) == 2 and len(neg[v[0][0]]) == 1 and sorted(v) == sorted([v[0], (neg[v[0][0]][0], (v[0][1] + level) % n2)])
                   for v in pre.values())
        nexp = npairs // 2; how = "exactly the two pairs (F, m) and (-F, m + %d)" % level
    check(len(allY) == nexp and len(pre) == nexp and each,
          tag + "%d index pairs give %d distinct crossing matrices, each from %s" % (npairs, nexp, how))
    welldef = all(len(v) == 1 for v in img.values())
    onto = {next(iter(v)) for v in img.values()} if welldef else set()
    print("     the map (F, m) -> (F^-1, -9m mod %d): on the %d index pairs it gives %d distinct matrices, all crossing matrices: %s;"
          % (n2, npairs, len(images), images <= allY))
    print("     on the %d distinct matrices it is %s%s" % (len(allY), "well defined" if welldef else "not well defined (two pairs of one matrix have different images)",
          ", with %d distinct images, a bijection of the %d matrices: %s" % (len(onto), len(allY), welldef and onto == allY) if welldef else ""))
    check(welldef and images <= allY and onto == allY,
          tag + "the map (F, m) -> (F^-1, -9m mod %d) is well defined on the %d matrices and a bijection of them" % (n2, len(allY)))
    for k, lab in zip(names, ("(p) Y' s3(Y) = 1, Q' = s2(W)^-1, Q4 = V Q'",
                              "(q)(i) det, denominators, pi Y, 2W, 2W^-1 integral; Y, pi W not integral at 2",
                              "(q)(ii) V = W s2^-1(W) s2(W), tr -5/8, det 1, Y s5(V) = V Y, Y s5(e) = e Y, eight matrices with rho only",
                              "(q)(iii) V' = V^-1, S' = -S, stability, integrality and the eight matrices for (Y', Q', e')",
                              "(p') Y' = E_z(-17m) F^-1 not a crossing; conjugation of Y', Q', V', e' by G = E_z(-17m)",
                              "(r) Z' = X'(u1) s3(X')(u2) and X'1^-1 Z' phi_A(X'1) = s3(Z'(a2, a1^2)) identically",
                              "(s) Z5 = X(u1) s5(X)(u2) and X1^-1 Z5 phi_A^2(X1) = s5(Z5(a2, a1^4)) identically")):
        check(ok[k], tag + lab)
    if first: print("     first failure:", first)
    print("     elapsed %.1f s" % (time.time() - t0)); sys.stdout.flush()
print("checks failed: %d; run time %.1f s" % (len(FAILS), time.time() - t0))
sys.exit(1 if FAILS else 0)
