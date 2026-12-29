"""section_13_1_the_family_for_the_letter_5_at_level_7_through_the_inverse_twist: the family for the letter 5 at level 7. The letter-5 square is semilinear over the inverse of the Frobenius at
2; its inverse is a twist with the letter 3, and the construction of Definition 13.1.57 to Proposition 13.1.67 applies to its
crossing (26 December 2026).

The program repeats Definition 13.1.57 to Proposition 13.1.67 for the letter 5 at level 7 and records which statements
extend. The construction with the fewest new elements is tried first.

Builds on: section_13_1_the_leg_space_over_the_integers_the_prime_diagonal_and_the_relative_curve_through_z_zeta_28 (its definitions, lines 1-285, are executed from its source text, unchanged: the ring
Z[zeta_28] as Fractions in the power basis, Q(zeta_28, omega) with omega^2 = -231, the sixteen third turns, the six
momenta, the 2-adic root t of -231 with t = 5 modulo 128, the test mint_at for integrality at the places over 2 where
omega = t); section_13_1_definition_13_1_8_the_residue_level_shtuka_its_family_over_the_leg_space_and_the_descent_at_two (the 192 walks, SIG = {3: 17, 5: 5}); section_13_1_the_idempotents_are_integral_at_2 (the change-of-generator test); Proposition 9.18'
(the canonical lift of each crossing, for both letters), Corollary 9.6 (the structure at 2 at level 7 is two letters)
and Section 4, Definition 4.1 (k is defined modulo r; the least displacement is taken over the lifts of k).

Pinned, all exact (Fractions in Q(zeta_28, omega); the 2-adic root enters only through that test mint_at):
- 0. sigma_5 fixes i; sigma_5^2 = sigma_25 = sigma_9^-1 on Q(zeta_28) (zeta_7 -> zeta_7^4, the inverse of the
  Frobenius sigma_2); sigma_5^4 = sigma_9; sigma_5^6 = 1; sigma_5^-1 = sigma_17, the lift of the letter 3 that fixes i.
  5^4 = 5^-2 = 2 modulo 7: the lifts k = 4 and k = -2 of Definition 4.1 both give the Frobenius at 2.
- A. For the 96 walks with the letter 5: det Y = 1; Y, W = Y sigma_5(Y) and Q4 = Y sigma_5(Y) sigma_5^2(Y) sigma_5^3(Y)
  have coordinates with denominators powers of 2; pi Y, 2W, 2W^-1, pi^4 Q4 and pi^4 Q4^-1 are integral; Y, pi W and
  pi^3 Q4 are not integral at 2.
- B. V = (Y sigma_5)^6 = W sigma_25(W) sigma_9(W); 8V has characteristic polynomial w^2 + 5w + 64; Y sigma_5(V) = V Y;
  e+- = (1 +- S)/2 with S = (16V + 5)/omega are complementary idempotents of rank one; Y sigma_5(e+-) = e+- Y,
  W sigma_25(e+-) = e+- W and Q4 sigma_9(e+-) = e+- Q4. For each walk exactly one square root of -231 in Z_2 makes the
  eight matrices e+ Y/pi, pi e- Y, pi Y^-1 e+, Y^-1 e-/pi, e+ W/pi^2, pi^2 e- W, pi^2 W^-1 e+, W^-1 e-/pi^2 integral at
  2, and the program prints which; with that root e+ Q4/pi^4, pi^4 e- Q4, pi^4 Q4^-1 e+ and Q4^-1 e-/pi^4 are integral.
- C. The inverse twist. Y' = sigma_17(Y)^-1 satisfies Y' sigma_17(Y) = 1, so (Y' sigma_17)(Y sigma_5) = 1: Phi^-1 =
  Y' sigma_17 is a twist with the letter 3. Q' = Y' sigma_17(Y') = sigma_9(W)^-1, so Phi^-2 = Q' sigma_9.
  V' = (Y' sigma_17)^6 = V^-1, and 8V' has characteristic polynomial w^2 + 5w + 64; S' = (16V' + 5)/omega = -S, so
  e'+- = e-+. Y' sigma_17(e'+-) = e'+- Y', Q' sigma_9(e'+-) = e'+- Q', V' = Q' sigma_9(Q') sigma_9^2(Q'). Y' and Q'
  lie in GL_2(Z[zeta_28][1/2]); pi Y', 2Q' and 2Q'^-1 are integral; Y' and pi Q' are not. With the root of B, the
  eight matrices of Proposition 13.1.59 for (Y', Q') with e'+- are integral, and so are e'+- themselves, with
  e'+ = (e'+ Q'/pi^2)(pi^2 Q'^-1). Q4 = V Q', that is Phi^4 = V Phi^-2.
- D. The families. With central scalars: X(c) = (c e+ + c^-1 e-) Y and X'(c) = (c e'+ + c^-1 e'-) Y' satisfy
  X'(c) = sigma_17(X(c))^-1; X(c1) sigma_5(X)(c2) = (c1 c2 e+ + (c1 c2)^-1 e-) W; X'(c1) sigma_17(X')(c2) =
  (c1 c2 e'+ + (c1 c2)^-1 e'-) Q' = sigma_9((c1 c2 e+ + (c1 c2)^-1 e-) W)^-1; and the four lifts X(c1) sigma_5(X)(c2)
  sigma_5^2(X)(c3) sigma_5^3(X)(c4) = (c e+ + c^-1 e-) Q4 with c = c1 c2 c3 c4. (Sample rationals; each identity is
  linear in the monomials of the central scalars.)
- E. The change-of-generator identity of Proposition 13.1.61(iii) for Q' and e'+-: g_v Z'(xi) = Z'(v xi) phi_A(g_v) holds
  with alpha = v phi(alpha) and fails with alpha = v phi(alpha) + 1 (sample rationals, as in the program of the idempotents).
- F. Residue arithmetic for the legs: 5 {1, 2, 4} = {3, 5, 6} modulo 7, so sigma_5 exchanges P+ and P- (part 0);
  with P- identified with P+ by complex conjugation, x -> x^5 is x -> x^2 (Proposition 9.29, k = 1); the Frobenius
  translates of a pair (x, x^5) are (x^2, x^3); in reversed order (x^3, x^2) the first lies over P- and the second
  over P+; (x^2, x^3) lies on the graph of x -> x^5, and (x^3, x^2) on the graph of x -> x^3.

READING, open (may or may not be physics in terms of our current understanding): none is made here.
"""

import os
import sys
import time

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(
    HERE,
    "section_13_1_the_leg_space_over_the_integers_the_prime_diagonal_and_the_relative_curve_through_z_zeta_28.py")

with open(SRC) as fh:
    src_lines = fh.read().split("\n")
assert src_lines[285].startswith("# ----") and "A, B, C over the 96 walks" in src_lines[285], src_lines[285]
prefix = "\n".join(src_lines[:285])

NS = {"__name__": "r4_o_definitions"}
_silenced = []
NS["print"] = lambda *a, **k: _silenced.append(" ".join(str(x) for x in a))
exec(compile(prefix, SRC + " (lines 1-285)", "exec"), NS)
NS["print"] = print

FAILS = []


def check(cond, label):
    print(("PASS  " if cond else "FAIL  ") + label)
    if not cond:
        FAILS.append(label)


print("section_13_1_the_family_for_the_letter_5_at_level_7_through_the_inverse_twist: definitions of the program of the leg space (lines 1-285) executed; its part-0 checks gave", len(NS["FAILS"]), "failures")
check(len(NS["FAILS"]) == 0, "part 0 of the program of the leg space (the ring Z[zeta_28], pi = 1 + i, the automorphisms, the root t) passes")
t = NS["t"]
check(t % 128 == 5, "the 2-adic root t of -231 is 5 modulo 128 (Proposition 9.18')")

Fr = NS["Fr"]
mm, maut, msc, madd, madj, meq = NS["mm"], NS["maut"], NS["msc"], NS["madd"], NS["madj"], NS["meq"]
mdet, mtr, no_omega = NS["mdet"], NS["mtr"], NS["no_omega"]
qmul, qadd, qsub, qzero, P_, el, scal, mul, aut = (NS["qmul"], NS["qadd"], NS["qsub"], NS["qzero"], NS["P_"], NS["el"],
                                                    NS["scal"], NS["mul"], NS["aut"])
mint_at, m_pow2, m_integral, m_odd = NS["mint_at"], NS["m_pow2"], NS["m_integral"], NS["m_odd"]
IDM, ZM, ZERO, ONE = NS["IDM"], NS["ZM"], NS["ZERO"], NS["ONE"]
PI, PIinv, PI2, PI2inv, I_, OMEGA_INV, half = (NS["PI"], NS["PIinv"], NS["PI2"], NS["PI2inv"], NS["I_"],
                                              NS["OMEGA_INV"], NS["half"])
PI4 = el({0: -4})            # pi^4 = (2i)^2 = -4
PI4inv = el({0: Fr(-1, 4)})
PI3 = mul(PI2, PI)

# ------------------------------------------------------------------ 0. the automorphisms
print("== 0. the letter 5 on Q(zeta_28)")
check(NS["aut"](I_, 5) == I_ and 5 % 4 == 1, "sigma_5 fixes i = zeta_28^7 (5 = 1 modulo 4), hence pi = 1 + i")
check((5 * 5) % 28 == 25 and (25 * 9) % 28 == 1 and 25 % 7 == 4 and (4 * 2) % 7 == 1,
      "sigma_5^2 = sigma_25 = sigma_9^-1 on Q(zeta_28); on Q(zeta_7) it is zeta -> zeta^4, the inverse of sigma_2")
check(pow(5, 4, 28) == 9 and pow(5, 6, 28) == 1 and (5 * 17) % 28 == 1 and 17 % 7 == 3,
      "sigma_5^4 = sigma_9 (the Frobenius sigma_2 fixing i), sigma_5^6 = 1, sigma_5^-1 = sigma_17 (the letter 3's lift)")
check(pow(5, 4, 7) == 2 and (pow(5, 2, 7) * 2) % 7 == 1,
      "5^4 = 2 and 5^-2 = 2 modulo 7: the lifts k = 4 and k = -2 of Definition 4.1 both give the Frobenius at 2")
check(sorted((5 * a) % 7 for a in (1, 2, 4)) == [3, 5, 6],
      "5 {1, 2, 4} = {3, 5, 6} modulo 7: sigma_5 exchanges the places P+ and P- over 2")


def S_of(Vm):
    return [[qmul(OMEGA_INV, qadd((scal(16, Vm[r][c][0]), scal(16, Vm[r][c][1])),
                                  P_(el({0: 5})) if r == c else P_(ZERO))) for c in range(2)] for r in range(2)]


def idempotents(Sm):
    Ep = [[qadd((mul(half, Sm[r][c][0]), mul(half, Sm[r][c][1])), P_(half) if r == c else P_(ZERO))
           for c in range(2)] for r in range(2)]
    Em = [[qsub(P_(half) if r == c else P_(ZERO), (mul(half, Sm[r][c][0]), mul(half, Sm[r][c][1])))
           for c in range(2)] for r in range(2)]
    return Ep, Em


def mneg(X):
    return [[(scal(-1, X[r][c][0]), scal(-1, X[r][c][1])) for c in range(2)] for r in range(2)]


def lin(a, A, b, B):
    """a A + b B for rational a, b and 2x2 matrices A, B over Q(zeta_28, omega)."""
    return madd(msc(el({0: a}), A), msc(el({0: b}), B))


def eight(Ym, Qm, Ep, Em):
    Yi, Qi = madj(Ym), madj(Qm)
    return [msc(PIinv, mm(Ep, Ym)), msc(PI, mm(Em, Ym)), msc(PI, mm(Yi, Ep)), msc(PIinv, mm(Yi, Em)),
            msc(PI2inv, mm(Ep, Qm)), msc(PI2, mm(Em, Qm)), msc(PI2, mm(Qi, Ep)), msc(PI2inv, mm(Qi, Em))]


def chain(Ym, e, n):
    """Y sigma_e(Y) ... sigma_e^(n-1)(Y)."""
    out, cur = IDM, Ym
    for _ in range(n):
        out = mm(out, cur)
        cur = maut(cur, e)
    return out


SCAL = (Fr(7), Fr(-2, 9), Fr(11, 4), Fr(13), Fr(-5, 3))
M231 = [[P_(el({0: -231})), P_(ZERO)], [P_(ZERO), P_(el({0: -231}))]]
FIVE = [[P_(el({0: 5})), P_(ZERO)], [P_(ZERO), P_(el({0: 5}))]]

ok = {k: True for k in (
    "A_det", "A_pow2", "A_int", "A_notint", "A_Q4int", "A_Q4notint",
    "B_V", "B_cp", "B_comm", "B_idem", "B_commE", "B_same", "B_Q4",
    "C_inv", "C_Q", "C_V", "C_cp", "C_S", "C_comm", "C_gl", "C_int", "C_notint", "C_eight", "C_eint", "C_fact",
    "C_Q4",
    "D_X", "D_Z5", "D_Z", "D_ZZ5", "D_four",
    "E_id", "E_neg")}
roots = {+1: 0, -1: 0, 0: 0, 2: 0}
nwalks = 0
for signs in NS["TURNS"]:
    F = NS["third_turn"](signs)
    for m in NS["MOMENTA"]:
        nwalks += 1
        Y = mm(F, NS["Ez"](m))
        W = mm(Y, maut(Y, 5))
        Q4 = chain(Y, 5, 4)
        V = chain(Y, 5, 6)
        # ---- A
        if not (qzero(qsub(mdet(Y), P_(ONE))) and qzero(qsub(mdet(W), P_(ONE))) and qzero(qsub(mdet(Q4), P_(ONE)))):
            ok["A_det"] = False
        if not (m_pow2(Y) and m_pow2(W) and m_pow2(Q4) and no_omega(Y) and no_omega(W) and no_omega(Q4)):
            ok["A_pow2"] = False
        if not (m_integral(msc(PI, Y)) and m_integral(msc(el({0: 2}), W)) and m_integral(msc(el({0: 2}), madj(W)))):
            ok["A_int"] = False
        if m_odd(Y) or m_odd(msc(PI, W)):
            ok["A_notint"] = False
        if not (m_integral(msc(PI4, Q4)) and m_integral(msc(PI4, madj(Q4)))):
            ok["A_Q4int"] = False
        if m_odd(msc(PI3, Q4)):
            ok["A_Q4notint"] = False
        # ---- B
        if not meq(V, mm(mm(W, maut(W, 25)), maut(W, 9))):
            ok["B_V"] = False
        if not (no_omega(V) and scal(8, mtr(V)[0]) == el({0: -5}) and scal(64, mdet(V)[0]) == el({0: 64})):
            ok["B_cp"] = False
        sq = madd(msc(el({0: 16}), V), FIVE)
        if not (meq(mm(sq, sq), M231) and meq(mm(Y, maut(V, 5)), mm(V, Y))):
            ok["B_comm"] = False
        S = S_of(V)
        Ep, Em = idempotents(S)
        if not (meq(madd(Ep, Em), IDM) and meq(mm(Ep, Em), ZM) and meq(mm(Em, Ep), ZM)
                and qzero(qsub(mtr(Ep), P_(ONE))) and qzero(qsub(mtr(Em), P_(ONE)))
                and qzero(mdet(Ep)) and qzero(mdet(Em))):
            ok["B_idem"] = False
        if not (meq(mm(Y, maut(Ep, 5)), mm(Ep, Y)) and meq(mm(Y, maut(Em, 5)), mm(Em, Y))
                and meq(mm(W, maut(Ep, 25)), mm(Ep, W)) and meq(mm(W, maut(Em, 25)), mm(Em, W))
                and meq(mm(Q4, maut(Ep, 9)), mm(Ep, Q4)) and meq(mm(Q4, maut(Em, 9)), mm(Em, Q4))):
            ok["B_commE"] = False
        mats = eight(Y, W, Ep, Em)
        good = []
        for sg in (+1, -1):
            okx = all(mint_at(X, sg * t) for X in mats[:4])
            okz = all(mint_at(X, sg * t) for X in mats[4:])
            if okx != okz:
                ok["B_same"] = False
            if okx and okz:
                good.append(sg)
        if len(good) == 1:
            roots[good[0]] += 1
            root = good[0] * t
        else:
            roots[0 if not good else 2] += 1
            root = t
        Q4i = madj(Q4)
        if not all(mint_at(X, root) for X in (msc(PI4inv, mm(Ep, Q4)), msc(PI4, mm(Em, Q4)),
                                              msc(PI4, mm(Q4i, Ep)), msc(PI4inv, mm(Q4i, Em)))):
            ok["B_Q4"] = False
        # ---- C: the inverse twist
        Yp = maut(madj(Y), 17)                       # sigma_17(Y)^-1, since det Y = 1
        if not meq(mm(Yp, maut(Y, 17)), IDM):
            ok["C_inv"] = False
        Qp = mm(Yp, maut(Yp, 17))
        if not meq(Qp, madj(maut(W, 9))):            # sigma_9(W)^-1, since det W = 1
            ok["C_Q"] = False
        Vp = chain(Yp, 17, 6)
        if not (meq(Vp, madj(V)) and meq(mm(Vp, V), IDM)
                and meq(Vp, mm(mm(Qp, maut(Qp, 9)), maut(Qp, 25)))):
            ok["C_V"] = False
        if not (no_omega(Vp) and scal(8, mtr(Vp)[0]) == el({0: -5}) and scal(64, mdet(Vp)[0]) == el({0: 64})):
            ok["C_cp"] = False
        Sp = S_of(Vp)
        Epp, Emp = idempotents(Sp)
        if not (meq(Sp, mneg(S)) and meq(Epp, Em) and meq(Emp, Ep)):
            ok["C_S"] = False
        if not (meq(mm(Yp, maut(Epp, 17)), mm(Epp, Yp)) and meq(mm(Yp, maut(Emp, 17)), mm(Emp, Yp))
                and meq(mm(Qp, maut(Epp, 9)), mm(Epp, Qp)) and meq(mm(Qp, maut(Emp, 9)), mm(Emp, Qp))):
            ok["C_comm"] = False
        if not (qzero(qsub(mdet(Yp), P_(ONE))) and qzero(qsub(mdet(Qp), P_(ONE)))
                and m_pow2(Yp) and m_pow2(Qp) and no_omega(Yp) and no_omega(Qp)):
            ok["C_gl"] = False
        if not (m_integral(msc(PI, Yp)) and m_integral(msc(el({0: 2}), Qp)) and m_integral(msc(el({0: 2}), madj(Qp)))):
            ok["C_int"] = False
        if m_odd(Yp) or m_odd(msc(PI, Qp)):
            ok["C_notint"] = False
        if not all(mint_at(X, root) for X in eight(Yp, Qp, Epp, Emp)):
            ok["C_eight"] = False
        if not (mint_at(Epp, root) and mint_at(Emp, root)):
            ok["C_eint"] = False
        if not (meq(mm(msc(PI2inv, mm(Epp, Qp)), msc(PI2, madj(Qp))), Epp)
                and meq(msc(PI2, madj(Qp)), msc(I_, msc(el({0: 2}), madj(Qp))))):
            ok["C_fact"] = False
        if not meq(Q4, mm(V, Qp)):
            ok["C_Q4"] = False
        # ---- D: the families, with central scalars
        for c1, c2, c3, c4 in ((SCAL[0], SCAL[1], SCAL[2], SCAL[3]), (SCAL[4], SCAL[2], SCAL[0], SCAL[1])):
            X1 = mm(lin(c1, Ep, 1 / c1, Em), Y)
            Xp1 = mm(lin(c1, Epp, 1 / c1, Emp), Yp)
            if not meq(Xp1, madj(maut(X1, 17))):
                ok["D_X"] = False
            X2 = maut(mm(lin(c2, Ep, 1 / c2, Em), Y), 5)
            Z5 = mm(X1, X2)
            c = c1 * c2
            if not meq(Z5, mm(lin(c, Ep, 1 / c, Em), W)):
                ok["D_Z5"] = False
            Xp2 = maut(mm(lin(c2, Epp, 1 / c2, Emp), Yp), 17)
            Zp = mm(Xp1, Xp2)
            if not meq(Zp, mm(lin(c, Epp, 1 / c, Emp), Qp)):
                ok["D_Z"] = False
            if not meq(Zp, madj(maut(mm(lin(c, Ep, 1 / c, Em), W), 9))):
                ok["D_ZZ5"] = False
            X3 = maut(mm(lin(c3, Ep, 1 / c3, Em), Y), 25)
            X4 = maut(mm(lin(c4, Ep, 1 / c4, Em), Y), 13)
            cc = c1 * c2 * c3 * c4
            if not meq(mm(mm(Z5, X3), X4), mm(lin(cc, Ep, 1 / cc, Em), Q4)):
                ok["D_four"] = False
        # ---- E: change of generator for Q' and e'+-
        for (c, v, phia) in ((Fr(7), Fr(5), Fr(3)), (Fr(-2, 9), Fr(11, 4), Fr(13))):
            for alpha, want in ((v * phia, True), (v * phia + 1, False)):
                lhs = mm(lin(alpha, Epp, 1 / alpha, Emp), mm(lin(c, Epp, 1 / c, Emp), Qp))
                rhs = mm(mm(lin(v * c, Epp, 1 / (v * c), Emp), Qp), lin(phia, maut(Epp, 9), 1 / phia, maut(Emp, 9)))
                if meq(lhs, rhs) != want:
                    ok["E_id" if want else "E_neg"] = False

print("== A. the crossing Y, the square W and the four-letter product Q4 for the 96 walks with the letter 5")
check(nwalks == 96, "96 walks: 16 third turns times the momenta 1, 3, 5, 9, 11, 13")
check(ok["A_det"], "det Y = det W = det Q4 = 1 for all 96 walks")
check(ok["A_pow2"], "Y, W and Q4 have coordinates in the power basis of Z[zeta_28] with denominators powers of 2")
check(ok["A_int"], "pi Y, 2W and 2W^-1 are integral: W lies in GL_2(Z[zeta_28][1/2])")
check(ok["A_notint"], "Y and pi W are not integral at 2")
check(ok["A_Q4int"], "pi^4 Q4 and pi^4 Q4^-1 are integral (Phi^4 = Q4 sigma_9 is modified by four coroots)")
check(ok["A_Q4notint"], "pi^3 Q4 is not integral at 2")

print("== B. the step, the idempotents and the root for the letter 5")
check(ok["B_V"], "V = (Y sigma_5)^6 = W sigma_25(W) sigma_9(W) for all 96 walks")
check(ok["B_cp"], "8V has characteristic polynomial w^2 + 5w + 64 (no omega part): tr V = -5/8, det V = 1")
check(ok["B_comm"], "(16V + 5)^2 = -231 and Y sigma_5(V) = V Y exactly, for all 96 walks")
check(ok["B_idem"], "e+ + e- = 1, e+ e- = e- e+ = 0, tr e+- = 1, det e+- = 0: complementary idempotents of rank one")
check(ok["B_commE"], "Y sigma_5(e+-) = e+- Y, W sigma_25(e+-) = e+- W and Q4 sigma_9(e+-) = e+- Q4 for all 96 walks")
check(ok["B_same"], "for each walk and each root, the four matrices of Y and the four of W are integral together or not")
check(roots[0] == 0 and roots[2] == 0 and roots[+1] + roots[-1] == 96,
      "for each walk exactly one square root of -231 in Z_2 makes the eight matrices e+ Y/pi, pi e- Y, pi Y^-1 e+, "
      "Y^-1 e-/pi, e+ W/pi^2, pi^2 e- W, pi^2 W^-1 e+, W^-1 e-/pi^2 integral (counts: root t = 5 mod 128: %d, "
      "root -t: %d)" % (roots[+1], roots[-1]))
check(roots[+1] == 96, "the root is t = 5 modulo 128 for all 96 walks, as for the letter 3 (Proposition 9.18')")
check(ok["B_Q4"], "with that root e+ Q4/pi^4, pi^4 e- Q4, pi^4 Q4^-1 e+ and Q4^-1 e-/pi^4 are integral at 2")

print("== C. the inverse twist Phi^-1 = Y' sigma_17, a twist with the letter 3")
check(ok["C_inv"], "Y' = sigma_17(Y)^-1 satisfies Y' sigma_17(Y) = 1, so (Y' sigma_17)(Y sigma_5) = 1 (sigma_17 sigma_5 = 1)")
check(ok["C_Q"], "Q' = Y' sigma_17(Y') = sigma_9(W)^-1, so Phi^-2 = Q' sigma_9")
check(ok["C_V"], "V' = (Y' sigma_17)^6 = V^-1 = Q' sigma_9(Q') sigma_9^2(Q')")
check(ok["C_cp"], "8V' has characteristic polynomial w^2 + 5w + 64: its eigenvalues have 2-adic valuations 0 and 6")
check(ok["C_S"], "S' = (16V' + 5)/omega = -S, so e'+ = e- and e'- = e+")
check(ok["C_comm"], "Y' sigma_17(e'+-) = e'+- Y' and Q' sigma_9(e'+-) = e'+- Q' for all 96 walks")
check(ok["C_gl"], "det Y' = det Q' = 1 and their coordinates have denominators powers of 2")
check(ok["C_int"], "pi Y', 2Q' and 2Q'^-1 are integral: Q' lies in GL_2(Z[zeta_28][1/2])")
check(ok["C_notint"], "Y' and pi Q' are not integral at 2")
check(ok["C_eight"], "with the root t, e'+ Y'/pi, pi e'- Y', pi Y'^-1 e'+, Y'^-1 e'-/pi, e'+ Q'/pi^2, pi^2 e'- Q', "
      "pi^2 Q'^-1 e'+ and Q'^-1 e'-/pi^2 are integral at 2 for all 96 walks")
check(ok["C_eint"], "e'+ and e'- are integral at 2 (omega -> t): g_v has entries in A^(2)")
check(ok["C_fact"], "e'+ = (e'+ Q'/pi^2)(pi^2 Q'^-1) and pi^2 Q'^-1 = i (2 Q'^-1)")
check(ok["C_Q4"], "Q4 = V Q': the lift k = 4 is the lift k = -2 times the step, Phi^4 = V Phi^-2")

print("== D. the families with central scalars")
check(ok["D_X"], "X'(c) = (c e'+ + c^-1 e'-) Y' equals sigma_17(X(c))^-1, X(c) = (c e+ + c^-1 e-) Y")
check(ok["D_Z5"], "X(c1) sigma_5(X)(c2) = (c1 c2 e+ + (c1 c2)^-1 e-) W")
check(ok["D_Z"], "X'(c1) sigma_17(X')(c2) = (c1 c2 e'+ + (c1 c2)^-1 e'-) Q'")
check(ok["D_ZZ5"], "(c e'+ + c^-1 e'-) Q' = sigma_9((c e+ + c^-1 e-) W)^-1: Z'(u1, u2) = sigma_9(Z5(u2, u1))^-1")
check(ok["D_four"], "X(c1) sigma_5(X)(c2) sigma_5^2(X)(c3) sigma_5^3(X)(c4) = (c e+ + c^-1 e-) Q4, c = c1 c2 c3 c4")

print("== E. the change of generator for the inverse twist")
check(ok["E_id"], "g_v Z'(xi) = Z'(v xi) phi_A(g_v) holds with alpha = v phi(alpha), for all 96 walks and both samples")
check(ok["E_neg"], "it fails with alpha = v phi(alpha) + 1, for all 96 walks and both samples")

print("== F. residue arithmetic for the legs (exponents of x, a point over P+, modulo 7)")
PPLUS, PMINUS = {1, 2, 4}, {3, 5, 6}
check(all((-5 * a) % 7 == (2 * a) % 7 for a in range(1, 7)) and pow(2, 1, 7) == 2,
      "with P- identified with P+ by complex conjugation (exponent a -> -a), x -> x^5 becomes x -> x^-5 = x^2, the "
      "Frobenius once (Proposition 9.29, k = 1 for the letter 5)")
check((2 * 1) % 7 == 2 and (2 * 5) % 7 == 3,
      "the Frobenius translates of the pair (x, x^5) are (x^2, x^10) = (x^2, x^3)")
check(2 in PPLUS and 3 in PMINUS,
      "x^2 lies over P+ and x^3 over P-: in the reversed order (x^3, x^2) the first leg lies over P- and the second over P+")
check((2 * 5) % 7 == 3, "(x^2)^5 = x^3: the pair (x^2, x^3), ordered by the places (P+, P-), lies on the graph of x -> x^5")
check((3 * 3) % 7 == 2, "(x^3)^3 = x^9 = x^2: the pair (x^3, x^2), in the order of the chain, lies on the graph of x -> x^3")

print("FAILS:", len(FAILS))
for f in FAILS:
    print("   ", f)
print("time %.1f s" % (time.time() - T0))
sys.exit(1 if FAILS else 0)
