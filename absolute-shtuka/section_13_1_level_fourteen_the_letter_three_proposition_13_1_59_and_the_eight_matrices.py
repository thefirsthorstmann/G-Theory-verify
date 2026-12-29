"""Level 14, the letter 3: Proposition 13.1.59 (i), the eight matrices of its proof, the four products that the proof
uses, and the identity (iv), in all 192 walks; level 7 (96 walks) as the control (27 December 2026).

Statements: Propositions 13.1.59 and 13.1.61, printed for level 7, which require the eight matrices for the crossings of
level 14, and Proposition 13.1.10.  Definitions from version 8: level 14 has eta = zeta_28 and
the twelve unit momenta modulo 28 (Remark 9.26); the letter 3 is sigma_17 (zeta_7 -> zeta_7^3, i fixed); sigma_2 =
sigma_9; V = (Y sigma_3)^6, S = (16 V + 5)/sqrt(-231), e+- = (1 +- S)/2 (Proposition 9.18' with Phi^6 for V, Remark
9.26); Q = Y sigma_3(Y); pi = 1 + i.  Integrality at the two places P+, P- over 2 by section_13_1_library_the_two_places_of_q_zeta_28_over_2_and_the_valuation_there; at odd
places by the denominators (powers of 2 only, in the integral basis 1, z, ..., z^11 of Z[zeta_28]).
Checked, per level and walk: (T) tr V = -5/8, det V = 1, S^2 = 1, Y s3(e+-) = e+- Y, Q s2(e+-) = e+- Q;
(i) det Y = det Q = 1, entries in Z[zeta_28][1/2], pi Y, 2Q, 2Q^-1 integral, Y and pi Q not integral at 2;
(ii) the eight matrices integral at P+ and P- with rho, not all integral with -rho, and S -> -S under rho -> -rho;
(P) the four products e+Q/pi^2 = (e+Y/pi) s3(e+Y/pi), pi^2 e-Q = (pi e-Y) s3(pi e-Y),
    pi^2 Q^-1 e+ = s3(pi Y^-1 e+)(pi Y^-1 e+), Q^-1 e-/pi^2 = s3(Y^-1 e-/pi)(Y^-1 e-/pi), exactly;
(iv) Z(u1,u2) = X(u1) s3(X)(u2) = closed form, and X1^-1 Z(a1,a2) phi_A(X1) = s3(Z(a2, a1^2)) with phi_A(X1) =
    s2(X)(L3), identically in independent L1, L2, L3.
Exit status 0 only when every check holds."""
import sys, time
from fractions import Fraction as Fr
sys.path.insert(0, __import__("os").path.dirname(__file__))
from section_13_1_library_the_field_q_zeta_28_with_a_square_root_of_minus_231_and_laurent_matrices import *
from section_13_1_library_the_two_places_of_q_zeta_28_over_2_and_the_valuation_there import mval
t0 = time.time(); FAILS = []
def check(ok, label):
    print(("PASS " if ok else "FAIL ") + label); sys.stdout.flush(); (None if ok else FAILS.append(label))
B, S2 = 17, 9
W_INV = W * k_rat(Fr(-1, 231)); HALF = k_rat(Fr(1, 2)); PI2, PI2_INV = PI * PI, PI_INV * PI_INV
check(pow(17, 2, 28) == 9 and pow(17, 6, 28) == 1 and 17 % 7 == 3 and 17 % 4 == 1, "17 = 3 mod 7, 1 mod 4; 17^2 = 9 mod 28; 17^6 = 1")
def step(Y, t):
    V = ONE; s = 1
    for _ in range(6): V = mm(V, msig(Y, s)); s = (s * t) % 28
    return V
def idem(V):
    S = msc(madd(msc(V, k_rat(16)), msc(ONE, k_rat(5))), W_INV)
    return S, msc(madd(ONE, S), HALF), msc(madd(ONE, msc(S, k_rat(-1))), HALF)
def two_power_denoms(M):
    return all((c.denominator & (c.denominator - 1)) == 0 for r in M for e in r for c in e.a + e.b)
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
for level, eta_exp, moms in ((7, 2, (1, 3, 5, 9, 11, 13)), (14, 1, (1, 3, 5, 9, 11, 13, 15, 17, 19, 23, 25, 27))):
    n = 0; ok = {k: True for k in "T i ii P iv".split()}; first = None
    vY = {}; vpiQ = {}
    for (sig, F) in frames():
        for m in moms:
            n += 1; Y = mm(F, Ez(m, eta_exp)); Qm = mm(Y, msig(Y, B)); V = step(Y, B); S, ep, em = idem(V)
            okT = mtr(V) == k_rat(Fr(-5, 8)) and mdet(V) == k_rat(1) and meq(mm(S, S), ONE) \
                and all(meq(mm(Y, msig(e, B)), mm(e, Y)) and meq(mm(Qm, msig(e, S2)), mm(e, Qm)) for e in (ep, em))
            Qi = madj(Qm)
            oki = mdet(Y) == k_rat(1) and mdet(Qm) == k_rat(1) and two_power_denoms(Y) and two_power_denoms(Qm)
            for pl in ("P+", "P-"):
                oki = oki and mval(msc(Y, PI), pl) >= 0 and mval(Qm, pl) >= -2 and mval(Qi, pl) >= -2
                vY[pl] = min(vY.get(pl, 99), mval(Y, pl)); vpiQ[pl] = min(vpiQ.get(pl, 99), mval(msc(Qm, PI), pl))
            oki = oki and min(mval(Y, p) for p in ("P+", "P-")) < 0 and min(mval(msc(Qm, PI), p) for p in ("P+", "P-")) < 0
            E8 = eight(Y, Qm, ep, em)
            okii = all(mval(M, pl) >= 0 for M in E8 for pl in ("P+", "P-"))
            okii = okii and not all(mval(M, pl, -1) >= 0 for M in E8 for pl in ("P+", "P-"))
            okii = okii and mval(ep, "P+") >= 0 and mval(ep, "P-") >= 0
            a, b, c, d = E8[0], E8[1], E8[2], E8[3]
            okP = meq(E8[4], mm(a, msig(a, B))) and meq(E8[5], mm(b, msig(b, B))) \
                and meq(E8[6], mm(msig(c, B), c)) and meq(E8[7], mm(msig(d, B), d))
            X1 = Xsym(ep, em, Y, 0); Z12 = Zsym(ep, em, Qm, 0, 1)
            okiv = lm_eq(lm_mul(X1, lm_adj(X1)), lm_from(ONE, (0, 0, 0))) \
                and lm_eq(Z12, lm_mul(X1, lm_sig(Xsym(ep, em, Y, 1), B))) \
                and lm_eq(lm_mul(lm_mul(lm_adj(X1), Z12), lm_sig(Xsym(ep, em, Y, 2), S2)), lm_sig(Zsym(ep, em, Qm, 1, 2), B))
            for k, v in zip("T i ii P iv".split(), (okT, oki, okii, okP, okiv)):
                if not v and ok[k]:
                    ok[k] = False; first = first or (k, sig, m)
    tag = "level %d, letter 3, %d walks: " % (level, n)
    check(n == 16 * len(moms), tag + "count = 16 third turns x %d unit momenta" % len(moms))
    check(ok["T"], tag + "(T) tr V = -5/8, det V = 1, S^2 = 1, Y s3(e+-) = e+- Y, Q s2(e+-) = e+- Q")
    check(ok["i"], tag + "(i) det Y = det Q = 1, denominators powers of 2, pi Y, 2Q, 2Q^-1 integral at P+-, Y and pi Q not integral at 2")
    print("     least valuation of Y: %s; of pi Q: %s" % (vY, vpiQ))
    check(ok["ii"], tag + "(ii) the eight matrices integral at P+ and P- with rho; not all with -rho; e+ integral")
    check(ok["P"], tag + "(P) the four products, exactly")
    check(ok["iv"], tag + "(iv) det X = 1, Z = X(u1) s3(X)(u2), X1^-1 Z(a1,a2) phi_A(X1) = s3(Z(a2,a1^2)) identically")
    if first: print("     first failure:", first)
    print("     elapsed %.1f s" % (time.time() - t0))
print("checks failed: %d; run time %.1f s" % (len(FAILS), time.time() - t0))
sys.exit(1 if FAILS else 0)
