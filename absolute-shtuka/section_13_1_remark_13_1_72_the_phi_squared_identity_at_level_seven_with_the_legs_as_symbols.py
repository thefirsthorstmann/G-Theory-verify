"""The phi^2 identity of Remark 13.1.72 for the letter 5 at level 7, in all 96 walks (27 December 2026).

Statement checked (Remark 13.1.72; written from version 8's definitions):
  X(u) = (lambda/pi) e+ Y + (pi/lambda) e- Y   (Proposition 9.18', lambda = pi - u, pi = 1 + i),
  Y = F E_z(m) a crossing at level 7 with the letter 5 (sigma_5: z -> z^5 on Q(zeta_28), fixing i and w = sqrt(-231)),
  V = (Y sigma_5)^6, S = (16 V + 5)/w, e+- = (1 +- S)/2, W = Y sigma_5(Y),
  Z5(u1, u2) = X(u1) sigma_5(X)(u2) = ((l1 l2/pi^2) e+ + (pi^2/(l1 l2)) e-) W,
  phi_A acts as sigma_2 = sigma_9 on coefficients and u -> u^2 (Definition 13.1.57; Proposition 13.1.59(iv)),
  so phi_A^2(X(u1)) = sigma_9^2(X)(u1^4), and the identity is
      X1^-1 . Z5(a1, a2) . phi_A^2(X1) = sigma_5( Z5(a2, a1^4) ),   X1 = X([a1]).
Method: (A) as an identity of 2x2 matrices of Laurent polynomials over K = Q(zeta_28)(w) in three INDEPENDENT
symbols L1 = lambda(u1), L2 = lambda(u2), L3 = lambda(u1^4) (stronger than needed: it holds for every value of L3);
(B) at concrete rational u1, u2 with L3 = pi - u1^4 exactly.  X1^-1 is the adjugate, after det X = 1 is checked.
The identity is algebraic in w, so it holds for both square roots of -231.  Control (C): with phi_A in place of
phi_A^2 (sigma_9 and u1^2) the analogous identity must FAIL in some walk; otherwise the check would be vacuous.
Exit status 0 only when every check holds and the control fails as expected."""
import sys, time
from fractions import Fraction as Fr
sys.path.insert(0, __import__("os").path.dirname(__file__))
from section_13_1_library_the_field_q_zeta_28_with_a_square_root_of_minus_231_and_laurent_matrices import *
t0 = time.time()
FAILS = []
def check(ok, label):
    print(("PASS " if ok else "FAIL ") + label); (None if ok else FAILS.append(label))
S5, S9, S25 = 5, 9, 25
check((5 * 5) % 28 == (9 * 9) % 28 == 25 and pow(5, 6, 28) == 1 and pow(9, 3, 28) == 1 and (5 * 17) % 28 == 1,
      "exponents modulo 28: 5^2 = 9^2 = 25 (sigma_5^2 = sigma_2^2), 5^6 = 1, 9^3 = 1, 5*17 = 1")
PI2, PI2_INV = PI * PI, PI_INV * PI_INV
check(PI * PI_INV == k_rat(1) and PI.sigma(5) == PI and PI.sigma(9) == PI, "pi = 1 + i is invertible and fixed by sigma_5, sigma_9")
HALF = k_rat(Fr(1, 2)); W_INV = W * k_rat(Fr(-1, 231))
def lift_data(Y, t):
    V = ONE; P = ONE; s = 1
    for j in range(6):
        V = mm(V, msig(Y, s)); s = (s * t) % 28
    S = msc(madd(msc(V, k_rat(16)), msc(ONE, k_rat(5))), W_INV)
    ep = msc(madd(ONE, S), HALF); em = msc(madd(ONE, msc(S, k_rat(-1))), HALF)
    return V, S, ep, em
def Xsym(ep, em, Y, var):              # (L/pi) e+ Y + (pi/L) e- Y as a Laurent matrix in symbol number var
    up = tuple(1 if j == var else 0 for j in range(3)); dn = tuple(-1 if j == var else 0 for j in range(3))
    return lm_add(lm_from(msc(mm(ep, Y), PI_INV), up), lm_from(msc(mm(em, Y), PI), dn))
def Zsym(ep, em, Wm, va, vb):          # ((La Lb/pi^2) e+ + (pi^2/(La Lb)) e-) W
    up = tuple(1 if j in (va, vb) else 0 for j in range(3)); dn = tuple(-x for x in up)
    return lm_add(lm_from(msc(mm(ep, Wm), PI2_INV), up), lm_from(msc(mm(em, Wm), PI2), dn))
def ev(Pm, Ls, Linv):
    def e1(p):
        r = k_rat(0)
        for k, v in p.items():
            x = v
            for j in range(3):
                for _ in range(abs(k[j])): x = x * (Ls[j] if k[j] > 0 else Linv[j])
            r = r + x
        return r
    return [[e1(Pm[r][c]) for c in range(2)] for r in range(2)]
def lam(u):                            # lambda = pi - u and its inverse, u rational
    a = 1 - Fr(u); n = a * a + 1
    return PI - k_rat(u), k_rat(a / n) - KI * k_rat(Fr(1) / n)
UVALS = [(Fr(1, 3), Fr(-2, 5)), (Fr(2), Fr(7, 3)), (Fr(-5, 4), Fr(1, 7))]
n_walks = 0; okA = okB = okP = okT = okC = True; ctrl_fail = 0
for (sig, F) in frames():
    for m in (1, 3, 5, 9, 11, 13):
        Y = mm(F, Ez(m, 2)); n_walks += 1
        V, S, ep, em = lift_data(Y, S5)
        okT &= mtr(V) == k_rat(Fr(-5, 8)) and mdet(V) == k_rat(1) and meq(mm(S, S), ONE) \
            and meq(mm(Y, msig(ep, S5)), mm(ep, Y)) and meq(mm(Y, msig(em, S5)), mm(em, Y))
        Wm = mm(Y, msig(Y, S5))
        X1 = Xsym(ep, em, Y, 0)
        okT &= lm_eq(lm_mul(X1, lm_adj(X1)), lm_from(ONE, (0, 0, 0)))        # det X = 1
        Z12 = Zsym(ep, em, Wm, 0, 1)
        okP &= lm_eq(Z12, lm_mul(X1, lm_sig(Xsym(ep, em, Y, 1), S5)))        # Z5 = X(u1) sigma_5(X)(u2)
        lhs = lm_mul(lm_mul(lm_adj(X1), Z12), lm_sig(Xsym(ep, em, Y, 2), S25))
        rhs = lm_sig(Zsym(ep, em, Wm, 1, 2), S5)
        okA &= lm_eq(lhs, rhs)
        for (u1, u2) in UVALS:                                               # (B) concrete values, L3 = pi - u1^4
            L1, L1i = lam(u1); L2, L2i = lam(u2); L3, L3i = lam(u1 ** 4)
            Ls, Li = (L1, L2, L3), (L1i, L2i, L3i)
            okB &= meq(ev(lhs, Ls, Li), ev(rhs, Ls, Li))
            okB &= meq(mm(madj(ev(X1, Ls, Li)), ev(X1, Ls, Li)), ONE)
        ctl = lm_mul(lm_mul(lm_adj(X1), Z12), lm_sig(Xsym(ep, em, Y, 2), S9))   # (C) phi_A in place of phi_A^2
        if not lm_eq(ctl, rhs): ctrl_fail += 1
        if not (okA and okB and okP and okT):
            print("FIRST FAILING WALK: frame", sig, "momentum", m); break
    else:
        continue
    break
check(n_walks == 96, "walks with the letter 5 at level 7: %d (sixteen third turns, six unit momenta mod 14)" % n_walks)
check(okT, "tr V = -5/8, det V = 1, S^2 = 1, Y sigma_5(e+-) = e+- Y, det X = 1 (identically in L), every walk")
check(okP, "Z5(u1, u2) = X(u1) sigma_5(X)(u2) equals ((l1 l2/pi^2) e+ + (pi^2/(l1 l2)) e-) W, every walk")
check(okA, "(A) X1^-1 Z5(a1,a2) sigma_2^2(X)(L3) = sigma_5(Z5)(L2, L3), identically in independent L1, L2, L3, every walk")
check(okB, "(B) the same at u = (1/3,-2/5), (2,7/3), (-5/4,1/7) with L3 = pi - u1^4 exactly, every walk")
check(ctrl_fail > 0, "(C) control: with sigma_2 (phi_A) in place of sigma_2^2 the identity fails in %d of %d walks" % (ctrl_fail, n_walks))
print("checks failed: %d; run time %.1f s" % (len(FAILS), time.time() - t0))
sys.exit(1 if FAILS else 0)
