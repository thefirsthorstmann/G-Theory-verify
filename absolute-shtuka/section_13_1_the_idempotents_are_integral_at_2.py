"""The idempotents e+- are integral at 2, the spectral identities are exact, and the change-of-generator identity
g_v Z(xi) = Z(v xi) phi_A(g_v) holds exactly when alpha = v phi(alpha) (26 December 2026).

The question: Drinfeld's lemma on B beyond (Div^1)^2, and whether the cover of Proposition 13.1.10 gives v-covers.
The family over B is defined directly; its proof uses three exact facts that the program of the leg space over the
integers does not test directly, and this program tests them.

Builds on: the program of the leg space over the integers,
section_13_1_the_leg_space_over_the_integers_the_prime_diagonal_and_the_relative_curve_through_z_zeta_28.py, whose
definitions, lines 1-285, are executed from its source text, unchanged: the ring Z[zeta_28] as Fractions in the power
basis, Q(zeta_28, omega) with omega^2 = -231, the sixteen third turns, the six momenta, the 2-adic root t of -231 with
t = 5 modulo 128. The program reads that file from this folder.

Pinned, all exact (Fractions in Q(zeta_28, omega); the 2-adic root enters only through the function mint_at of that
program):
- For each of the 96 walks with the letter 3, e+ = (1 + S)/2 and e- = (1 - S)/2, S = (16V + 5)/omega, are integral
  at every place over 2 under omega -> t. So g_v = alpha e+ + alpha^-1 e- has entries in W(R+) (x) O_2.
- e+ = (e+ Q / pi^2)(pi^2 Q^-1) and pi^2 Q^-1 = i (2 Q^-1): the integrality of e+ follows from parts A
  and B of that program.
- (16V + 5)^2 = -231 (the identity matrix times -231), Q sigma_9(V) = V Q and Y sigma_17(V) = V Y, with V = Y
  sigma_17(Y) ... sigma_17^5(Y) = Q sigma_9(Q) sigma_9^2(Q).
- With central scalars c, v, alpha, phi(alpha), the identity (alpha e+ + alpha^-1 e-)(c e+ + c^-1 e-) Q =
  (v c e+ + (v c)^-1 e-) Q (phi(alpha) sigma_9(e+) + phi(alpha)^-1 sigma_9(e-)) holds when alpha = v phi(alpha) and
  fails when alpha = v phi(alpha) + 1 (sample rationals; the identity is linear in the central scalars' monomials).

READING, open (may or may not be physics in terms of our current understanding): none is made here.
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(
    HERE,
    "section_13_1_the_leg_space_over_the_integers_the_prime_diagonal_and_the_relative_curve_through_z_zeta_28.py")

with open(SRC) as fh:
    src_lines = fh.read().split("\n")
assert src_lines[285].startswith("# ----") and "A, B, C over the 96 walks" in src_lines[285], src_lines[285]
prefix = "\n".join(src_lines[:285])

NS = {"__name__": "leg_space_definitions"}
_silenced = []
NS["print"] = lambda *a, **k: _silenced.append(" ".join(str(x) for x in a))
exec(compile(prefix, SRC + " (lines 1-285)", "exec"), NS)
NS["print"] = print

FAILS = []


def check(cond, label):
    print(("PASS  " if cond else "FAIL  ") + label)
    if not cond:
        FAILS.append(label)


print("definitions of the program of the leg space over the integers (lines 1-285) executed; its part-0 checks gave", len(NS["FAILS"]), "failures")
check(len(NS["FAILS"]) == 0, "part 0 of the program of the leg space (the ring Z[zeta_28], pi = 1 + i, the automorphisms, the root t) passes")
t = NS["t"]
check(t % 128 == 5, "the 2-adic root t of -231 is 5 modulo 128 (Proposition 9.18')")

mm, maut, msc, madd, madj, meq = NS["mm"], NS["maut"], NS["msc"], NS["madd"], NS["madj"], NS["meq"]
qmul, qadd, qsub, P_, el, scal, mul = NS["qmul"], NS["qadd"], NS["qsub"], NS["P_"], NS["el"], NS["scal"], NS["mul"]
mint_at, IDM, ZERO = NS["mint_at"], NS["IDM"], NS["ZERO"]
PI2, PI2inv, I_, OMEGA_INV, half = NS["PI2"], NS["PI2inv"], NS["I_"], NS["OMEGA_INV"], NS["half"]
Fr = NS["Fr"]


def scalar_matrix(q):
    return [[P_(el({0: q})), P_(ZERO)], [P_(ZERO), P_(el({0: q}))]]


def lin(a, A, b, B):
    """a A + b B for rational a, b and 2x2 matrices A, B over Q(zeta_28, omega)."""
    return madd(msc(el({0: a}), A), msc(el({0: b}), B))


n = 0
ok_int = ok_fact = ok_sq = ok_comm = ok_id = ok_neg = True
M231 = scalar_matrix(Fr(-231))
for signs in NS["TURNS"]:
    F = NS["third_turn"](signs)
    for m in NS["MOMENTA"]:
        n += 1
        Y = mm(F, NS["Ez"](m))
        Q = mm(Y, maut(Y, 17))
        V, cur = IDM, Y
        for _ in range(6):
            V = mm(V, cur)
            cur = maut(cur, 17)
        S = [[qmul(OMEGA_INV, qadd((scal(16, V[r][c][0]), scal(16, V[r][c][1])),
                                   P_(el({0: 5})) if r == c else P_(ZERO))) for c in range(2)] for r in range(2)]
        Ep = [[qadd((mul(half, S[r][c][0]), mul(half, S[r][c][1])), P_(half) if r == c else P_(ZERO))
               for c in range(2)] for r in range(2)]
        Em = [[qsub(P_(half) if r == c else P_(ZERO), (mul(half, S[r][c][0]), mul(half, S[r][c][1])))
               for c in range(2)] for r in range(2)]
        # 1. integrality of e+- at 2
        if not (mint_at(Ep, t) and mint_at(Em, t)):
            ok_int = False
        # 2. e+ = (e+ Q/pi^2)(pi^2 Q^-1) and pi^2 Q^-1 = i (2 Q^-1), det Q = 1
        Qi = madj(Q)
        if not (meq(mm(msc(PI2inv, mm(Ep, Q)), msc(PI2, Qi)), Ep)
                and meq(msc(PI2, Qi), msc(I_, msc(el({0: 2}), Qi)))):
            ok_fact = False
        # 3. (16V + 5)^2 = -231
        W = madd(msc(el({0: 16}), V), scalar_matrix(Fr(5)))
        if not meq(mm(W, W), M231):
            ok_sq = False
        # 4. Q sigma_9(V) = V Q, Y sigma_17(V) = V Y, V = Q sigma_9(Q) sigma_9^2(Q)
        if not (meq(mm(Q, maut(V, 9)), mm(V, Q)) and meq(mm(Y, maut(V, 17)), mm(V, Y))
                and meq(V, mm(mm(Q, maut(Q, 9)), maut(Q, 81 % 28)))):
            ok_comm = False
        # 5. the change-of-generator identity with sample central scalars
        for (c, v, phia) in ((Fr(7), Fr(5), Fr(3)), (Fr(-2, 9), Fr(11, 4), Fr(13))):
            for alpha, want in ((v * phia, True), (v * phia + 1, False)):
                lhs = mm(lin(alpha, Ep, 1 / alpha, Em), mm(lin(c, Ep, 1 / c, Em), Q))
                rhs = mm(mm(lin(v * c, Ep, 1 / (v * c), Em), Q), lin(phia, maut(Ep, 9), 1 / phia, maut(Em, 9)))
                if meq(lhs, rhs) != want:
                    if want:
                        ok_id = False
                    else:
                        ok_neg = False

check(n == 96, "96 walks: 16 third turns times the momenta 1, 3, 5, 9, 11, 13")
check(ok_int, "e+ and e- are integral at every place over 2 (omega -> t) for all 96 walks: g_v has entries in A^(2)")
check(ok_fact, "e+ = (e+ Q/pi^2)(pi^2 Q^-1) and pi^2 Q^-1 = i (2 Q^-1) for all 96 walks")
check(ok_sq, "(16V + 5)^2 = -231 exactly for all 96 walks, so S^2 = 1 and e+- are the spectral projectors of V")
check(ok_comm, "Q sigma_9(V) = V Q, Y sigma_17(V) = V Y and V = Q sigma_9(Q) sigma_9^2(Q) exactly for all 96 walks")
check(ok_id, "g_v Z(xi) = Z(v xi) phi_A(g_v) holds with alpha = v phi(alpha), for all 96 walks and both samples")
check(ok_neg, "it fails with alpha = v phi(alpha) + 1, for all 96 walks and both samples (the condition is needed)")

print("FAILS:", len(FAILS))
sys.exit(1 if FAILS else 0)
