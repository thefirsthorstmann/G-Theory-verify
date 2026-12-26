#!/usr/bin/env python3
"""The two stable lines of Proposition 9.18' split the walk's lattice at level 7, without Katz
(24 December 2026).

Question: do the two stable lines of Proposition
9.18' (Section 9 of version 8) give the splitting of the walk's
lattice directly, so that the 13.2 hypothesis (Katz 1979) can go?

Builds on section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py (the walk; prefix executed up to "Z7INV = kz(-4)") and section_13_2_proposition_13_2_10_the_walks_lattice_against_the_split_mu_ordinary_lattice_over_the_smallest_ring.py (its local models O_P / 2^M and the
embedding of Q(zeta_28) into them; the block of section_13_2_proposition_13_2_10_the_walks_lattice_against_the_split_mu_ordinary_lattice_over_the_smallest_ring.py from "M = 64" to "# consistency of the embedding" is executed
here unchanged). Proposition 9.18' is taken as written in Section 9: K' = Q(zeta_7, i, root 33), root(-231) = root(-7) root(33),
root(-7) = 1 + 2(zeta_7 + zeta_7^2 + zeta_7^4), S = (16V + 5)/root(-231), the prime p of Q(root(-231)) over 2 at which
root(-231) is the 2-adic root congruent to 5 modulo 128.

Pinned, all exact (K1 in Q(zeta_28); K2 to K4 in O_P / 2^64 at the two places P+ and P- of Q(zeta_28) over 2, each
with both choices of root 33, that is at the four places of K' over 2):
- K1. For both letters, the eight third turns and the six starting units: (16V + 5)^2 = -231, tr(16V + 5) = 0, and
  Y1 sigma_c(V) = V Y1 (the step commutes with the walk's Frobenius); E_z(m + 7) = -E_z(m), so the twelve momenta of Proposition 9.18'
  modulo 14 give the same W = Y1 sigma_c(Y1) in pairs and the 96 cases here are its 192 up to the sign of Y1.
- K2. root(-7) maps to 1 + 2 eta at each place (square -7, congruent to 1 modulo 4 at P+ and to 3 at P-); 33 has two
  2-adic roots; at P+ exactly one of them makes root(-7) root(33) equal to r (r = 5 modulo 128), at P- it is the other
  one, so the two places of K' over p lie one over each of P+ and P-, and a letter, which exchanges P+ and P- and
  fixes root(-231), sends root(33) to -root(33), as Proposition 9.18' states.
- K3. At all four places S^2 = 1, and (1 + S)/2 is integral (because 8V is integral and root(-231) is odd), idempotent
  of trace 1, and commutes with the local Frobenius: (1 + S)/2 . W' = W' . sigma((1 + S)/2), W' = pi^2 W. Its image and
  the image of (1 - S)/2 are complementary direct summands of rank one, stable under W sigma: the walk's lattice splits.
- K4. At the two places over p the image of (1 + S)/2 is the line on which W sigma acts with valuation +2 (and it equals
  section_13_2_proposition_13_2_10_the_walks_lattice_against_the_split_mu_ordinary_lattice_over_the_smallest_ring.py's Pi_+); at the two places over the other prime it is the line of valuation -2. So over p the lift X of Proposition 9.18'
  acts on the two lines by lambda and lambda^-1 times units, and over the other prime by lambda/pi^2 and pi^2/lambda.

The splitting therefore needs no theorem from the literature: S^2 = 1 and the integrality of 8V suffice. What it
does not give by itself is the identification with (Lambda_0, pi^mu): over W(F_8)[i] the split lattice is
(Lambda_0, diag(rho, rho^-1)) with rho^3 = alpha, and the units are removed only over O_E-breve (section_13_2_proposition_13_2_10_the_walks_lattice_against_the_split_mu_ordinary_lattice_over_the_smallest_ring.py J7 to J9).

A slip caught before the first run: a draft of this program divided 16V + 5 + root(-231) by 2 modulo 2^64 and so lost
one bit; three checks failed for that reason only. The roots of -231, -7 and 33 are now computed modulo 2^72 and
(5 + root)/2 is formed exactly.

READING, open (may or may not be physics in terms of our current understanding): none in this program.
"""
import contextlib
import io
import pathlib
import time
from fractions import Fraction
from math import gcd

T_START = time.time()
HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py"
TEXT = SRC.read_text(encoding="utf-8")
CUT = TEXT.index("Z7INV = kz(-4)")
NS = {"__name__": "op2_a_prefix"}
BUF = io.StringIO()
with contextlib.redirect_stdout(BUF):
    exec(compile(TEXT[:CUT], str(SRC), "exec"), NS)
SRCJ = HERE / "section_13_2_proposition_13_2_10_the_walks_lattice_against_the_split_mu_ordinary_lattice_over_the_smallest_ring.py"
TEXTJ = SRCJ.read_text(encoding="utf-8")
BLOCK = TEXTJ[TEXTJ.index("M = 64\n"):TEXTJ.index("# consistency of the embedding")]
NS["gcd"] = gcd
NS["Fraction"] = Fraction
exec(compile(BLOCK, str(SRCJ) + " [block]", "exec"), NS)

FAILS = []
NCHECK = [0]


def claim(tag, ok, detail=""):
    NCHECK[0] += 1
    print(("HOLD  " if ok else "FAIL  ") + tag + (("  [" + detail + "]") if detail else ""))
    if not ok:
        FAILS.append(tag)


print("Proposition 13.2.10: the two stable lines of Proposition 9.18' split the walk's lattice at level 7")
print("section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py prefix executed; lines containing FAIL in its output:", BUF.getvalue().count("FAIL"))
print("section_13_2_proposition_13_2_10_the_walks_lattice_against_the_split_mu_ordinary_lattice_over_the_smallest_ring.py block executed:", len(BLOCK.splitlines()), "lines")
print()

K, mm, mdet, msig, Ez = (NS[k] for k in ("K", "mm", "mdet", "msig", "Ez"))
TURNS, LETTERS, ONE, ZERO, I, PI = NS["TURNS"], NS["LETTERS"], NS["ONE"], NS["ZERO"], NS["I"], NS["PI"]
get_loc, to_loc, m2mul, m2frob, m2det, m2adj, m2scal = (NS[k] for k in ("get_loc", "to_loc", "m2mul", "m2frob",
                                                                        "m2det", "m2adj", "m2scal"))
M = NS["M"]

# K1 ------------------------------------------------------------------------------------------------
CASES = []
ok_sq = ok_tr = ok_comm = True
for b, (c, n) in LETTERS.items():
    c2, c4 = (c * c) % 28, (c ** 4) % 28
    for t in TURNS:
        for a0 in range(1, 7):
            Y1 = mm(t["F"], Ez(a0))
            W = mm(Y1, msig(Y1, c))
            V = mm(mm(W, msig(W, c2)), msig(W, c4))
            A16 = [[K.add(K.scal(16, V[i][j]), K.scal(5, ONE) if i == j else ZERO) for j in range(2)] for i in range(2)]
            sq = mm(A16, A16)
            ok_sq &= sq == [[K.scal(-231, ONE), ZERO], [ZERO, K.scal(-231, ONE)]]
            ok_tr &= K.add(A16[0][0], A16[1][1]) == ZERO
            ok_comm &= mm(Y1, msig(V, c)) == mm(V, Y1)
            CASES.append(dict(b=b, c=c, c2=c2, a0=a0, signs=t["signs"], W=W, V=V))
claim("K1 (16V + 5)^2 = -231 in all 96 cases", ok_sq)
claim("K1 tr(16V + 5) = 0, so S = (16V + 5)/root(-231) has trace 0 and square 1", ok_tr)
claim("K1 Y1 sigma_c(V) = V Y1: the step commutes with the walk's Frobenius", ok_comm)
claim("K1 E_z(m + 7) = -E_z(m) for m = 1..6", all(Ez(m + 7) == [[K.neg(x) for x in row] for row in Ez(m)]
                                                for m in range(1, 7)))
print()

# K2 ------------------------------------------------------------------------------------------------
MOD = 1 << M
MB = M + 8
MODB = 1 << MB              # roots are computed modulo 2^(M+8), so that (5 + root)/2 is exact modulo 2^M
r = 5
k_ = 8
while k_ < MB + 8:
    if (r * r + 231) % (1 << (k_ + 1)) != 0:
        r += 1 << (k_ - 1)
    k_ += 1
r %= MODB
claim("K2 r^2 = -231 modulo 2^72 with r = 5 modulo 128", (r * r + 231) % MODB == 0 and r % 128 == 5)
s33 = 1
k_ = 4
while k_ < MB + 4:
    if (s33 * s33 - 33) % (1 << (k_ + 1)) != 0:
        s33 += 1 << (k_ - 1)
    k_ += 1
s33 %= MODB
claim("K2 33 has the 2-adic roots s and -s, s = 1 modulo 4", (s33 * s33 - 33) % MODB == 0 and s33 % 4 == 1)
ROOT7 = K.add(ONE, K.scal(2, NS["ETA"]))
claim("K2 root(-7) = 1 + 2 eta squares to -7 in Q(zeta_28)", K.mul(ROOT7, ROOT7) == K.scal(-7, ONE))
places = {}
for plus in (True, False):
    L = get_loc(plus, M)
    r7 = to_loc(L, ROOT7)
    r7int = r7[0]
    assert r7 == L.const(r7int)
    r7big = (1 + 2 * get_loc(plus, MB).eta) % MODB
    assert (r7big - r7int) % MOD == 0 and (r7big * r7big + 7) % MODB == 0
    good = [sgn for sgn in (1, -1) if (r7big * sgn * s33 - r) % MODB == 0]
    places[plus] = (r7big, good)
    claim(f"K2 at {'P+' if plus else 'P-'}: root(-7) maps to {r7int % 4} modulo 4, and exactly one root of 33 makes "
          f"root(-7) root(33) = r", len(good) == 1 and r7int % 4 == (1 if plus else 3), f"sign of s: {good}")
claim("K2 the root of 33 over p at P- is the negative of the one at P+ (a letter sends root 33 to -root 33)",
      places[True][1][0] == -places[False][1][0])
print()

# K3, K4 --------------------------------------------------------------------------------------------
PI2_K = K.mul(PI, PI)
st = dict(sq=0, integral=0, idem=0, comm=0, split=0, over_p=0, over_other=0, eq_pi_plus=0)
NC = 0
for cs in CASES:
    kfrob = 2 if cs["c2"] == 9 else 4
    for plus in (True, False):
        L = get_loc(plus, M)
        Wp = [[to_loc(L, K.mul(PI2_K, x)) for x in row] for row in cs["W"]]
        V8 = [[to_loc(L, K.scal(8, x)) for x in row] for row in cs["V"]]
        r7big = places[plus][0]
        for sgn in (1, -1):
            NC += 1
            rootbig = (r7big * sgn * s33) % MODB
            root231 = rootbig % MOD
            over_p = (rootbig - r) % MODB == 0
            halfc = ((5 + rootbig) // 2) % MOD           # exact, since rootbig is odd and known modulo 2^(M+8)
            A16 = [[L.add(L.scal(2, V8[i][j]), L.const(5) if i == j else L.zero()) for j in range(2)] for i in range(2)]
            rinv = L.inv_unit(L.const(root231))
            S = m2scal(L, rinv, A16)
            Id = [[L.one(), L.zero()], [L.zero(), L.one()]]
            if m2mul(L, S, S) == Id:
                st["sq"] += 1
            num = [[L.add(A16[i][j], L.const(root231) if i == j else L.zero()) for j in range(2)] for i in range(2)]
            integral = all(v % 2 == 0 for row in num for x in row for v in x)
            if integral:
                st["integral"] += 1
            half = [[L.add(V8[i][j], L.const(halfc) if i == j else L.zero()) for j in range(2)] for i in range(2)]
            P = m2scal(L, rinv, half)                     # (1 + S)/2 = (8V + (5 + root)/2)/root
            Q = [[L.sub(Id[i][j], P[i][j]) for j in range(2)] for i in range(2)]
            if m2mul(L, P, P) == P and L.add(P[0][0], P[1][1]) == L.one():
                st["idem"] += 1
            if m2mul(L, P, Wp) == m2mul(L, Wp, m2frob(L, P, kfrob)):
                st["comm"] += 1

            def primcol(Mx):
                for j in range(2):
                    col = [Mx[0][j], Mx[1][j]]
                    if any(L.residue(x) != (0, 0, 0) for x in col):
                        return col
                return None
            e1, e2 = primcol(P), primcol(Q)
            h = [[e1[0], e2[0]], [e1[1], e2[1]]]
            dh = m2det(L, h)
            unit = L.residue(dh) != (0, 0, 0)
            D = m2mul(L, m2mul(L, m2scal(L, L.inv_unit(dh), m2adj(L, h)), Wp), m2frob(L, h, kfrob))
            offd = all(v % (1 << 30) == 0 for v in D[0][1]) and all(v % (1 << 30) == 0 for v in D[1][0])
            v1, v2 = L.val(D[0][0]), L.val(D[1][1])
            if unit and offd:
                st["split"] += 1
            if over_p and (v1, v2) == (4, 0):
                st["over_p"] += 1
            if (not over_p) and (v1, v2) == (0, 4):
                st["over_other"] += 1
            if over_p:
                eightbeta = L.const(((-5 - r) // 2) % MOD)
                PiPlus = [[L.mul(L.sub(V8[i][j], eightbeta if i == j else L.zero()), L.inv_unit(L.const(r % MOD)))
                           for j in range(2)] for i in range(2)]
                if PiPlus == P:
                    st["eq_pi_plus"] += 1
NP = NC // 2
claim("K3 S^2 = 1 at all four places, all cases", st["sq"] == NC, f"{st['sq']}/{NC}")
claim("K3 (1 + S)/2 is integral at all four places (8V integral, root(-231) odd)", st["integral"] == NC,
      f"{st['integral']}/{NC}")
claim("K3 (1 + S)/2 is an idempotent of trace 1", st["idem"] == NC, f"{st['idem']}/{NC}")
claim("K3 (1 + S)/2 . W' = W' . sigma((1 + S)/2): the two lines are stable under W sigma", st["comm"] == NC,
      f"{st['comm']}/{NC}")
claim("K3 the images of (1 + S)/2 and (1 - S)/2 are complementary rank-one summands, and W' is diagonal in that basis "
      "modulo 2^30", st["split"] == NC, f"{st['split']}/{NC}")
claim("K4 over p the image of (1 + S)/2 is the line of valuation +2 for W (W' valuations 4, 0)", st["over_p"] == NP,
      f"{st['over_p']}/{NP}")
claim("K4 over the other prime it is the line of valuation -2 (W' valuations 0, 4)", st["over_other"] == NP,
      f"{st['over_other']}/{NP}")
claim("K4 over p, (1 + S)/2 equals section_13_2_proposition_13_2_10_the_walks_lattice_against_the_split_mu_ordinary_lattice_over_the_smallest_ring.py's Pi_+ = (8V - 8 beta)/r exactly", st["eq_pi_plus"] == NP,
      f"{st['eq_pi_plus']}/{NP}")

print()
print(f"checks: {NCHECK[0]}, failing: {len(FAILS)}")
print(f"runtime {time.time() - T_START:.1f} s")
if FAILS:
    print("FAILING:", FAILS)
    raise SystemExit(1)
print("ALL HOLD")
