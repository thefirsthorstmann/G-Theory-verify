#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Every lift of the square of Proposition 9.19, and the minuscule lift at both places, as a family through the walk
(24 December 2026; Open problem 2 of version 7, Step A, part (iii), completing section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py).

Builds on: section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py, whose arithmetic in Q(zeta_28)
(class Cyc, the third turns, E_z, the letters, the polynomial helpers, the valuations at P+ and P-) is reused by
executing that program's source up to the start of its V5 loop; its own checks V1 to V4 run again on the way and must
hold. The sha256 of section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py is printed. Conventions are section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py's: i = z^7, zeta_7 = z^4, b = 3 is sigma_17, b = 5 is
sigma_5, n = 1 for b = 3 and n = 2 for b = 5, W = F E_z(a) sigma(F E_z(a)) the walk's square read at either place.

Pinned, all exact (polynomials over Q(zeta_28); coprimality by the Euclidean algorithm over the field):
- C0. The leg polynomials pi - u^(2^n) and pibar - u^(2^n) are Eisenstein at P+ (v(pi) = v(pibar) = 1), hence
  irreducible over Q(zeta_28) and over its completions; so "numerator nonzero modulo a leg" reads off the order there.
- C1. The minuscule lift X' of Proposition 9.24 at P-: the generic square X-'(u) sigma(X+')(u^(2^n)), with legs
  pi - zeta7^-1 u, pibar - zeta7^-1 u, pi - u^(2^n), pibar - u^(2^n), has four pairwise coprime legs,
  det = (-i)^2 times the product of the four legs over (the two conjugate legs)^2, exponents (0,1) at the pi-type legs
  and (-1,0) at the conjugate legs, integral numerator, and value W at u = 0. (section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py V6 did P+.) 96 squares.
- C2. The lift X of Proposition 9.18, generic square, at both places: the two legs and their two conjugates are four
  pairwise coprime polynomials. Since det R = 1 and the denominator of R is l1 l2 (section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py V5), R is integral and
  invertible at both conjugate legs: the bound is ((1,-1),(0,0)) at each leg over Z_2 for the restricted group.
- C3. The lift of the frame (lambda+ = lambda- = pi - u) and the translate lift (lambda- = pi - u^(2^n)), at both
  places, both letters, all eight third turns and six units: the legs coincide at P+ under the frame and at P-
  under the translate, and are coprime Frobenius translates (pi - u and pi - u^(2^n)) at the other place; the
  numerator is integral, det R = 1, R(0) = W; at coprime legs R is exactly one coroot at each; at coinciding legs R
  has position (k,-k) with k read off exactly (tally printed), and k <= 2 always.

READING, open (may or may not be physics in terms of our current understanding): none is drawn here.

Exit status 0 when every check holds.
"""

import contextlib
import hashlib
import io
import pathlib
import sys
import time

T_START = time.time()
HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py"
TEXT = SRC.read_text(encoding="utf-8")
CUT = TEXT.index("Z7INV = kz(-4)")
NS = {"__name__": "op2_a_prefix"}
BUF = io.StringIO()
with contextlib.redirect_stdout(BUF):
    exec(compile(TEXT[:CUT], str(SRC), "exec"), NS)

FAILS = []


def claim(tag, ok, detail=""):
    print(f"[{'HOLDS' if ok else 'FAILS'}] {tag}" + (f": {detail}" if detail else ""))
    if not ok:
        FAILS.append(tag)


print("=" * 100)
print("Proposition 13.2.3: every lift of the square, and the minuscule lift at both places, through the two-legged model (exact)")
print("=" * 100)
print("reused: section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py sha256 " + hashlib.sha256(SRC.read_bytes()).hexdigest() + " (source up to its V5 loop)")
held = BUF.getvalue().count("[HOLDS]")
claim("C0 section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py's checks V1 to V4 hold again on the way", not NS["FAILS"] and held > 0, f"{held} held, 0 failing")

K, ONE, ZERO, I, PI, PIB = NS["K"], NS["ONE"], NS["ZERO"], NS["I"], NS["PI"], NS["PIB"]
TURNS, LETTERS, Ez, mm, msig, kz, vP = (NS[x] for x in ("TURNS", "LETTERS", "Ez", "mm", "msig", "kz", "vP"))
ptrim, pmul, pc, psubs, pmod, PM, PDET, PCONST, P0, integral, nonzero_mod = (
    NS[x] for x in ("ptrim", "pmul", "pc", "psubs", "pmod", "PM", "PDET", "PCONST", "P0", "integral", "nonzero_mod"))
Qnum, Qnum_minuscule, lam_lin = NS["Qnum"], NS["Qnum_minuscule"], NS["lam_lin"]


def pdivmod(p, l):
    """Quotient and remainder of p by l over the field K."""
    p, l = ptrim(list(p)), ptrim(list(l))
    dl = len(l) - 1
    inv = K.inv(l[-1])
    q = [ZERO] * max(1, len(p) - dl)
    while p and len(p) - 1 >= dl:
        co = K.mul(p[-1], inv)
        sh = len(p) - 1 - dl
        q[sh] = K.add(q[sh], co)
        for k, x in enumerate(l):
            p[sh + k] = K.sub(p[sh + k], K.mul(co, x))
        p = ptrim(p)
    return ptrim(q), p


def pgcd(p, q):
    p, q = ptrim(list(p)), ptrim(list(q))
    while q:
        p, q = q, pmod(list(p), q)
    inv = K.inv(p[-1])
    return [K.mul(x, inv) for x in p]


def coprime(p, q):
    return len(pgcd(p, q)) == 1


def min_order(A, l):
    """Least order at the irreducible l over the entries of the polynomial matrix A (A nonzero)."""
    k = 0
    cur = [[list(x) for x in row] for row in A]
    while True:
        if any(pmod(list(x), l) for row in cur for x in row):
            return k
        cur = [[pdivmod(x, l)[0] for x in row] for row in cur]
        k += 1


def scal_mat(c, M):
    return [[K.mul(c, x) for x in row] for row in M]


Z7INV = kz(-4)
PI2, PIB2 = K.mul(PI, PI), K.mul(PIB, PIB)
MI2 = K.mul(K.neg(I), K.neg(I))

# C0: Eisenstein ------------------------------------------------------------------------------------
claim("C0 v(pi) = v(pibar) = 1 at P+ (and at P-): pi - u^(2^n) and pibar - u^(2^n) are Eisenstein, irreducible",
      vP(PI, True) == 1 and vP(PIB, True) == 1 and vP(PI, False) == 1 and vP(PIB, False) == 1)

# C1: minuscule lift at P- ---------------------------------------------------------------------------
ok1 = dict(coprime=True, det=True, exps=True, at0=True, integral=True)
n1 = 0
for b, (c, n) in LETTERS.items():
    lm, lmb = lam_lin(PI, Z7INV), lam_lin(PIB, Z7INV)
    lt, ltb = psubs(lam_lin(PI, ONE), 2 ** n), psubs(lam_lin(PIB, ONE), 2 ** n)
    legs = [lm, lmb, lt, ltb]
    cop = all(coprime(legs[i], legs[j]) for i in range(4) for j in range(i + 1, 4))
    prod4 = pmul(pmul(lm, lmb), pmul(lt, ltb))
    for t in TURNS:
        for a in range(1, 7):
            E, Es = PCONST(Ez(a)), PCONST(msig(Ez(a), c))
            W = mm(mm(t["F"], Ez(a)), msig(mm(t["F"], Ez(a)), c))
            M1 = PM(Qnum_minuscule(t, lm, lmb), E)          # X-'(u) E = M1 / lmb
            M2 = PM(Qnum_minuscule(t, lt, ltb), Es)         # sigma(X+')(u^(2^n)) E_sigma = M2 / ltb
            Num = PM(M1, M2)                                 # R' = Num / (lmb ltb)
            n1 += 1
            ok1["coprime"] &= cop
            ok1["det"] &= PDET(Num) == pmul(pc(MI2), prod4)
            ok1["exps"] &= all(nonzero_mod(Num, l) for l in legs)
            ok1["at0"] &= P0(Num) == scal_mat(PIB2, W)
            ok1["integral"] &= integral(Num)
claim("C1 minuscule generic lift at P-: four pairwise coprime legs", ok1["coprime"], f"{n1} squares")
claim("C1 det of the numerator = (-i)^2 l lbar l2 l2bar, so det R' = (-i)^2 (l/lbar)(l2/l2bar)", ok1["det"])
claim("C1 numerator nonzero modulo every leg: exponents (0,1) at pi-type legs, (-1,0) at conjugate legs", ok1["exps"])
claim("C1 numerator integral over Z[zeta_28][u], and R'(0) = W (numerator value pibar^2 W)",
      ok1["integral"] and ok1["at0"])

# C2: lift X, generic square, conjugate legs ------------------------------------------------------------
ok2 = True
cases2 = []
for b, (c, n) in LETTERS.items():
    cprime = K.sigma(Z7INV, c)
    for place in ("+", "-"):
        if place == "+":
            l1, l2 = lam_lin(PI, ONE), lam_lin(PI, cprime)
            b1, b2 = lam_lin(PIB, ONE), lam_lin(PIB, cprime)
        else:
            l1, l2 = lam_lin(PI, Z7INV), psubs(lam_lin(PI, ONE), 2 ** n)
            b1, b2 = lam_lin(PIB, Z7INV), psubs(lam_lin(PIB, ONE), 2 ** n)
        legs = [l1, l2, b1, b2]
        ok = all(coprime(legs[i], legs[j]) for i in range(4) for j in range(i + 1, 4))
        ok2 &= ok
        cases2.append((b, place, ok))
claim("C2 generic lift of X, both places, both letters: the legs and their conjugates are four pairwise coprime "
      "polynomials, so R (det 1, denominator l1 l2) is integral and invertible at the conjugate legs", ok2,
      f"{len(cases2)} (letter, place) pairs")

# C3: the frame lift and the translate lift ------------------------------------------------------------
ok3 = dict(integral=True, det=True, at0=True, coprime_one_coroot=True, chain=True, k_le_2=True, pattern=True)
tally_k = {}
n3 = 0
for lift in ("frame", "translate"):
    for b, (c, n) in LETTERS.items():
        lp = lam_lin(PI, ONE)
        lmn = lam_lin(PI, ONE) if lift == "frame" else psubs(lam_lin(PI, ONE), 2 ** n)
        for place in ("+", "-"):
            if place == "+":
                l1, l2 = lp, NS["psig"](lmn, c)
            else:
                l1, l2 = lmn, psubs(NS["psig"](lp, c), 2 ** n)
            same = (ptrim(l1) == ptrim(l2))
            expected_same = (lift == "frame" and place == "+") or (lift == "translate" and place == "-")
            ok3["pattern"] &= (same == expected_same)
            if not same:
                ok3["coprime_one_coroot"] &= coprime(l1, l2)
            for t in TURNS:
                for a in range(1, 7):
                    E, Es = PCONST(Ez(a)), PCONST(msig(Ez(a), c))
                    W = mm(mm(t["F"], Ez(a)), msig(mm(t["F"], Ez(a)), c))
                    N1 = PM(Qnum(t, l1), E)
                    N2 = PM(Qnum(t, l2), Es)
                    Num = PM(N1, N2)                           # R = Num / (l1 l2)
                    n3 += 1
                    ok3["integral"] &= integral(Num)
                    ok3["det"] &= PDET(Num) == pmul(pmul(l1, l1), pmul(l2, l2))
                    ok3["at0"] &= P0(Num) == scal_mat(PI2, W)
                    ok3["chain"] &= (nonzero_mod(N1, l1) and nonzero_mod(N2, l2)
                                     and PDET(N1) == pmul(l1, l1) and PDET(N2) == pmul(l2, l2))
                    if same:
                        k = 2 - min_order(Num, l1)             # R = Num / l^2, det R = 1: position (k, -k)
                        ok3["k_le_2"] &= 0 <= k <= 2
                        key = (lift, b, place, k)
                    else:
                        ok3["coprime_one_coroot"] &= nonzero_mod(Num, l1) and nonzero_mod(Num, l2)
                        key = (lift, b, place, "one coroot at each of two coprime legs")
                    tally_k[key] = tally_k.get(key, 0) + 1
claim("C3 frame and translate lifts: legs coincide exactly at P+ (frame) and at P- (translate), elsewhere they are "
      "pi - u and pi - u^(2^n)", ok3["pattern"], f"{n3} squares")
claim("C3 numerators integral, det R = 1, R(0) = W", ok3["integral"] and ok3["det"] and ok3["at0"])
claim("C3 at the Frobenius-translate places the two legs are coprime and R is exactly one coroot at each",
      ok3["coprime_one_coroot"])
claim("C3 each step of the chain (L0, X1 L0, R L0) is one coroot at its own leg", ok3["chain"])
claim("C3 at coinciding legs R has position (k,-k) with 0 <= k <= 2", ok3["k_le_2"])
print("C3 tally (lift, letter, place, k or kind): count")
for key in sorted(tally_k, key=str):
    print(f"    {key}: {tally_k[key]}")

print("-" * 100)
print(f"claims failing: {len(FAILS)}" + (f" -> {FAILS}" if FAILS else ""))
print(f"runtime {time.time() - T_START:.1f} s")
sys.exit(1 if FAILS else 0)
