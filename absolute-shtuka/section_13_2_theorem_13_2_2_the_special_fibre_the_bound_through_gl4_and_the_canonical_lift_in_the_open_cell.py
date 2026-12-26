#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""The special fibre of the two-legged model at the special point, the bound through GL_4, and the canonical lift
in the open cell of twice the coroot (24 December 2026; version 7, Open problem 2).

The clause of the lift is the canonical lift (clause 5 of Definition 13.1.1).
Builds on: section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py (its source is executed up to its V5 loop, so its checks V1 to V4 run again on the way and its
valuation routine at the two places over 2 is reused); Proposition 9.18', whose formula for the
canonical lift is Y_can = (lambda/pi) Y sigma(Pi+) + (pi/lambda) Y sigma(Pi-), Pi+- the projections onto the slope
lines of V = (Y sigma)^6; Scholze-Weinstein, Berkeley lectures, Lecture 20, Proposition 20.5.4 (read at source), for the bound through GL_4.

Pinned, all exact (fractions in Q(zeta_28) and in L = Q(zeta_28)(r), r^2 = -231; sympy's Smith form over Z):
- D1. The lattices of determinant one between pi^2 L0 and pi^-2 L0 over W(F_q)[i], enumerated by their Hermite
  forms [[pi^a, beta], [0, pi^-a]] with beta written in Teichmueller digits, number 1 + q + q^2 + q^3 + q^4:
  31, 341 and 4681 for q = 2, 4, 8; by position (0,0), (1,-1), (2,-2) they number 1, (q+1)q, (q+1)q^3, so the
  cells have dimensions 0, 2, 4. At q = 8 the cells number 1, 72 and 4608.
- D2. Over W, with O = W[i] = W + W i, the O-lattice pi^-k O + pi^k O has W-position (1,0,0,-1), (1,1,-1,-1),
  (2,1,-1,-2), (2,2,-2,-2) for k = 1, 2, 3, 4 (Smith forms of the matrix of pi^k = (1+i)^k over Z). Exactly the
  k <= 2 lie below 2nu = (2,0,0,-2) in the dominance order, and exactly k <= 1 below nu = (1,0,0,-1). Where two
  legs have one underlying Z_2-untilt, conjugate to each other, the positions (k1,-k1) and (k2,-k2) on the two
  factors give the GL_4-position of (k1, k2, -k2, -k1) sorted, below (2,0,0,-2) exactly when k1 + k2 <= 2.
- D3. For both letters, all eight third turns and all six starting units (96 crossings Y = F E_z(a)): tr V = -5/8,
  det V = 1 and 8V is integral at both places; with r = sqrt(-231) adjoined, Pi+ = (V - beta)/(alpha - beta),
  alpha = (-5 + r)/16, beta = (-5 - r)/16, is an idempotent of trace one with V Pi+ = alpha Pi+, and the extension
  of the letter that fixes r satisfies Pi+ Y = Y sigma(Pi+) exactly. With A+- = Pi+- Y:
      A+ sigma(A+) = Pi+ W,  A+ sigma(A-) = 0,  A- sigma(A+) = 0,  A- sigma(A-) = Pi- W,
  exactly in M_2(L). At both places over 2, with r read as the 2-adic root congruent to 5 modulo 128 (r^2 = -231
  modulo 2^64 for the integer used), alpha has valuation 6 and beta -6, Pi+- are integral, the least valuations of
  the entries of A+, A-, Pi+ W, Pi- W are 1, -1, 2, -2, and the approximation of r changes none of them.
- D4. The legs of the canonical square in the letter coordinate, lambda in {pi - u, pi - i u} and its image under
  u -> u^D (D = 4 for b = 3, D = 2 for b = 5), have no common zero: the second leg takes at the zero of the first a
  value of valuation 1 at both places. In the paper's coordinate the legs pi - u and pi - u^(2^n) (n = 1, 2) at the
  place where the letter moves u are coprime in the same way, and they coincide at the other place.

From D3 and D4 follows, by hand: N_can = Y_can sigma~(Y_can) = (l1 l2/pi^2) Pi+ W + (pi^2/(l1 l2)) Pi- W
for every action sigma~ of the letter on u, with l1 = lambda and l2 = sigma~(lambda); so N_can is integral after
inverting l1 l2, has determinant one, is one coroot at each of two coprime legs (or twice the coroot at one leg
where they coincide), and N_can(0) = W.

READING, open (may or may not be physics in terms of our current understanding): none is drawn here. §10: 72 =
(q+1)q at q = 8 arises as the size of the cell of one coroot and is not read; -231 = -3 x 7 x 11 and the slope 6
arise from the trace -5/8 and are not read.

Exit status 0 when every check holds.
"""

import contextlib
import hashlib
import io
import itertools
import pathlib
import sys
import time
from fractions import Fraction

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
print("Theorem 13.2.2: the special fibre, the bound through GL_4, and the canonical lift in the open cell (exact)")
print("=" * 100)
print("reused: section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py sha256 " + hashlib.sha256(SRC.read_bytes()).hexdigest() + " (source up to its V5 loop)")
held = BUF.getvalue().count("[HOLDS]")
claim("D0 section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py's checks V1 to V4 hold again on the way", not NS["FAILS"] and held > 0, f"{held} held, 0 failing")

K, ONE, ZERO, I, PI = NS["K"], NS["ONE"], NS["ZERO"], NS["I"], NS["PI"]
TURNS, LETTERS, Ez, mm, mdet, msig, v2int = (NS[x] for x in ("TURNS", "LETTERS", "Ez", "mm", "mdet", "msig", "v2int"))
_in_power = NS["_in_power"]

# ---------------------------------------------------------------------------------------------
# D1. Hermite forms of the lattices between pi^2 L0 and pi^-2 L0 of determinant one over W(F_q)[i].
# beta in pi^-2 O / pi^a O has the digits d_j (j = -2, ..., a-1) in F_q; only zero / non-zero matters for v(beta).
# The position is (k, -k) with k = max(|a|, -v(beta)).
# ---------------------------------------------------------------------------------------------
d1_ok = True
d1_rows = []
for q in (2, 4, 8):
    cells = {0: 0, 1: 0, 2: 0}
    total = 0
    for a in range(-2, 3):
        ndig = a + 2                      # digits at j = -2, ..., a - 1
        for digits in itertools.product(range(q), repeat=ndig):
            total += 1
            nz = [j for j, d in zip(range(-2, a), digits) if d != 0]
            vb = min(nz) if nz else None
            k = abs(a) if vb is None else max(abs(a), -vb)
            cells[k] += 1
    expect_total = 1 + q + q ** 2 + q ** 3 + q ** 4
    expect_cells = {0: 1, 1: (q + 1) * q, 2: (q + 1) * q ** 3}
    d1_ok &= total == expect_total == (q ** 5 - 1) // (q - 1) and cells == expect_cells
    d1_rows.append(f"q={q}: {total} lattices, cells {cells[0]}, {cells[1]}, {cells[2]}")
claim("D1 the special fibre Gr^W_{<=(2,-2)} over F_q has 1 + q + q^2 + q^3 + q^4 points, cells 1, (q+1)q, (q+1)q^3 "
      "(dimensions 0, 2, 4)", d1_ok, "; ".join(d1_rows))

# ---------------------------------------------------------------------------------------------
# D2. W-positions of O-lattices, O = W[i] with W-basis (1, i); pi = 1 + i acts by P = [[1, -1], [1, 1]].
# ---------------------------------------------------------------------------------------------
from sympy import Matrix, ZZ                                      # noqa: E402
from sympy.matrices.normalforms import smith_normal_form          # noqa: E402

P = Matrix([[1, -1], [1, 1]])


def snf_exponents(M):
    S = smith_normal_form(M, domain=ZZ)
    out = []
    for j in range(min(S.shape)):
        d = abs(int(S[j, j]))
        assert d != 0
        e = 0
        while d % 2 == 0:
            d //= 2
            e += 1
        assert d == 1, "elementary divisors must be powers of 2"
        out.append(e)
    return sorted(out)


def dominated(lam, mu):
    lam, mu = sorted(lam, reverse=True), sorted(mu, reverse=True)
    if sum(lam) != sum(mu):
        return False
    s1 = s2 = 0
    for x, y in zip(lam, mu):
        s1 += x
        s2 += y
        if s1 > s2:
            return False
    return True


NU, TWONU = (1, 0, 0, -1), (2, 0, 0, -2)
d2_pos = {}
for k in range(0, 5):
    ek = snf_exponents(P ** k) if k > 0 else [0, 0]
    pos = tuple(sorted([x for x in ek] + [-x for x in ek], reverse=True))   # pi^-k gives +e, pi^k gives -e
    d2_pos[k] = pos
d2_expect = {0: (0, 0, 0, 0), 1: (1, 0, 0, -1), 2: (1, 1, -1, -1), 3: (2, 1, -1, -2), 4: (2, 2, -2, -2)}
claim("D2 the O-lattice pi^-k O + pi^k O has W-position (0,0,0,0), (1,0,0,-1), (1,1,-1,-1), (2,1,-1,-2), (2,2,-2,-2) "
      "for k = 0, ..., 4", d2_pos == d2_expect, str(d2_pos))
below2 = [k for k in d2_pos if dominated(d2_pos[k], TWONU)]
below1 = [k for k in d2_pos if dominated(d2_pos[k], NU)]
claim("D2 exactly k <= 2 lie below 2nu = (2,0,0,-2) and exactly k <= 1 below nu = (1,0,0,-1)",
      below2 == [0, 1, 2] and below1 == [0, 1], f"below 2nu: {below2}; below nu: {below1}")
conj_ok = True
for k1 in range(0, 4):
    for k2 in range(0, 4):
        pos = tuple(sorted([k1, -k1, k2, -k2], reverse=True))
        conj_ok &= dominated(pos, TWONU) == (k1 + k2 <= 2)
claim("D2 conjugate legs over one Z_2-untilt: (k1, k2, -k2, -k1) lies below (2,0,0,-2) exactly when k1 + k2 <= 2",
      conj_ok)

# ---------------------------------------------------------------------------------------------
# D3. The canonical lift, exactly in L = K(r), r^2 = -231. An element of L is a pair (a, b) = a + b r.
# ---------------------------------------------------------------------------------------------
LZ, LO = (ZERO, ZERO), (ONE, ZERO)
R_ = (ZERO, ONE)


def Ladd(x, y):
    return (K.add(x[0], y[0]), K.add(x[1], y[1]))


def Lsub(x, y):
    return (K.sub(x[0], y[0]), K.sub(x[1], y[1]))


def Lmul(x, y):
    return (K.add(K.mul(x[0], y[0]), K.scal(-231, K.mul(x[1], y[1]))), K.add(K.mul(x[0], y[1]), K.mul(x[1], y[0])))


def Lsig(x, c):
    return (K.sigma(x[0], c), K.sigma(x[1], c))      # the extension of sigma_c that fixes r


def Lq(qa, qb=0):
    return (K.scal(Fraction(qa), ONE), K.scal(Fraction(qb), ONE))


def Lzero(x):
    return K.iszero(x[0]) and K.iszero(x[1])


def LM(A, B):
    return [[Ladd(Lmul(A[r][0], B[0][c]), Lmul(A[r][1], B[1][c])) for c in range(2)] for r in range(2)]


def LMsig(A, c):
    return [[Lsig(x, c) for x in row] for row in A]


def LMsub(A, B):
    return [[Lsub(A[r][c], B[r][c]) for c in range(2)] for r in range(2)]


def LMscal(s, A):
    return [[Lmul(s, x) for x in row] for row in A]


def LMzero(A):
    return all(Lzero(x) for row in A for x in row)


def toL(A):
    return [[(x, ZERO) for x in row] for row in A]


LID = [[LO, LZ], [LZ, LO]]

# the integer approximation of the 2-adic root of -231 congruent to 5 modulo 128
NBITS = 64
r0 = 5
for n in range(8, NBITS):
    if (r0 * r0 + 231) % (2 ** (n + 1)) != 0:
        r0 += 2 ** (n - 1)
    assert (r0 * r0 + 231) % (2 ** (n + 1)) == 0
r0 %= 2 ** (NBITS - 1)
if r0 % 128 != 5:
    r0 = (-r0) % 2 ** (NBITS - 1)
assert (r0 * r0 + 231) % (2 ** NBITS) == 0 and r0 % 128 == 5
# v_2(r0 - r2) >= NBITS - 1 for the true root r2 = 5 mod 128, since v_2(r0 + r2) = 1; so v_pi(r0 - r2) >= 2(NBITS-1)
ERR = 2 * (NBITS - 1)
claim("D3 an integer r0 = 5 mod 128 with r0^2 = -231 modulo 2^64 (so it agrees with the 2-adic root to 2^63)",
      True, f"r0 mod 2^12 = {r0 % 4096}, v_2(r0 - 5) = {v2int(r0 - 5)}")


def vlight(alpha, plus):
    """Exact valuation at P+ or P- (v(pi) = 1) of a nonzero element of K, by divisibility tests only."""
    if K.iszero(alpha):
        return None
    D = K.den(alpha)
    t = v2int(D)
    beta = K.scal(D, alpha)
    r = 0
    while _in_power(beta, r + 1, plus):
        r += 1
        assert r < 1000
    return r - 2 * t


def vL(x, plus):
    """Valuation at the place of an element a + b r of L, with r read as the 2-adic root = 5 mod 128.
    Returns (value, exact): exact when v(a + b r0) < v(b) + ERR, so the error b (r2 - r0) cannot change it."""
    val = K.add(x[0], K.scal(r0, x[1]))
    v = vlight(val, plus)
    if K.iszero(x[1]):
        return v, True
    vb = vlight(x[1], plus)
    return v, (v is not None and v < vb + ERR)


def vLmin(A, plus):
    vals, exact = [], True
    for row in A:
        for x in row:
            if not Lzero(x):
                v, ex = vL(x, plus)
                exact &= ex
                if v is not None:
                    vals.append(v)
    return min(vals), exact


ALPHA = (K.scal(Fraction(-5, 16), ONE), K.scal(Fraction(1, 16), ONE))
BETA = (K.scal(Fraction(-5, 16), ONE), K.scal(Fraction(-1, 16), ONE))
INV_AMB = (ZERO, K.scal(Fraction(-8, 231), ONE))      # 1/(alpha - beta) = 8/r = -8 r/231
claim("D3 alpha + beta = -5/8, alpha beta = 1, (alpha - beta) * (-8r/231) = 1 in L",
      Ladd(ALPHA, BETA) == Lq(Fraction(-5, 8)) and Lmul(ALPHA, BETA) == LO
      and Lmul(Lsub(ALPHA, BETA), INV_AMB) == LO)
va = [vL(ALPHA, p) for p in (True, False)]
vb_ = [vL(BETA, p) for p in (True, False)]
claim("D3 with r read as the root = 5 mod 128, v(alpha) = 6 and v(beta) = -6 at both places (alpha is the slope "
      "of the positive line)", all(x == (6, True) for x in va) and all(x == (-6, True) for x in vb_),
      f"alpha {va}, beta {vb_}")

stats = dict(cases=0, trdet=0, eightV=0, idem=0, eig=0, stab=0, four=0, vals=0, exact=0, w0=0)
val_table = {}
for b, (c, n) in LETTERS.items():
    c2, c4 = (c * c) % 28, (c ** 4) % 28
    for t in TURNS:
        for a in range(1, 7):
            stats["cases"] += 1
            Y = mm(t["F"], Ez(a))
            W = mm(Y, msig(Y, c))
            V = mm(mm(W, msig(W, c2)), msig(W, c4))
            trV = K.add(V[0][0], V[1][1])
            if trV == K.scal(Fraction(-5, 8), ONE) and mdet(V) == ONE:
                stats["trdet"] += 1
            eightV = [[K.scal(8, x) for x in row] for row in V]
            if all(K.iszero(x) or vlight(x, p) >= 0 for row in eightV for x in row for p in (True, False)):
                stats["eightV"] += 1
            YL, WL, VL = toL(Y), toL(W), toL(V)
            PP = LMscal(INV_AMB, LMsub(VL, [[BETA, LZ], [LZ, BETA]]))          # Pi+
            PM_ = LMsub(LID, PP)                                                 # Pi-
            tr1 = Ladd(PP[0][0], PP[1][1]) == LO
            if LMzero(LMsub(LM(PP, PP), PP)) and LMzero(LM(PP, PM_)) and tr1:
                stats["idem"] += 1
            if LMzero(LMsub(LM(VL, PP), LMscal(ALPHA, PP))):
                stats["eig"] += 1
            if LMzero(LMsub(LM(PP, YL), LM(YL, LMsig(PP, c)))):
                stats["stab"] += 1
            Ap, Am = LM(PP, YL), LM(PM_, YL)
            PW, MW = LM(PP, WL), LM(PM_, WL)
            ok4 = (LMzero(LMsub(LM(Ap, LMsig(Ap, c)), PW)) and LMzero(LM(Ap, LMsig(Am, c)))
                   and LMzero(LM(Am, LMsig(Ap, c))) and LMzero(LMsub(LM(Am, LMsig(Am, c)), MW)))
            if ok4:
                stats["four"] += 1
            if LMzero(LMsub([[Ladd(PW[r][s], MW[r][s]) for s in range(2)] for r in range(2)], WL)):
                stats["w0"] += 1
            allv, allex = True, True
            for plus in (True, False):
                got = []
                for Mx in (PP, PM_, Ap, Am, PW, MW):
                    v, ex = vLmin(Mx, plus)
                    got.append(v)
                    allex &= ex
                got = tuple(got)
                val_table[got] = val_table.get(got, 0) + 1
                allv &= got == (0, 0, 1, -1, 2, -2)
            stats["vals"] += allv
            stats["exact"] += allex

N = stats["cases"]
claim("D3 tr V = -5/8 and det V = 1 for all 96 crossings", stats["trdet"] == N, f"{stats['trdet']} of {N}")
claim("D3 8V is integral at both places for all 96", stats["eightV"] == N, f"{stats['eightV']} of {N}")
claim("D3 Pi+ is an idempotent of trace one, Pi+ Pi- = 0, and V Pi+ = alpha Pi+, exactly in M_2(L)",
      stats["idem"] == N and stats["eig"] == N, f"{stats['idem']}, {stats['eig']} of {N}")
claim("D3 Pi+ Y = Y sigma(Pi+) exactly, for the extension of the letter that fixes r", stats["stab"] == N,
      f"{stats['stab']} of {N}")
claim("D3 A+ sigma(A+) = Pi+ W, A+ sigma(A-) = 0, A- sigma(A+) = 0, A- sigma(A-) = Pi- W, exactly",
      stats["four"] == N, f"{stats['four']} of {N}")
claim("D3 Pi+ W + Pi- W = W (the value of the canonical square at u = 0)", stats["w0"] == N, f"{stats['w0']} of {N}")
claim("D3 at both places the least valuations of Pi+, Pi-, A+, A-, Pi+ W, Pi- W are 0, 0, 1, -1, 2, -2",
      stats["vals"] == N, f"table {val_table}")
claim("D3 none of these valuations can change under the approximation of r (each is below v(b) + 126)",
      stats["exact"] == N, f"{stats['exact']} of {N}")

# ---------------------------------------------------------------------------------------------
# D4. The legs of the canonical square.
# ---------------------------------------------------------------------------------------------


def kpow(x, e):
    out = ONE
    for _ in range(e):
        out = K.mul(out, x)
    return out


d4_ok = True
d4_rows = []
for b, D in ((3, 4), (5, 2)):
    for cname, cc in (("pi - u", ONE), ("pi - i u", I)):
        root = K.mul(PI, K.inv(cc))                       # the zero of pi - cc u
        second = K.sub(PI, K.mul(cc, kpow(root, D)))      # pi - cc u^D at that zero (the letter fixes i)
        vs = [vlight(second, p) for p in (True, False)]
        d4_ok &= vs == [1, 1]
        d4_rows.append(f"b={b}, {cname}: v = {vs}")
for b, (c, n) in LETTERS.items():
    second = K.sub(PI, kpow(PI, 2 ** n))                  # pi - u^(2^n) at u = pi
    vs = [vlight(second, p) for p in (True, False)]
    d4_ok &= vs == [1, 1]
    d4_rows.append(f"paper's coordinate b={b}, n={n}: v = {vs}")
claim("D4 at the zero of the first leg the second leg has valuation 1, so the two legs have no common zero "
      "(letter coordinate, both leg ideals; paper's coordinate where the letter moves u)", d4_ok, "; ".join(d4_rows))

print("-" * 100)
print(f"time {time.time() - T_START:.1f} s; checks failing: {len(FAILS)}")
if FAILS:
    for f in FAILS:
        print("  FAILED:", f)
    sys.exit(1)
print("ALL CHECKS HOLD")
