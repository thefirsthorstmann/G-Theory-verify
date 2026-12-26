#!/usr/bin/env python3
"""The walk's cell in the local model, the jet tangent spaces, and the comparison at finite order
(24 December 2026).

The program locates the walk's point in the local model for the bound ((2, -2), (0, 0)), computes the tangent spaces
of the shtuka's deformations and of the local model with the jets of order 4 that the local model diagram needs, and
says where a finite-order argument exists (Propositions 13.2.4, 13.2.8 and 13.2.9).

Builds on section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py (the walk W = Y1 sigma(Y1) at level 7; its prefix is executed up to "Z7INV = kz(-4)", as
section_13_2_theorem_13_2_2_the_special_fibre_the_bound_through_gl4_and_the_canonical_lift_in_the_open_cell.py does), Theorem 13.2.2 and Proposition 13.2.5 (jets of order 4 at level 7).

Pinned, all exact:
- H1, mixed characteristic, the walk itself: for b = 3, 5, the eight third turns and the six starting units (96
  cases), at both places over 2, W and W^-1 have elementary divisors pi^2 and pi^-2, so W L0 and W^-1 L0 lie in the
  open cell Gr_(2,-2) of Gr_<=(2,-2), not in Gr_(1,-1) or Gr_(0,0); the Hermite form [[pi^a, beta], [0, pi^-a]] of
  each lattice confirms it (min(a, -a, v(beta)) = -2) and its shape (a, v(beta)) is tallied.
- H2, the strata over F_q, q = 2 and 8, by enumerating Hermite forms: Gr_<=(2,-2)(F_q) has 1 + (q+1)q + (q+1)q^3
  = 1 + q + ... + q^4 points (4681 for q = 8); the open cell splits by a = 2, 1, 0, -1, -2 into q^4, (q-1)q^2,
  (q-1)q, q-1 and 1 points.
- H3, equal characteristic (F_2((t)) in place of the completed field, the leg fixed at t = 0), first order, for
  t^mu and for every Hermite shape found in H1: Lie L+G meets Ad(b^-1) Lie L+G in codimension 4, so the first-order
  deformations of the shtuka form a space of dimension 4; the tangent space at b L0 of the open cell has dimension 4;
  jets of order 4 suffice and order 3 does not; the trivialized jet space has tangent dimension 20, the differential
  of its map to the local model is surjective with kernel of dimension 16, and the torsor fibre has dimension 16.
- H4, the Dwork product over F_2[eps]/(eps^n): at n = 2 Frobenius kills eps and the product is u itself; for every
  n it is a finite product and it converts sigma-conjugation into left multiplication; for b = t^mu and
  u = 1 + eps E21 the matrix Psi(u) b stays inside t^-2 L0 for n <= 4 and acquires a pole of order 6 at n = 5, so it
  leaves the bound at the order q^2 + 1 = 5 (q = 2).

READING, open (may or may not be physics in terms of our current understanding): none in this program.
"""
import contextlib
import io
import itertools
import pathlib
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
NCHECK = [0]


def claim(tag, ok, detail=""):
    NCHECK[0] += 1
    print(("HOLD  " if ok else "FAIL  ") + tag + (("  [" + detail + "]") if detail else ""))
    if not ok:
        FAILS.append(tag)


print("Proposition 13.2.4: the walk's cell in the local model, the jet tangent spaces, and the comparison at finite order")
print("section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py prefix executed; lines containing FAIL in its output:", BUF.getvalue().count("FAIL"))
print()

# H1 ------------------------------------------------------------------------------------------------
K, vP, mm, mdet, msig, Ez, position = (NS[k] for k in ("K", "vP", "mm", "mdet", "msig", "Ez", "position"))
TURNS, LETTERS, ONE = NS["TURNS"], NS["LETTERS"], NS["ONE"]


def val(x, plus):
    return None if K.iszero(x) else vP(x, plus)


def hermite(M, plus):
    """Columns of M span L. L meets E+0 in pi^a O, projects onto pi^c O; beta is defined modulo pi^a."""
    vd = val(mdet(M), plus)
    c, j = min((val(M[1][jj], plus), jj) for jj in (0, 1) if not K.iszero(M[1][jj]))
    a = vd - c
    vb = val(M[0][j], plus)                 # v(beta) = v(m1j) + c - v(m2j) = v(m1j)
    return a, c, (vb if (vb is not None and vb < a) else None)


def p1_class(a, vb):
    """Image in the base P^1 of the open cell: the line of pi^2 L in L0/pi L0."""
    if a == 2:
        return "G_m" if vb == -2 else "[0:1]"
    return "[1:0]"


def inv2(M):
    return [[M[1][1], K.neg(M[0][1])], [K.neg(M[1][0]), M[0][0]]]


shapes = {}
ok_cell = ok_herm = True
cases = 0
for b, (c, n) in LETTERS.items():
    for t in TURNS:
        for a0 in range(1, 7):
            cases += 1
            Y1 = mm(t["F"], Ez(a0))
            W = mm(Y1, msig(Y1, c))
            Wi = inv2(W)
            ok_cell &= mdet(W) == ONE
            for plus in (True, False):
                pw, dw = position(W, plus)
                pwi, dwi = position(Wi, plus)
                ok_cell &= pw == (2, -2) and pwi == (2, -2) and dw == 4 and dwi == 4
                for name, M in (("W", W), ("W^-1", Wi)):
                    a, cc, vb = hermite(M, plus)
                    e_min = min(a, -a) if vb is None else min(a, -a, vb)
                    ok_herm &= (a + cc == 0) and -2 <= a <= 2 and e_min == -2
                    key = (name, a, vb, p1_class(a, vb))
                    shapes.setdefault(key, {})
                    k2 = (b, "+" if plus else "-")
                    shapes[key][k2] = shapes[key].get(k2, 0) + 1
claim("H1 W and W^-1 have elementary divisors pi^2, pi^-2 at both places in all cases: the walk's point lies in "
      "the open cell Gr_(2,-2), not in Gr_(1,-1) or Gr_(0,0)", ok_cell, f"{cases} cases x 2 places")
claim("H1 the Hermite form of W L0 and of W^-1 L0 has a + c = 0, |a| <= 2 and min(a, -a, v(beta)) = -2", ok_herm)
print("H1 tally of Hermite shapes (lattice, a, v(beta) or None for beta = 0 mod pi^a, image in P^1): "
      "{(letter b, place): count}")
for key in sorted(shapes, key=str):
    print("    ", key, dict(sorted(shapes[key].items())))
print()

# H2 ------------------------------------------------------------------------------------------------


def strata(q):
    cnt = {0: 0, -1: 0, -2: 0}
    piece = {}
    for a in range(-2, 3):
        nd = max(0, a + 2)                 # digits of beta at t^-2 .. t^(a-1)
        for digs in itertools.product(range(q), repeat=nd):
            vb = next((-2 + i for i, d in enumerate(digs) if d), None)
            e = min(a, -a) if vb is None else min(a, -a, vb)
            cnt[e] += 1
            if e == -2:
                piece[a] = piece.get(a, 0) + 1
    return cnt, piece


for q in (2, 8):
    cnt, piece = strata(q)
    ok = (cnt[0] == 1 and cnt[-1] == (q + 1) * q and cnt[-2] == (q + 1) * q ** 3
          and sum(cnt.values()) == sum(q ** j for j in range(5))
          and piece == {2: q ** 4, 1: (q - 1) * q ** 2, 0: (q - 1) * q, -1: q - 1, -2: 1})
    claim(f"H2 q = {q}: strata (0,0), (1,-1), (2,-2) have 1, (q+1)q, (q+1)q^3 points, total 1+q+...+q^4; the open "
          f"cell splits by a into q^4, (q-1)q^2, (q-1)q, q-1, 1", ok,
          f"{cnt[0]}, {cnt[-1]}, {cnt[-2]}; total {sum(cnt.values())}; by a {dict(sorted(piece.items()))}")
print()

# H3 ------------------------------------------------------------------------------------------------
Z0 = frozenset()


def pmul2(x, y):
    out = set()
    for e1 in x:
        for e2 in y:
            out ^= {e1 + e2}
    return frozenset(out)


def mmul(A, B):
    return [[pmul2(A[r][0], B[0][c]) ^ pmul2(A[r][1], B[1][c]) for c in range(2)] for r in range(2)]


def Eij(i, j, k):
    M = [[Z0, Z0], [Z0, Z0]]
    M[i][j] = frozenset({k})
    return M


def vec(M, lo, hi):
    v, width = 0, hi - lo
    for i in range(2):
        for j in range(2):
            for e in M[i][j]:
                if e < lo:
                    raise ValueError("pole below the window")
                if e < hi:
                    v |= 1 << ((2 * i + j) * width + (e - lo))
    return v


def rank2(vecs):
    basis, r = {}, 0
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                r += 1
                break
    return r


def shape_matrix(a, vb):
    beta = Z0 if vb is None else frozenset({vb})
    return ([[frozenset({a}), beta], [Z0, frozenset({-a})]],
            [[frozenset({-a}), beta], [Z0, frozenset({a})]])          # det 1; over F_2, -beta = beta


def ad(g, X, gi):
    return mmul(mmul(g, X), gi)


def least_m(g, gi):
    for m in range(0, 9):
        if all(min(min(x) for row in ad(g, Eij(i, j, m), gi) for x in row if x) >= 0
               for i in range(2) for j in range(2)):
            return m
    return None


def lie_data(b, bi):
    IJ = [(i, j) for i in range(2) for j in range(2)]
    lo, hi = -4, 4                                    # t^-4 Lie / t^4 Lie, dimension 32
    VL = [vec(Eij(i, j, e), lo, hi) for (i, j) in IJ for e in range(4)]
    Vm = [vec(ad(bi, Eij(i, j, k), b), lo, hi) for (i, j) in IJ for k in range(8)]
    Vp = [vec(ad(b, Eij(i, j, k), bi), lo, hi) for (i, j) in IJ for k in range(8)]
    rL, rm, rp = rank2(VL), rank2(Vm), rank2(Vp)
    d = dict(rL=rL, rm=rm, rp=rp, inter=rL + rm - rank2(VL + Vm), defo=rank2(VL + Vm) - rm,
             tang=rank2(VL + Vp) - rp, mjet=(least_m(bi, b), least_m(b, bi)))
    lo2, hi2 = -4, 8                                  # t^-4 Lie / t^8 Lie, dimension 48
    VL2 = [vec(Eij(i, j, e), lo2, hi2) for (i, j) in IJ for e in range(8)]
    Vb2 = [vec(ad(bi, Eij(i, j, k), b), lo2, hi2) for (i, j) in IJ for k in range(12)]
    Wb2 = [vec(ad(bi, Eij(i, j, k), b), lo2, hi2) for (i, j) in IJ for k in range(4, 12)]
    rL2, rb2, rw2 = rank2(VL2), rank2(Vb2), rank2(Wb2)
    d["w_in_L"] = rank2(VL2 + Wb2) == rL2
    d["tsht"] = rank2(VL2 + Vb2) - rw2
    d["ker"] = rL2 - rw2
    d["img"] = rank2(VL2 + Vb2) - rL2
    d["fibre"] = rb2 - rw2
    return d


EXPECT = dict(rL=16, rm=16, rp=16, inter=12, defo=4, tang=4, mjet=(4, 4), w_in_L=True, tsht=20, ker=16, img=4,
              fibre=16)
test_shapes = [("t^mu", 2, None)] + sorted({(k[0], k[1], k[2]) for k in shapes}, key=str)
for name, a, vb in test_shapes:
    b, bi = shape_matrix(a, vb)
    d = lie_data(b, bi)
    claim(f"H3 shape {name} a = {a}, v(beta) = {vb}: dim Lie L^4G 16, Lie L+G cap Ad(b^-1) Lie L+G of codimension "
          f"4 (Def = 4), T at b L0 = 4, jet order 4 (not 3), trivialized jet space 20 -> T_y surjective, kernel 16, "
          f"torsor fibre 16", d == EXPECT, str(d))
print()

# H4 ------------------------------------------------------------------------------------------------


def A_mul(x, y, n):
    out = set()
    for (i1, e1) in x:
        for (i2, e2) in y:
            if i1 + i2 < n:
                out ^= {(i1 + i2, e1 + e2)}
    return frozenset(out)


def AM(A, B, n):
    return [[A_mul(A[r][0], B[0][c], n) ^ A_mul(A[r][1], B[1][c], n) for c in range(2)] for r in range(2)]


def AS(A, n):                                         # sigma: eps -> eps^2 (q = 2), t fixed
    return [[frozenset((2 * i, e) for (i, e) in x if 2 * i < n) for x in row] for row in A]


def A_add(A, B):
    return [[A[r][c] ^ B[r][c] for c in range(2)] for r in range(2)]


ONE_A = [[frozenset({(0, 0)}), Z0], [Z0, frozenset({(0, 0)})]]


def lift(M):
    return [[frozenset((0, e) for e in x) for x in row] for row in M]


def phi_b(X, bA, biA, n):
    return AM(AM(bA, AS(X, n), n), biA, n)


def dwork(u, bA, biA, n):
    out, cur, steps = u, u, 0
    for _ in range(16):
        cur = phi_b(cur, bA, biA, n)
        if cur == ONE_A:
            return out, steps
        out = AM(out, cur, n)
        steps += 1
    raise RuntimeError("product did not terminate")


def inv_unip(k, n):
    N = A_add(k, ONE_A)
    out, P = ONE_A, ONE_A
    for _ in range(n):
        P = AM(P, N, n)
        out = A_add(out, P)
    return out


def min_exp(A):
    return min(e for row in A for x in row for (i, e) in x)


def u_of(i, j, extra=()):
    u = [[set(x) for x in row] for row in ONE_A]
    u[i][j] ^= {(1, 0)}
    for (ii, jj, p, e) in extra:
        u[ii][jj] ^= {(p, e)}
    return [[frozenset(x) for x in row] for row in u]


ok_first = ok_inter = True
for name, a, vb in test_shapes:
    b, bi = shape_matrix(a, vb)
    bA, biA = lift(b), lift(bi)
    report = []
    for (i, j) in [(0, 0), (0, 1), (1, 0), (1, 1)]:
        first = None
        for n in range(2, 10):
            u = u_of(i, j)
            psi, _ = dwork(u, bA, biA, n)
            if n == 2:
                ok_first &= psi == u and phi_b(u, bA, biA, 2) == ONE_A
            if first is None and min_exp(AM(psi, bA, n)) < -2:
                first = (n, min_exp(AM(psi, bA, n)))
        report.append(f"E{i + 1}{j + 1}: " + (f"leaves at n = {first[0]} (pole {-first[1]})" if first
                                              else "inside t^-2 L0 for n <= 9"))
    for n in range(2, 10):
        u = u_of(1, 0, extra=((0, 1, 1, 1),))
        k = u_of(0, 1, extra=((1, 0, 1, 0), (0, 0, 2, 3)))
        kinv = inv_unip(k, n)
        ok_inter &= AM(k, kinv, n) == ONE_A
        lhs, _ = dwork(AM(AM(kinv, u, n), phi_b(k, bA, biA, n), n), bA, biA, n)
        rhs = AM(kinv, dwork(u, bA, biA, n)[0], n)
        ok_inter &= lhs == rhs
    print(f"H4 shape {name} a = {a}, v(beta) = {vb}; Psi(1 + eps X) b against the bound t^-2 L0:", "; ".join(report))
claim("H4 at n = 2 (first order) phi_b(u) = 1 for u = 1 + eps X, so Psi(u) = u for every shape", ok_first)
claim("H4 for n = 2..9 the Dwork product is finite and Psi(k^-1 u phi_b(k)) = k^-1 Psi(u) (sigma-conjugation becomes "
      "left multiplication)", ok_inter)
bA, biA = lift(shape_matrix(2, None)[0]), lift(shape_matrix(2, None)[1])
poles = {}
for n in range(2, 10):
    psi, steps = dwork(u_of(1, 0), bA, biA, n)
    poles[n] = -min_exp(AM(psi, bA, n))
claim("H4 b = t^mu, u = 1 + eps E21: the pole order of Psi(u) b is at most 2 for n <= 4 = q^2, is 6 for n = 5..8 "
      "and 10 at n = 9, so Psi leaves the bound at the order q^2 + 1", all(poles[n] <= 2 for n in range(2, 5))
      and all(poles[n] == 6 for n in range(5, 9)) and poles[9] == 10, str(poles))
print()
print(f"checks: {NCHECK[0]}; checks failing: {len(FAILS)}; time {time.time() - T_START:.1f} s")
print("ALL HOLD" if not FAILS else "FAILING: " + "; ".join(FAILS))
