"""Checks Remark 10.7 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

It checks the norms of lambda^-1 - lambda, the Newton slopes of the step, and the move of k letters on O^2 and Lambda at
the eight pairs of Proposition 9.4.

The statement. Let pi = 1 + i, Lambda = O e1 + O (1, 1)/(1 + i) and O^2 the standard lattice, at a place over 2 of
Q(zeta_8, zeta_2N). Remark 10.7 states that at N = 7, 9, 14 and 18 the step has the Newton slopes +3 and -3 at 2, those
of x^2 - t x + 1 with t = -5/8 or 1/8, so that by Lemma 9.5 every lattice is moved by at least the bound of Corollary
9.6; that lambda^-1 - lambda, lambda = zeta_2N^a, has odd norm (7, 3, 1 and 1 at the four levels), so that the axial
rotation moves Lambda by one coroot; and that k letters of the twist move both Lambda and O^2 by exactly k coroots, for
k = d of Proposition 9.4 and for the step, k = 6, at each of the eight pairs (N, b) of Proposition 9.4.

The method. Exact arithmetic: Gaussian rationals as pairs of fractions; norms as resultants with cyclotomic polynomials
(sympy); the residue field at 2 as F_8 = F_2[y]/(y^3 + y + 1) at levels 7 and 14 and F_64 = F_2[y]/(y^6 + y^3 + 1) at
levels 9 and 18, its elements as bit masks. Check 1: the 24 elements of the binary tetrahedral group keep Lambda with
determinant 1; the 8 third turns are among them; only the 8 units of the quaternion group are integral on O^2. Check 2:
the norms of zeta^-a - zeta^a, zeta = zeta_2N, for every unit a modulo 2N, are odd. Check 3: the Newton slopes at t =
-5/8 and 1/8. Check 4: with the exponent r of the twist (r odd, r = b mod N, and r = 1 mod 4 at even N), the reduction
modulo pi of (1 + i)^k times the matrix of k letters, in Lambda and in O^2, is nonzero for the 16 elements (+-1 +-i +-j
+-k)/2, which include the 8 third turns, for every unit a, and for k = d and k = 6. Each letter times 1 + i is integral
in both lattices (checks 1 and 2), so a nonzero residue is a move of exactly k coroots. The program prints OK or FAIL
with a detail for each of the five lines, and a last line ALL True 5 of 5 when all hold; it exits with status 0 in every
case.

Command line: python3 section_10_the_octahedral_lattice_realizes_the_least_displacement_at_2.py. Runtime a few
seconds.
"""
from fractions import Fraction as Fr
import itertools, sympy as sp

def gmul(x, y): return (x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0])
def gadd(x, y): return (x[0] + y[0], x[1] + y[1])
def mmul(A, B): return [[gadd(gmul(A[r][0], B[0][c]), gmul(A[r][1], B[1][c])) for c in range(2)] for r in range(2)]
def det(A): d = gadd(gmul(A[0][0], A[1][1]), gmul((-A[0][1][0], -A[0][1][1]), A[1][0])); return d
def gint(x): return x[0].denominator == 1 and x[1].denominator == 1
h = Fr(1, 2); u = (h, -h)                                    # 1/(1+i) = (1-i)/2
A = [[(Fr(1), Fr(0)), u], [(Fr(0), Fr(0)), u]]               # columns e1 and (1,1)/(1+i)
Ainv = [[(Fr(1), Fr(0)), (Fr(-1), Fr(0))], [(Fr(0), Fr(0)), (Fr(1), Fr(1))]]
assert mmul(Ainv, A) == [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
def su2(a, b, c, d):                                          # quaternion a + bi + cj + dk as an SU(2) matrix
    return [[(a, b), (c, d)], [(-c, d), (a, -b)]]
units = [(1, 0, 0, 0)]
quats = set()
for s in itertools.permutations(range(4)):
    pass
q8 = []
for k in range(4):
    for sg in (1, -1):
        v = [0, 0, 0, 0]; v[k] = sg; q8.append(tuple(Fr(x) for x in v))
qh = [tuple(Fr(s, 2) for s in sg) for sg in itertools.product((1, -1), repeat=4)]
T24 = q8 + qh
res = []
def check(name, ok, detail=""):
    res.append(bool(ok)); print(("OK  " if ok else "FAIL"), name, ("| " + detail) if detail else "")
keepL = [q for q in T24 if all(gint(e) for row in mmul(mmul(Ainv, su2(*q)), A) for e in row) and det(mmul(mmul(Ainv, su2(*q)), A)) == (1, 0)]
intO = [q for q in T24 if all(gint(e) for row in su2(*q) for e in row)]
third = [q for q in qh if q[0] == h]
check("1: all 24 elements of the binary tetrahedral group keep Lambda with determinant 1", len(keepL) == 24, f"{len(keepL)} of 24")
check("1: the 8 third turns (real part 1/2) are among them; in O^2 only the 8 units of the quaternion group are integral at 2",
      len(third) == 8 and all(q in keepL for q in third) and len(intO) == 8, f"third turns {len(third)}, integral in O^2: {len(intO)}")
z = sp.symbols("z")
ok2 = True; detail2 = []
for N in (7, 9, 14, 18):
    M = 2 * N; Phi = sp.cyclotomic_poly(M, z)
    us = [a for a in range(1, M) if sp.gcd(a, M) == 1]
    norms = [sp.resultant(Phi, z**(M - a) - z**a, z) for a in us]
    odd = all(int(nm) % 2 == 1 for nm in norms)
    ok2 = ok2 and odd; detail2.append(f"N={N}: {len(us)} units, norms {sorted(set(abs(int(n)) for n in norms))}")
check("2: at N = 7, 9, 14, 18 every zeta^-a - zeta^a is a unit at 2 (odd norm), so each axial rotation moves Lambda by one coroot", ok2, "; ".join(detail2))
x = sp.symbols("x")
slopes = {}
for t in (Fr(-5, 8), Fr(1, 8)):
    vt = sp.multiplicity(2, t.denominator) * -1 if t.numerator % 2 else None
    slopes[str(t)] = (-vt, vt)                                # Newton polygon of x^2 - t x + 1: points (0,0), (1, v(t)), (2,0)
check("3: the Newton polygon of x^2 - t x + 1 at t = -5/8 and 1/8 has slopes +3 and -3 in v_2 (gap 12 in units of pi)",
      slopes == {"-5/8": (3, -3), "1/8": (3, -3)}, str(slopes))
pairs = {(7, 3): 2, (14, 3): 2, (7, 5): 4, (14, 5): 4, (9, 2): 1, (18, 11): 1, (9, 5): 5, (18, 5): 5}
def f2mul(u_, v_, m, f):                      # F_(2^f) = F_2[y]/(m), elements as bit masks
    r = 0
    while v_:
        if v_ & 1: r ^= u_
        v_ >>= 1; u_ <<= 1
        if u_ >> f & 1: u_ ^= m
    return r
def f2pow(u_, e, m, f):
    r = 1
    for _ in range(e): r = f2mul(r, u_, m, f)
    return r
def matmul2(X, Y, m, f):
    return [[f2mul(X[r][0], Y[0][c], m, f) ^ f2mul(X[r][1], Y[1][c], m, f) for c in range(2)] for r in range(2)]
def red_gauss(e):                             # a Gaussian integer a + b i modulo 1 + i is (a + b) mod 2
    assert gint(e); return int(e[0] + e[1]) % 2
ok4 = True; lines = []
for (N, b), d in pairs.items():
    No = N // 2 if N % 2 == 0 else N; two_k = 2 * N // No
    m, f = {7: (0b1011, 3), 9: (0b1001001, 6)}[No]          # y^3 + y + 1 and y^6 + y^3 + 1, irreducible over F_2
    c = pow(two_k, -1, No)                                   # zeta_2N = (a power of i) * zeta_No^c, and i = 1 modulo 1 + i
    y = 0b10
    rr = min(t for t in range(1, 2 * N) if t % N == b % N and t % 2 == 1 and (N % 2 == 1 or t % 4 == 1))
    worst = {"Lambda": 0, "O2": 0}
    for dd in (d, 6):
        for q in qh:
            F = su2(*q)
            FO = [[red_gauss(gmul((Fr(1), Fr(1)), F[r][cc])) for cc in range(2)] for r in range(2)]     # (1 + i) F modulo 1 + i
            FL = [[red_gauss(e) for e in row] for row in mmul(mmul(Ainv, F), A)]                          # A^-1 F A modulo 1 + i
            for a0 in range(1, 2 * N):
                if sp.gcd(a0, N) != 1: continue
                PO = [[1, 0], [0, 1]]; PL = [[1, 0], [0, 1]]
                for j in range(dd):
                    aj = a0 * pow(rr, j, 2 * N) % (2 * N)
                    lam = f2pow(y, c * aj % No, m, f); lami = f2pow(y, (-c * aj) % No, m, f)
                    PO = matmul2(PO, matmul2(FO, [[lami, 0], [0, lam]], m, f), m, f)
                    PL = matmul2(PL, matmul2(FL, [[0, lami ^ lam], [0, 0]], m, f), m, f)
                if not any(PO[r][cc] for r in range(2) for cc in range(2)): worst["O2"] += 1
                if not any(PL[r][cc] for r in range(2) for cc in range(2)): worst["Lambda"] += 1
    ok4 = ok4 and worst == {"Lambda": 0, "O2": 0}
    lines.append(f"({N},{b}) d={d} r={rr}: zero residues {worst['Lambda']} in Lambda, {worst['O2']} in O^2")
check("4: at every pair (N, b) of Proposition 9.4, for all 16 third-turn matrices and every unit a, (1 + i)^k times Phi^k (k = d and the step, k = 6) "
      "is nonzero modulo the prime over 2 in Lambda and in O^2, so each moves both lattices by exactly k coroots", ok4, "; ".join(lines))
print("ALL", all(res), sum(res), "of", len(res))
