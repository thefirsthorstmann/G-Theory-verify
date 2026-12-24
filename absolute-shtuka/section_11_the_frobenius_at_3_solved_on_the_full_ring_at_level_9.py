"""Checks Proposition 11.6 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

It checks part (b) at level 9, by the rank of the linear equations over Q. It shares its arithmetic in Q(zeta_36) and
its solver with section_11_second_program_the_frobenius_at_3_by_resultants_controls_and_every_extension.py.

The statement. At level 9 the full ring Z[1/2, i][T]/(T^9 - 1) has components of levels 1, 3 and 9, held in Q(zeta_36)
with t = zeta_36: level 1 in Q(i), level 3 in Q(zeta_12) and level 9 in Q(zeta_36). The twist extends through the
torsion unit u = -T^5, the only unit +-T^k equal to zeta_18 on the component of level 9. A Frobenius at 3 that commutes
with the twist is v -> M psi_3(v); the commutation splits into the equations A_1 sigma_b(M_1) = M_1 A_1, A_3
sigma_b(M_3) = M_3 A_1 and A_9 sigma_b(M_9) = M_9 A_3 on the three components, A_d being the component of level d of the
twist. Proposition 11.6(b) states that M_3 = M_9 = 0 for every datum, and that on the component of level 1 the solutions
form a space of dimension 2 over Q(i).

The method. Exact rational arithmetic in Q(zeta_36) = Q[t]/(t^12 - t^6 + 1); sympy for the null spaces. For the 96 data
(two letters, eight third turns, six units) the program writes each equation as a linear system over Q in the
coordinates of M on the component and computes its solution space. It also checks that -T^5 is the only torsion unit
+-T^k equal to zeta_18 on the component of level 9, and, as a control, that A_9 has relative position (-1/2, 1/2) at the
place above 2 (valuations normalized by v(2) = 1), the coroot of Proposition 9.2. For psi_3 the program uses the map T
-> T^3 that fixes i; the psi_3 of Section 11 also sends i to -i. On the components of levels 3 and 9 the two maps give
the same solution space, zero, as section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py checks with both;
on the component of level 1 the solutions found here are the centralizer of the frame F, and those of Section 11 the
matrices M with M J in it, spaces of the same dimension. The two checks that compare traces hold without content, since
no solution exists at levels 3 and 9 and the traces differ; the comparison of characteristic polynomials is made in
section_11_second_program_the_frobenius_at_3_by_resultants_controls_and_every_extension.py. The program prints the
solution dimensions over Q, the traces, and the relative positions at 3 of any solutions, then HOLDS or FAILS for each
of five checks and the count; it exits with status 0 in every case.

Command line: python3 section_11_the_frobenius_at_3_solved_on_the_full_ring_at_level_9.py. Runtime under one minute.
"""
from fractions import Fraction as Fr
import itertools, sys
import sympy as sp
DEG = 12
def red(c):
    c = list(c) + [Fr(0)] * max(0, DEG - len(c))
    for k in range(len(c) - 1, DEG - 1, -1):
        if c[k]:
            x = c[k]; c[k] = Fr(0); c[k - 6] += x; c[k - 12] -= x
    return c[:DEG]
POW = [red([Fr(0)] * m + [Fr(1)]) for m in range(36)]
tp = lambda m: POW[m % 36][:]
add = lambda x, y: [a + b for a, b in zip(x, y)]
sub = lambda x, y: [a - b for a, b in zip(x, y)]
scal = lambda s, x: [s * a for a in x]
def mul(x, y):
    c = [Fr(0)] * (2 * DEG - 1)
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                if b: c[i + j] += a * b
    return red(c)
def tau(x, cc):
    r = [Fr(0)] * DEG
    for k, a in enumerate(x):
        if a: r = add(r, scal(a, tp(cc * k)))
    return r
ZERO, ONE, I_ = [Fr(0)] * DEG, tp(0), tp(9)
mm = lambda A, B: [[add(mul(A[i][0], B[0][j]), mul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]
mtau = lambda A, cc: [[tau(A[i][j], cc) for j in range(2)] for i in range(2)]
mtr = lambda A: add(A[0][0], A[1][1])
mdet = lambda A: sub(mul(A[0][0], A[1][1]), mul(A[0][1], A[1][0]))
def frame(s):
    w, x, y, z = Fr(1, 2), Fr(s[0], 2), Fr(s[1], 2), Fr(s[2], 2)
    e = lambda re, im: add(scal(re, ONE), scal(im, I_))
    return [[e(w, x), e(y, z)], [e(-y, z), e(w, -x)]]
FRAMES = [frame(s) for s in itertools.product((1, -1), repeat=3)]
U = {9: 2, 3: 6, 1: 18}                       # u = -T^5 at T = zeta_9, zeta_3, 1: zeta_18, zeta_6, -1
Ez = lambda a, d: [[tp(U[d] * a), ZERO], [ZERO, tp(-U[d] * a)]]
TAU = {2: 29, 5: 5}                           # the letter on Q(zeta_36): zeta_9 -> zeta_9^b, i -> i
t = sp.symbols("t"); PHI36 = sp.Poly(t**12 - t**6 + 1, t)
def v(x, p):                                  # valuation at the one place above p, normalized v(p) = 1
    if not any(x): return None
    pol = sp.Poly(sum(sp.Rational(a.numerator, a.denominator) * t**k for k, a in enumerate(x)), t)
    N = sp.Rational(sp.resultant(PHI36.as_expr(), pol.as_expr(), t))
    num, den = sp.fraction(N)
    return Fr(sp.multiplicity(p, abs(num)) - sp.multiplicity(p, den), 12)
def relpos(M, p):
    vals = [v(M[i][j], p) for i in range(2) for j in range(2) if any(M[i][j])]
    d1 = min(vals); vd = v(mdet(M), p)
    return (d1, (vd - d1) if vd is not None else None)
ok = {}
# 0. the lift of zeta_18 and the control at 2
lifts = [(s, k) for s in (1, -1) for k in range(9) if (tp(4 * k) if s == 1 else scal(-1, tp(4 * k))) == tp(2)]
ok["the only torsion unit +-T^k equal to zeta_18 on the level-9 component is -T^5"] = lifts == [(-1, 5)]
ctrl = {relpos(mm(F, Ez(a, 9)), 2) for F in FRAMES for a in (1, 2, 4, 5, 7, 8)}
print("control at 2, relative positions of A_9 (normalized v(2) = 1):", ctrl)
ok["control: A_9 at the place above 2 is (-1/2, 1/2) in v(2) = 1, that is (-1, 1) in the uniformizer, for every frame and unit"] = ctrl == {(Fr(-1, 2), Fr(1, 2))}
# 1. the three equations, solved exactly over Q
BASIS = {9: list(range(12)), 3: [0, 3, 6, 9], 1: [0, 9]}
def solve(A, B, cc, d):
    cols, units = [], []
    for i in range(2):
        for j in range(2):
            for k in BASIS[d]:
                E = [[ZERO, ZERO], [ZERO, ZERO]]; E[i][j] = tp(k)
                L = [[sub(x, y) for x, y in zip(r1, r2)] for r1, r2 in zip(mm(A, mtau(E, cc)), mm(E, B))]
                cols.append([c for r in L for e in r for c in e]); units.append((i, j, k))
    Mx = sp.Matrix(cols).T.applyfunc(lambda q: sp.Rational(q.numerator, q.denominator))
    ns = Mx.nullspace()
    sols = []
    for vec in ns:
        S = [[ZERO, ZERO], [ZERO, ZERO]]
        for (i, j, k), c in zip(units, vec):
            if c != 0: S[i][j] = add(S[i][j], scal(Fr(int(sp.fraction(c)[0]), int(sp.fraction(c)[1])), tp(k)))
        sols.append(S)
    return sols
rows = []
for b, cc in TAU.items():
    for fi, F in enumerate(FRAMES):
        for a in (1, 2, 4, 5, 7, 8):
            A9, A3, A1 = mm(F, Ez(a, 9)), mm(F, Ez(a, 3)), mm(F, Ez(a, 1))
            s1, s3, s9 = solve(A1, A1, cc, 1), solve(A3, A1, cc, 3), solve(A9, A3, cc, 9)
            P = mm(A3, mtau(A3, cc)); F2 = mm(F, F)
            St = A9; T_ = A9
            for k in range(1, 6):
                T_ = mtau(T_, cc); St = mm(St, T_)
            P3 = mm(mm(P, P), P)
            rows.append(dict(b=b, f=fi, a=a, n1=len(s1), n3=len(s3), n9=len(s9),
                             trF2=mtr(F2), trP=mtr(P), trSt=mtr(St), trP3=mtr(P3), s9=s9, s3=s3, s1=s1))
from collections import Counter
print("solution dimensions over Q (n1, n3, n9) across the 96 data:", Counter((r["n1"], r["n3"], r["n9"]) for r in rows))
ok["second way, level 3: n3 > 0 exactly when tr P = tr F^2"] = all((r["n3"] > 0) == (r["trP"] == r["trF2"]) for r in rows)
ok["second way, level 9: n9 > 0 exactly when tr Step_9 = tr P^3"] = all((r["n9"] > 0) == (r["trSt"] == r["trP3"]) for r in rows)
ok["level 1: the commutant of F, dimension 4 over Q (2 over Q(i)), for every datum"] = all(r["n1"] == 4 for r in rows)
def as_float(x):
    import cmath
    z = sum(float(a) * cmath.exp(2j * cmath.pi * k / 36) for k, a in enumerate(x)); return round(z.real, 6) + 0j * 0 if abs(z.imag) < 1e-9 else z
print("traces seen: tr F^2", {str(as_float(r["trF2"])) for r in rows}, "| tr P", sorted({str(as_float(r["trP"])) for r in rows}))
print("tr Step_9 vs tr P^3 (first 12 data):", [(r["b"], r["f"], r["a"], str(as_float(r["trSt"])), str(as_float(r["trP3"]))) for r in rows[:12]])
# relative positions at 3 of the level-9 and level-3 solutions where they exist
rp9 = Counter(); rp3 = Counter(); inv9 = Counter()
for r in rows:
    for S in r["s9"]:
        rp9[relpos(S, 3)] += 1; inv9[any(mdet(S))] += 1
    for S in r["s3"]:
        rp3[relpos(S, 3)] += 1
print("relative positions at 3 of the level-9 solution vectors:", dict(rp9), "| invertible:", dict(inv9))
print("relative positions at 3 of the level-3 solution vectors:", dict(rp3))
ok = {k: bool(v_) for k, v_ in ok.items()}
print(); [print("HOLDS" if v_ else "FAILS", "-", k) for k, v_ in ok.items()]; print(sum(ok.values()), "of", len(ok))
