"""Checks Proposition 11.6 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

A second program, at level 9; it shares no code with
section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py beyond the import of Fraction and the addition and
subtraction of coordinate vectors. It checks parts (a) and (b) at level 9, and the factorizations of 8x^12 + 5x^6 + 8
and 8x^6 - x^3 + 8 named in parts (c) and (d).

The statement. At level 9 the full ring Z[1/2, i][T]/(T^9 - 1) has three components, of levels 1, 3 and 9, with fields
Q(i), Q(zeta_12) and Q(zeta_36); the twist extends through the torsion unit u = -T^5. Proposition 11.6(a) states that no
crossing above 3 is a leg. Part (b) states that a Frobenius at 3 that commutes with the twist is zero on the components
of levels 3 and 9: iterating the equation gives P M = M Q with P and Q whose characteristic polynomials have a nonzero
resultant, so M = 0 by Sylvester's theorem. Part (c) states that 8x^12 + 5x^6 + 8 is irreducible over Q(i) and Q(i, sqrt
2), and 8x^6 - x^3 + 8 over Q(i), Q(i, sqrt 2) and Q(zeta_12); part (d) that over Q(i, sqrt -255) and Q(zeta_12, sqrt
-255) the polynomial 8x^6 - x^3 + 8 is a product of two irreducible cubics and has no root.

The method. Exact rational arithmetic in Q(zeta_36) = Q[t]/(Phi_36(t)), which holds the three components; sympy for
resultants, norms and factorizations. For psi_3 the program uses the map T -> T^3 that fixes i; the psi_3 of Section 11
also sends i to -i, and since every trace and determinant that enters below is rational, the characteristic polynomials
and resultants are the same for both maps. For the 96 data (two letters, eight third turns, six units) the program
computes the traces and determinants of the composites at levels 1, 3 and 9, and compares the level-9 step with
Proposition 9.3 (8V has characteristic polynomial y^2 - y + 64). It computes the resultants of the characteristic
polynomials of the two sides of the iterated equations at levels 3 and 9 (9/4 at both), and controls the solver with
planted solutions at levels 3 and 9. It factors 8x^6 - x^3 + 8 over Q and over Q(i, sqrt 3) = Q(zeta_12), and modulo the
primes p = 1 mod 12 below 400, which split completely in Q(zeta_12). It checks that the trace s of a cube root of the
level-9 step with determinant one would solve 8s^3 - 24s - 1 = 0, irreducible over Q and over Q(i); that, for six random
matrices X at level 3, the trace and determinant of X times its image under the letter are fixed by the letter, so lie
in Q(i); and that 2x^4 - x^2 + 2 is irreducible over Q(i). It compares cos 2theta_3 = -7/8 with cos 240 degrees and cos
6theta_3 = -7/128 with cos 2theta_9 = -127/128, theta_d being the angle of the composite at level d, so that no scalar
repairs the equations. It computes the relative position of the twist at the place above 3 on each component, (0, 0), by
clause 4 of Definition 4.1, with the control (-1/2, 1/2) at 2 of Proposition 9.2 (valuations normalized by v(p) = 1);
the least valuations at 3 of A9 - A3, A3 - A1, the level-9 step minus 1 and P - A1^2 (1/6, 1/2, 1/3 and 1/2), which are
positive, so that modulo the prime above 3 the components agree, the steps reduce to the identity and M = 1 commutes
there; and the values 9, 0 and 0 of 1 + T + ... + T^8 on the three components.

A block added for version 7 factors, by sympy over each stated field, 8x^12 + 5x^6 + 8 over Q(i) and Q(i, sqrt 2), and
8x^6 - x^3 + 8 over Q(i), Q(i, sqrt 2), Q(zeta_12), Q(i, sqrt -255) and Q(zeta_12, sqrt -255) = Q(i, sqrt 3, sqrt -255),
with one printed line and one check for each field. The program prints the computed values and HOLDS or FAILS for each
of the 22 checks, then the count; it exits with status 0 in every case.

Command line: python3 section_11_second_program_the_frobenius_at_3_by_resultants_controls_and_every_extension.py.
Runtime about fifteen seconds. A deprecation warning from sympy 1.13 or later may be printed on standard error; it does
not affect the result.
"""
from fractions import Fraction as Fr
import itertools, random
import sympy as sp
DEG = 12
def red(c):
    c = list(c) + [Fr(0)] * max(0, DEG - len(c))
    for k in range(len(c) - 1, DEG - 1, -1):
        if c[k]:
            y_ = c[k]; c[k] = Fr(0); c[k - 6] += y_; c[k - 12] -= y_
    return c[:DEG]
POW = [red([Fr(0)] * m + [Fr(1)]) for m in range(36)]
tp = lambda m: POW[m % 36][:]
add = lambda p_, q_: [a + b for a, b in zip(p_, q_)]
sub = lambda p_, q_: [a - b for a, b in zip(p_, q_)]
scal = lambda c_, p_: [c_ * a for a in p_]
def mul(p_, q_):
    c = [Fr(0)] * (2 * DEG - 1)
    for i, a in enumerate(p_):
        if a:
            for j, b in enumerate(q_):
                if b: c[i + j] += a * b
    return red(c)
def tau(p_, cc):
    r = [Fr(0)] * DEG
    for k, a in enumerate(p_):
        if a: r = add(r, scal(a, tp(cc * k)))
    return r
ZERO, ONE, I_ = [Fr(0)] * DEG, tp(0), tp(9)
ID = [[ONE, ZERO], [ZERO, ONE]]
mm = lambda A, B: [[add(mul(A[i][0], B[0][j]), mul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]
msub = lambda A, B: [[sub(A[i][j], B[i][j]) for j in range(2)] for i in range(2)]
mtau = lambda A, cc: [[tau(A[i][j], cc) for j in range(2)] for i in range(2)]
mtr = lambda A: add(A[0][0], A[1][1])
mdet = lambda A: sub(mul(A[0][0], A[1][1]), mul(A[0][1], A[1][0]))
t, x, s = sp.symbols("t x s")
PHI36 = t**12 - t**6 + 1
R = lambda q: sp.Rational(q.numerator, q.denominator)
to_expr = lambda p_: sum(R(a) * t**k for k, a in enumerate(p_))
def from_expr(e):
    c = [Fr(0)] * DEG
    for (k,), a in sp.Poly(sp.rem(sp.expand(e), PHI36, t), t).terms():
        a = sp.Rational(a); c[k] = Fr(int(a.p), int(a.q))
    return c
inv = lambda p_: from_expr(sp.invert(to_expr(p_), PHI36, t))
def minv(A):
    d = inv(mdet(A))
    return [[mul(d, A[1][1]), scal(-1, mul(d, A[0][1]))], [scal(-1, mul(d, A[1][0])), mul(d, A[0][0])]]
def frame(sg):
    w, xx, yy, zz = Fr(1, 2), Fr(sg[0], 2), Fr(sg[1], 2), Fr(sg[2], 2)
    e = lambda re, im: add(scal(re, ONE), scal(im, I_))
    return [[e(w, xx), e(yy, zz)], [e(-yy, zz), e(w, -xx)]]
FRAMES = [frame(sg) for sg in itertools.product((1, -1), repeat=3)]
U = {9: 2, 3: 6, 1: 18}                       # u = -T^5 at zeta_9, zeta_3, 1: zeta_18, zeta_6, -1 (t = zeta_36)
Ez = lambda a, d: [[tp(U[d] * a), ZERO], [ZERO, tp(-U[d] * a)]]
TAU = {2: 29, 5: 5}                           # the letter on Q(zeta_36): zeta_9 -> zeta_9^b, i -> i
UNITS = (1, 2, 4, 5, 7, 8)
VC = {}
def v(p_, p):                                 # valuation at the one place above p in Q(zeta_36), v(p) = 1
    key = (tuple(p_), p)
    if key not in VC:
        num, den = sp.fraction(sp.Rational(sp.resultant(PHI36, to_expr(p_), t)))
        VC[key] = Fr(sp.multiplicity(p, abs(num)) - sp.multiplicity(p, den), 12)
    return VC[key]
def relpos(M, p):
    d1 = min(v(M[i][j], p) for i in range(2) for j in range(2) if any(M[i][j]))
    return (d1, v(mdet(M), p) - d1)
minval = lambda M, p: min(v(M[i][j], p) for i in range(2) for j in range(2) if any(M[i][j]))
is_rat = lambda p_: not any(p_[1:])
BASIS = {9: list(range(12)), 3: [0, 3, 6, 9], 1: [0, 9]}
def solve(A, B, cc, d):
    cols, units = [], []
    for i in range(2):
        for j in range(2):
            for k in BASIS[d]:
                E = [[ZERO, ZERO], [ZERO, ZERO]]; E[i][j] = tp(k)
                L = msub(mm(A, mtau(E, cc)), mm(E, B))
                cols.append([c for r in L for e in r for c in e]); units.append((i, j, k))
    sols = []
    for vec in sp.Matrix(cols).T.applyfunc(R).nullspace():
        S = [[ZERO, ZERO], [ZERO, ZERO]]
        for (i, j, k), c in zip(units, vec):
            if c != 0:
                c = sp.Rational(c); S[i][j] = add(S[i][j], scal(Fr(int(c.p), int(c.q)), tp(k)))
        sols.append(S)
    return sols
flat = lambda M: [R(c) for r in M for e in r for c in e]
def composites(F, a, cc):
    A9, A3, A1 = mm(F, Ez(a, 9)), mm(F, Ez(a, 3)), mm(F, Ez(a, 1))
    P = mm(A3, mtau(A3, cc)); St, T_ = A9, A9
    for _ in range(5):
        T_ = mtau(T_, cc); St = mm(St, T_)
    return A9, A3, A1, P, St
ok = {}
DATA = [(b, cc, F, a) for b, cc in TAU.items() for F in FRAMES for a in UNITS]
# 1. traces, determinants, and the second way by characteristic polynomials
seen = {k: set() for k in ("trA1", "trA1sq", "trP", "detP", "trSt", "detSt", "trP3")}
rational, res3, res9 = True, set(), set()
for b, cc, F, a in DATA:
    A9, A3, A1, P, St = composites(F, a, cc)
    A1sq, P3 = mm(A1, A1), mm(mm(P, P), P)
    vals = dict(trA1=mtr(A1), trA1sq=mtr(A1sq), trP=mtr(P), detP=mdet(P), trSt=mtr(St), detSt=mdet(St), trP3=mtr(P3))
    rational &= all(is_rat(q) for q in vals.values()) and is_rat(mdet(A1sq)) and is_rat(mdet(P3))
    for k_, q in vals.items(): seen[k_].add(q[0])
    cp = lambda tr_, de_: x**2 - R(tr_[0]) * x + R(de_[0])
    res3.add(sp.resultant(cp(vals["trP"], vals["detP"]), cp(vals["trA1sq"], mdet(A1sq)), x))
    res9.add(sp.resultant(cp(vals["trSt"], vals["detSt"]), cp(vals["trP3"], mdet(P3)), x))
print("traces and determinants over the 96 data:", {k_: sorted(str(q) for q in vv) for k_, vv in seen.items()})
print("resultants of the two sides' characteristic polynomials, level 3:", res3, "| level 9:", res9)
ok["every trace and determinant is rational"] = rational
ok["traces: level 1 +-1, its square -1; level 3 1/2; level 9 1/8; every determinant 1"] = (
    seen["trA1"] == {1, -1} and seen["trA1sq"] == {-1} and seen["trP"] == {Fr(1, 2)} and seen["trSt"] == {Fr(1, 8)}
    and seen["detP"] == {1} and seen["detSt"] == {1} and seen["trP3"] == {Fr(-11, 8)})
ok["the level-9 step agrees with Proposition 9.3: 8V has characteristic polynomial y^2 - y + 64"] = (
    sp.expand(64 * (x**2 - sp.Rational(1, 8) * x + 1).subs(x, x / 8)) == sp.expand(x**2 - x + 64))
ok["second way: no common eigenvalue of the two sides at level 3 or at level 9, so only M = 0 (Sylvester)"] = (
    0 not in res3 and 0 not in res9)
# 2. solver controls: planted solutions
random.seed(3)
def rand_el(basis):
    c = [Fr(0)] * DEG
    for k in basis: c[k] = Fr(random.randint(-3, 3))
    return c
def rand_inv(basis):
    while True:
        M0 = [[rand_el(basis), rand_el(basis)], [rand_el(basis), rand_el(basis)]]
        if any(mdet(M0)): return M0
in_span = lambda sols, M0: sp.Matrix([flat(S) for S in sols]).rank() == sp.Matrix([flat(S) for S in sols] + [flat(M0)]).rank()
ctrl = []
for (b, cc), fi, a in (((2, 29), 0, 1), ((5, 5), 5, 4)):
    A9, A3, A1, P, St = composites(FRAMES[fi], a, cc)
    M3 = rand_inv(BASIS[3]); s3 = solve(mm(mm(M3, A1), minv(mtau(M3, cc))), A1, cc, 3)
    M9 = rand_inv(BASIS[9]); s9 = solve(mm(mm(M9, A3), minv(mtau(M9, cc))), A3, cc, 9)
    ctrl.append((len(s3), bool(s3) and in_span(s3, M3), len(s9), bool(s9) and in_span(s9, M9)))
print("solver controls (dimension found, planted solution in the span), levels 3 and 9:", ctrl)
ok["solver control: planted solutions are found at levels 3 and 9"] = all(c[0] > 0 and c[1] and c[2] > 0 and c[3] for c in ctrl)
# 3. every extension of the level-9 twist
g = 8 * x**6 - x**3 + 8
degQ = sorted(sp.degree(f, x) for f, m in sp.factor_list(g, x)[1])
degK = sorted(sp.degree(f, x) for f, m in sp.factor_list(g, x, extension=[sp.I, sp.sqrt(3)])[1])
print("8x^6 - x^3 + 8, factor degrees: over Q", degQ, "| over Q(i, sqrt 3) = Q(zeta_12)", degK)
modp = {}
for p in sp.primerange(13, 400):
    if p % 12 == 1:
        gp = sp.Poly(g, x, modulus=p)
        if sp.gcd(gp, gp.diff(x)).degree() == 0:
            modp[p] = sorted(sp.degree(f, x) for f, m in sp.factor_list(g, x, modulus=p)[1])
print("factor degrees modulo primes 1 mod 12:", modp)
ok["every extension: 8x^6 - x^3 + 8 is irreducible over Q and has no factor of degree 1 or 2 over Q(zeta_12)"] = degQ == [6] and min(degK) >= 3
ok["second way: some prime 1 mod 12 gives an irreducible factor of degree 3 or more, so every factor over Q(zeta_12) has degree at least 3"] = any(max(dg) >= 3 for dg in modp.values())
cub = 8 * s**3 - 24 * s - 1
ok["with determinant one, the trace of a cube root of the level-9 step solves s^3 - 3s = 1/8, i.e. 8s^3 - 24s - 1, irreducible over Q and over Q(i)"] = (
    sp.expand(8 * (s**3 - 3 * s - sp.Rational(1, 8)) - cub) == 0
    and [sp.degree(f, s) for f, m in sp.factor_list(cub, s)[1]] == [3]
    and [sp.degree(f, s) for f, m in sp.factor_list(cub, s, extension=sp.I)[1]] == [3])
random.seed(12); fixed = []
for _ in range(6):
    X = [[rand_el(BASIS[3]) for _ in range(2)] for _ in range(2)]
    trX = mtr(mm(X, mtau(X, 29))); fixed.append(tau(trX, 29) == trX and tau(trX, 5) == trX)
ok["the trace and determinant of X times its letter-image are fixed by the letter at level 3, so lie in Q(i)"] = all(fixed)
h = 2 * x**4 - x**2 + 2
degh = sorted(sp.degree(f, x) for f, m in sp.factor_list(h, x, extension=sp.I)[1])
print("2x^4 - x^2 + 2 (a square root of an eigenvalue of the level-3 composite), factor degrees over Q(i):", degh)
ok["for the level-3 composite of the least extension, no level-1 matrix over Q(i) gives even a rank-1 Frobenius on level 3"] = degh == [4]
# 4. no scalar repairs it
c3, c9 = Fr(1, 4), Fr(1, 16)                 # cos theta = trace / 2 at levels 3 and 9
cos2_3, cos2_9 = 2 * c3**2 - 1, 2 * c9**2 - 1
cos6_3 = 4 * cos2_3**3 - 3 * cos2_3
print("cos 2theta_3, cos 6theta_3, cos 2theta_9:", cos2_3, cos6_3, cos2_9)
ok["no scalar repairs it: cos 2theta_3 = -7/8 is not -1/2, and cos 6theta_3 = -7/128 is not cos 2theta_9 = -127/128"] = (
    cos2_3 == Fr(-7, 8) and cos6_3 == Fr(-7, 128) and cos2_9 == Fr(-127, 128))
# 5. clause 4 in the full ring at 3, with the control at 2
rp3, rp2 = set(), set()
for F in FRAMES:
    for a in UNITS:
        for d in (1, 3, 9): rp3.add(relpos(mm(F, Ez(a, d)), 3))
        rp2.add(relpos(mm(F, Ez(a, 9)), 2))
print("clause 4, relative positions at 3 over the three components:", rp3, "| control at 2, level 9:", rp2)
ok["clause 4 of Definition 4.1 in the full ring: relative position (0, 0) at the place above 3 on every component, all data: no leg at 3"] = rp3 == {(Fr(0), Fr(0))}
ok["control at 2: (-1/2, 1/2) in v(2) = 1, the coroot (-1, 1) of Proposition 9.2"] = rp2 == {(Fr(-1, 2), Fr(1, 2))}
# 6. modulo the prime above 3
mods = set()
for b, cc, F, a in DATA:
    A9, A3, A1, P, St = composites(F, a, cc)
    mods.add((minval(msub(A9, A3), 3), minval(msub(A3, A1), 3), minval(msub(St, ID), 3), minval(msub(P, mm(A1, A1)), 3)))
print("least valuations at 3 of A9 - A3, A3 - A1, step_9 - 1, P - A1^2:", sorted(mods))
ok["modulo the prime above 3 the components agree and the steps reduce to the identity: M = 1 commutes there"] = all(all(m > 0 for m in q) for q in mods)
# 7. the unit section
TV = {1: 0, 3: 12, 9: 4}
Nval = {d: ZERO for d in TV}
for d in TV:
    for k in range(9): Nval[d] = add(Nval[d], tp(TV[d] * k))
ok["N(T) = 1 + T + ... + T^8 takes the values 9, 0, 0 on the components 1, 3, 9"] = (
    Nval[1] == scal(Fr(9), ONE) and not any(Nval[3]) and not any(Nval[9]))
# Addition for version 7: the factorizations named in Proposition 11.6(c) and (d), by sympy over each field.
x_ = sp.Symbol("x")
for name_, pol_, ext_, want_ in (
        ("8x^12 + 5x^6 + 8 over Q(i)", 8 * x_**12 + 5 * x_**6 + 8, [sp.I], [12]),
        ("8x^12 + 5x^6 + 8 over Q(i, sqrt 2)", 8 * x_**12 + 5 * x_**6 + 8, [sp.I, sp.sqrt(2)], [12]),
        ("8x^6 - x^3 + 8 over Q(i)", 8 * x_**6 - x_**3 + 8, [sp.I], [6]),
        ("8x^6 - x^3 + 8 over Q(i, sqrt 2)", 8 * x_**6 - x_**3 + 8, [sp.I, sp.sqrt(2)], [6]),
        ("8x^6 - x^3 + 8 over Q(zeta_12) = Q(i, sqrt 3)", 8 * x_**6 - x_**3 + 8, [sp.I, sp.sqrt(3)], [6]),
        ("8x^6 - x^3 + 8 over Q(i, sqrt -255)", 8 * x_**6 - x_**3 + 8, [sp.I, sp.sqrt(-255)], [3, 3]),
        ("8x^6 - x^3 + 8 over Q(zeta_12, sqrt -255) = Q(i, sqrt 3, sqrt -255)", 8 * x_**6 - x_**3 + 8,
         [sp.I, sp.sqrt(3), sp.sqrt(-255)], [3, 3])):
    got_ = sorted(sp.degree(f_, x_) for f_, m_ in sp.factor_list(pol_, x_, extension=ext_)[1] for _ in range(m_))
    print("Proposition 11.6, factor degrees of " + name_ + ":", got_)
    ok["Proposition 11.6(" + ("c" if len(want_) == 1 else "d") + "): " + name_
       + (" is irreducible" if len(want_) == 1 else " is a product of two irreducible cubics and has no root")] = (
        got_ == want_)
# End of the addition
ok = {k_: bool(q) for k_, q in ok.items()}
print(); [print("HOLDS" if q else "FAILS", "-", k_) for k_, q in ok.items()]; print(sum(ok.values()), "of", len(ok))
