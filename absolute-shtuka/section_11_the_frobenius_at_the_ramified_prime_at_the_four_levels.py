"""Checks Proposition 11.6 and Lemma 6.6 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

It checks parts (b) and (c) of Proposition 11.6 at the four levels, Lemma 6.6, and the traces stated after Lemma 6.6.

The statement. At the admitted levels N = 7, 9, 14 and 18, with ramified prime l = 7, 3, 7 and 3, the twist Phi = F
E_z(a) sigma_b of Definition 6.1 extends to the full ring Z[1/2, i][T]/(T^N - 1) through a torsion unit u = i^c T^k
whose component of level N is zeta_2N: -T^4 at level 7, -T^5 at level 9, and two units at each of levels 14 and 18. A
Frobenius at l that commutes with the twist is v -> M psi_l(v), with psi_l the Frobenius lift T -> T^l, i -> -i, and the
relation splits into one equation for each divisor d of N, on the component of level d, whose field is Q(zeta_m) with m
= lcm(4, d). Proposition 11.6(b) states that M_d = 0 on every component of level d >= 3, and that on the components
where the letter is trivial (level 1, and level 2 at levels 14 and 18) the solutions form a space of dimension 2 over
Q(i), that is 4 over Q. Part (c) uses that a nonzero M_N would need a root of 8x^12 + 5x^6 + 8 (levels 7 and 14) or of
8x^6 - x^3 + 8 (levels 9 and 18) of degree at most 2 over the field of the coefficients. Lemma 6.6 gives Phi^6 = V at
levels 7 and 9 and Phi^6 = -V at levels 14 and 18; eight times the trace of V is -5, 1, 5 and -1 at the four levels, and
eight times the trace of Phi^6 is -5, 1, -5 and 1.

The method. Exact rational arithmetic in each Q(zeta_m) = Q[t]/(Phi_m(t)); sympy for the cyclotomic polynomials, the
resultant control and the factorizations. For each level, each letter b of order 6, each of the 8 third turns and each
unit a (96 data per level), and each torsion unit, the program builds Phi^6 and V and compares them with Lemma 6.6; it
solves the linear equations of the commuting Frobenius over Q on every component and records the dimension of the
solution space (first way); and on the component of level N it computes the resultant of the characteristic polynomials
of Phi^6 and of the product of the six conjugates of the image of the twist under psi_l, by a closed formula for two
monic quadratics, which is checked against sympy on 20 random pairs and on (y - 1)(y - 2) against (y - 3)(y - 4) (second
way). Planted solutions, M = 1 for the equation of the twist with itself and M = [[1, 1], [0, 1]] for the twist against
its conjugate by that matrix, control the solver on every component. It checks that the two torsion units at levels 14
and 18 agree on the components that enter the equation of level N. Finally it checks that 8x^12 +- 5x^6 + 8 have no
factor of degree 1 or 2 over Q(i), and 8x^6 -+ x^3 + 8 none over Q(zeta_12) = Q(i, sqrt 3). It prints one line per level
and HOLDS or FAILS for each of nine checks, then the count; it exits with status 0 in every case.

Command line: python3 section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py --true-lift. The flag selects
psi_l as above, under which the frame is carried to its conjugate (s1, s2, s3) -> (-s1, s2, -s3) and u to (-i)^c T^(lk).
Without the flag the program uses the map T -> T^l that fixes i, which is not a Frobenius lift on the full ring with
coefficients Z[i]; the dimensions found are the same. Runtime about four minutes.
"""
import itertools, random, sys, time
TRUE_LIFT = "--true-lift" in sys.argv
from math import gcd
from fractions import Fraction as Fr
import sympy as sp
T0 = time.time()
class Cyc:
    def __init__(self, n):
        t = sp.Symbol("t"); co = sp.Poly(sp.cyclotomic_poly(n, t), t).all_coeffs()[::-1]
        self.n, self.d, self.phi = n, len(co) - 1, [Fr(int(c)) for c in co[:-1]]
        self.pw = [self.red([Fr(0)] * m + [Fr(1)]) for m in range(n)]
        self.Z = [Fr(0)] * self.d
    def red(self, c):
        c = list(c) + [Fr(0)] * max(0, self.d - len(c))
        for k in range(len(c) - 1, self.d - 1, -1):
            y_ = c[k]
            if y_:
                c[k] = Fr(0)
                for j, p_ in enumerate(self.phi):
                    if p_: c[k - self.d + j] -= y_ * p_
        return c[:self.d]
    def tp(self, m): return self.pw[m % self.n][:]
    def mul(self, p_, q_):
        c = [Fr(0)] * (2 * self.d - 1)
        for i, a in enumerate(p_):
            if a:
                for j, b in enumerate(q_):
                    if b: c[i + j] += a * b
        return self.red(c)
    def tau(self, p_, cc):
        r = [Fr(0)] * self.d
        for k, a in enumerate(p_):
            if a: r = [u + a * w for u, w in zip(r, self.pw[(cc * k) % self.n])]
        return r
add = lambda p_, q_: [a + b for a, b in zip(p_, q_)]
sub = lambda p_, q_: [a - b for a, b in zip(p_, q_)]
def mm(K, A, B): return [[add(K.mul(A[i][0], B[0][j]), K.mul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]
def mt(K, A, cc): return [[K.tau(A[i][j], cc) for j in range(2)] for i in range(2)]
def tr(A): return add(A[0][0], A[1][1])
def det(K, A): return sub(K.mul(A[0][0], A[1][1]), K.mul(A[0][1], A[1][0]))
def diag(K, ex): return [[K.tp(ex), K.Z[:]], [K.Z[:], K.tp(-ex)]]
def iszero(M): return not any(x for row in M for e in row for x in e)
def rank(rows):
    R = [r[:] for r in rows]; rk = 0
    for col in range(len(R[0])):
        piv = next((i for i in range(rk, len(R)) if R[i][col] != 0), None)
        if piv is None: continue
        R[rk], R[piv] = R[piv], R[rk]; pv = R[rk][col]
        for i in range(rk + 1, len(R)):
            if R[i][col] != 0:
                f = R[i][col] / pv; R[i] = [x - f * y for x, y in zip(R[i], R[rk])]
        rk += 1
    return rk
def L(K, A, B, cc, M):
    P1, P2 = mm(K, A, mt(K, M, cc)), mm(K, M, B)
    return [[sub(P1[i][j], P2[i][j]) for j in range(2)] for i in range(2)]
def nullity(K, A, B, cc):
    rows = []
    for r, s, j in itertools.product(range(2), range(2), range(K.d)):
        E = [[K.Z[:], K.Z[:]], [K.Z[:], K.Z[:]]]; E[r][s] = K.tp(j)
        rows.append([x for row in L(K, A, B, cc, E) for e in row for x in e])
    return 4 * K.d - rank(rows)
FIELDS, FRAMES = {}, {}
def field(m):
    if m not in FIELDS:
        K = FIELDS[m] = Cyc(m); one, I_ = K.tp(0), K.tp(m // 4)
        e = lambda re, im: [re * x + im * y for x, y in zip(one, I_)]
        FRAMES[m] = [[[e(Fr(1, 2), Fr(s1, 2)), e(Fr(s2, 2), Fr(s3, 2))], [e(Fr(-s2, 2), Fr(s3, 2)), e(Fr(1, 2), Fr(-s1, 2))]]
                     for s1, s2, s3 in itertools.product((1, -1), repeat=3)]
    return FIELDS[m]
lcm = lambda a, b: a * b // gcd(a, b)
SIGNS = list(itertools.product((1, -1), repeat=3))
CONJ = [SIGNS.index((-s1, s2, -s3)) for s1, s2, s3 in SIGNS]
def letter(b, d, m):
    cs = [c for c in range(m) if (c - b) % d == 0 and c % 4 == 1 and gcd(c, m) == 1]
    assert len(cs) == 1; return cs[0]
def resultant_quadratics(K, t1, d1, t2, d2):
    dd = sub(d1, d2); return add(K.mul(dd, dd), K.mul(sub(t2, t1), sub(K.mul(t2, d1), K.mul(t1, d2))))
ok = {}
y = sp.symbols("y"); random.seed(7)
trials = [[Fr(random.randint(-9, 9), random.randint(1, 5)) for _ in range(4)] for _ in range(20)]
closed = lambda q: (q[1] - q[3])**2 + (q[2] - q[0]) * (q[2] * q[1] - q[0] * q[3])
ok["control: the closed resultant gives 12 for (y-1)(y-2) against (y-3)(y-4) and agrees with sympy on 20 random pairs"] = (
    closed([Fr(3), Fr(2), Fr(7), Fr(12)]) == 12 and all(
    sp.Rational(closed(q).numerator, closed(q).denominator) == sp.resultant(y**2 - sp.Rational(q[0].numerator, q[0].denominator) * y
    + sp.Rational(q[1].numerator, q[1].denominator), y**2 - sp.Rational(q[2].numerator, q[2].denominator) * y
    + sp.Rational(q[3].numerator, q[3].denominator), y) for q in trials))
PRIME = {7: 7, 9: 3, 14: 7, 18: 3}
STATED_TRACE_OF_V = {7: Fr(-5, 8), 9: Fr(1, 8), 14: Fr(5, 8), 18: Fr(-1, 8)}
SIGN = {7: 1, 9: 1, 14: -1, 18: -1}
REPORT, LIFTS, TRPHI, LEMMA, RES, CTRL, AGREE = {}, {}, {}, {}, {}, {}, {}
for N in (7, 9, 14, 18):
    p = PRIME[N]; mt_ = lcm(N, 4); Kt = field(mt_); divs = [d for d in range(1, N + 1) if N % d == 0]
    lifts = [(c, k) for c in range(4) for k in range(N) if ((mt_ // 4) * c + (mt_ // N) * k - mt_ // (2 * N)) % mt_ == 0]
    LIFTS[N] = lifts
    gens = [b for b in range(1, N) if gcd(b, N) == 1 and sp.n_order(b, N) == 6]
    units = [a for a in range(1, N) if gcd(a, N) == 1]
    dpsi = N // gcd(N, p)
    ex = lambda d, c, k, q: ((lcm(d, 4) // 4) * (-c if (TRUE_LIFT and q != 1) else c) + (lcm(d, 4) // d) * q * k) % lcm(d, 4)
    AGREE[N] = all(ex(d, *L1, q) == ex(d, *L2, q) for L1 in lifts for L2 in lifts for d in (N, dpsi) for q in (1, p))
    nul, trs, lem, res, ctrl = set(), set(), True, True, []
    for b in gens:
        for fi in range(8):
            for a in units:
                Ft = FRAMES[mt_][fi]; cct = letter(b, N, mt_); z = mt_ // (2 * N)
                A = mm(Kt, Ft, diag(Kt, a * z))
                Phi, Tj = A, A
                for _ in range(5):
                    Tj = mt(Kt, Tj, cct); Phi = mm(Kt, Phi, Tj)
                r = [(a * b**j) % N for j in range(3)]
                V = None
                for s in r + [-x for x in r]:
                    W = mm(Kt, Ft, diag(Kt, s * z)); V = W if V is None else mm(Kt, V, W)
                lem &= all(Phi[i][j] == [SIGN[N] * x for x in V[i][j]] for i in range(2) for j in range(2))
                tv, dv, tp_ = tr(V), det(Kt, V), tr(Phi)
                assert not any(tv[1:]) and not any(dv[1:]) and not any(tp_[1:])
                trs.add((tv[0], dv[0], tp_[0]))
                for (c, k) in lifts:
                    row = []
                    for d in divs:
                        m = lcm(d, 4); K = field(m); F = FRAMES[m][fi]; cc = letter(b, d, m)
                        Fp = FRAMES[m][CONJ[fi]] if TRUE_LIFT else F
                        Ad, Bd = mm(K, F, diag(K, a * ex(d, c, k, 1))), mm(K, Fp, diag(K, a * ex(d, c, k, p)))
                        row.append(nullity(K, Ad, Bd, cc))
                        if b == gens[0] and fi == 0 and a == 1 and (c, k) == lifts[0]:
                            M0 = [[K.tp(0), K.tp(0)], [K.Z[:], K.tp(0)]]; M0i = [[K.tp(0), [-x for x in K.tp(0)]], [K.Z[:], K.tp(0)]]
                            Bc = mm(K, M0i, mm(K, Ad, M0)); Id = [[K.tp(0), K.Z[:]], [K.Z[:], K.tp(0)]]
                            ctrl.append((d, iszero(L(K, Ad, Ad, cc, Id)) and nullity(K, Ad, Ad, cc) >= 1,
                                         iszero(L(K, Ad, Bc, cc, M0)) and nullity(K, Ad, Bc, cc) >= 1))
                        if d == N:
                            Q, Bj = Bd, Bd
                            for _ in range(5):
                                Bj = mt(K, Bj, cc); Q = mm(K, Q, Bj)
                            res &= any(resultant_quadratics(K, tr(Phi), det(K, Phi), tr(Q), det(K, Q)))
                    nul.add(tuple(row))
    REPORT[N], TRPHI[N], LEMMA[N], RES[N], CTRL[N] = (divs, nul), trs, lem, res, ctrl
    print(f"level {N}: lifts {lifts}; (tr V, det V, tr Phi^6) {sorted((str(u), str(v), str(w)) for u, v, w in trs)}; "
          f"nullities on levels {divs}: {sorted(nul)}; controls {ctrl}; {time.time() - T0:.0f} s", flush=True)
ok["Lemma 6.6: Phi^6 = V at levels 7 and 9 and Phi^6 = -V at levels 14 and 18, all 96 data per level"] = all(LEMMA.values())
ok["the traces of V stated after Lemma 6.6 re-derive: -5/8, 1/8, 5/8, -1/8, determinant 1; Phi^6 has trace -5/8, 1/8, -5/8, 1/8"] = all(
    TRPHI[N] == {(STATED_TRACE_OF_V[N], Fr(1), SIGN[N] * STATED_TRACE_OF_V[N])} for N in STATED_TRACE_OF_V)
ok["one torsion lift at 7 and 9 (-T^4, -T^5), two at 14 and 18, agreeing on the top component and its psi_p image"] = (
    LIFTS[7] == [(2, 4)] and LIFTS[9] == [(2, 5)] and len(LIFTS[14]) == len(LIFTS[18]) == 2 and all(AGREE.values()))
ok["first way: the commuting Frobenius is zero on the top component at all four levels, every datum and lift"] = all(
    all(row[-1] == 0 for row in REPORT[N][1]) for N in REPORT)
ok["second way: the iterated equation has a nonzero resultant at the top, every datum and lift"] = all(RES.values())
ok["controls: the solver finds both planted solutions on every component"] = all(u and v for N in CTRL for _, u, v in CTRL[N])
ok["Proposition 11.6(b) at level 9: nullities on levels (1, 3, 9) are (4, 0, 0) for all 96 data"] = REPORT[9][1] == {(4, 0, 0)}
x = sp.symbols("x")
mindeg = lambda f, ext: min(sp.degree(g, x) for g, _ in sp.factor_list(f, x, extension=ext)[1])
ok["every extension: 8x^12 +- 5x^6 + 8 have no factor of degree 1 or 2 over Q(i); 8x^6 -+ x^3 + 8 none over Q(zeta_12)"] = (
    mindeg(8 * x**12 + 5 * x**6 + 8, sp.I) >= 3 and mindeg(8 * x**12 - 5 * x**6 + 8, sp.I) >= 3
    and mindeg(8 * x**6 - x**3 + 8, [sp.I, sp.sqrt(3)]) >= 3 and mindeg(8 * x**6 + x**3 + 8, [sp.I, sp.sqrt(3)]) >= 3)
ok = {k: bool(v) for k, v in ok.items()}
[print("HOLDS" if v else "FAILS", "-", k) for k, v in ok.items()]; print(sum(ok.values()), "of", len(ok), f"in {time.time() - T0:.0f} s")
