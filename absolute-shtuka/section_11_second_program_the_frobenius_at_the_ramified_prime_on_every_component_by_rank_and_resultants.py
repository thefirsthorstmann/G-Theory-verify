"""Checks Proposition 11.6 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

A second program for parts (b) and (e) of Proposition 11.6 at the four levels, by the rank of the linear equations and
by resultants, with planted controls; it also checks the step used in part (c). It shares with
section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py only four short functions, the trace and the
determinant of a 2 x 2 matrix, the exponent of the letter on a component, and the closed formula for the resultant of
two monic quadratics, which it checks against sympy, and the lines that list the units, form the least common multiple
and collect the verdicts; its field arithmetic, the assembly of the equations, the rank modulo a prime and the controls
are its own.

The statement. At the admitted levels N = 7, 9, 14 and 18, with ramified prime l = 7, 3, 7 and 3, S (x) Q is the product
of the fields Q(zeta_m), m = lcm(d, 4), over the divisors d of N. The torsion extension of the twist keeps the frame F,
one of the eight third turns, and writes the axial rotation with a unit u = i^c T^k whose component of level N is
zeta_2N; on the component of level d it is A_d = F diag(u_d^(-a), u_d^a) followed by the letter sigma_b. A Frobenius at
l, v -> M psi_l(v) with psi_l: T -> T^l, i -> -i, commutes with it exactly when A_d sigma_b(M_d) = M_d B_d on each
component, B_d being the component of level d of psi_l(A). Proposition 11.6(b) states that M_d = 0 on every component of
level d >= 3, and that on the component of level 1, and at levels 14 and 18 on that of level 2, the solutions are the
M_d with M_d J in the centralizer of A_d, J = [[0, 1], [-1, 0]], a space of dimension 2 over Q(i). Part (e) states that
at level 9 the residual A J - J psi_3(A) of M = J is zero on the component of level 1, with least valuations 1/6 on the
component of level 9 and 1/2 on that of level 3, where 3 has valuation 1. Part (c) uses that on the component of level N
the sixfold product is Phi^6, with eigenvalues the roots of 8y^2 + 5y + 8 at levels 7 and 14 and of 8y^2 - y + 8 at
levels 9 and 18 (Lemma 6.6 and Proposition 9.3).

The method. Integer arithmetic in Z[zeta_m] on the power basis (2A_d and 2B_d are integral). For each level, both
letters of order 6, the eight third turns, the six starting units a and each torsion unit u, the matrix over Q of M ->
A_d sigma_b(M) - M B_d is assembled and its rank computed modulo the prime p = 2^61 - 1; full rank modulo p implies full
rank over Q, so M_d = 0 there. On the components of levels 1 and 2 the rank modulo p is 4, so the nullity over Q is at
most 4, and the four matrices J^-1, i J^-1, A_d J^-1 and i A_d J^-1 are checked to be solutions, exactly, and
independent: the nullity is exactly 4. There B_d = J A_d J^-1 is checked exactly. Second way: on every component the
products of A_d and of B_d with their conjugates under the letter have characteristic polynomials with a nonzero
resultant on the components of level d >= 3 and a zero one on levels 1 and 2, by a closed formula for two monic
quadratics, checked against sympy. On the component of level N the product is Phi^6, whose trace is -5/8 at levels 7 and
14 and 1/8 at levels 9 and 18, with determinant 1, for all 96 data. Controls: for one datum per level and component, B'
= X^-1 A_d sigma_b(X) with X = [[1, zeta_m], [0, 1]]; X solves the planted equation exactly, and the assembled matrix is
rank-deficient. The map T -> T^l that fixes i gives the same nullities. Part (e): the valuations of the entries of the
residual at the prime above 3 are computed through their norms (resultants with the cyclotomic polynomial), after
checking that Q(zeta_12) and Q(zeta_36) have one prime above 3; for M = 1 the residual on the component of level 1 has
valuation 0. The program prints one line per level (the nullities for both maps, the trace and determinant of Phi^6, the
controls and the elapsed seconds), the valuations of part (e), then HOLDS or FAILS for each of nine checks and the
count; it exits with status 0 in every case.

Command line: python3
section_11_second_program_the_frobenius_at_the_ramified_prime_on_every_component_by_rank_and_resultants.py. Runtime
under one minute.
"""
import itertools, time
from fractions import Fraction as Fr
from math import gcd
import sympy as sp

T0 = time.time()
PR = (1 << 61) - 1
LEVELS = {7: 7, 9: 3, 14: 7, 18: 3}
LIFTS = {7: [(2, 4)], 9: [(2, 5)], 14: [(1, 11), (3, 4)], 18: [(1, 14), (3, 5)]}
lcm = lambda a, b: a * b // gcd(a, b)
t = sp.Symbol("t")

class Field:
    """Q(zeta_m) in the power basis 1, z, ..., z^(n-1), reduction modulo the monic Phi_m; entries int or Fraction."""
    def __init__(self, m):
        co = [int(c) for c in sp.Poly(sp.cyclotomic_poly(m, t), t).all_coeffs()[::-1]]
        self.m, self.n, self.phi = m, len(co) - 1, co
        self.pw = [self.reduce([0] * j + [1]) for j in range(m)]
    def reduce(self, c):
        c = list(c)
        for k in range(len(c) - 1, self.n - 1, -1):
            y = c[k]
            if y:
                c[k] = 0
                for j in range(self.n + 1):
                    if self.phi[j]: c[k - self.n + j] -= y * self.phi[j]
        return (c + [0] * self.n)[:self.n]
    def zero(self): return [0] * self.n
    def mono(self, e): return list(self.pw[e % self.m])
    def mul(self, x, y):
        c = [0] * (2 * self.n - 1)
        for i, a in enumerate(x):
            if a:
                for j, b in enumerate(y):
                    if b: c[i + j] += a * b
        return self.reduce(c)
    def mul_mono(self, x, k):
        r = [0] * self.n
        for s, a in enumerate(x):
            if a:
                img = self.pw[(s + k) % self.m]
                r = [u + a * w for u, w in zip(r, img)]
        return r
    def sigma(self, x, cc):
        r = [0] * self.n
        for j, a in enumerate(x):
            if a:
                img = self.pw[(cc * j) % self.m]
                r = [u + a * w for u, w in zip(r, img)]
        return r

FIELDS, FRAMES2 = {}, {}
def field(m):
    if m not in FIELDS:
        K = FIELDS[m] = Field(m)
        one, I_ = K.mono(0), K.mono(m // 4)
        e = lambda re, im: [re * a + im * b for a, b in zip(one, I_)]
        fr = []
        for sx, sy, sz in itertools.product((1, -1), repeat=3):
            # 2F = I*2 + i(sx sigma_x + sy sigma_y + sz sigma_z) = [[1 + i sz, sy + i sx], [-sy + i sx, 1 - i sz]]
            F2 = [[e(1, sz), e(sy, sx)], [e(-sy, sx), e(1, -sz)]]
            F2b = [[e(1, -sz), e(sy, -sx)], [e(-sy, -sx), e(1, sz)]]   # complex conjugate entries
            fr.append((F2, F2b))
        FRAMES2[m] = fr
    return FIELDS[m]

add = lambda x, y: [a + b for a, b in zip(x, y)]
sub = lambda x, y: [a - b for a, b in zip(x, y)]
neg = lambda x: [-a for a in x]
def mm(K, A, B): return [[add(K.mul(A[r][0], B[0][s]), K.mul(A[r][1], B[1][s])) for s in range(2)] for r in range(2)]
def msig(K, A, cc): return [[K.sigma(A[r][s], cc) for s in range(2)] for r in range(2)]
def msub(A, B): return [[sub(A[r][s], B[r][s]) for s in range(2)] for r in range(2)]
def tr(A): return add(A[0][0], A[1][1])
def det(K, A): return sub(K.mul(A[0][0], A[1][1]), K.mul(A[0][1], A[1][0]))
def iszero(A): return not any(v for row in A for e in row for v in e)
def scale(A, f): return [[[f * v for v in A[r][s]] for s in range(2)] for r in range(2)]

def letter_exponent(b, d, m):
    cs = [c for c in range(m) if (c - b) % d == 0 and c % 4 == 1 and gcd(c, m) == 1]
    assert len(cs) == 1
    return cs[0]

def order(c, m):
    k, y = 1, c % m
    while y != 1: y = (y * c) % m; k += 1
    return k

def rank_mod_p(rows):
    R = [[v % PR for v in row] for row in rows]
    rk, ncol = 0, len(R[0])
    for col in range(ncol):
        piv = next((i for i in range(rk, len(R)) if R[i][col]), None)
        if piv is None: continue
        R[rk], R[piv] = R[piv], R[rk]
        inv = pow(R[rk][col], PR - 2, PR)
        R[rk] = [(v * inv) % PR for v in R[rk]]
        for i in range(len(R)):
            if i != rk and R[i][col]:
                f = R[i][col]
                R[i] = [(a - f * b) % PR for a, b in zip(R[i], R[rk])]
        rk += 1
    return rk

def assembled_rows(K, A2, B2, cc):
    """columns = images of E_rs z^j under M -> A2 sigma(M) - M B2 (A2 = 2A, B2 = 2B, integral)"""
    cols = []
    for r, s, j in itertools.product(range(2), range(2), range(K.n)):
        img = [[K.zero(), K.zero()], [K.zero(), K.zero()]]
        k = (cc * j) % K.m                              # sigma(z^j) = z^(cc j)
        img[0][s] = add(img[0][s], K.mul_mono(A2[0][r], k))   # A2 E_rs z^k: column s is A2[:, r] z^k
        img[1][s] = add(img[1][s], K.mul_mono(A2[1][r], k))
        img[r][0] = sub(img[r][0], K.mul_mono(B2[s][0], j))   # E_rs z^j B2: row r is z^j B2[s, :]
        img[r][1] = sub(img[r][1], K.mul_mono(B2[s][1], j))
        cols.append([v for row in img for e in row for v in e])
    return [list(rw) for rw in zip(*cols)]

def res_quadratic(K, t1, d1, t2, d2):
    dd = sub(d1, d2)
    return add(K.mul(dd, dd), K.mul(sub(t2, t1), sub(K.mul(t2, d1), K.mul(t1, d2))))

y_, T1, D1, T2, D2 = sp.symbols("y T1 D1 T2 D2")
closed_ok = sp.expand(sp.resultant(y_**2 - T1*y_ + D1, y_**2 - T2*y_ + D2, y_) - ((D1 - D2)**2 + (T2 - T1)*(T2*D1 - T1*D2))) == 0

def valuation_at(K, x, p):
    """v(x) at the unique prime above p of Q(zeta_m), normalized v(p) = 1; x an integer vector"""
    if not any(x): return None
    poly = sum(int(v) * t**j for j, v in enumerate(x))
    nm = int(sp.resultant(sp.cyclotomic_poly(K.m, t), poly, t))
    return Fr(int(sp.multiplicity(p, abs(nm))), K.n)

one_prime = {m: len(sp.factor_list(sp.cyclotomic_poly(m, t), modulus=3)[1]) == 1 for m in (12, 36)}
ok = {"closed form of the resultant of two monic quadratics agrees with sympy": closed_ok,
      "Q(zeta_12) and Q(zeta_36) have exactly one prime above 3 (Phi_m is a power of one irreducible modulo 3)": all(one_prime.values())}
SUMMARY, RES, PHI6, CTRL, EXACT12, B12, NUL_FIX = {}, {}, {}, {}, {}, {}, {}
for N, l in LEVELS.items():
    divs = [d for d in range(1, N + 1) if N % d == 0]
    gens = [b for b in range(1, N) if gcd(b, N) == 1 and order(b, N) == 6]
    units = [a for a in range(1, N) if gcd(a, N) == 1]
    nul_true, nul_fix, res_ok, phi6, ctrl, ex12, b12 = set(), set(), True, set(), [], True, True
    for (cu, ku) in LIFTS[N]:
        for b in gens:
            for fi in range(8):
                for a in units:
                    row_t, row_f = [], []
                    for d in divs:
                        m = lcm(d, 4); K = field(m)
                        F2, F2b = FRAMES2[m][fi]
                        cc = letter_exponent(b, d, m)
                        eu = ((m // 4) * cu + (m // d) * ku) % m
                        ep_true = ((m // 4) * (-cu) + (m // d) * l * ku) % m
                        ep_fix = ((m // 4) * cu + (m // d) * l * ku) % m
                        diag = lambda e: [[K.mono(-a * e), K.zero()], [K.zero(), K.mono(a * e)]]
                        A2, B2t, B2f = mm(K, F2, diag(eu)), mm(K, F2b, diag(ep_true)), mm(K, F2, diag(ep_fix))
                        n_true = 4 * K.n - rank_mod_p(assembled_rows(K, A2, B2t, cc))
                        n_fix = 4 * K.n - rank_mod_p(assembled_rows(K, A2, B2f, cc))
                        row_t.append(n_true); row_f.append(n_fix)
                        r = order(cc, m)
                        NA, NB, Aj, Bj = A2, B2t, A2, B2t
                        for _ in range(r - 1):
                            Aj = msig(K, Aj, cc); Bj = msig(K, Bj, cc)
                            NA = mm(K, NA, Aj); NB = mm(K, NB, Bj)
                        # NA = 2^r (A sigma(A) ... sigma^(r-1)(A)); characteristic polynomials over Q(zeta_m), exact
                        tA = [Fr(v, 2 ** r) for v in tr(NA)]; dA = [Fr(v, 4 ** r) for v in det(K, NA)]
                        tB = [Fr(v, 2 ** r) for v in tr(NB)]; dB = [Fr(v, 4 ** r) for v in det(K, NB)]
                        rs = res_quadratic(K, tA, dA, tB, dB)
                        res_ok &= (any(rs) if d >= 3 else not any(rs))
                        if d == N:
                            assert r == 6 and not any(tA[1:]) and not any(dA[1:])
                            phi6.add((tA[0], dA[0]))
                        if d in (1, 2):
                            J = [[K.zero(), K.mono(0)], [neg(K.mono(0)), K.zero()]]
                            Jinv = [[K.zero(), neg(K.mono(0))], [K.mono(0), K.zero()]]
                            iI = [[K.mono(K.m // 4), K.zero()], [K.zero(), K.mono(K.m // 4)]]
                            b12 &= (mm(K, mm(K, J, A2), Jinv) == B2t) and (B2f == A2)
                            sols = [Jinv, mm(K, iI, Jinv), mm(K, A2, Jinv), mm(K, iI, mm(K, A2, Jinv))]
                            # A sigma(X) = X B  <=>  A2 sigma(X) = X B2t (both sides times 2); sigma trivial here (cc = 1)
                            exact = cc == 1 and all(iszero(msub(mm(K, A2, msig(K, X, cc)), mm(K, X, B2t))) for X in sols)
                            indep = sp.Matrix([[v for row_ in X for e in row_ for v in e] for X in sols]).rank() == 4
                            ex12 &= exact and indep and n_true == 4
                        if b == gens[0] and fi == 0 and a == units[0] and (cu, ku) == LIFTS[N][0]:
                            X = [[K.mono(0), K.mono(1)], [K.zero(), K.mono(0)]]
                            Xinv = [[K.mono(0), neg(K.mono(1))], [K.zero(), K.mono(0)]]
                            Bp2 = mm(K, Xinv, mm(K, A2, msig(K, X, cc)))          # 2 B' = X^-1 (2A) sigma(X)
                            solved = iszero(msub(mm(K, A2, msig(K, X, cc)), mm(K, X, Bp2)))
                            deficient = 4 * K.n - rank_mod_p(assembled_rows(K, A2, Bp2, cc)) >= 1
                            ctrl.append((d, solved and deficient))
                    nul_true.add(tuple(row_t)); nul_fix.add(tuple(row_f))
    SUMMARY[N], NUL_FIX[N], RES[N], PHI6[N], CTRL[N], EXACT12[N], B12[N] = (divs, nul_true), nul_fix, res_ok, phi6, ctrl, ex12, b12
    print(f"N={N}: factors {divs}; nullities over Q (true lift) {sorted(nul_true)}; (map fixing i) {sorted(nul_fix)}; "
          f"(tr, det) of Phi^6 {sorted((str(p_), str(q_)) for p_, q_ in phi6)}; controls {ctrl}; {time.time() - T0:.0f} s", flush=True)

expect = {7: {(4, 0)}, 9: {(4, 0, 0)}, 14: {(4, 4, 0, 0)}, 18: {(4, 4, 0, 0, 0, 0)}}
ok["Proposition 11.6(b), first way: true lift, nullity 0 on every factor of level >= 3 (full rank mod 2^61 - 1) and exactly 4 on levels 1 and 2, all data and units"] = (
    all(SUMMARY[N][1] == expect[N] for N in LEVELS) and all(EXACT12.values()))
ok["Proof of Proposition 11.6(b), levels 1 and 2: on levels 1 and 2, psi_l(A) = J A J^-1 (true lift) and psi_l(A) = A (map fixing i), exactly"] = all(B12.values())
ok["Proposition 11.6(b), second way: the r-fold products have characteristic polynomials with nonzero resultant on every factor of level >= 3, zero on 1 and 2"] = all(RES.values())
ok["Proposition 11.6(c), the step: Phi^6 on the factor of level N has trace -5/8 (7, 14) or 1/8 (9, 18) and determinant 1, all 96 data"] = (
    PHI6[7] == {(Fr(-5, 8), Fr(1))} and PHI6[14] == {(Fr(-5, 8), Fr(1))} and PHI6[9] == {(Fr(1, 8), Fr(1))} and PHI6[18] == {(Fr(1, 8), Fr(1))})
ok["Proposition 11.6(b), controls: a planted solution is exact and the assembled matrix is deficient on every factor at every level"] = all(
    all(v for _, v in CTRL[N]) and len(CTRL[N]) == len(SUMMARY[N][0]) for N in LEVELS)
ok["Proposition 11.6(b), the map fixing i: the map that fixes i gives the same nullities on every factor"] = all(NUL_FIX[N] == expect[N] for N in LEVELS)

# Proposition 11.6(e): the reduction at level 9, true lift, M = J and M = 1 (valuations of 2R = valuations of R at 3)
N, l, (cu, ku) = 9, 3, LIFTS[9][0]
vals_J, vals_1, zero1 = set(), set(), True
for fi in range(8):
    for a in (1, 2, 4, 5, 7, 8):
        per = {}
        for d in (1, 3, 9):
            m = lcm(d, 4); K = field(m)
            F2, F2b = FRAMES2[m][fi]
            eu = ((m // 4) * cu + (m // d) * ku) % m
            ep = ((m // 4) * (-cu) + (m // d) * l * ku) % m
            diag = lambda e: [[K.mono(-a * e), K.zero()], [K.zero(), K.mono(a * e)]]
            A2, B2 = mm(K, F2, diag(eu)), mm(K, F2b, diag(ep))
            J = [[K.zero(), K.mono(0)], [neg(K.mono(0)), K.zero()]]
            per[d] = (K, msub(mm(K, A2, J), mm(K, J, B2)), msub(A2, B2))
        K1, RJ1, R11 = per[1]
        zero1 &= iszero(RJ1)
        mv = lambda K, R: min(v for v in (valuation_at(K, R[r][s], 3) for r in range(2) for s in range(2)) if v is not None)
        vals_J.add((mv(*per[9][:2]), mv(*per[3][:2])))
        vals_1.add(mv(K1, R11))
print("Proposition 11.6(e): least valuations (factor 9, factor 3) of the residual of M = J:", sorted((str(p_), str(q_)) for p_, q_ in vals_J),
      "| residual of M = 1 on the factor of level 1, least valuation:", sorted(str(v) for v in vals_1))
ok["Proposition 11.6(e): level 9, M = J: residual 0 on the factor of level 1, least valuations 1/6 (factor 9) and 1/2 (factor 3); M = 1: valuation 0 on level 1"] = (
    zero1 and vals_J == {(Fr(1, 6), Fr(1, 2))} and vals_1 == {Fr(0)})

ok = {k: bool(v) for k, v in ok.items()}
for k, v in ok.items(): print("HOLDS" if v else "FAILS", "-", k)
print(sum(ok.values()), "of", len(ok), f"in {time.time() - T0:.0f} s")
