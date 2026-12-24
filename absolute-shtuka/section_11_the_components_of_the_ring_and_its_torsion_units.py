"""Checks the statements of Section 11 on the components of S (x) Q and the units of the torsion extension, and parts
(b) and (d) of Proposition 11.6, of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

It checks the decomposition of S (x) Q into fields, the field fixed by the letter, and the torsion units of S at levels
7, 14 and 18.

The statement. Section 11 states that, since 4 does not divide N at the admitted levels, S (x) Q = Q(i)[T]/(T^N - 1) is
the product of the fields Q(zeta_d, i) over the divisors d of N. Proposition 11.6(d) uses that the field fixed by the
letter on the component of level N, Q(zeta_28) at levels 7 and 14 and Q(zeta_36) at 9 and 18, is Q(i), so that the norm
of a scalar lies in Q(i). The torsion extension of Section 11 writes the axial rotation with a unit u = i^c T^k whose
component of level N is zeta_2N, and Proposition 11.6(b) is stated for these units. At level 7 the torsion units of S
are exactly the 28 elements i^c T^k. At levels 14 and 18, where e = (1 + T^(N/2))/2 is an idempotent of S, S has further
torsion units, such as u' = e + (1 - e)(-i T^k0) with -i T^k0 = -i T^4 at level 14 and -i T^5 at level 18, whose
component of level N is zeta_2N; for u' the equation of Proposition 11.6(b) has nonzero solutions on components of level
at least 3, while for the units i^c T^k it has none.

The method. Exact arithmetic. The cyclotomic polynomials Phi_d of the divisors d of N are irreducible over Q(i) (sympy).
The letter sigma_c on Q(zeta_m), as a matrix on the power basis, has a fixed space of dimension 2 containing i (sympy
null space). At level 7 the pairs of roots of unity on the components of levels 1 and 7 that come from S are found by
testing whether the element of S (x) Q with these components lies in S, that is whether (x_1 - i^c')/7 lies in Z[1/2,
i]. At levels 14 and 18 the idempotent e is checked modulo T^N - 1, and the components of u' in each component field.
For u', for the eight third turns and both letters, the nullity over Q of M -> Y_d sigma_b(M) - M psi_l(Y)_d on the
component of level 7 at level 14 and on those of levels 3 and 9 at level 18 is computed by exact Gaussian elimination
over Q (with Y = F there); as a control the same maps for the units i T^11 and -i T^5 have nullity 0. The program prints
one line per computation, then HOLDS or FAILS for each of six checks and the count; it exits with status 0 in every
case.

Command line: python3 section_11_the_components_of_the_ring_and_its_torsion_units.py. Runtime under half a minute.
"""
import re, itertools, time
from fractions import Fraction as Fr
from math import gcd
import sympy as sp

t0 = time.time()
x, t = sp.symbols("x t")
ok = {}

# Section 11: the components
q1 = True
for N in (7, 9, 14, 18):
    for d in [d for d in range(1, N + 1) if N % d == 0]:
        fl = sp.factor_list(sp.cyclotomic_poly(d, x), x, extension=sp.I)[1]
        q1 &= len(fl) == 1 and fl[0][1] == 1
print("Section 11, the components: Phi_d irreducible over Q(i) for every divisor d of 7, 9, 14, 18:", q1)
ok["Section 11, the components: S (x) Q is the product of the fields Q(zeta_d, i) over the divisors d of N"] = q1


class Field:
    """Q(zeta_m) on the power basis 1, t, ..., t^(n-1), t = zeta_m, exact."""
    def __init__(self, m):
        self.m = m
        self.n = int(sp.totient(m))
        self.phi = [Fr(int(c)) for c in sp.Poly(sp.cyclotomic_poly(m, t), t).all_coeffs()[::-1]]
        self.pw = [self.red([Fr(0)] * e + [Fr(1)]) for e in range(m)]

    def red(self, c):
        c = list(c) + [Fr(0)] * max(0, self.n - len(c))
        for k in range(len(c) - 1, self.n - 1, -1):
            q = c[k]
            if q:
                for j in range(self.n + 1):
                    c[k - self.n + j] -= q * self.phi[j]
        return c[:self.n]

    def mul(self, a, b):
        c = [Fr(0)] * (2 * self.n - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        c[i + j] += ai * bj
        return self.red(c)

    def terms(self, ts):
        v = [Fr(0)] * self.n
        for co, e in ts:
            p = self.pw[e % self.m]
            for j in range(self.n):
                v[j] += co * p[j]
        return v

    def sig(self, a, c):
        v = [Fr(0)] * self.n
        for j, aj in enumerate(a):
            if aj:
                p = self.pw[(c * j) % self.m]
                for k in range(self.n):
                    v[k] += aj * p[k]
        return v


def add(a, b): return [p + q for p, q in zip(a, b)]
def sub(a, b): return [p - q for p, q in zip(a, b)]
def mm(K, A, B): return [[add(K.mul(A[i][0], B[0][j]), K.mul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]


def rank(rows):
    R = [r[:] for r in rows]
    rk = 0
    for col in range(len(R[0])):
        piv = next((i for i in range(rk, len(R)) if R[i][col] != 0), None)
        if piv is None:
            continue
        R[rk], R[piv] = R[piv], R[rk]
        pv = R[rk][col]
        for i in range(len(R)):
            if i != rk and R[i][col] != 0:
                f = R[i][col] / pv
                R[i] = [a - f * b for a, b in zip(R[i], R[rk])]
        rk += 1
    return rk


# Proposition 11.6(d): the field fixed by the letter
q2 = True
for N, b_list in ((7, (3, 5)), (14, (3, 5)), (9, (2, 5)), (18, (5, 11))):
    m = N * 4 // gcd(N, 4)
    K = Field(m)
    for b in b_list:
        c = next(c for c in range(m) if (c - b) % N == 0 and c % 4 == 1 and gcd(c, m) == 1)
        cols = [K.sig(K.pw[j], c) for j in range(K.n)]
        Mat = sp.Matrix(K.n, K.n, lambda r, s: cols[s][r])
        fixed = (Mat - sp.eye(K.n)).nullspace()
        iv = K.pw[m // 4]
        i_fixed = K.sig(iv, c) == iv
        q2 &= len(fixed) == 2 and i_fixed
        print(f"Proposition 11.6(d), the field fixed by the letter: level {N}, b = {b}: sigma_c with c = {c} on Q(zeta_{m}); fixed subspace of dimension {len(fixed)}; i fixed: {i_fixed}")
ok["Proposition 11.6(d), the field fixed by the letter: the field fixed by the letter on the component of level N is Q(i) at all four levels"] = q2


# Section 11: the torsion units at level 7
def in_Z_half_i(z):
    z = sp.expand(z)
    for v in (sp.re(z), sp.im(z)):
        q = sp.Rational(v).q
        while q % 2 == 0:
            q //= 2
        if q != 1:
            return False
    return True


inS = [(c1, c2, k) for c1 in range(4) for c2 in range(4) for k in range(7) if in_Z_half_i((sp.I**c1 - sp.I**c2) / 7)]
e0 = len(inS) == 28 and all(c1 == c2 for c1, c2, _ in inS)
print(f"Section 11, the torsion units at level 7: level 7: pairs of roots of unity on the components of levels 1 and 7 that come from S: {len(inS)} of 112, "
      f"all with equal powers of i: {all(c1 == c2 for c1, c2, _ in inS)}")
ok["Section 11, the torsion units at level 7: at level 7 the torsion units of S are exactly the 28 elements i^c T^k"] = e0

# a further torsion unit at levels 14 and 18
e1 = True
for N, k0 in ((14, 4), (18, 5)):
    h = N // 2
    TT = sp.Symbol("T")
    e = sp.Poly((1 + TT**h) / 2, TT, domain="QQ")
    idem = sp.rem(e * e - e, sp.Poly(TT**N - 1, TT)).is_zero
    # u' = e + (1 - e)(-i T^k0) as terms (coeff, power of i, power of T)
    up = [(Fr(1, 2), 0, 0), (Fr(1, 2), 0, h), (Fr(-1, 2), 1, k0), (Fr(1, 2), 1, h + k0)]
    divs = [d for d in range(1, N + 1) if N % d == 0]
    vals, roots_ok, top_ok, low_ok = {}, True, True, True
    for d in divs:
        m = d * 4 // gcd(d, 4)
        K = Field(m)
        v = K.terms([(co, p * (m // 4) + q * (m // d)) for co, p, q in up])
        vals[d] = v
        e_pw = next((j for j in range(m) if K.pw[j] == v), None)          # v is a power of zeta_m
        roots_ok &= e_pw is not None and (2 * N) % (m // gcd(m, e_pw) if e_pw else 1) == 0
        if d == N:
            top_ok = v == K.pw[m // (2 * N)]
        if h % d == 0:
            low_ok &= v == K.pw[0]
    differs = True
    for cc in range(4):
        for kk in range(N):
            same_all = True
            for d in divs:
                m = d * 4 // gcd(d, 4)
                K = Field(m)
                if K.terms([(Fr(1), cc * (m // 4) + kk * (m // d))]) != vals[d]:
                    same_all = False
                    break
            if same_all:
                differs = False
    print(f"A further torsion unit at levels 14 and 18: level {N}: e = (1 + T^{h})/2 idempotent: {idem}; u' = e + (1 - e)(-i T^{k0}): components are 2N-th roots "
          f"of unity: {roots_ok}; component zeta_{2*N} on level {N}: {top_ok}; component 1 on the levels dividing {h}: {low_ok}; "
          f"differs from every i^c T^k: {differs}")
    e1 &= idem and roots_ok and top_ok and low_ok and differs
ok["A further torsion unit at levels 14 and 18: at levels 14 and 18, u' is a torsion unit of S with component zeta_2N on level N, not of the form i^c T^k"] = e1

# Proposition 11.6(b) with the further unit, and the control
F_list = [(sx, sy, sz) for sx in (1, -1) for sy in (1, -1) for sz in (1, -1)]


def Y_terms(s, cu, ku, a):
    sx, sy, sz = s
    h = Fr(1, 2)
    Fm = [[[(h, 0, 0), (h * sz, 1, 0)], [(h * sy, 0, 0), (h * sx, 1, 0)]],
          [[(-h * sy, 0, 0), (h * sx, 1, 0)], [(h, 0, 0), (-h * sz, 1, 0)]]]
    D = [(-a * cu, -a * ku), (a * cu, a * ku)]
    return [[[(co, p + D[col][0], q + D[col][1]) for co, p, q in Fm[r][col]] for col in range(2)] for r in range(2)]


def at(K, d, Yt, l=None):
    m = K.m
    if l is None:
        return [[K.terms([(co, p * (m // 4) + q * (m // d)) for co, p, q in Yt[r][c]]) for c in range(2)] for r in range(2)]
    return [[K.terms([(co, -p * (m // 4) + l * q * (m // d)) for co, p, q in Yt[r][c]]) for c in range(2)] for r in range(2)]


def nullity(l, d, b, Yt):
    m = d * 4 // gcd(d, 4)
    K = Field(m)
    c = next(c for c in range(m) if (c - b) % d == 0 and c % 4 == 1 and gcd(c, m) == 1)
    Yd, Bd = at(K, d, Yt), at(K, d, Yt, l)
    zero = [Fr(0)] * K.n
    cols = []
    for r, s_, j in itertools.product(range(2), range(2), range(K.n)):
        M = [[zero, zero], [zero, zero]]
        M[r][s_] = K.pw[j]
        Ms = [[K.sig(M[i][k], c) for k in range(2)] for i in range(2)]
        L, R = mm(K, Yd, Ms), mm(K, M, Bd)
        cols.append([v for i in range(2) for k in range(2) for v in sub(L[i][k], R[i][k])])
    return 4 * K.n - rank([list(r) for r in zip(*cols)]), 4 * K.n


gens = {14: (3, 5), 18: (5, 11)}
e2, e3 = True, True
for N, l, comps, ctrl in ((14, 7, (7,), (1, 11)), (18, 3, (3, 9), (3, 5))):
    for d in comps:
        nul_u, nul_c = {}, {}
        for s in F_list:
            for b in gens[N]:
                nl, tot = nullity(l, d, b, Y_terms(s, 0, 0, 1))
                nul_u[nl] = nul_u.get(nl, 0) + 1
                nl2, _ = nullity(l, d, b, Y_terms(s, ctrl[0], ctrl[1], 1))
                nul_c[nl2] = nul_c.get(nl2, 0) + 1
        print(f"Proposition 11.6(b) with the further unit: level {N}, component {d}, unit u' (Y = F there), {tot} unknowns over Q: nullity -> number of (frame, letter): {nul_u}")
        print(f"Proposition 11.6(b), control: level {N}, component {d}, control u = i^{ctrl[0]} T^{ctrl[1]}, starting unit 1: nullity -> number: {nul_c}")
        e2 &= min(nul_u) > 0
        e3 &= set(nul_c) == {0}
ok["Proposition 11.6(b) with the further unit: for u', the equation of (b) has nonzero solutions on component 7 at level 14 and on components 3 and 9 at level 18"] = e2
ok["Proposition 11.6(b), control: control, for the units i^c T^k the same equations have only M = 0"] = e3

ok = {k: bool(v) for k, v in ok.items()}
for k, v in ok.items():
    print("HOLDS" if v else "FAILS", "-", k)
print(sum(ok.values()), "of", len(ok), f"in {time.time() - t0:.0f} s")
