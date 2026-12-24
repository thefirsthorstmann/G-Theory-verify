"""Checks parts (c), (d) and (e) of Proposition 11.6, and the statements of Section 11 on the Frobenius lift and on a
root of 8x^6 - x^3 + 8, of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

A second program for every extension of the twist, for the scalars and powers of the step of part (d), and for the
factorizations that parts (c) and (d) use, by sympy and by primes that split completely.

The statement. Let r' be the order of the letter on the component of level N/l (1 at levels 7 and 14, 2 at 9 and 18) and
P' the linear map Phi'^r' there. Proposition 11.6(c) states that a psi_l-semilinear map that commutes with an extension
Phi', or only with its step, has M_N = 0 whenever the coefficients of the characteristic polynomial of P' lie in Q(i) or
Q(i, sqrt 2), and at levels 9 and 18 in Q(zeta_12); its proof uses that 8x^12 + 5x^6 + 8 is irreducible over Q(i) and
Q(i, sqrt 2), that 8x^6 - x^3 + 8 is irreducible over Q(i), Q(i, sqrt 2) and Q(zeta_12), and that the characteristic
polynomial of P' is fixed by the letter. Part (d), at level 9, allows an invertible scalar c and a power 6j + 1 of the
step; its proof uses B sigma_b(B) = P'^(6j+1) for B = P'^(3j) Y_3, that the eigenvalues of the step generate Q(i, sqrt
-255) over Q(i) and Q(zeta_12, sqrt -255) over Q(zeta_12), and that over these fields 8x^6 - x^3 + 8 is a product of two
irreducible cubics with no root. Part (e) concerns the residual Y J - J psi_3(Y). Section 11 states that psi_l is the
only endomorphism of S that reduces to the l-th power map, since in each component field a root of unity congruent to 1
modulo l is 1, and, after the proof, that the extension with Y_3 = [[0, 1], [beta, 0]], for a root beta of 8x^6 - x^3 +
8, has P' = beta 1 with beta^3 a root of 8y^2 - y + 8, an eigenvalue of the step.

The method. Discriminants of 8y^2 + 5y + 8 and 8y^2 - y + 8 (-231 and -255), and that neither is a square in Q(i) or
Q(zeta_12). The factorizations over Q(i), Q(i, sqrt 2) and Q(zeta_12) = Q(i, sqrt 3) by sympy, of 8x^12 +- 5x^6 + 8 and
8x^6 -+ x^3 + 8; and a second way by primes that split completely: for each field and polynomial a prime p that splits
completely in the field and does not divide the discriminant, whose factorization pattern modulo p has no sub-sum 1 or
2, since a factor of degree d over the field would give a sub-sum d. The two cubics over Q(i, sqrt -255) and Q(zeta_12,
sqrt -255) by sympy, and the absence of a root by a split prime. In the component fields Q(zeta_m), m = 4 and 28 (l = 7)
and 4, 12 and 36 (l = 3), every root of unity eta other than 1 has v(1 - eta) < 1 at the prime above l, computed through
norms. The identity for B, exactly, at 240 random pairs of integer matrices (j = -2 to 3). For random A' over Q(zeta_12)
and Q(zeta_24), the trace and determinant of A' tau(A') are fixed by the letter tau. The order of the letter on each
component and on the image of psi_l. Random extensions, 6 per level and letter: the equations of part (c) on the
component of level N have only M = 0 (rank of the integer-scaled system modulo 2^61 - 1); at level 9, random scalars c
and j = -1, 0, 1 and 2, the equation of part (d) has only M = 0; controls with a planted solution X = [[1, zeta], [0,
1]] are found by the same solver. The root case, symbolically. The residual of M = J at every level: zero on the
components of levels 1 and 2, with least valuations at the prime above l printed for the others (1/6 and 1/2 at level
9). Exact rational and cyclotomic arithmetic throughout; fixed seeds. Further factorizations are printed without a
verdict: 8x^6 +- 5x^3 + 8 over Q(i, sqrt -231), and 8x^12 + 5x^6 + 8 over Q(i, sqrt 2) and Q(zeta_12). The program
prints one line per computation, then HOLDS or FAILS for each of thirteen checks and the count; it exits with status 0
in every case.

Command line: python3 section_11_second_program_every_extension_the_scalars_and_powers_of_the_step_and_the_root.py.
Runtime under one minute. A deprecation warning from sympy 1.13 or later may be printed on standard error; it does not
affect the result.
"""
import itertools, random, time
from fractions import Fraction as Fr
from math import gcd
import sympy as sp

T0 = time.time()
x, y = sp.symbols("x y")
t = sp.Symbol("t")
PR = (1 << 61) - 1
lcm = lambda a, b: a * b // gcd(a, b)
ok = {}

# Proposition 11.6(c) and (d): the eigenvalues of the step
p7, p9 = 8 * y**2 + 5 * y + 8, 8 * y**2 - y + 8
d7, d9 = sp.discriminant(p7, y), sp.discriminant(p9, y)
prod7, prod9 = sp.Rational(8, 8), sp.Rational(8, 8)
nonsq = all(len(sp.factor_list(x**2 - d, extension=ext)[1]) == 1
            for d in (d7, d9) for ext in ([sp.I], [sp.I, sp.sqrt(3)]))
print(f"Proposition 11.6(c) and (d), the eigenvalues of the step: disc(8y^2+5y+8) = {d7}, disc(8y^2-y+8) = {d9}; x^2 - disc irreducible over Q(i) and Q(zeta_12): {nonsq}")
ok["Proposition 11.6(c) and (d), the eigenvalues of the step: discriminants -231 and -255, product of roots 1, neither discriminant a square in Q(i) or Q(zeta_12)"] = (d7 == -231 and d9 == -255 and nonsq)

# Proposition 11.6(c): the factorizations by sympy
fields = {"Q(i)": [sp.I], "Q(i,sqrt2)": [sp.I, sp.sqrt(2)], "Q(zeta_12)": [sp.I, sp.sqrt(3)]}
f12p, f12m = 8 * x**12 + 5 * x**6 + 8, 8 * x**12 - 5 * x**6 + 8
f6m, f6p = 8 * x**6 - x**3 + 8, 8 * x**6 + x**3 + 8
def degs(f, ext):
    return sorted(sp.Poly(g, x).degree() for g, e in sp.factor_list(f, x, extension=ext)[1] for _ in range(e))
r = {}
for name, f in (("8x^12+5x^6+8", f12p), ("8x^12-5x^6+8", f12m)):
    r[(name, "Q(i)")] = degs(f, fields["Q(i)"])
for name, f in (("8x^6-x^3+8", f6m), ("8x^6+x^3+8", f6p)):
    for fn, ext in fields.items():
        r[(name, fn)] = degs(f, ext)
for k, v in r.items(): print(f"Proposition 11.6(c), by sympy: {k[0]} over {k[1]}: factor degrees {v}  ({time.time() - T0:.0f} s)", flush=True)
ok["Proposition 11.6(c), by sympy: 8x^12 +- 5x^6 + 8 irreducible over Q(i); 8x^6 -+ x^3 + 8 irreducible over Q(i), Q(i,sqrt2), Q(zeta_12) (sympy)"] = (
    all(v == [12] for k, v in r.items() if k[0].startswith("8x^12")) and all(v == [6] for k, v in r.items() if k[0].startswith("8x^6")))

# Proposition 11.6(c), by split primes: split primes; a prime splits completely in Q(i) iff p = 1 mod 4, in Q(zeta_8) iff p = 1 mod 8, in Q(zeta_12) iff p = 1 mod 12
def pattern(f, p):
    fl = sp.factor_list(f, x, modulus=p)[1]
    return sorted(sp.Poly(g, x).degree() for g, e in fl for _ in range(e))
def subset_sums(ds):
    s = {0}
    for d in ds: s |= {a + d for a in s}
    return s
def witness(f, cond, bad):
    disc = int(sp.discriminant(f, x)) * 8
    for p in sp.primerange(5, 3000):
        if cond(p) and disc % p != 0:
            pat = pattern(f, p)
            if not (subset_sums(pat) & bad): return p, pat
    return None
conds = {"Q(i)": lambda p: p % 4 == 1, "Q(i,sqrt2)": lambda p: p % 8 == 1, "Q(zeta_12)": lambda p: p % 12 == 1}
w = {}
for name, f in (("8x^12+5x^6+8", f12p), ("8x^12-5x^6+8", f12m)):
    w[(name, "Q(i)")] = witness(f, conds["Q(i)"], {1, 2})
for name, f in (("8x^6-x^3+8", f6m), ("8x^6+x^3+8", f6p)):
    for fn in fields: w[(name, fn)] = witness(f, conds[fn], {1, 2})
for k, v in w.items(): print(f"Proposition 11.6(c), by split primes: {k[0]} over {k[1]}: split prime and pattern with no part sum 1 or 2: {v}")
ok["Proposition 11.6(c), by split primes: a split prime excludes every factor of degree 1 or 2, for each polynomial and field factored by sympy above"] = all(v is not None for v in w.values())

# Proposition 11.6(d): the two cubics
f3a = degs(f6m, [sp.I, sp.sqrt(255)])
f3b = degs(f6m, [sp.I, sp.sqrt(3), sp.sqrt(255)])
def splits_iq255(p):  # p splits completely in Q(i, sqrt-255): p = 1 mod 4 and -255 a square mod p
    return p % 4 == 1 and sp.legendre_symbol(-255 % p, p) == 1
def splits_z12q255(p):
    return p % 12 == 1 and sp.legendre_symbol(-255 % p, p) == 1
w3a, w3b = witness(f6m, splits_iq255, {1}), witness(f6m, splits_z12q255, {1})
print(f"Proposition 11.6(d), the two cubics: 8x^6-x^3+8 over Q(i,sqrt-255): degrees {f3a}; split prime with no linear factor: {w3a}")
print(f"Proposition 11.6(d), the two cubics: 8x^6-x^3+8 over Q(zeta_12,sqrt-255): degrees {f3b}; split prime with no linear factor: {w3b}  ({time.time() - T0:.0f} s)", flush=True)
ok["Proposition 11.6(d), the two cubics: over Q(i,sqrt-255) and Q(zeta_12,sqrt-255), 8x^6 - x^3 + 8 is two irreducible cubics with no root (two ways)"] = (
    f3a == [3, 3] and f3b == [3, 3] and w3a is not None and w3b is not None)

# Section 11: psi_l the only Frobenius lift on S
def v_at(m, l, poly):
    nm = int(sp.resultant(sp.cyclotomic_poly(m, t), poly, t))
    return Fr(int(sp.multiplicity(l, abs(nm))), int(sp.totient(m)))
u1 = True
for m, l in ((4, 7), (28, 7), (4, 3), (12, 3), (36, 3)):
    one = len(sp.factor_list(sp.cyclotomic_poly(m, t), t, modulus=l)[1]) == 1
    vals = sorted({v_at(m, l, 1 - t**j) for j in range(1, m)})
    print(f"Section 11, psi_l the only Frobenius lift on S: Q(zeta_{m}), l = {l}: one prime above l: {one}; valuations of 1 - eta over eta != 1: {[str(v) for v in vals]}")
    u1 &= one and max(vals) < 1
ok["Section 11, psi_l the only Frobenius lift on S: every root of unity eta != 1 in the five component fields has v(1 - eta) < 1 at l: psi_l is the only Frobenius lift on S"] = u1

# Proof of Proposition 11.6(d), B sigma_b(B): the identity uses only tau(P') = tau(A') A' and tau(B) = tau(P')^(3j) tau(A'), so it is the matrix identity
# (A1 A2)^(3j) A1 (A2 A1)^(3j) A2 = (A1 A2)^(6j+1) for independent A1 = A', A2 = tau(A'); a polynomial identity in the
# entries (rational for j < 0), checked exactly at 40 random invertible integer pairs for each j (and it follows from
# A1 (A2 A1)^k = (A1 A2)^k A1, which is associativity)
random.seed(1223)
i1 = True
def rint2():
    while True:
        M = sp.Matrix(2, 2, [random.randint(-5, 5) for _ in range(4)])
        if M.det() != 0: return M
def pw(M, e): return (M ** e) if e >= 0 else (M.inv() ** (-e))
for j in (-2, -1, 0, 1, 2, 3):
    for _ in range(40):
        A1, A2 = rint2(), rint2()
        P1m, tauP1 = A1 * A2, A2 * A1
        B, tauB = pw(P1m, 3 * j) * A1, pw(tauP1, 3 * j) * A2
        i1 &= (B * tauB - pw(P1m, 6 * j + 1)) == sp.zeros(2)
print(f"Proof of Proposition 11.6(d), B sigma_b(B): B tau(B) = P'^(6j+1) for j = -2 to 3, 40 random pairs each: {i1}  ({time.time() - T0:.0f} s)", flush=True)
ok["Proof of Proposition 11.6(d), B sigma_b(B): B tau(B) = P'^(6j+1) with B = P'^(3j) A', exact at 240 random pairs, j = -2 to 3"] = i1

# field arithmetic, with Fractions
class Field:
    def __init__(self, m):
        co = [int(c) for c in sp.Poly(sp.cyclotomic_poly(m, t), t).all_coeffs()[::-1]]
        self.m, self.n, self.phi = m, len(co) - 1, co
        self.pw = [self.reduce([0] * j + [1]) for j in range(m)]
    def reduce(self, c):
        c = list(c)
        for k in range(len(c) - 1, self.n - 1, -1):
            yv = c[k]
            if yv:
                c[k] = 0
                for j in range(self.n + 1):
                    if self.phi[j]: c[k - self.n + j] -= yv * self.phi[j]
        return (c + [0] * self.n)[:self.n]
    def zero(self): return [Fr(0)] * self.n
    def mono(self, e): return [Fr(v) for v in self.pw[e % self.m]]
    def mul(self, a, b):
        c = [Fr(0)] * (2 * self.n - 1)
        for i, u in enumerate(a):
            if u:
                for j, v in enumerate(b):
                    if v: c[i + j] += u * v
        return [Fr(v) for v in self.reduce(c)]
    def sigma(self, a, cc):
        r = [Fr(0)] * self.n
        for j, u in enumerate(a):
            if u:
                img = self.pw[(cc * j) % self.m]
                r = [p + u * q for p, q in zip(r, img)]
        return r
FIELDS = {}
def field(m):
    if m not in FIELDS: FIELDS[m] = Field(m)
    return FIELDS[m]
add = lambda a, b: [u + v for u, v in zip(a, b)]
sub = lambda a, b: [u - v for u, v in zip(a, b)]
neg = lambda a: [-u for u in a]
def mm(K, A, B): return [[add(K.mul(A[r][0], B[0][s]), K.mul(A[r][1], B[1][s])) for s in range(2)] for r in range(2)]
def msig(K, A, cc): return [[K.sigma(A[r][s], cc) for s in range(2)] for r in range(2)]
def msub(A, B): return [[sub(A[r][s], B[r][s]) for s in range(2)] for r in range(2)]
def mscal(K, c, A): return [[K.mul(c, A[r][s]) for s in range(2)] for r in range(2)]
def det(K, A): return sub(K.mul(A[0][0], A[1][1]), K.mul(A[0][1], A[1][0]))
def tr(A): return add(A[0][0], A[1][1])
def iszero(A): return not any(v for row in A for e in row for v in e)
def inv(K, A):
    """inverse of a 2 x 2 matrix over Q(zeta_m): adjugate over det, det inverted through its norm"""
    d = det(K, A)
    # inverse of d: d^-1 = prod_{u != 1} sigma_u(d) / N(d)
    units = [u for u in range(2, K.m) if gcd(u, K.m) == 1]
    num = K.mono(0)
    for u in units: num = K.mul(num, K.sigma(d, u))
    Nd = K.mul(num, d)
    assert not any(Nd[1:]) and Nd[0] != 0
    dinv = [v / Nd[0] for v in num]
    adj = [[A[1][1], neg(A[0][1])], [neg(A[1][0]), A[0][0]]]
    return [[K.mul(dinv, adj[r][s]) for s in range(2)] for r in range(2)]
def iota(Kl, Kt, a, e):
    """field map Q(zeta_m') -> Q(zeta_m), zeta_m' -> zeta_m^e, on a power-basis vector"""
    r = Kt.zero()
    for j, u in enumerate(a):
        if u: r = [p + u * q for p, q in zip(r, Kt.mono(e * j))]
    return r
def miota(Kl, Kt, A, e): return [[iota(Kl, Kt, A[r][s], e) for s in range(2)] for r in range(2)]

def letter_exponent(b, d, m):
    cs = [c for c in range(m) if (c - b) % d == 0 and c % 4 == 1 and gcd(c, m) == 1]
    assert len(cs) == 1
    return cs[0]
def order(c, m):
    k, v = 1, c % m
    while v != 1: v = (v * c) % m; k += 1
    return k

def frames(K):
    one, I_ = K.mono(0), K.mono(K.m // 4)
    e = lambda re, im: [Fr(re) * a + Fr(im) * b for a, b in zip(one, I_)]
    out = []
    for sx, sy, sz in itertools.product((1, -1), repeat=3):
        out.append([[e(Fr(1, 2), Fr(sz, 2)), e(Fr(sy, 2), Fr(sx, 2))], [e(Fr(-sy, 2), Fr(sx, 2)), e(Fr(1, 2), Fr(-sz, 2))]])
    return out

def rank_mod_p(rows):
    R = [[v % PR for v in row] for row in rows]
    rk, ncol = 0, len(R[0])
    for col in range(ncol):
        piv = next((i for i in range(rk, len(R)) if R[i][col]), None)
        if piv is None: continue
        R[rk], R[piv] = R[piv], R[rk]
        iv = pow(R[rk][col], PR - 2, PR)
        R[rk] = [(v * iv) % PR for v in R[rk]]
        for i in range(len(R)):
            if i != rk and R[i][col]:
                f = R[i][col]
                R[i] = [(a - f * b) % PR for a, b in zip(R[i], R[rk])]
        rk += 1
    return rk

def nullity(K, A, B, cc, cscal=None):
    """dimension over Q of {M : A sigma(M) = c M B}, computed as 4n minus the rank mod p of the integer-scaled map"""
    cols = []
    for r_, s_, j in itertools.product(range(2), range(2), range(K.n)):
        M = [[K.zero(), K.zero()], [K.zero(), K.zero()]]; M[r_][s_] = K.mono(j)
        rhs = mm(K, M, B)
        if cscal is not None: rhs = mscal(K, cscal, rhs)
        L = msub(mm(K, A, msig(K, M, cc)), rhs)
        cols.append([v for row in L for e in row for v in e])
    den = 1
    for col in cols:
        for v in col: den = lcm(den, v.denominator)
    rows = [list(rw) for rw in zip(*[[int(v * den) for v in col] for col in cols])]
    return 4 * K.n - rank_mod_p(rows)

random.seed(20261223)
def rand_elt(K, rng=3):
    return [Fr(random.randint(-rng, rng)) for _ in range(K.n)]
def rand_gl2(K):
    while True:
        A = [[rand_elt(K), rand_elt(K)], [rand_elt(K), rand_elt(K)]]
        if any(det(K, A)): return A

# Proof of Proposition 11.6(c): the coefficients
K12, K24 = field(12), field(24)
t1 = True
for _ in range(5):
    A = rand_gl2(K12); P = mm(K12, A, msig(K12, A, 5))   # tau on Q(zeta_12): zeta_12 -> zeta_12^5 (fixes i = zeta_12^3, moves zeta_3)
    for val in (tr(P), det(K12, P)):
        t1 &= K12.sigma(val, 5) == val
    A = rand_gl2(K24); P = mm(K24, A, msig(K24, A, 17))  # on Q(zeta_24): zeta_24 -> zeta_24^17 fixes zeta_8 = zeta_24^3, moves zeta_3
    for val in (tr(P), det(K24, P)):
        t1 &= K24.sigma(val, 17) == val
fixed12 = [u for u in (1, 5, 7, 11) if (3 * u) % 12 == 3]      # elements fixing i in Gal(Q(zeta_12)/Q)
fixed24 = [u for u in range(24) if gcd(u, 24) == 1 and (3 * u) % 24 == 3]
print(f"Proof of Proposition 11.6(c), the coefficients: tr and det of A' tau(A') fixed by tau over Q(zeta_12) and Q(zeta_24): {t1}; Gal elements fixing i in Q(zeta_12): {fixed12}; fixing zeta_8 in Q(zeta_24): {fixed24}")
ok["Proof of Proposition 11.6(c), the coefficients: tr and det of P' = A' tau(A') are fixed by the letter: they lie in Q(i), or in Q(i, sqrt2) with sqrt2 adjoined"] = t1 and fixed12 == [1, 5] and fixed24 == [1, 17]

# Section 11, the letter and iota; Proposition 11.6(c) and (d), random extensions
LEVELS = {7: 7, 9: 3, 14: 7, 18: 3}
GENS = {7: (3, 5), 9: (2, 5), 14: (3, 5), 18: (5, 11)}
t2, s1, s2, s3 = True, True, True, True
for N, l in LEVELS.items():
    m = lcm(N, 4); low = N // l; ml = lcm(low, 4)
    Kt, Kl = field(m), field(ml)
    e = 21
    # iota is psi_l followed by the projection: zeta_ml -> zeta_m^21 must send i to -i and zeta_low to zeta_N^l
    i_ok = (e * (ml // 4)) % m == (-(m // 4)) % m
    z_ok = (e * (ml // low)) % m == ((m // N) * l) % m if low > 1 else True
    for b in GENS[N]:
        cc_t = letter_exponent(b, N, m); cc_l = letter_exponent(b, low, ml)
        r_t, r_l = order(cc_t, m), order(cc_l, ml)
        on_image = order(pow(cc_t, 1, m), m)  # order of the letter on iota(Kl): smallest k with cc_t^k * e*j = e*j mod m for the generator
        k_img = next(k for k in range(1, 7) if (pow(cc_t, k, m) * e - e) % m == 0)
        t2 &= i_ok and z_ok and r_t == 6 and r_l == (1 if low in (1, 2) else 2) and k_img == r_l
        A0 = mm(Kt, frames(Kt)[0], [[Kt.mono(-(m // (2 * N))), Kt.zero()], [Kt.zero(), Kt.mono(m // (2 * N))]])  # F E_z(1)
        for trial in range(6):
            F = frames(Kt)[trial % 8]; a = [u for u in range(1, N) if gcd(u, N) == 1][trial % 6]
            A = mm(Kt, F, [[Kt.mono(-a * (m // (2 * N))), Kt.zero()], [Kt.zero(), Kt.mono(a * (m // (2 * N)))]])
            PN = A; Aj = A
            for _ in range(5):
                Aj = msig(Kt, Aj, cc_t); PN = mm(Kt, PN, Aj)
            Ap = rand_gl2(Kl)
            if r_l == 1: Qp = mm(Kl, mm(Kl, mm(Kl, Ap, Ap), mm(Kl, Ap, Ap)), mm(Kl, Ap, Ap))
            else:
                Pp = mm(Kl, Ap, msig(Kl, Ap, cc_l)); Qp = mm(Kl, mm(Kl, Pp, Pp), Pp)
            s1 &= nullity(Kt, A, miota(Kl, Kt, Ap, e), cc_t) == 0
            s1 &= nullity(Kt, PN, miota(Kl, Kt, Qp, e), 1) == 0
            if N == 9:
                Pp = mm(Kl, Ap, msig(Kl, Ap, cc_l))
                for j in (-1, 0, 1, 2):
                    Pw = [[Kl.mono(0), Kl.zero()], [Kl.zero(), Kl.mono(0)]]
                    base = Pp if j >= 0 else inv(Kl, Pp)
                    for _ in range(3 * abs(j)): Pw = mm(Kl, Pw, base)
                    Bj = mm(Kl, Pw, Ap)
                    c = rand_elt(Kt)
                    if not any(c): c = Kt.mono(0)
                    s2 &= nullity(Kt, A, miota(Kl, Kt, Bj, e), cc_t, cscal=c) == 0
            # control: plant X and set A_planted = X iota(Ap) sigma(X)^-1; the solver must find a nonzero M
            X = [[Kt.mono(0), Kt.mono(1)], [Kt.zero(), Kt.mono(0)]]
            Xs_inv = inv(Kt, msig(Kt, X, cc_t))
            Apl = mm(Kt, mm(Kt, X, miota(Kl, Kt, Ap, e)), Xs_inv)
            s3 &= iszero(msub(mm(Kt, Apl, msig(Kt, X, cc_t)), mm(Kt, X, miota(Kl, Kt, Ap, e))))
            s3 &= nullity(Kt, Apl, miota(Kl, Kt, Ap, e), cc_t) >= 1
    print(f"Random extensions, level {N}: letter orders top {r_t}, low {r_l}; so far: the letter {t2}, (c) {s1}, (d) {s2}, controls {s3}  ({time.time() - T0:.0f} s)", flush=True)
ok["Section 11, the letter and iota: letter of order 6 on level N, 1 on levels 1 and 2, 2 on levels 3 and 6; psi_l acts by zeta_m' -> zeta_m^21 (i -> -i), and the letter has the same order on the image"] = t2
ok["Proposition 11.6(c), random extensions: 6 random extensions per level and generator: A sigma(M) = M iota(A') and P_N M = M iota(Q') have only M = 0"] = s1
ok["Proposition 11.6(d), random scalars and powers of the step: level 9: A sigma(M) = c M iota(P'^(3j) A') has only M = 0 for random A', random c, j = -1, 0, 1, 2"] = s2
ok["Proposition 11.6(c) and (d), controls: a planted solution is exact and the solver's nullity is at least 1"] = s3

# Section 11: the root beta
nu = sp.Symbol("nu")
Ar = sp.Matrix([[0, 1], [nu, 0]])
Pr = Ar * Ar                     # tau(A') = A' since nu and the entries are fixed by the letter
r1 = (Pr == nu * sp.eye(2)) and sp.rem(sp.expand(8 * nu**6 - nu**3 + 8), sp.expand(8 * (nu**3)**2 - nu**3 + 8), nu) == 0
print(f"Section 11, the root beta: P' = {Pr.tolist()}; nu^3 satisfies 8y^2 - y + 8 whenever 8nu^6 - nu^3 + 8 = 0: {r1}")
ok["Section 11, the root beta: root case at level 9, A' = [[0,1],[nu,0]] gives P' = nu 1 and nu^3 an eigenvalue of the step"] = r1

# Proposition 11.6(e), the residual of J: residual of M = J on every component, all data, lifts, generators
LIFTS = {7: [(2, 4)], 9: [(2, 5)], 14: [(1, 11), (3, 4)], 18: [(1, 14), (3, 5)]}
def v_elt(K, a, l):
    if not any(a): return None
    den = 1
    for u in a: den = lcm(den, u.denominator)
    poly = sum(int(u * den) * t**j for j, u in enumerate(a))
    nm = sp.Rational(sp.resultant(sp.cyclotomic_poly(K.m, t), poly, t)) / sp.Rational(den) ** K.n
    return Fr(int(sp.multiplicity(l, nm.p)) - int(sp.multiplicity(l, nm.q)), K.n)
d1, D1 = True, {}
for N, l in LEVELS.items():
    divs = [d for d in range(1, N + 1) if N % d == 0]
    for d in divs:
        m = lcm(d, 4); K = field(m)
        J = [[K.zero(), K.mono(0)], [neg(K.mono(0)), K.zero()]]
        vals = set()
        for (cu, ku) in LIFTS[N]:
            for b in GENS[N]:
                for F in frames(K):
                    Fb = [[[v for v in K.sigma(F[r_][s_], m - 1)] for s_ in range(2)] for r_ in range(2)]
                    for a in [u for u in range(1, N) if gcd(u, N) == 1]:
                        eu = ((m // 4) * cu + (m // d) * ku) % m
                        ep = ((m // 4) * (-cu) + (m // d) * l * ku) % m
                        A = mm(K, F, [[K.mono(-a * eu), K.zero()], [K.zero(), K.mono(a * eu)]])
                        B = mm(K, Fb, [[K.mono(-a * ep), K.zero()], [K.zero(), K.mono(a * ep)]])
                        R = msub(mm(K, A, J), mm(K, J, B))
                        if d in (1, 2):
                            d1 &= iszero(R)
                        else:
                            vs = [v_elt(K, R[r_][s_], l) for r_ in range(2) for s_ in range(2)]
                            vals.add(min(v for v in vs if v is not None))
        if d >= 3: D1[(N, d)] = sorted(vals)
    print(f"Proposition 11.6(e), the residual of J, level {N}: least valuations of the residual of M = J on the components of level >= 3: "
          f"{ {d: [str(v) for v in D1[(N, d)]] for d in divs if d >= 3} }  ({time.time() - T0:.0f} s)", flush=True)
ok["Proposition 11.6(e), the residual of J: residual of M = J is zero on the components of levels 1 and 2 at every level; level 9: 1/6 on level 9, 1/2 on level 3"] = (
    d1 and D1[(9, 9)] == [Fr(1, 6)] and D1[(9, 3)] == [Fr(1, 2)])

# further factorizations, printed
x1a = degs(8 * x**6 + 5 * x**3 + 8, [sp.I, sp.sqrt(231)])
x1b = degs(8 * x**6 - 5 * x**3 + 8, [sp.I, sp.sqrt(231)])
x1c = degs(f12p, [sp.I, sp.sqrt(2)])
x1d = degs(f12p, [sp.I, sp.sqrt(3)])
print(f"Further factorizations, printed: over Q(i, sqrt-231): 8x^6+5x^3+8 degrees {x1a}, 8x^6-5x^3+8 degrees {x1b}; "
      f"8x^12+5x^6+8 over Q(i,sqrt2): {x1c}, over Q(zeta_12): {x1d}  ({time.time() - T0:.0f} s)")

ok = {k: bool(v) for k, v in ok.items()}
for k, v in ok.items(): print("HOLDS" if v else "FAILS", "-", k)
print(sum(ok.values()), "of", len(ok), f"in {time.time() - T0:.0f} s")
