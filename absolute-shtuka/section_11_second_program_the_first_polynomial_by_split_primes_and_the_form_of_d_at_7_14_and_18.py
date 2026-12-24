"""Checks Proposition 11.6(c) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

It checks by primes that split completely that 8x^12 + 5x^6 + 8 has no factor of degree 1 or 2 over Q(i, sqrt 2), and it
computes two tests of the form of part (d) at levels 7, 14 and 18, which Section 11 leaves open.

The statement. Proposition 11.6(c) uses that 8x^12 + 5x^6 + 8 is irreducible over Q(i) and Q(i, sqrt 2): a nonzero M_N
would need a root of it of degree at most 2 over the field of the coefficients. A factor of degree d over a field K
gives, modulo a prime p that splits completely in K and does not divide the discriminant, factors whose degrees sum to
d; so a prime whose pattern has no sub-sum 1 or 2 excludes every factor of degree 1 or 2 over K. Section 11 leaves open
the form of part (d), commutation up to a scalar and a power of the step, at levels 7, 14 and 18. At levels 7 and 14 a
nonzero solution of that form would need a root of 8x^6 + 5x^3 + 8 or 8x^6 - 5x^3 + 8 in Q(i, sqrt -231).

The method. Factorization modulo p by sympy. The first check finds, for 8x^12 + 5x^6 + 8 and 8x^12 - 5x^6 + 8 over Q(i,
sqrt 2) (p = 1 mod 8) and over Q(zeta_12) (p = 1 mod 12), a split prime prime to the discriminant whose pattern has no
sub-sum 1 or 2. The second finds, for 8x^6 +- 5x^3 + 8, a prime that splits completely in Q(i, sqrt -231) (p = 1 mod 4
and -231 a square modulo p) with no linear factor. The third takes random extensions over the field of the component of
level N/l, random scalars c of the component of level N and j = -1, 0, 1 and 2, and finds that A sigma_b(M) = c M
iota(B) on the component of level N has only M = 0 at levels 7, 14 and 18 (B = A'^(6j+1) at 7 and 14, B = P'^(3j) A' at
18; rank of the integer-scaled system modulo 2^61 - 1, exact rational arithmetic in Q(zeta_m), fixed seed); controls
with a planted solution are found by the same solver. The second and third checks bear on the open question; no
statement of the paper rests on them. The program prints one line per computation, then HOLDS or FAILS for each of the
three checks and the count; it exits with status 0 in every case.

Command line: python3
section_11_second_program_the_first_polynomial_by_split_primes_and_the_form_of_d_at_7_14_and_18.py. Runtime under half a
minute. A deprecation warning from sympy 1.13 or later may be printed on standard error; it does not affect the result.
"""
import itertools, random, time
from fractions import Fraction as Fr
from math import gcd
import sympy as sp

T0 = time.time()
x, t = sp.symbols("x t")
PR = (1 << 61) - 1
lcm = lambda a, b: a * b // gcd(a, b)
ok = {}

def pattern(f, p):
    return sorted(sp.Poly(g, x).degree() for g, e in sp.factor_list(f, x, modulus=p)[1] for _ in range(e))
def subset_sums(ds):
    s = {0}
    for d in ds: s |= {a + d for a in s}
    return s
def witness(f, cond, bad, top=5000):
    disc = int(sp.discriminant(f, x)) * 8
    for p in sp.primerange(5, top):
        if cond(p) and disc % p != 0:
            pat = pattern(f, p)
            if not (subset_sums(pat) & bad): return p, pat
    return None

f12p, f12m = 8 * x**12 + 5 * x**6 + 8, 8 * x**12 - 5 * x**6 + 8
w1 = {}
for name, f in (("8x^12+5x^6+8", f12p), ("8x^12-5x^6+8", f12m)):
    w1[(name, "Q(i,sqrt2)")] = witness(f, lambda p: p % 8 == 1, {1, 2})
    w1[(name, "Q(zeta_12)")] = witness(f, lambda p: p % 12 == 1, {1, 2})
for k, v in w1.items(): print(f"Proposition 11.6(c), by split primes: {k[0]} over {k[1]}: split prime, pattern with no part sum 1 or 2: {v}")
ok["Proposition 11.6(c), by split primes: 8x^12 +- 5x^6 + 8 has no factor of degree 1 or 2 over Q(i, sqrt2) or Q(zeta_12) (split primes)"] = all(v is not None for v in w1.values())

f6p5, f6m5 = 8 * x**6 + 5 * x**3 + 8, 8 * x**6 - 5 * x**3 + 8
sp231 = lambda p: p % 4 == 1 and sp.legendre_symbol((-231) % p, p) == 1
w2 = {"8x^6+5x^3+8": witness(f6p5, sp231, {1}), "8x^6-5x^3+8": witness(f6m5, sp231, {1})}
for k, v in w2.items(): print(f"The form of (d) at levels 7, 14 and 18, no root: {k} over Q(i,sqrt-231): split prime with no linear factor: {v}")
ok["The form of (d) at levels 7, 14 and 18, no root: 8x^6 +- 5x^3 + 8 has no root in Q(i, sqrt-231) (split primes)"] = all(v is not None for v in w2.values())

# field arithmetic, as in section_11_second_program_every_extension_the_scalars_and_powers_of_the_step_and_the_root.py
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
def iszero(A): return not any(v for row in A for e in row for v in e)
def inv(K, A):
    d = det(K, A)
    num = K.mono(0)
    for u in [u for u in range(2, K.m) if gcd(u, K.m) == 1]: num = K.mul(num, K.sigma(d, u))
    Nd = K.mul(num, d)
    assert not any(Nd[1:]) and Nd[0] != 0
    dinv = [v / Nd[0] for v in num]
    adj = [[A[1][1], neg(A[0][1])], [neg(A[1][0]), A[0][0]]]
    return [[K.mul(dinv, adj[r][s]) for s in range(2)] for r in range(2)]
def iota(Kt, a, e):
    r = Kt.zero()
    for j, u in enumerate(a):
        if u: r = [p + u * q for p, q in zip(r, Kt.mono(e * j))]
    return r
def miota(Kt, A, e): return [[iota(Kt, A[r][s], e) for s in range(2)] for r in range(2)]
def letter_exponent(b, d, m):
    cs = [c for c in range(m) if (c - b) % d == 0 and c % 4 == 1 and gcd(c, m) == 1]
    assert len(cs) == 1
    return cs[0]
def frames(K):
    one, I_ = K.mono(0), K.mono(K.m // 4)
    e = lambda re, im: [Fr(re) * a + Fr(im) * b for a, b in zip(one, I_)]
    return [[[e(Fr(1, 2), Fr(sz, 2)), e(Fr(sy, 2), Fr(sx, 2))], [e(Fr(-sy, 2), Fr(sx, 2)), e(Fr(1, 2), Fr(-sz, 2))]]
            for sx, sy, sz in itertools.product((1, -1), repeat=3)]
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

random.seed(4)
def rand_elt(K, rng=3): return [Fr(random.randint(-rng, rng)) for _ in range(K.n)]
def rand_gl2(K):
    while True:
        A = [[rand_elt(K), rand_elt(K)], [rand_elt(K), rand_elt(K)]]
        if any(det(K, A)): return A
def mpow(K, A, e):
    R = [[K.mono(0), K.zero()], [K.zero(), K.mono(0)]]
    base = A if e >= 0 else inv(K, A)
    for _ in range(abs(e)): R = mm(K, R, base)
    return R

GENS = {7: (3, 5), 14: (3, 5), 18: (5, 11)}
LOW = {7: 1, 14: 2, 18: 6}
w3, ctrl = True, True
for N, b_list in GENS.items():
    m = lcm(N, 4); low = LOW[N]; ml = lcm(low, 4)
    Kt, Kl = field(m), field(ml)
    for b in b_list:
        cc_t, cc_l = letter_exponent(b, N, m), letter_exponent(b, low, ml)
        units = [u for u in range(1, N) if gcd(u, N) == 1]
        for trial in range(4):
            F = frames(Kt)[(3 * trial + b) % 8]; a = units[trial % 6]
            A = mm(Kt, F, [[Kt.mono(-a * (m // (2 * N))), Kt.zero()], [Kt.zero(), Kt.mono(a * (m // (2 * N)))]])
            Ap = rand_gl2(Kl)
            for j in (-1, 0, 1, 2):
                if low in (1, 2): B = mpow(Kl, Ap, 6 * j + 1)
                else:
                    Pp = mm(Kl, Ap, msig(Kl, Ap, cc_l)); B = mm(Kl, mpow(Kl, Pp, 3 * j), Ap)
                c = rand_elt(Kt)
                if not any(c): c = Kt.mono(0)
                w3 &= nullity(Kt, A, miota(Kt, B, 21), cc_t, cscal=c) == 0
            X = [[Kt.mono(0), Kt.mono(1)], [Kt.zero(), Kt.mono(0)]]
            Apl = mm(Kt, mm(Kt, X, miota(Kt, Ap, 21)), inv(Kt, msig(Kt, X, cc_t)))
            ctrl &= nullity(Kt, Apl, miota(Kt, Ap, 21), cc_t) >= 1
    print(f"The form of (d) at levels 7, 14 and 18, random, level {N}: only M = 0 so far: {w3}; controls: {ctrl}  ({time.time() - T0:.0f} s)", flush=True)
ok["The form of (d) at levels 7, 14 and 18, random: scalar-and-power form at levels 7, 14 and 18, random extensions, scalars and j = -1 to 2: only M = 0 (controls find planted solutions)"] = w3 and ctrl

ok = {k: bool(v) for k, v in ok.items()}
for k, v in ok.items(): print("HOLDS" if v else "FAILS", "-", k)
print(sum(ok.values()), "of", len(ok), f"in {time.time() - T0:.0f} s")
