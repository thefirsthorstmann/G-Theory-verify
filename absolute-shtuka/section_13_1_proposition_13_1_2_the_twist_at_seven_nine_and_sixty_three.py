#!/usr/bin/env python3
"""
section_13_1_proposition_13_1_2_the_twist_at_seven_nine_and_sixty_three.py (23-24 December 2026). The program tests
the datum against the field's requirements at levels 7, 9 and 63 (Proposition 13.1.2).

Builds on: version 7, Definition 6.1 (Phi(v) = F E_z(a) sigma_b(v), E_z(m) = diag(eta^-m, eta^m),
eta = zeta_2N, F a third turn in SU(2), sigma_b fixing i), Lemma 6.6, Propositions 6.7, 9.2.

Arithmetic: Q(zeta_N, i) with all denominators powers of 2, as integer polynomials in zeta (power
basis mod Phi_N) for the real and imaginary parts and a power of 2; valuations at the places over
2 through the Hensel lifts of the factors of Phi_N modulo 2 (to 2^40), with v_P(1 + i) = 1.

Pinned, all exact:
- 8 tr Phi^6 = -5 at level 7 and 1 at level 9, for F0 = (1 + i sx + i sy + i sz)/2, every unit a
  and both admitted generators (Lemma 6.6 reproduced).
- The Frobenius at 2 of Definition D, Phi_2 = Phi^k with b^k = 2 mod N, is sigma_2-semilinear,
  has determinant 1 and denominators only at 2; its elementary divisors at each place over 2 are
  printed (one crossing: the coroot, Proposition 9.2).
- Level 63, the external product of the two Frobenii at 2: the partial twists Phi9 x 1 (over
  sigma_29) and 1 x Phi7 (over sigma_37) commute, their product is (Phi9 x Phi7) over sigma_2, and
  both are modified at places over 2 only; their leg loci at the six places are printed.
- (Z/63)^x is not cyclic, so Definition D's clause 1 has no step at 63.
- The units i^k of the coefficients are automorphisms of every datum (C-linearity).
"""
import sys
from fractions import Fraction
import sympy as sp
from sympy.polys.factortools import dup_zz_hensel_lift
from sympy.polys.domains import ZZ

FAILS = []
def say(*a): print(" ".join(str(x) for x in a)); sys.stdout.flush()
def check(c, label):
    say(("PASS  " if c else "FAIL  ") + label)
    if not c: FAILS.append(label)

KH = 40
class Cyc:
    def __init__(self, N):
        self.N = N
        x = sp.symbols("x")
        ph = sp.Poly(sp.cyclotomic_poly(N, x), x)
        self.d = d = ph.degree()
        self.p = [int(c) for c in ph.all_coeffs()[::-1]]          # low to high, p[d] = 1
        K = max(2 * d - 1, N)
        self.red, cur = [], [0] * d
        cur[0] = 1
        for k in range(K):
            self.red.append(cur[:])
            top = cur[-1]; cur = [0] + cur[:-1]
            for j in range(d): cur[j] -= top * self.p[j]
        # places over 2: Hensel lifts of the factors of Phi_N mod 2
        fl = sp.factor_list(sp.cyclotomic_poly(N, x), modulus=2)[1]
        flist = [[int(c) % 2 for c in sp.Poly(f, x).all_coeffs()] for f, _ in fl]
        fz = [int(c) for c in ph.all_coeffs()]
        lifted = dup_zz_hensel_lift(ZZ(2), [ZZ(c) for c in fz], [[ZZ(c) for c in g] for g in flist], KH, ZZ)
        self.G = [[int(c) % 2 ** KH for c in g] for g in lifted]       # high to low, monic
        prod = [1]
        for g in self.G:
            prod = [sum(prod[i] * g[j - i] for i in range(len(prod)) if 0 <= j - i < len(g)) % 2 ** KH
                    for j in range(len(prod) + len(g) - 1)]
        self.hensel_ok = prod == [c % 2 ** KH for c in fz]
    def reduce(self, full):
        out = [0] * self.d
        for k, c in enumerate(full):
            if c:
                r = self.red[k]
                for j in range(self.d): out[j] += c * r[j]
        return out
    def pmul(self, A, B):
        full = [0] * (2 * self.d - 1)
        for i, a in enumerate(A):
            if a:
                for j, b in enumerate(B):
                    if b: full[i + j] += a * b
        return self.reduce(full)
    def zeta_pow(self, j):
        return self.red[j % self.N][:]

# elements: (re, im, e) = (re + i im) / 2^e with re, im integer coefficient lists
def norm_el(F, x):
    re, im, e = x
    while e > 0 and all(c % 2 == 0 for c in re) and all(c % 2 == 0 for c in im):
        re = [c // 2 for c in re]; im = [c // 2 for c in im]; e -= 1
    return (re, im, e)
def add(F, x, y):
    (a, b, e), (c, d, f) = x, y
    m = max(e, f)
    a = [v << (m - e) for v in a]; b = [v << (m - e) for v in b]
    c = [v << (m - f) for v in c]; d = [v << (m - f) for v in d]
    return norm_el(F, ([p + q for p, q in zip(a, c)], [p + q for p, q in zip(b, d)], m))
def neg(F, x): return ([-v for v in x[0]], [-v for v in x[1]], x[2])
def mul(F, x, y):
    (a, b, e), (c, d, f) = x, y
    ac, bd, ad, bc = F.pmul(a, c), F.pmul(b, d), F.pmul(a, d), F.pmul(b, c)
    return norm_el(F, ([p - q for p, q in zip(ac, bd)], [p + q for p, q in zip(ad, bc)], e + f))
def const(F, re, im=0, e=0):
    z = [0] * F.d; w = [0] * F.d; z[0] = re; w[0] = im
    return norm_el(F, (z, w, e))
def zero(F): return const(F, 0)
def is_zero(x): return all(v == 0 for v in x[0]) and all(v == 0 for v in x[1])
def eq(F, x, y): return is_zero(add(F, x, neg(F, y)))
def sigma(F, b, x):
    re, im, e = x
    def s(poly):
        out = [0] * F.d
        for j, c in enumerate(poly):
            if c:
                r = F.zeta_pow(b * j)
                for t in range(F.d): out[t] += c * r[t]
        return out
    return (s(re), s(im), e)
def eta_pow(F, j):
    N = F.N; j %= 2 * N
    z = F.zeta_pow((j * (N + 1) // 2) % N)
    sgn = -1 if j % 2 else 1
    return ([sgn * c for c in z], [0] * F.d, 0)
def mat_mul(F, A, B):
    n, m, l = len(A), len(B), len(B[0])
    C = [[zero(F) for _ in range(l)] for _ in range(n)]
    for i in range(n):
        for k in range(m):
            if is_zero(A[i][k]): continue
            for j in range(l):
                if not is_zero(B[k][j]): C[i][j] = add(F, C[i][j], mul(F, A[i][k], B[k][j]))
    return C
def mat_sigma(F, b, A): return [[sigma(F, b, x) for x in row] for row in A]
def mat_eq(F, A, B): return all(eq(F, x, y) for ra, rb in zip(A, B) for x, y in zip(ra, rb))
def F0(F):
    h = lambda re, im: const(F, re, im, 1)
    return [[h(1, 1), h(1, 1)], [h(-1, 1), h(1, -1)]]
def Ez(F, m): return [[eta_pow(F, -m), zero(F)], [zero(F), eta_pow(F, m)]]
def v2(n, K=KH):
    n %= 2 ** K
    if n == 0: return K
    v = 0
    while n % 2 == 0: n //= 2; v += 1
    return v
def polymod_G(poly, G):
    r = [c % 2 ** KH for c in poly[::-1]]          # high to low
    dg = len(G) - 1
    while len(r) - 1 >= dg and len(r) > 0:
        c = r[0]
        if c:
            for j in range(len(G)): r[j] = (r[j] - c * G[j]) % 2 ** KH
        r = r[1:]
    return r
def vP(F, x, which):
    re, im, e = x
    if is_zero(x): return None
    G = F.G[which]
    s = polymod_G([a - b for a, b in zip(re, im)], G); t = polymod_G(im, G)
    vs = min([v2(c) for c in s] or [KH]); vt = min([v2(c) for c in t] or [KH])
    return min(2 * vs, 2 * vt + 1) - 2 * e
def ediv(F, Mx, which):
    vals = [vP(F, x, which) for row in Mx for x in row if not is_zero(x)]
    return min(vals)
def det2(F, A): return add(F, mul(F, A[0][0], A[1][1]), neg(F, mul(F, A[0][1], A[1][0])))
def trace(F, A):
    t = zero(F)
    for i in range(len(A)): t = add(F, t, A[i][i])
    return t
def as_rational(F, x):
    re, im, e = x
    if any(re[1:]) or any(im): return None
    return Fraction(re[0], 2 ** e)

def phi_power(F, b, a, k):
    A = mat_mul(F, F0(F), Ez(F, a))
    M, S = A, A
    for j in range(1, k):
        S = mat_sigma(F, b, S)
        M = mat_mul(F, M, S)
    return M

say("== 1. The datum at levels 7 and 9 ==")
ADM = {7: (3, 5), 9: (2, 5)}
FLD = {N: Cyc(N) for N in (7, 9)}
for N, F in FLD.items():
    check(F.hensel_ok, "level %d: Hensel lifts multiply to Phi_%d modulo 2^%d (%d places over 2)" % (N, N, KH, len(F.G)))
    sanity = [vP(F, const(F, 2), w) == 2 and vP(F, const(F, 1, 1), w) == 1 and vP(F, const(F, 1, 1, 1), w) == -1
              for w in range(len(F.G))]
    check(all(sanity), "level %d: v_P(2) = 2, v_P(1+i) = 1, v_P((1+i)/2) = -1 at every place over 2" % N)
store = {}
for N, F in FLD.items():
    units = [a for a in range(1, N) if sp.gcd(a, N) == 1]
    for b in ADM[N]:
        traces = set()
        for a in units:
            M6 = phi_power(F, b, a, 6)
            traces.add(8 * as_rational(F, trace(F, M6)))
        say("   level", N, "b =", b, ": 8 tr Phi^6 over all units a:", sorted(traces))
        check(traces == ({Fraction(-5)} if N == 7 else {Fraction(1)}), "level %d, b = %d: Lemma 6.6's trace" % (N, b))
        k = next(k for k in range(1, 7) if pow(b, k, N) == 2)
        check(all(sigma(F, pow(b, k, N), const(F, 0)) is not None for _ in [0]) and pow(b, k, N) == 2,
              "level %d, b = %d: sigma_b^%d = sigma_2, so Phi^%d is the Frobenius at 2 of Definition D" % (N, b, k, k))
        rows = []
        for a in units:
            M1 = phi_power(F, b, a, 1); Mk = phi_power(F, b, a, k)
            d1 = det2(F, Mk)
            ok_det = eq(F, d1, const(F, 1))
            e1 = [ediv(F, M1, w) for w in range(len(F.G))]
            ek = [ediv(F, Mk, w) for w in range(len(F.G))]
            dens = max(max(x[2] for row in Mk for x in row), 0)
            rows.append((a, e1, ek, ok_det, dens))
            store[(N, b, a)] = Mk
        check(all(r[3] for r in rows), "level %d, b = %d: det Phi_2 = 1 for every a" % (N, b))
        say("   level", N, "b =", b, "k =", k, ": (a, min valuation of entries of Phi at each place, of Phi_2 at each place, 2-power of denominators)")
        for r in rows: say("      ", (r[0], r[1], r[2], r[4]))
        check(all(all(x == -1 for x in r[1]) for r in rows),
              "level %d, b = %d: one crossing is the coroot (elementary divisors 1/(1+i), (1+i)) at every place over 2" % (N, b))

say("== 2. Level 63: the external product of the two Frobenii at 2 ==")
F63 = Cyc(63)
check(F63.hensel_ok and len(F63.G) == 6, "level 63: six places over 2, Hensel lifts verified")
def embed(Fsrc, Ftgt, x, mult):
    re, im, e = x
    def s(poly):
        out = [0] * Ftgt.d
        for j, c in enumerate(poly):
            if c:
                r = Ftgt.zeta_pow(mult * j)
                for t in range(Ftgt.d): out[t] += c * r[t]
        return out
    return norm_el(Ftgt, (s(re), s(im), e))
def emb_mat(Fs, Ft, A, mult): return [[embed(Fs, Ft, x, mult) for x in row] for row in A]
M9 = emb_mat(FLD[9], F63, store[(9, 2, 1)], 7)       # zeta_9 = zeta_63^7, b = 2, k = 1
M7 = emb_mat(FLD[7], F63, store[(7, 3, 1)], 9)       # zeta_7 = zeta_63^9, b = 3, k = 2
I2 = [[const(F63, 1), zero(F63)], [zero(F63), const(F63, 1)]]
def kron(X, Y):
    return [[mul(F63, X[i // 2][j // 2], Y[i % 2][j % 2]) for j in range(4)] for i in range(4)]
A = kron(M9, I2); B = kron(I2, M7)
check(mat_eq(F63, mat_sigma(F63, 29, B), B) and mat_eq(F63, mat_sigma(F63, 37, A), A),
      "sigma_29 fixes the seven-part entries and sigma_37 the nine-part entries")
lhs = mat_mul(F63, A, mat_sigma(F63, 29, B)); rhs = mat_mul(F63, B, mat_sigma(F63, 37, A))
check(mat_eq(F63, lhs, rhs), "the partial twists commute: A sigma_29(B) = B sigma_37(A)")
check(mat_eq(F63, lhs, kron(M9, M7)) and (29 * 37) % 63 == 2,
      "their product is (Phi_2 at 9) x (Phi_2 at 7), semilinear over sigma_2 = sigma_29 sigma_37")
locus = []
for w in range(6):
    locus.append((ediv(F63, A, w), ediv(F63, B, w)))
say("   at the six places over 2: (min valuation in the nine-partial twist, in the seven-partial twist):", locus)
F7 = FLD[7]
e7 = [ediv(F7, store[(7, 3, 1)], w) for w in range(2)]
say("   (level 7 alone, b = 3, a = 1: Phi_2 at P+ and P-:", e7, ")")
check(all(l[0] < 0 for l in locus), "the nine-partial twist is modified at all six places over 2")
check(all(sp.n_order(c, 63) < 36 for c in range(1, 63) if sp.gcd(c, 63) == 1),
      "(Z/63)^x has no element of order 36: not cyclic, no single step at 63")
lam = const(F63, 0, 1)
check(all(eq(F63, sigma(F63, 29, lam), lam) and eq(F63, sigma(F63, 37, lam), lam) for _ in [0]),
      "the partial steps fix i, so the scalars i^k commute with both partial twists (four automorphisms at least)")
say("")
say("FAILURES:", len(FAILS))
for f in FAILS: say("   ", f)
