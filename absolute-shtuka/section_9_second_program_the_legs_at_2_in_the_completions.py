"""Checks Propositions 9.2 and 9.3, Corollary 9.6 and Proposition 9.16 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program; it shares no code with the first programs. Z_2 (x) Z[zeta_N], N = 7 or 9, is built as the product of
(Z/2^K)[x]/(f_j) over the 2-adic factors f_j of Phi_N, obtained by linear Hensel lifting of the factorization modulo 2; i
is adjoined formally, and v_P(u + v i) = v_2(u^2 + v^2). The exact traces come from unit quaternions over the real field
Q(2 cos(pi/2N)), in Fraction arithmetic.
- C1 (Proposition 9.2): the frame twist F L_z(m) moves the standard lattice by exactly one coroot (distance 2 in units of
  pi) at every place over 2, for all eight third turns, every momentum and all four levels.
- C2: the rotations about x, y and z move the standard lattice by 4, 4 and 0, at every place and level.
- C3 (Proposition 9.3): 8 tr V exactly at the eight admitted pairs; 8V has root valuations 0 and 6 at 2; discriminants
  -231 and -255.
- C4 (Corollary 9.6): the least move of the Frobenius at 2 over the lattices near the standard one: all 658 vertices within
  distance 3 at level 7 and all 4226 within distance 2 at level 9; least 4 and 2, attained by the standard lattice.
- C5 (Proposition 9.16): modifying the bundle at P- by the letter's crossing gives crossings (4, 0), one leg of twice the
  coroot in place of two of one coroot.

The step V of the paper is written U in the output. Exit status 0 when every check holds. Runtime about 12 seconds.
"""
import itertools, math, sys, time
from fractions import Fraction as Fr
import sympy as sp

T0 = time.time()
OUT = []
def claim(tag, text, ok):
    OUT.append(bool(ok)); print(f"{'HOLDS' if ok else 'FAILS'}  [{tag}] {text}")

K = 48; MOD = 1 << K
# ------------------------------------------------------------------ polynomials over Z, F_2 helpers
def zpoly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                if v: out[i + j] += u * v
    return out
def zpoly_sub(a, b):
    n = max(len(a), len(b)); a = a + [0] * (n - len(a)); b = b + [0] * (n - len(b))
    return [u - v for u, v in zip(a, b)]
def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0: a.pop()
    return a
def f2(a): return trim([u % 2 for u in a])
def f2_divmod(a, b):
    a = f2(a); b = f2(b); q = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and any(a):
        s = len(a) - len(b); q[s] = 1
        a = f2(zpoly_sub(a, [0] * s + b))
        if a == [0]: break
    return trim(q), a
def f2_mul(a, b): return f2(zpoly_mul(a, b))
def f2_add(a, b): return f2(zpoly_sub(a, b))
def f2_xgcd(a, b):                                   # s a + t b = 1 over F_2
    r0, r1, s0, s1, t0, t1 = f2(a), f2(b), [1], [0], [0], [1]
    while r1 != [0]:
        q, r = f2_divmod(r0, r1)
        r0, r1 = r1, r
        s0, s1 = s1, f2_add(s0, f2_mul(q, s1))
        t0, t1 = t1, f2_add(t0, f2_mul(q, t1))
    assert r0 == [1]
    return s0, t0
def cyclotomic(n): return [int(c) for c in sp.Poly(sp.cyclotomic_poly(n, sp.symbols('y')), sp.symbols('y')).all_coeffs()[::-1]]
def hensel(F, g0, h0):                                # F = g h over Z/2^K with g = g0, h = h0 mod 2, g, h monic
    s, t = f2_xgcd(g0, h0)
    g, h = list(g0), list(h0)
    for k in range(1, K):
        e = [(c // (1 << k)) % 2 for c in zpoly_sub(F, zpoly_mul(g, h)) + [0]]
        assert all(c % (1 << k) == 0 for c in zpoly_sub(F, zpoly_mul(g, h)))
        e = f2(e)
        a = f2_divmod(f2_mul(t, e), g0)[1]
        rest = f2_add(e, f2_mul(a, h0))
        b, r = f2_divmod(rest, g0)
        assert r == [0]
        a = (a + [0] * len(g))[:len(g) - 1]; b = (b + [0] * len(h))[:len(h) - 1]
        g = [(c + (1 << k) * (a[i] if i < len(a) else 0)) % MOD for i, c in enumerate(g)]
        h = [(c + (1 << k) * (b[i] if i < len(b) else 0)) % MOD for i, c in enumerate(h)]
    assert all(c % MOD == 0 for c in zpoly_sub(F, zpoly_mul(g, h)))
    return g, h

# ------------------------------------------------------------------ the unramified ring R_f = (Z/2^K)[x]/(f) and R_f[i]
class Ring:
    def __init__(self, f):
        self.f = [c % MOD for c in f]; self.d = len(f) - 1; assert self.f[-1] == 1
    def red(self, p):
        p = [c % MOD for c in p]; d = self.d
        for k in range(len(p) - 1, d - 1, -1):
            c = p[k]
            if c:
                for j in range(d + 1): p[k - d + j] = (p[k - d + j] - c * self.f[j]) % MOD
        return tuple((p + [0] * d)[:d])
    def mul(self, a, b): return self.red(zpoly_mul(list(a), list(b)))
    def add(self, a, b): return tuple((u + v) % MOD for u, v in zip(a, b))
    def sub(self, a, b): return tuple((u - v) % MOD for u, v in zip(a, b))
    def const(self, c): return tuple([c % MOD] + [0] * (self.d - 1))
    def x(self): return tuple([0, 1] + [0] * (self.d - 2))
    def pw(self, a, e):
        r = self.const(1)
        while e:
            if e & 1: r = self.mul(r, a)
            a = self.mul(a, a); e >>= 1
        return r
    def v2(self, a):
        m = K
        for c in a:
            c %= MOD
            if c: m = min(m, (c & -c).bit_length() - 1)
        return m
    def subst(self, a, img):                           # a(x) -> a(img)
        out, p = self.const(0), self.const(1)
        for c in a:
            if c: out = self.add(out, tuple((c * u) % MOD for u in p))
            p = self.mul(p, img)
        return out
# elements of R[i]: pairs (u, v) = u + v i
def cm(R, p, q): return (R.sub(R.mul(p[0], q[0]), R.mul(p[1], q[1])), R.add(R.mul(p[0], q[1]), R.mul(p[1], q[0])))
def ca(R, p, q): return (R.add(p[0], q[0]), R.add(p[1], q[1]))
def cs(R, p, q): return (R.sub(p[0], q[0]), R.sub(p[1], q[1]))
def cc(R, a, b=0): return (R.const(a), R.const(b))
def vpi(R, p): return R.v2(R.add(R.mul(p[0], p[0]), R.mul(p[1], p[1])))       # valuation at pi = 1 + i
def csubst(R, p, img): return (R.subst(p[0], img), R.subst(p[1], img))
def mmul(R, A, B): return [[ca(R, cm(R, A[i][0], B[0][j]), cm(R, A[i][1], B[1][j])) for j in range(2)] for i in range(2)]
def mdet(R, A): return cs(R, cm(R, A[0][0], A[1][1]), cm(R, A[0][1], A[1][0]))
def madj(R, A):
    z = cc(R, 0)
    return [[A[1][1], cs(R, z, A[0][1])], [cs(R, z, A[1][0]), A[0][0]]]
def msubst(R, A, img): return [[csubst(R, e, img) for e in row] for row in A]
def dist(R, X):                                       # tree distance between O^2 and X O^2 (X integral, invertible)
    a = min(vpi(R, e) for row in X for e in row)
    return vpi(R, mdet(R, X)) - 2 * a

# ------------------------------------------------------------------ the completions at 2 for N = 7 and 9
y7 = cyclotomic(7); g7, h7 = hensel(y7, [1, 1, 0, 1], [1, 0, 1, 1])          # x^3 + x + 1 and x^3 + x^2 + 1, lifted
PLACES = {7: [Ring(g7), Ring(h7)], 9: [Ring(cyclotomic(9))]}
for N, Rs in PLACES.items():
    for R in Rs:
        assert R.pw(R.x(), N) == R.const(1) and R.pw(R.x(), 1) != R.const(1)    # x is a primitive N-th root of unity
        two = R.pw(R.x(), 2); fx2 = R.const(0); pp = R.const(1)                  # x -> x^2 is an automorphism of R: f(x^2) = 0
        for c in R.f: fx2 = R.add(fx2, tuple((c * u) % MOD for u in pp)); pp = R.mul(pp, two)
        assert fx2 == R.const(0)
# zeta_2N for the letters at level N, as an element of R[i] at a place over 2 of Q(zeta_N_odd, i)
def zeta2N(R, N):
    if N in (7, 9):  return (tuple((-c) % MOD for c in R.pw(R.x(), (N + 1) // 2)), R.const(0))   # -x^((N+1)/2)
    if N == 14: return (R.const(0), tuple((-c) % MOD for c in R.pw(R.x(), 2)))                      # zeta_28 = -i zeta_7^2
    if N == 18: return (R.const(0), R.pw(R.x(), 7))                                                  # zeta_36 = i zeta_9^7
def cpow(R, p, e):
    if e < 0:                                          # p is a root of unity here: inverse = p^(order - 1)
        e %= 4 * 18 * 7
    r = cc(R, 1)
    while e:
        if e & 1: r = cm(R, r, p)
        p = cm(R, p, p); e >>= 1
    return r
def base_place(N): return 7 if N in (7, 14) else 9
THIRD = [(1, s1, s2, s3) for s1 in (1, -1) for s2 in (1, -1) for s3 in (1, -1)]        # 2q for q = (1 +- e_x +- e_y +- e_z)/2
def su2_twice(q, R):                                   # 2 * (unit quaternion) as an SU(2) matrix, with e_a -> -i sigma_a
    a, b, c, d = q                                     # a + b e_x + c e_y + d e_z -> a - i(b sx + c sy + d sz)
    return [[(R.const(a), R.const(-d)), (R.const(-c), R.const(-b))],
            [(R.const(c), R.const(-b)), (R.const(a), R.const(d))]]
def Lz(R, N, m):
    z = zeta2N(R, N); return [[cpow(R, z, m), cc(R, 0)], [cc(R, 0), cpow(R, z, -m)]]
def zeta2N_sigma(R, N, b):                            # iota(sigma_b(zeta_2N)): the same formula with x -> x^b before reduction
    if N in (7, 9):  return (tuple((-c) % MOD for c in R.pw(R.x(), b * (N + 1) // 2)), R.const(0))
    if N == 14: return (R.const(0), tuple((-c) % MOD for c in R.pw(R.x(), 2 * b)))
    if N == 18: return (R.const(0), R.pw(R.x(), 7 * b))
def Lz_sigma(R, N, m, b):
    z = zeta2N_sigma(R, N, b); return [[cpow(R, z, m), cc(R, 0)], [cc(R, 0), cpow(R, z, -m)]]
def literal_twice(R, N, m, axis):                      # 2 exp(i pi m/N sigma_axis)
    z = cpow(R, zeta2N(R, N), m); zb = cpow(R, zeta2N(R, N), -m)
    two_c = ca(R, z, zb); two_is = cs(R, z, zb)        # 2cos, 2i sin
    if axis == 'z': return [[ca(R, z, z), cc(R, 0)], [cc(R, 0), ca(R, zb, zb)]]
    if axis == 'x': return [[two_c, two_is], [two_is, two_c]]
    two_s = cm(R, two_is, cc(R, 0, -1))                # 2 sin = -i (2 i sin)
    return [[two_c, two_s], [cs(R, cc(R, 0), two_s), two_c]]

# ------------------------------------------------------------------ C1, C2
ADM = [(7, 3), (7, 5), (9, 2), (9, 5), (14, 3), (14, 5), (18, 5), (18, 11)]
c1, c2 = set(), {}
for N in (7, 9, 14, 18):
    for R in PLACES[base_place(N)]:
        for m in range(1, N):
            if math.gcd(m, N) != 1: continue
            for q in THIRD:
                c1.add(dist(R, mmul(R, su2_twice(q, R), Lz(R, N, m))))
            for ax in 'xyz':
                c2.setdefault(ax, set()).add(dist(R, literal_twice(R, N, m, ax)))
print(f"   C1: distances of the frame twist F L_z(m), all third turns, momenta, places, levels: {c1}")
print(f"   C2: distances of the literal letters by axis: {c2}")
claim("C1", "the frame twist moves the standard lattice by exactly one coroot (distance 2) at every place over 2, for all eight "
      "third turns, every momentum and all four levels", c1 == {2})
claim("C2", "the literal letters move it by twice the coroot (distance 4) about x and y and by nothing about z, at every place "
      "and level: counted on the letters clause (ii) names, the per-letter count is not one coroot per letter", c2 == {'x': {4}, 'y': {4}, 'z': {0}})

# ------------------------------------------------------------------ C3: exact traces by quaternions over Q(2cos(pi/2N))
xs = sp.symbols('xs')
def field(N):
    mp = sp.Poly(sp.minimal_polynomial(2 * sp.cos(sp.pi / (2 * N)), xs), xs)
    co = [Fr(int(v)) for v in mp.all_coeffs()[::-1]]; d = len(co) - 1
    def red(p):
        p = list(p)
        for k in range(len(p) - 1, d - 1, -1):
            c = p[k]
            if c:
                p[k] = Fr(0)
                for j in range(d): p[k - d + j] -= c * co[j]
        return tuple((p + [Fr(0)] * d)[:d])
    def mul(a, b):
        p = [Fr(0)] * (2 * d - 1)
        for i, u in enumerate(a):
            if u:
                for j, v in enumerate(b):
                    if v: p[i + j] += u * v
        return red(p)
    one = tuple([Fr(1)] + [Fr(0)] * (d - 1)); cgen = tuple([Fr(0), Fr(1)] + [Fr(0)] * (d - 2))
    Dk = [tuple(2 * u for u in one), cgen]
    for _ in range(4 * N + 4): Dk.append(tuple(u - v for u, v in zip(mul(cgen, Dk[-1]), Dk[-2])))
    return d, mul, one, Dk
def exact_trace(N, b, q=(1, -1, -1, -1), a=1):
    d, mul, one, Dk = field(N)
    add = lambda u, v: tuple(s + t for s, t in zip(u, v)); neg = lambda u: tuple(-s for s in u)
    sc = lambda k, u: tuple(k * s for s in u)
    def qm(p, r):
        a1, b1, c1, d1 = p; a2, b2, c2, d2 = r
        return (add(add(mul(a1, a2), neg(mul(b1, b2))), add(neg(mul(c1, c2)), neg(mul(d1, d2)))),
                add(add(mul(a1, b2), mul(b1, a2)), add(mul(c1, d2), neg(mul(d1, c2)))),
                add(add(mul(a1, c2), neg(mul(b1, d2))), add(mul(c1, a2), mul(d1, b2))),
                add(add(mul(a1, d2), mul(b1, c2)), add(neg(mul(c1, b2)), mul(d1, a2))))
    twocos = lambda j: Dk[abs(j)]                     # 2cos(j pi/(2N))
    Fq = tuple(sc(Fr(q[k], 2), one) for k in range(4))
    def Lzq(m):                                       # exp(i pi m/N sigma_z) -> cos - sin e_z
        co = sc(Fr(1, 2), twocos(2 * m)); si = sc(Fr(1, 2), twocos(N - 2 * m))
        return (co, sc(0, one), sc(0, one), neg(si))
    r = [a * pow(b, k, N) % N for k in range(3)]; ms = r + [-v for v in r]
    U = (one, sc(0, one), sc(0, one), sc(0, one))
    for m in ms: U = qm(U, qm(Fq, Lzq(m)))
    t = sc(2, U[0])
    assert all(v == 0 for v in t[1:]), "trace not rational"
    return 8 * t[0]
traces = {(N, b): exact_trace(N, b) for N, b in ADM}
print(f"   C3: 8 tr U exactly, with the turning unit as frame, (1 + i sx + i sy + i sz)/2: {traces}")
def newton_vals(t8):                                  # 2-adic valuations of the roots of y^2 - t8 y + 64
    v = lambda n: (n & -n).bit_length() - 1 if n else 99
    t8 = int(t8)
    return (v(t8), 6 - v(t8)) if 2 * v(t8) < 6 else (3, 3)
nv = {k: newton_vals(t) for k, t in traces.items()}
disc = {N: int(traces[(N, b)] ** 2 - 256) for N, b in ((7, 3), (9, 2), (14, 3), (18, 5))}
print(f"   C3: root valuations at 2 {nv}; discriminants {disc}; factored {[sp.factorint(-v) for v in disc.values()]}")
claim("C3", "8 tr U = -5, 1, 5, -1 at 7, 9, 14, 18 for both admitted bases; 8U has root valuations 0 and 6 at 2 everywhere, a gap "
      "of 12 in pi-units at a place; discriminants -231 at 7 and 14, -255 at 9 and 18",
      [traces[p] for p in ADM] == [-5, -5, 1, 1, 5, 5, -1, -1] and set(nv.values()) == {(0, 6)}
      and disc == {7: -231, 9: -255, 14: -231, 18: -255})

# ------------------------------------------------------------------ C4: the least move of the Frobenius at 2 over lattices
def frob_matrix(R, N, b, q=(1, -1, -1, -1), a=1):
    """the linear part M and the exponent e of x -> x^e for the Frobenius at 2 at the place R: Phi^2 at 7, Phi at 9."""
    n = base_place(N); Fm = su2_twice(q, R)
    if n == 9:
        return mmul(R, Fm, Lz(R, N, a)), b % 9
    # Phi^2 = F L(a) sigma_b(F L(a)) sigma_b^2 ; sigma_b(L(a)) evaluated by x -> x^b at the same place
    M1 = mmul(R, Fm, Lz(R, N, a))
    M1b = mmul(R, Fm, Lz_sigma(R, N, a, b))            # iota(sigma_b(F L(a))): F is fixed, L(a) moves
    return mmul(R, M1, M1b), (b * b) % 7
def tree(R, depth, q):
    reps = [tuple(((k >> j) & 1) for j in range(R.d)) for k in range(1 << R.d)]
    pi = (R.const(1), R.const(1))
    pis = [cc(R, 1)]
    for _ in range(depth): pis.append(cm(R, pis[-1], pi))
    def elems(n):                                     # representatives of O / pi^n
        for digs in itertools.product(range(len(reps)), repeat=n):
            s = cc(R, 0)
            for j, dg in enumerate(digs): s = ca(R, s, cm(R, (reps[dg], R.const(0)), pis[j]))
            yield s
    out = [[[cc(R, 1), cc(R, 0)], [cc(R, 0), cc(R, 1)]]]
    for n in range(1, depth + 1):
        for y in elems(n): out.append([[pis[n], y], [cc(R, 0), cc(R, 1)]])
        for z in elems(n - 1): out.append([[cc(R, 1), cc(R, 0)], [cm(R, pi, z), pis[n]]])
    return out
c4 = {}
for N, b in ((7, 3), (7, 5), (9, 2), (9, 5)):
    for pidx, R in enumerate(PLACES[N]):
        M, e = frob_matrix(R, N, b)
        img = R.pw(R.x(), e)
        depth = 3 if N == 7 else 2
        best, at_std, count = 10 ** 9, None, 0
        for B in tree(R, depth, None):
            X = mmul(R, mmul(R, madj(R, B), M), msubst(R, B, img))
            dd = dist(R, X); count += 1
            if at_std is None: at_std = dd
            best = min(best, dd)
        c4[(N, b, pidx)] = (count, best, at_std)
print(f"   C4 (vertices, least move, move of the standard lattice): {c4}")
claim("C4", "the Frobenius at 2 moves every enumerated lattice by at least 4 at level 7 (each place, both b, 658 vertices) and at "
      "least 2 at level 9 (4226 vertices); the standard lattice attains both",
      all(v == (658, 4, 4) for k, v in c4.items() if k[0] == 7) and all(v == (4226, 2, 2) for k, v in c4.items() if k[0] == 9))

# ------------------------------------------------------------------ C5: the partial-Frobenius pair at level 7
R_p, R_m = PLACES[7]
def M_at(R, N=7, q=(1, -1, -1, -1), a=1): return mmul(R, su2_twice(q, R), Lz(R, N, a))
# Phi: (Phi v)_+ = M_+ psi(v_-), psi: R_- -> R_+, x -> x_+^b ; (Phi v)_- = M_- psi'(v_+), psi': R_+ -> R_-, x -> x_-^b
b = 3
psi_img = R_p.pw(R_p.x(), b); psi2_img = R_m.pw(R_m.x(), b)
def to_plus(A): return [[(R_p.subst(e[0], psi_img), R_p.subst(e[1], psi_img)) for e in row] for row in A]
def to_minus(A): return [[(R_m.subst(e[0], psi2_img), R_m.subst(e[1], psi2_img)) for e in row] for row in A]
# check that psi really is a ring map R_- -> R_+: f_-(x_+^b) = 0
fm_img = R_p.const(0); p = R_p.const(1)
for c in R_m.f:
    fm_img = R_p.add(fm_img, tuple((c * u) % MOD for u in p)); p = R_p.mul(p, psi_img)
assert fm_img == R_p.const(0), "x_+^b is not a root of f_-"
Mp, Mm = M_at(R_p), M_at(R_m)
I2p = [[cc(R_p, 1), cc(R_p, 0)], [cc(R_p, 0), cc(R_p, 1)]]; I2m = [[cc(R_m, 1), cc(R_m, 0)], [cc(R_m, 0), cc(R_m, 1)]]
# standard pair: crossings d(O^2, M_+ psi(O^2)) and d(O^2, M_- psi'(O^2))
std = (dist(R_p, Mp), dist(R_m, Mm))
# modified pair: Lambda_+ = O^2, Lambda_- = M_- psi'(O^2) = M_- O^2
Lm = Mm                                                # basis of Lambda_- at P-
cross_minus = dist(R_m, mmul(R_m, madj(R_m, Lm), mmul(R_m, Mm, I2m)))          # Lambda_- against (Phi Lambda)_- = M_- psi'(O^2)
cross_plus = dist(R_p, mmul(R_p, Mp, to_plus(Lm)))                               # O^2 against M_+ psi(Lambda_-)
print(f"   C5: crossings (P+, P-) of the standard pair {std}; of the pair modified at P- by the letter {(cross_plus, cross_minus)}")
claim("C5", "D's bundle has crossings (2, 2); modified at P- by the letter's own crossing it has (4, 0): the two legs of one coroot "
      "coalesce into one leg of twice the coroot at P+, the shape of a partial Frobenius followed by coalescence (Lafforgue's term)",
      std == (2, 2) and (cross_plus, cross_minus) == (4, 0))

print(f"\n{sum(OUT)} of {len(OUT)} claims hold, {time.time() - T0:.1f} s")
sys.exit(0 if all(OUT) else 1)
