#!/usr/bin/env python3
"""
section_13_1_corollary_13_1_5_the_one_sided_unfoldings_and_the_letter_five.py (24 December 2026). It follows
section_13_1_proposition_13_1_3_and_theorem_13_1_4_the_twist_on_seven_tensor_seven.py on whether level 7 has two legs
or one orbit of two crossings (Corollary 13.1.5).

Builds on: section_13_1_proposition_13_1_3_and_theorem_13_1_4_the_twist_on_seven_tensor_seven.py (the component model of R7 (x) R7, the commutant D = Q(i, sqrt-7)[V], the
translations along the axis of V, the class of the prime over 2 in Q(sqrt-231)); version 7,
Definition 6.1, Lemma 6.6, Proposition 9.15.

Pinned, all exact:
- The Frobenius at 2 of Definition D for the letter 5 is Phi^4 (5^4 = 2 mod 7, the least such
  power), sigma_2-semilinear with linear part C2 = C sigma_4(C); at both places over 2 its
  elementary divisors are (pi^-4, pi^4), and the linear maps commuting with it form the same
  eight-dimensional commutant I, V, g, gV, i, iV, ig, igV.
- Explicit S-units of F = Q(i, sqrt7, sqrt33) (S = {2, 7}) with translations (2, -2), (0, 6) and
  (2, 4), each checked two ways (the abstract embedding and the matrix in the commutant).
- Scaled by an element of Q(i, sqrt-7) to determinant a unit at 2, each gives a commutant element
  L with unimodular partial twists; for the letter 3:
  (2, 4): Phi_1 = L C has one coroot at P+ and none at P-; Phi_2' = L^-1 has one at P+ and two at P-;
  (4, 2): the mirror image, Phi_1 with one coroot at P- only.
  Both are efficient (the coroots of the partial twists add up to those of Phi_2 at each place),
  and with the trivial unfolding they are the only efficient unfoldings with unimodular partial
  twists allowed by the translation lattice {t even, t+ + t- = 0 mod 6}.
- For the letter 5 at Phi^4 the place split needs (0, 8) and the equal split (4, 4), sums 8, not
  divisible by 6; efficient unfoldings allowed by the lattice include (0, 6), with Phi_2' = L^-1
  three coroots at P- only and Phi_1 four at P+ and one at P-, exhibited.

READING, open (may or may not be physics in terms of our current understanding): see subsection 13.1.
"""
import sys, random, time
from fractions import Fraction as Fr
from math import gcd
import sympy as sp
from sympy.polys.factortools import dup_zz_hensel_lift
from sympy.polys.domains import ZZ

FAILS = []
def say(*a): print(" ".join(str(x) for x in a)); sys.stdout.flush()
def check(c, label):
    say(("PASS  " if c else "FAIL  ") + label)
    if not c: FAILS.append(label)

# ---------------------------------------------------------------- Q(zeta_7), cyclic form
class Q7:
    __slots__ = ("c",)
    def __init__(self, c):
        c = [Fr(x) for x in c] + [Fr(0)] * (7 - len(c))
        t = c[6]
        self.c = tuple(x - t for x in c) if t else tuple(c)
    @staticmethod
    def zeta(j):
        c = [0] * 7; c[j % 7] = 1; return Q7(c)
    def __add__(s, o): o = q7(o); return Q7([a + b for a, b in zip(s.c, o.c)])
    __radd__ = __add__
    def __neg__(s): return Q7([-a for a in s.c])
    def __sub__(s, o): return s + (-q7(o))
    def __rsub__(s, o): return q7(o) - s
    def __mul__(s, o):
        o = q7(o); r = [Fr(0)] * 7
        for i, a in enumerate(s.c):
            if a:
                for j, b in enumerate(o.c):
                    if b: r[(i + j) % 7] += a * b
        return Q7(r)
    __rmul__ = __mul__
    def sigma(s, a):
        r = [Fr(0)] * 7
        for j, x in enumerate(s.c): r[(a * j) % 7] += x
        return Q7(r)
    def is_zero(s): return all(x == 0 for x in s.c)
    def inv(s):
        p = Q7([1])
        for a in range(2, 7): p = p * s.sigma(a)
        n = p * s
        assert all(x == 0 for x in n.c[1:])
        return p * Q7([1 / n.c[0]])
def q7(x): return x if isinstance(x, Q7) else Q7([x])

class K:
    """a + b i with a, b in Q(zeta_7)."""
    __slots__ = ("a", "b")
    def __init__(self, a, b=0): self.a = q7(a); self.b = q7(b)
    def __add__(s, o): o = kk(o); return K(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return K(-s.a, -s.b)
    def __sub__(s, o): return s + (-kk(o))
    def __mul__(s, o): o = kk(o); return K(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def sigma(s, t): return K(s.a.sigma(t), s.b.sigma(t))
    def is_zero(s): return s.a.is_zero() and s.b.is_zero()
    def inv(s):
        d = (s.a * s.a + s.b * s.b).inv(); return K(s.a * d, -(s.b * d))
    def coords(s): return list(s.a.c[:6]) + list(s.b.c[:6])
def kk(x): return x if isinstance(x, K) else K(x)
I_ = K(0, 1)
def Z(j): return K(Q7.zeta(j))
ZERO, ONE = K(0), K(1)
def mm(A, B): return [[A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
                      [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]]]
def ms(t, A): return [[x.sigma(t) for x in r] for r in A]
def mscal(s, A): return [[kk(s) * x for x in r] for r in A]
def madd(A, B): return [[x + y for x, y in zip(r, q)] for r, q in zip(A, B)]
def det(A): return A[0][0] * A[1][1] - A[0][1] * A[1][0]
def minv(A):
    d = det(A).inv()
    return [[A[1][1] * d, -(A[0][1] * d)], [-(A[1][0] * d), A[0][0] * d]]
def meq(A, B): return all((x - y).is_zero() for r, q in zip(A, B) for x, y in zip(r, q))
IDM = [[ONE, ZERO], [ZERO, ONE]]
def tr(A): return A[0][0] + A[1][1]
def rational(x):
    if any(v != 0 for v in x.a.c[1:]) or not x.b.is_zero(): return None
    return x.a.c[0]

def rank_q(rows):
    """Rank over Q by exact Gaussian elimination on Fractions (sympy's rank stalled on these matrices)."""
    M = [[Fr(x) for x in r] for r in rows]
    rk = 0
    for col in range(len(M[0]) if M else 0):
        piv = next((r for r in range(rk, len(M)) if M[r][col] != 0), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]
        pv = M[rk][col]
        for r in range(len(M)):
            if r != rk and M[r][col] != 0:
                f = M[r][col] / pv
                M[r] = [a - f * b for a, b in zip(M[r], M[rk])]
        rk += 1
    return rk

# ---------------------------------------------------------------- places over 2
MP = 72
x_ = sp.symbols("x")
fl = sp.factor_list(sp.cyclotomic_poly(7, x_), modulus=2)[1]
flist = [[int(c) % 2 for c in sp.Poly(f, x_).all_coeffs()] for f, _ in fl]
lifted = dup_zz_hensel_lift(ZZ(2), [ZZ(1)] * 7, [[ZZ(c) for c in g] for g in flist], MP, ZZ)
G = [[int(c) % 2 ** MP for c in g] for g in lifted]                  # high to low
PLUS = next(k for k, f in enumerate(flist) if f == [1, 0, 1, 1])      # x^3 + x + 1
MINUS = 1 - PLUS
NAME = {PLUS: "P+", MINUS: "P-"}
INF = 10 ** 6
def v2i(n):
    n %= 2 ** MP
    if n == 0: return INF
    v = 0
    while n % 2 == 0: n //= 2; v += 1
    return v
def red_P(q, w):
    """q in Q(zeta_7) -> (r, s): q = r / 2^s in W(F_8) modulo 2^MP, r low to high of degree < 3."""
    den = 1
    for x in q.c: den = den * x.denominator // gcd(den, x.denominator)
    s = 0
    while den % 2 == 0: den //= 2; s += 1
    D = den * 2 ** s
    inv = pow(den, -1, 2 ** MP)
    A = [(int(x * D) * inv) % 2 ** MP for x in q.c]                   # low to high, degree <= 6
    r = A[::-1]
    g = G[w]
    while len(r) > 3:
        c0 = r[0]
        if c0:
            for j in range(4): r[j] = (r[j] - c0 * g[j]) % 2 ** MP
        r = r[1:]
    return r[::-1], s
def vW_pair(r, s):
    m = min(v2i(c) for c in r)
    return INF if m >= INF else m - s
def vW(q, w): return vW_pair(*red_P(q, w))
def vP(x, w):
    if x.is_zero(): return INF
    a = vW(x.a - x.b, w); b = vW(x.b, w)
    return min(2 * a if a < INF else INF, 2 * b + 1 if b < INF else INF)
def ed(A, w):
    vals = [vP(x, w) for r in A for x in r]
    e1 = min(vals); vd = vP(det(A), w)
    return (e1, vd - e1)

# ---------------------------------------------------------------- the datum
PI = K(1, 1)
F0 = [[K(Fr(1, 2), Fr(1, 2)), K(Fr(1, 2), Fr(1, 2))], [K(Fr(-1, 2), Fr(1, 2)), K(Fr(1, 2), Fr(-1, 2))]]
def eta_pow(j):  # eta = -zeta^4, eta^j = (-1)^j zeta^(4j)
    return K(Q7.zeta(4 * j)) * (1 if j % 2 == 0 else -1)
def Ez(m): return [[eta_pow(-m), ZERO], [ZERO, eta_pow(m)]]
THETA = Z(1) + Z(2) + Z(4)
GAUSS = ONE + THETA * 2                                               # sqrt(-7)
def datum(b, m):
    c = (b * b) % 7
    C1 = mm(F0, Ez(m)); C = mm(C1, ms(b, C1))
    V = mm(mm(C, ms(c, C)), ms((c * c) % 7, C))
    return c, C1, C, V
def commutant_dim(C, c):
    basis = []
    for e in range(4):
        for part in range(2):
            for j in range(6):
                x = K(Q7.zeta(j)) if part == 0 else K(0, Q7.zeta(j))
                L = [[ZERO, ZERO], [ZERO, ZERO]]; L[e // 2][e % 2] = x
                basis.append(L)
    cols = []
    for L in basis:
        D = madd(mm(L, C), mscal(-1, mm(C, ms(c, L))))
        cols.append([v for r in D for x in r for v in x.coords()])
    return 48 - rank_q(cols)
def in_commutant(L, C, c): return meq(mm(L, C), mm(C, ms(c, L)))
def vec(L): return [v for r in L for x in r for v in x.coords()]
def hensel_root(f, df, x0):
    x = x0
    for _ in range(12):
        x = (x - f(x) * pow(df(x), -1, 2 ** MP)) % 2 ** MP
    return x
W1 = hensel_root(lambda w: w * w + 5 * w + 64, lambda w: 2 * w + 5, 1)   # unit root
W2 = (-5 - W1) % 2 ** MP
thP = hensel_root(lambda y: y * y + y + 2, lambda y: 2 * y + 1, 0)       # theta at P+ (positive valuation)
thM = (-1 - thP) % 2 ** MP
gP = (1 + 2 * thP) % 2 ** MP; gM = (1 + 2 * thM) % 2 ** MP               # sqrt(-7) at P+ and P-
def decompose(L, V):
    """L = alpha I + gamma (8V); returns (alpha, gamma) in K."""
    W8 = mscal(8, V)
    gamma = L[0][1] * W8[0][1].inv()
    alpha = L[0][0] - gamma * W8[0][0]
    return alpha, gamma
def lam_val(alpha, gamma, wroot, w):
    """valuation at P of alpha + gamma * wroot, wroot a 2-adic integer."""
    ra, sa = red_P(alpha.a, w); rb, sb = red_P(alpha.b, w)
    ga, sga = red_P(gamma.a, w); gb, sgb = red_P(gamma.b, w)
    s = max(sa, sb, sga, sgb)
    def comb(r1, s1, r2, s2):
        return [((x << (s - s1)) + ((y * wroot) << (s - s2))) % 2 ** MP for x, y in zip(r1, r2)]
    re = comb(ra, sa, ga, sga); im = comb(rb, sb, gb, sgb)
    a = vW_pair([(x - y) % 2 ** MP for x, y in zip(re, im)], s); bb = vW_pair(im, s)
    return min(2 * a if a < INF else INF, 2 * bb + 1 if bb < INF else INF)
def translation(L, V):
    alpha, gamma = decompose(L, V)
    out = []
    for w in (PLUS, MINUS):
        out.append(lam_val(alpha, gamma, W1, w) - lam_val(alpha, gamma, W2, w))
    return tuple(out), alpha, gamma
def mul_t(p, q):  # Z[theta]
    a, b = p; c, d = q
    return (a * c - 2 * b * d, a * d + b * c - b * d)
def mul_e(x, y):
    A = (x[0], x[1]); B = (x[2], x[3]); C2 = (y[0], y[1]); D2 = (y[2], y[3])
    ac = mul_t(A, C2); bd = mul_t(B, D2); ad = mul_t(A, D2); bc = mul_t(B, C2)
    return (ac[0] - bd[0], ac[1] - bd[1], ad[0] + bc[0], ad[1] + bc[1])
def norm_abs(x):
    A = (x[0], x[1]); B = (x[2], x[3])
    n1 = mul_t(A, A); n2 = mul_t(B, B); s = (n1[0] + n2[0], n1[1] + n2[1])
    a, b = s
    return a * a - a * b + 2 * b * b
def smooth(n):
    n = abs(n)
    if n == 0: return False
    for p in (2, 7):
        while n % p == 0: n //= p
    return n == 1
def emb(x, th):   # Z[i, theta] -> (re, im) in Z_2 mod 2^MP
    return ((x[0] + x[1] * th) % 2 ** MP, (x[2] + x[3] * th) % 2 ** MP)
def vpi(re, im):
    a = v2i(re - im); b = v2i(im)
    return min(2 * a if a < INF else INF, 2 * b + 1 if b < INF else INF)
SQ33 = {(g, wr): ((2 * wr + 5) * pow(g, -1, 2 ** MP)) % 2 ** MP for g in (gP, gM) for wr in (W1, W2)}
def trans(A, Gm):
    out = []
    for th, g in ((thP, gP), (thM, gM)):
        ar, ai = emb(A, th); gr, gi = emb(Gm, th)
        vals = []
        for wr in (W1, W2):
            sq33 = SQ33[(g, wr)]
            vals.append(vpi((ar + gr * sq33) % 2 ** MP, (ai + gi * sq33) % 2 ** MP))
        out.append(vals[0] - vals[1])
    return tuple(out)

# ================================================================ the checks
def kel(x):
    """Z[i, theta] element (a0, a1, a2, a3) = a0 + a1 theta + i (a2 + a3 theta) as an element of K."""
    return K(Q7([x[0]]) + THETA.a * x[1], Q7([x[2]]) + THETA.a * x[3])
def sq33_matrix(V): return mscal(GAUSS.inv(), madd(mscal(16, V), mscal(5, IDM)))
def L_of(A, Gm, V): return madd(mscal(kel(A), IDM), mscal(kel(Gm), sq33_matrix(V)))
def dval(x): return (vP(x, PLUS), vP(x, MINUS))

say("== 1. The letter 5 at the Frobenius at 2 ==")
k5 = next(k for k in range(1, 7) if pow(5, k, 7) == 2)
check(k5 == 4, "5^k = 2 mod 7 first at k = 4, so the Frobenius at 2 of Definition D for the letter 5 is Phi^4")
for m in (1, 2, 3):
    c, C1, C, V = datum(5, m)                       # C sigma_4 = Phi^2, V = Phi^6
    C2 = mm(C, ms(4, C))                             # Phi^4 = C2 sigma_2
    e2 = [ed(C2, w) for w in (PLUS, MINUS)]
    V2 = mm(mm(C2, ms(2, C2)), ms(4, C2))            # (Phi^4)^3 = Phi^12
    dim = commutant_dim(C2, 2)
    gI = [[GAUSS, ZERO], [ZERO, GAUSS]]; iI = [[I_, ZERO], [ZERO, I_]]
    cand = [IDM, V, gI, mm(gI, V), iI, mm(iI, V), mm(gI, iI), mm(mm(gI, iI), V)]
    allin = all(in_commutant(L, C2, 2) for L in cand)
    say("   m = %d: ed of the linear part of Phi^4 at (P+, P-) = %s; commutant dimension %d" % (m, e2, dim))
    check(e2 == [(-4, 4), (-4, 4)], "letter 5, m = %d: Phi^4 moves the standard lattice by four coroots at each place over 2" % m)
    check(meq(V2, mm(V, V)), "letter 5, m = %d: (Phi^4)^3 = V^2, so Phi^4 translates the axis of V by two thirds of V's -12, that is -8" % m)
    check(dim == 8 and allin, "letter 5, m = %d: the commutant of Phi^4 has dimension 8 and is spanned by I, V, g, gV, i, iV, ig, igV" % m)
req5 = {"place split (Phi_1 only at P+, Phi_2' only at P-)": (0, 8), "equal split (two coroots each at each place)": (4, 4)}
for name, t in req5.items():
    check((t[0] + t[1]) % 6 != 0, "letter 5 at Phi^4: the %s needs t(L) = %s, whose sum %d is not divisible by 6" % (name, t, t[0] + t[1]))

say("\n== 2. Explicit S-units with translations (2, -2), (0, 6) and (2, 4) ==")
targets = {(2, -2): None, (0, 6): None, (2, 4): None}
R_A = 8
t0 = time.time()
rngA = range(-R_A, R_A + 1)
gels = [(a, b, c, d) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1) for d in (-1, 0, 1) if (a, b, c, d) != (0, 0, 0, 0)]
for Gm in gels:
    if all(v is not None for v in targets.values()): break
    g2 = mul_e(Gm, Gm); g33 = tuple(33 * v for v in g2)
    for A in ((a, b, c, d) for a in rngA for b in rngA for c in rngA for d in rngA):
        a2 = mul_e(A, A)
        n = (a2[0] - g33[0], a2[1] - g33[1], a2[2] - g33[2], a2[3] - g33[3])
        N = norm_abs(n)
        if N != 0 and smooth(N):
            t = trans(A, Gm)
            if t in targets and targets[t] is None: targets[t] = (A, Gm)
say("   found:", targets, "(%.1f s)" % (time.time() - t0))
check(all(v is not None for v in targets.values()), "S-units with translations (2, -2), (0, 6) and (2, 4) exist in the box")

# generators of the primes P+ and P- of E = Q(i, sqrt-7): elements of valuation (1, 0) and (0, 1)
gen = {}
small = range(-3, 4)
for x in ((a, b, c, d) for a in small for b in small for c in small for d in small):
    if x == (0, 0, 0, 0): continue
    v = dval(kel(x))
    if v in ((1, 0), (0, 1)) and v not in gen:
        nx = norm_abs(x)
        if smooth(nx): gen[v] = x
    if len(gen) == 2: break
say("   generators of P+ and P- in Z[i, theta]:", gen)
check(set(gen) == {(1, 0), (0, 1)}, "P+ and P- are principal in E = Q(i, sqrt-7), with generators of norm a power of 2")
def kpow(x, n):
    r = ONE
    if n >= 0:
        for _ in range(n): r = r * x
    else:
        xi = x.inv()
        for _ in range(-n): r = r * xi
    return r
def normalize(L):
    """scale L by an S-unit of E so that its determinant is a unit at both places over 2"""
    vd = dval(det(L))
    if vd[0] % 2 or vd[1] % 2: return None
    s = kpow(kel(gen[(1, 0)]), -vd[0] // 2) * kpow(kel(gen[(0, 1)]), -vd[1] // 2)
    return mscal(s, L)

say("\n== 3. The efficient unfoldings with unimodular partial twists, letter 3 ==")
c, C1, C, V = datum(3, 1)
Ls = {}
for t, (A, Gm) in targets.items():
    L = L_of(A, Gm, V)
    tm, _, _ = translation(L, V)
    Ln = normalize(L)
    ok = in_commutant(L, C, c) and tm == t and Ln is not None and dval(det(Ln)) == (0, 0)
    check(ok, "the element with translation %s: in the commutant, the matrix route gives the same translation, and it scales to determinant a unit at 2" % (t,))
    Ls[t] = Ln
L42 = normalize(mm(mm(Ls[(2, -2)], Ls[(2, -2)]), Ls[(0, 6)]))
check(translation(L42, V)[0] == (4, 2), "the product of (2, -2) twice and (0, 6) has translation (4, 2)")
Ls[(4, 2)] = L42
cinv = pow(c, -1, 7)
for t in ((2, 4), (4, 2)):
    L = Ls[t]
    e1 = [ed(mm(L, C), w) for w in (PLUS, MINUS)]; e2 = [ed(minv(L), w) for w in (PLUS, MINUS)]
    say("   t = %s: Phi_1 = L C has ed %s, Phi_2' = L^-1 has ed %s (at P+, P-)" % (t, e1, e2))
    eff = all((e1[j][1] - e1[j][0]) + (e2[j][1] - e2[j][0]) == 4 for j in (0, 1))
    uni = all(e[0] == -e[1] for e in e1 + e2)
    M1 = {a: mm(L, C) for a in range(1, 7)}; M2 = {a: minv(L) for a in range(1, 7)}
    comm = all(meq(mm(M1[a], ms(c, M2[(a * cinv) % 7])), mm(M2[a], M1[(c * a) % 7])) for a in range(1, 7))
    prod = all(meq(mm(M1[a], ms(c, M2[(a * cinv) % 7])), C) for a in range(1, 7))
    check(eff and uni and comm and prod,
          "t = %s: unimodular, efficient (the coroots add up to Phi_2's two at each place), commuting, product Phi_2 on all six graphs" % (t,))
L24 = Ls[(2, 4)]
check([ed(mm(L24, C), w) for w in (PLUS, MINUS)] == [(-1, 1), (0, 0)] and [ed(minv(L24), w) for w in (PLUS, MINUS)] == [(-1, 1), (-2, 2)],
      "t = (2, 4): Phi_1 is modified only at P+, its own leg on the graphs of 1, 2, 4 (one coroot); Phi_2' carries one coroot at P+ and two at P-")
lattice_ok = all((x % 2 == 0 and y % 2 == 0 and (x + y) % 6 == 0) for (x, y) in [(2, -2), (0, 6), (2, 4), (4, 2)])
eff_list = [(x, y) for x in (0, 2, 4) for y in (0, 2, 4) if (x + y) % 6 == 0]
check(lattice_ok and eff_list == [(0, 0), (2, 4), (4, 2)],
      "in the lattice {t even, t+ + t- = 0 mod 6} the efficient translations for Phi_2 (0 <= t <= 4 at each place) are exactly (0, 0), (2, 4), (4, 2)")

say("\n== 4. The letter 5 at Phi^4: an efficient unfolding with Phi_2' confined to one place ==")
c5, C15, C5, V5 = datum(5, 1)
C2 = mm(C5, ms(4, C5))
A, Gm = targets[(0, 6)]
L = normalize(L_of(A, Gm, V5))
t5 = translation(L, V5)[0]
e1 = [ed(mm(L, C2), w) for w in (PLUS, MINUS)]; e2 = [ed(minv(L), w) for w in (PLUS, MINUS)]
say("   letter 5: L with translation %s; Phi_1 = L C2 has ed %s, Phi_2' = L^-1 has ed %s" % (t5, e1, e2))
M1 = {a: mm(L, C2) for a in range(1, 7)}; M2 = {a: minv(L) for a in range(1, 7)}
comm = all(meq(mm(M1[a], ms(2, M2[(a * 4) % 7])), mm(M2[a], M1[(2 * a) % 7])) for a in range(1, 7))
prod = all(meq(mm(M1[a], ms(2, M2[(a * 4) % 7])), C2) for a in range(1, 7))
check(in_commutant(L, C2, 2) and t5 == (0, 6) and e2 == [(0, 0), (-3, 3)] and e1 == [(-4, 4), (-1, 1)] and comm and prod,
      "letter 5: t = (0, 6) gives Phi_2' three coroots at P- only and Phi_1 four at P+ and one at P-, commuting, product Phi^4 on all six graphs")
eff5 = [(x, y) for x in range(0, 9, 2) for y in range(0, 9, 2) if (x + y) % 6 == 0]
say("   letter 5: efficient translations allowed by the lattice:", eff5)
check((0, 8) not in eff5 and (4, 4) not in eff5 and (8, 0) not in eff5,
      "letter 5: the place splits (0, 8), (8, 0) and the equal split (4, 4) are not in the lattice")

say("\nFAILURES:", len(FAILS))
for f in FAILS: say("  ", f)
