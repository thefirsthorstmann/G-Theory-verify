#!/usr/bin/env python3
"""
section_13_1_proposition_13_1_3_and_theorem_13_1_4_the_twist_on_seven_tensor_seven.py (24 December 2026). The program
builds the twist on R7 (x) R7 with partial twists over psi2 (x) 1 and 1 (x) psi2, each modified only along its own
leg and with product Phi2 on every graph (Proposition 13.1.3), and decides whether level 7 has two legs or one orbit
of two crossings (Theorem 13.1.4).

Builds on: version 7, Definition 6.1 (Phi = F E_z(m) sigma_b, eta = -zeta_7^4), Lemma 6.6,
Propositions 9.2, 9.3, 9.15, 9.16, Corollary 9.6, Proposition 10.5; Definition 13.1.1 and Proposition 13.1.2.

Setting. R7 = Z[zeta_7, 1/7], K = Q(zeta_7, i). The structure at 2 of level 7 is Phi_2 = Phi^2 =
C sigma_c with C = C1 sigma_b(C1), C1 = F0 E_z(m), c = b^2 mod 7 (c = 2 for b = 3, c = 4 for
b = 5). On B = R7 (x) R7 (x) Z[i] = prod over a in (Z/7)^x of R7[i] (the graph of sigma_a is the
component where 1 (x) zeta = zeta^a (x) 1), partial twists Phi_1 = M1 (sigma_c (x) 1) and
Phi_2' = M2 (1 (x) sigma_c) act on components as (Phi_1 v)(a) = M1(a) sigma_c(v(a/c)) and
(Phi_2' v)(a) = M2(a) v(c a).

Pinned, all exact:
- The component map p(x, y) -> (p(zeta, zeta^a))_a is injective on Q(zeta_7) (x) Q(zeta_7) (rank 36),
  and the partial Frobenii act on components by the two formulas above.
- 8 tr V = -5 and det V = 1 for V = Phi^6 (Lemma 6.6), for b = 3 and 5 and every momentum m.
- At both places over 2 (P+ over x^3 + x + 1, P- over x^3 + x^2 + 1): the elementary divisors of C are
  (pi^-2, pi^2) and those of V are (pi^-6, pi^6), so the standard lattice lies on the axis of V
  (d = 12 equals the translation length).
- The linear maps commuting with Phi_2 form a Q-space of dimension 8, spanned by I, V, g, gV, i, iV,
  ig, igV (g = 1 + 2(zeta + zeta^2 + zeta^4), g^2 = -7): the commutant is Q(i, sqrt-7)[V].
- L = (5 + sqrt33)/2 / (1 + i), with sqrt33 = (16V + 5)/g, lies in the commutant, satisfies
  L^2 - (5/pi) L - 2/pi^2 = 0 ... (checked as varpi^2 = 5 varpi + 2), has determinant i, and translates
  the axis by +2 at one place over 2 and -2 at the other. Its partial twists: Phi_2' = L^-1 has one
  coroot at each place; Phi_1 = L C has one coroot at one place and three at the other.
- With M1(a) = L C and M2(a) = L^-1 (L in the commutant) the partial twists commute and their product
  is Phi_2 on all six graphs; the trivial unfolding is L = I.
- Translations computed two ways (eigenvalues in Q_2, and the field F = Q(i, sqrt7, sqrt33)) agree.
- Class group facts in Q(sqrt-231): (5 + sqrt-231)/2 has norm 64, so q^6 is principal; q^k is not
  principal for k = 1..5; q^j r is not principal for j = 0..5, with r the prime over 7.
- Search: every S-unit (S = {2, 7}) of F of the form A + G sqrt33, A and G in Z[i, theta], A with
  coefficients in [-8, 8] and G nonzero with coefficients in [-1, 1], has translation sum t+ + t- divisible
  by 6; none has (t+, t-) = (2, 2). (A consistency check of the proof of Theorem 13.1.4, not a proof.)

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

say("== 0. Arithmetic and the two places over 2 ==")
check(all(vP(K(2), w) == 2 and vP(PI, w) == 1 for w in (0, 1)), "v_P(2) = 2 and v_P(1 + i) = 1 at both places over 2")
check(rational(GAUSS * GAUSS) == -7, "g = 1 + 2(zeta + zeta^2 + zeta^4) satisfies g^2 = -7")
check((THETA * THETA + THETA + 2).is_zero(), "theta = zeta + zeta^2 + zeta^4 satisfies theta^2 + theta + 2 = 0")
check(vP(THETA, PLUS) == 2 and vP(THETA, MINUS) == 0, "theta generates P+ (valuation 2 = one prime of Q(sqrt-7) ramified by i), unit at P-")
check(all(vP(Z(j) - 1, w) == 0 for j in range(1, 7) for w in (0, 1)), "1 - zeta^j is a unit at 2 for j = 1..6 (so the graphs are disjoint integrally away from 7)")

say("\n== 1. R7 (x) R7 as the product of its six graphs ==")
def comp(p, a):  # p: dict (i, j) -> rational, as p(x, y) with x^7 = y^7 = 1
    r = Q7([0])
    for (i, j), v in p.items(): r = r + Q7.zeta(i + a * j) * v
    return r
rows = []
for i in range(7):
    for j in range(7):
        rows.append([c for a in range(1, 7) for c in comp({(i, j): 1}, a).c[:6]])
rk = rank_q(rows)
check(rk == 36, "the map Q[x,y]/(x^7-1, y^7-1) -> Q(zeta_7)^6, p -> (p(zeta, zeta^a))_a, has rank 36 = dim Q(zeta_7) (x) Q(zeta_7)")
random.seed(7)
ok1 = ok2 = True
for c in (2, 4):
    cinv = pow(c, -1, 7)
    for _ in range(20):
        p = {(random.randrange(7), random.randrange(7)): random.randint(-5, 5) for _ in range(6)}
        p1 = {}
        for (i, j), v in p.items(): p1[((c * i) % 7, j)] = p1.get(((c * i) % 7, j), 0) + v
        p2 = {}
        for (i, j), v in p.items(): p2[(i, (c * j) % 7)] = p2.get((i, (c * j) % 7), 0) + v
        for a in range(1, 7):
            ok1 &= (comp(p1, a) - comp(p, (a * cinv) % 7).sigma(c)).is_zero()
            ok2 &= (comp(p2, a) - comp(p, (c * a) % 7)).is_zero()
check(ok1, "(sigma_c (x) 1) acts on components as f -> (a -> sigma_c(f(a/c))), c = 2 and 4")
check(ok2, "(1 (x) sigma_c) acts on components as f -> (a -> f(c a)), c = 2 and 4")
legs = {}
for a in range(1, 7):
    l1 = [w for w in (PLUS, MINUS) if vP(THETA, w) > 0]                       # theta (x) 1 on component a
    l2 = [w for w in (PLUS, MINUS) if vP((ONE * -1 - THETA).sigma(a), w) > 0]  # 1 (x) theta-bar on component a
    legs[a] = (NAME[l1[0]], NAME[l2[0]])
say("   on the graph of sigma_a: (place of P+ of factor 1, place of P- of factor 2) =", legs)
check(all(legs[a] == ("P+", "P-") for a in (1, 2, 4)) and all(legs[a] == ("P+", "P+") for a in (3, 5, 6)),
      "the leg P+ of the first factor and the leg P- of the second are apart on the graphs of 1, 2, 4 and coincide on those of 3, 5, 6")

say("\n== 2. The structure at 2 of level 7 and its commutant ==")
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
results = {}
for b in (3, 5):
    for m in range(1, 7):
        c, C1, C, V = datum(b, m)
        t8 = rational(tr(V) * 8); dV = rational(det(V))
        eC = [ed(C, w) for w in (PLUS, MINUS)]; eV = [ed(V, w) for w in (PLUS, MINUS)]
        results[(b, m)] = (c, C1, C, V)
        say("   b = %d, m = %d: 8 tr V = %s, det V = %s, ed(C) = %s, ed(V) = %s" % (b, m, t8, dV, eC, eV))
        check(t8 == -5 and dV == 1, "b = %d, m = %d: 8 tr V = -5 and det V = 1 (Lemma 6.6)" % (b, m))
        check(eC == [(-2, 2)] * 2 and eV == [(-6, 6)] * 2,
              "b = %d, m = %d: C moves the standard lattice by twice the coroot, V by six coroots, at both places" % (b, m))
for (b, m) in [(3, 1), (3, 2), (5, 1), (5, 3)]:
    c, C1, C, V = results[(b, m)]
    dim = commutant_dim(C, c)
    gI = [[GAUSS, ZERO], [ZERO, GAUSS]]; iI = [[I_, ZERO], [ZERO, I_]]
    cand = [IDM, V, gI, mm(gI, V), iI, mm(iI, V), mm(gI, iI), mm(mm(gI, iI), V)]
    allin = all(in_commutant(L, C, c) for L in cand)
    rk8 = rank_q([vec(L) for L in cand])
    check(dim == 8 and allin and rk8 == 8,
          "b = %d, m = %d: the commutant of Phi_2 has dimension 8 and is spanned by I, V, g, gV, i, iV, ig, igV" % (b, m))

say("\n== 3. Translations along the axis of V, two ways ==")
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
check(v2i(thP) >= 1 and v2i(thM) == 0 and (gP * gP + 7) % 2 ** MP == 0 and (gP + gM) % 2 ** MP == 0,
      "theta embeds at P+ as the root of x^2 + x + 2 of positive valuation; g = sqrt(-7) has opposite signs at P+ and P-")
check((W1 * W1 + 5 * W1 + 64) % 2 ** MP == 0 and v2i(W1) == 0 and v2i(W2) == 6,
      "w^2 + 5w + 64 has roots w1 (a unit) and w2 (valuation 6) in Z_2 (Newton polygon)")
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
for (b, m) in [(3, 1), (3, 4), (5, 2)]:
    c, C1, C, V = results[(b, m)]
    sq33 = mscal(GAUSS.inv(), madd(mscal(16, V), mscal(5, IDM)))
    check(meq(mm(sq33, sq33), mscal(33, IDM)), "b = %d, m = %d: (16V + 5)/g squares to 33" % (b, m))
    varpi = mscal(Fr(1, 2), madd(mscal(5, IDM), sq33))
    check(meq(mm(varpi, varpi), madd(mscal(5, varpi), mscal(2, IDM))) and rational(det(varpi)) == -2,
          "b = %d, m = %d: varpi = (5 + sqrt33)/2 satisfies varpi^2 = 5 varpi + 2 and has determinant -2" % (b, m))
    L = mscal(PI.inv(), varpi)
    dL = det(L)
    check(in_commutant(L, C, c) and (dL - I_).is_zero(), "b = %d, m = %d: L = varpi/(1+i) commutes with Phi_2 and has determinant i" % (b, m))
    tV, aV, gV_ = translation(V, V); tL, aL, gL = translation(L, V); tI = (0, 0)
    fixed = all((x.sigma(c) - x).is_zero() for x in (aL, gL))
    check(fixed, "b = %d, m = %d: the coefficients of L on I and 8V lie in Q(i, sqrt-7) (fixed by sigma_c)" % (b, m))
    say("   b = %d, m = %d: translations (t at P+, t at P-): V %s, L %s" % (b, m, tV, tL))
    check(tV == (-12, -12) and sorted(tL) == [-2, 2] and tL[0] == -tL[1],
          "b = %d, m = %d: V translates by -12 at both places; L by +2 at one place and -2 at the other" % (b, m))
    eLinv = [ed(minv(L), w) for w in (PLUS, MINUS)]; eLC = [ed(mm(L, C), w) for w in (PLUS, MINUS)]
    say("   b = %d, m = %d: Phi_2' = L^-1 has ed %s; Phi_1 = L C has ed %s (at P+, P-)" % (b, m, eLinv, eLC))
    pred = [(-abs(t - 4) // 2, abs(t - 4) // 2) for t in tL]
    check(eLinv == [(-1, 1), (-1, 1)] and eLC == pred and sorted(abs(e[0]) for e in eLC) == [1, 3],
          "b = %d, m = %d: Phi_2' carries one coroot at each place; Phi_1 carries one at one place and three at the other, as the translations predict" % (b, m))
    # the two-way check: the same translations from the abstract field F = Q(i, sqrt7, sqrt33)
    tabs = []
    for gX in (gP, gM):
        vals = []
        for wr in (W1, W2):
            sqv = ((2 * wr + 5) * pow(gX, -1, 2 ** MP)) % 2 ** MP
            vals.append(2 * v2i((5 + sqv) % 2 ** MP) - 2 - 1)     # varpi = (5 + sqrt33)/2, then / pi
        tabs.append(vals[0] - vals[1])
    check(tuple(tabs) == tL, "b = %d, m = %d: the field computation in F gives the same translations of L, %s" % (b, m, tuple(tabs)))

say("\n== 4. The partial twists on the six graphs ==")
for (b, m) in [(3, 1), (5, 1)]:
    c, C1, C, V = results[(b, m)]
    cinv = pow(c, -1, 7)
    sq33 = mscal(GAUSS.inv(), madd(mscal(16, V), mscal(5, IDM)))
    Lw = mscal(PI.inv(), mscal(Fr(1, 2), madd(mscal(5, IDM), sq33)))
    for name, L in (("I (trivial unfolding)", IDM), ("V", V), ("varpi/pi", Lw)):
        M1 = {a: mm(L, C) for a in range(1, 7)}
        Li = minv(L)
        M2 = {a: Li for a in range(1, 7)}
        comm = all(meq(mm(M1[a], ms(c, M2[(a * cinv) % 7])), mm(M2[a], M1[(c * a) % 7])) for a in range(1, 7))
        prod = all(meq(mm(M1[a], ms(c, M2[(a * cinv) % 7])), C) for a in range(1, 7))
        e1 = [ed(M1[1], w) for w in (PLUS, MINUS)]; e2 = [ed(M2[1], w) for w in (PLUS, MINUS)]
        say("   b = %d, L = %s: Phi_1 ed %s, Phi_2' ed %s (P+, P-)" % (b, name, e1, e2))
        check(comm and prod, "b = %d, L = %s: the partial twists commute and multiply to Phi_2 on all six graphs" % (b, name))
    choice = {1: IDM, 2: V, 4: Lw, 3: Lw, 5: IDM, 6: mm(V, Lw)}
    M1 = {a: mm(choice[a], C) for a in range(1, 7)}
    M2 = {a: minv(choice[(c * a) % 7]) for a in range(1, 7)}
    comm = all(meq(mm(M1[a], ms(c, M2[(a * cinv) % 7])), mm(M2[a], M1[(c * a) % 7])) for a in range(1, 7))
    prod = all(meq(mm(M1[a], ms(c, M2[(a * cinv) % 7])), C) for a in range(1, 7))
    check(comm and prod, "b = %d: with L_a chosen independently on each graph (M1(a) = L_a C, M2(a) = L_(ca)^-1) the partial twists still commute and multiply to Phi_2" % b)
    check(ed(C, MINUS) == (-2, 2),
          "b = %d: on the graphs of 3, 5, 6 the legs P+ (factor 1) and P- (factor 2) both sit at P+, while Phi_2 is modified at P- by twice the coroot" % b)

say("\n== 5. The class of the prime over 2 in Q(sqrt-231) ==")
def represented(n):   # n = (x^2 + 231 y^2)/4 with x = y mod 2 ?
    sols = []
    y = 0
    while 231 * y * y <= 4 * n:
        r = 4 * n - 231 * y * y
        x = int(r ** 0.5)
        while x * x < r: x += 1
        while x * x > r: x -= 1
        if x * x == r and (x - y) % 2 == 0: sols.append((x, y))
        y += 1
    return sols
check(represented(64) and (5, 1) in represented(64), "(5 + sqrt-231)/2 has norm 64 (q^6 principal; 5 odd, so it is prime to its conjugate at 2)")
for k in range(1, 6):
    sols = [s for s in represented(2 ** k) if s[1] != 0]
    check(not sols, "q^%d is not principal: x^2 + 231 y^2 = 4 * 2^%d has no solution with y != 0" % (k, k))
for j in range(0, 6):
    check(not represented(7 * 2 ** j), "q^%d r is not principal (no element of norm 7 * 2^%d)" % (j, j))

say("\n== 6. Search: translation sums of S-units of F = Q(i, sqrt7, sqrt33) ==")
# elements A + G sqrt33 (over 2), A, G in Z[i, theta]; basis (1, theta, i, i theta), theta^2 = -theta - 2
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
RA, RG = 8, 1
els = [(a, b, c, d) for a in range(-RA, RA + 1) for b in range(-RA, RA + 1) for c in range(-RA, RA + 1) for d in range(-RA, RA + 1)]
gels = [(a, b, c, d) for a in range(-RG, RG + 1) for b in range(-RG, RG + 1) for c in range(-RG, RG + 1) for d in range(-RG, RG + 1)]
sq = {e: mul_e(e, e) for e in set(els) | set(gels)}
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
t0 = time.time()
hits = {}
nG = 0
for Gm in gels:
    if Gm == (0, 0, 0, 0): continue
    g2 = sq[Gm]; g33 = tuple(33 * v for v in g2)
    for A in els:
        a2 = sq[A]
        n = (a2[0] - g33[0], a2[1] - g33[1], a2[2] - g33[2], a2[3] - g33[3])
        N = norm_abs(n)
        if N != 0 and smooth(N):
            t = trans(A, Gm)
            hits.setdefault(t, (A, Gm))
            nG += 1
say("   box: A coefficients in [-%d, %d], G in [-%d, %d]: %d pairs, %d S-units with G != 0, distinct translations %d, %.1f s"
    % (RA, RA, RG, RG, len(els) * (len(gels) - 1), nG, len(hits), time.time() - t0))
say("   translations found:", sorted(hits))
sums = sorted(set(t[0] + t[1] for t in hits))
say("   translation sums t+ + t- found:", sums)
check(all(s % 6 == 0 for s in sums), "every S-unit found has t+ + t- divisible by 6, as the norm to Q(sqrt-231) requires")
check((2, 2) not in hits and all(t[0] + t[1] != 4 for t in hits), "no S-unit found has translation (2, 2), or any sum 4")

say("\nFAILURES:", len(FAILS))
for f in FAILS: say("  ", f)
