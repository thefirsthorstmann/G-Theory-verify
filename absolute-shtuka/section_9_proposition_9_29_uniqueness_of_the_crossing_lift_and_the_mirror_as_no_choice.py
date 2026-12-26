#!/usr/bin/env python3
"""
section_9_proposition_9_29_uniqueness_of_the_crossing_lift_and_the_mirror_as_no_choice.py (24 December 2026). The
program asks whether the crossing lift is unique, so that Lemma H becomes a theorem, gives the counterexample where
uniqueness fails, and says whether the mirror condition M is derived from that principle or only restates it
(Proposition 9.29).

Builds on: section_9_proposition_9_29_the_mirror_and_the_symmetry_clause.py (the monoid of monomial semilinear
endomorphisms, Gamma, T, the lifted mirror mu, the test family); version 7, Section 9.9 (Propositions 9.18 and 9.24)
and Proposition A.1.4 (the sixteen matrices of the eight third turns); Theorem 2.27 (P6, and whether the direction of
the passage is a datum).

Model as in section_9_proposition_9_29_the_mirror_and_the_symmetry_clause.py: R = Z[zeta_7, i][1/7], A = R[[u]], phi = (2, 0, 2), the letters (a, 0, 1),
the letter lifts (b, j, 2^k) with c0 = zeta^j, the coordinate changes (1, e, 1). A crossing lift
is lambda = pi - c u with pi = 1 + i (monomial), or lambda = (pi - u) w with w a unit polynomial.

Pinned, all exact:
- Section 1: the four lifts (j, c) = (0, 1), (0, i), (0, -1), (0, -i) all satisfy Lemma H and give
  one point of Div^1, and lie in four different isomorphism classes; (0, 1) and (0, zeta^-1) lie
  in different classes; the formal quotient of pi - a u by pi - b u has a coefficient that is not
  integral at 2 for (a, b) = (1, i) and (1, zeta^-1), so the leg ideals differ;
- Section 2: each of the sixteen matrices of the third turns factors as lower unipotent times
  diag(d1, 1/d1) times upper unipotent with unipotent parts over Z[i]; 1/d1 runs over the four
  generators 1 + i, 1 - i, -1 + i, -1 - i of the prime over 2, each four times; for the turning
  unit 1/d1 = 1 - i, and with pi = 1 + i its factor is diag(i pi^-1, -i pi), as the paper states;
- Section 3: E(u) = u^2 - 2u + 2 = (u - pi)(u - pibar); pi/pibar = i; among the test directions
  and the units of Z[i], pi/c is a zero of E exactly for c = 1 and c = i; 1 - zeta^j has norm 49
  for j = 1..6; the base-change clause (BK) holds exactly for (j, c) = (0, 1) and (0, i), and
  both satisfy Lemma H, the mirror condition and one point of Div^1; every letter fixes pi; the
  discriminant of x^(2^n) - pi has norm 2^5, 2^19, 2^55 for n = 1, 2, 3, and that of the seventh
  cyclotomic polynomial is -7^5;
- Section 4: for lambda = (pi - u) w, mu(lambda) = (pi - u) mu(w) and sigma~(lambda) =
  (pi - u^(2^k)) sigma~(w); the leg is fixed by the mirror for every w, while mu(lambda) = lambda,
  the class fixed by the mirror, and Lemma H hold exactly as the table says; w = 1 + zeta u gives
  one point of Div^1 with mu(lambda) != lambda and no letter-fixed class;
- Section 5: lambda lambda-bar = E(u); pi - i u = i (pibar - u); the coroot of pi - u sits at
  u = pi and that of pi - i u at u = pibar; for b = 5, k = 1, sigma~ = phi o mu with mu = (6, 0, 1)
  in the letter coordinate, and sigma~^2 = phi^2; for b = 3, k = 2, sigma~ = phi^2 o mu;
- Section 6: sigma_-1(eta) = eta^-1 for the phase eta = -zeta^4, and the letters carrying eta to
  eta or eta^-1 are exactly 1 and 6, the letter fixing eta exactly 1; on the test family, the
  class of a lift is fixed by the mirror exactly when mu fixes lambda, and fixed by every letter
  exactly when it contains a lift satisfying Lemma H; the lifts (0, zeta^-1) and (1, 1) fail the
  mirror condition and reduce to the walk;
- Section 7: through 1/7 the mirror is the shift of the line by three, d -> 9 - d.

READING, open (may or may not be physics in terms of our current understanding): see
subsection 13.3.
"""
import sys
from itertools import product
from fractions import Fraction as Fr

FAILS = []
def say(*a): print(" ".join(str(x) for x in a)); sys.stdout.flush()
def check(c, label):
    say(("PASS  " if c else "FAIL  ") + label)
    if not c: FAILS.append(label)

# ---------------- Q(zeta_7)(i), cyclic form (re-implemented from section_9_proposition_9_29_the_mirror_and_the_symmetry_clause.py; no import) ----------------
def nz(c):
    t = c[6]
    return tuple(x - t for x in c) if t else tuple(c)
class E:
    __slots__ = ("a", "b")
    def __init__(self, a, b=None):
        self.a = nz(tuple(Fr(x) for x in a)); self.b = nz(tuple(Fr(x) for x in (b or [0] * 7)))
    @staticmethod
    def zeta(j):
        c = [0] * 7; c[j % 7] = 1
        return E(c)
    @staticmethod
    def rat(q, im=0): return E([q] + [0] * 6, [im] + [0] * 6)
    def __add__(s, o): return E([x + y for x, y in zip(s.a, o.a)], [x + y for x, y in zip(s.b, o.b)])
    def __neg__(s): return E([-x for x in s.a], [-x for x in s.b])
    def __sub__(s, o): return s + (-o)
    @staticmethod
    def _m(p, q):
        r = [Fr(0)] * 7
        for i, x in enumerate(p):
            if x:
                for j, y in enumerate(q):
                    if y: r[(i + j) % 7] += x * y
        return r
    def __mul__(s, o):
        ac, bd, ad, bc = E._m(s.a, o.a), E._m(s.b, o.b), E._m(s.a, o.b), E._m(s.b, o.a)
        return E([x - y for x, y in zip(ac, bd)], [x + y for x, y in zip(ad, bc)])
    def sigma(s, t):
        def sg(p):
            r = [Fr(0)] * 7
            for j, x in enumerate(p): r[(t * j) % 7] += x
            return r
        return E(sg(s.a), sg(s.b))
    def ibar(s): return E(s.a, [-x for x in s.b])
    def key(s): return (s.a, s.b)
    def is_zero(s): return all(x == 0 for x in s.a) and all(x == 0 for x in s.b)
    def __eq__(s, o): return (s - o).is_zero()
def ofkey(k): return E(list(k[0]), list(k[1]))
ONE, ZERO, I_ = E.rat(1), E.rat(0), E.rat(0, 1)
PI = E.rat(1, 1)
PIBAR = E.rat(1, -1)
PIINV = E.rat(Fr(1, 2), Fr(-1, 2))          # 1/(1 + i) = (1 - i)/2

def ksig(kc, t):
    a, b = kc; ra = [0] * 7; rb = [0] * 7
    for j in range(7):
        ra[(t * j) % 7] = a[j]; rb[(t * j) % 7] = b[j]
    return (nz(ra), nz(rb))
def kshift(kc, e):
    a, b = kc; ra = [0] * 7; rb = [0] * 7
    for j in range(7):
        ra[(j + e) % 7] = a[j]; rb[(j + e) % 7] = b[j]
    return (nz(ra), nz(rb))

def normQ(x):
    pr = ONE
    for t in range(1, 7):
        y = x.sigma(t); pr = pr * y * y.ibar()
    assert all(v == 0 for v in pr.a[1:]) and all(v == 0 for v in pr.b)
    return pr.a[0]
def v2(q):
    q = Fr(q); n, d, v = q.numerator, q.denominator, 0
    while n % 2 == 0: n //= 2; v += 1
    while d % 2 == 0: d //= 2; v -= 1
    return v

# ---------------- the monoid of monomial semilinear endomorphisms (as in section_9_proposition_9_29_the_mirror_and_the_symmetry_clause.py) ----------------
def comp(g, h):
    (a, e, d), (a2, e2, d2) = g, h
    return ((a * a2) % 7, (a * e2 + e * d2) % 7, d * d2)
def inv(g):
    a, e, d = g
    assert d == 1
    ai = pow(a, -1, 7)
    return (ai, (-ai * e) % 7, 1)
def conj(g, h): return comp(comp(g, h), inv(g))
def act(g, p):
    a, e, d = g
    out = {}
    for j, r in p.items():
        c = r.sigma(a) * E.zeta((e * j) % 7)
        out[d * j] = (out[d * j] + c) if (d * j) in out else c
    return {x: y for x, y in out.items() if not y.is_zero()}
def peq(p, q):
    return all((p.get(x, ZERO) - q.get(x, ZERO)).is_zero() for x in set(p) | set(q))
def pmul(p, q):
    out = {}
    for i, x in p.items():
        for j, y in q.items():
            out[i + j] = (out[i + j] + x * y) if (i + j) in out else x * y
    return {x: y for x, y in out.items() if not y.is_zero()}
def pev(p, x):
    out = ZERO; xp = ONE; m = max(p) if p else 0
    for j in range(m + 1):
        if j in p: out = out + p[j] * xp
        xp = xp * x
    return out

GAMMA = [(a, e, 1) for a in range(1, 7) for e in range(7)]
T = [(1, e, 1) for e in range(7)]
ID = (1, 0, 1)
KOF = {3: 2, 5: 1}          # least n = 2k: 4 for b = 3, 2 for b = 5

# the test family of section_9_proposition_9_29_the_mirror_and_the_symmetry_clause.py, Section 3: six base directions closed under the letters and under T
base = {"1": ONE, "i": I_, "zeta + zeta^-1": E.zeta(1) + E.zeta(6), "1 + i zeta": ONE + I_ * E.zeta(1),
        "2 + zeta": E.rat(2) + E.zeta(1), "1 + zeta + zeta^2": ONE + E.zeta(1) + E.zeta(2)}
fam = {}
for n, w in base.items():
    kw = w.key()
    for a in range(1, 7):
        for e in range(7):
            fam.setdefault(kshift(ksig(kw, a), e), n)
MU4 = {"1": ONE, "i": I_, "-1": -ONE, "-i": -I_}

def mu_of(b, j): return (6, (-j * pow(b, -1, 7)) % 7, 1)
def lemma_h(j, kc): return j == 0 and all(ksig(kc, a) == kc for a in range(2, 7))
def one_point(b, j, kc):
    k = KOF[b]
    return kshift(ksig(kc, b), j) == ksig(kc, pow(2, k, 7))
def mu_fixes(b, j, kc): return kshift(ksig(kc, 6), mu_of(b, j)[1]) == kc
def same_class(b, x, y):
    D = 2 ** KOF[b]
    return any(conj((1, s, 1), (b, x[0], D))[1] == y[0] and kshift(x[1], s) == y[1] for s in range(7))

say("== 1. Uniqueness fails as stated: lifts with the same frame, letter, Frobenius and walk ==")
for b in (3, 5):
    k = KOF[b]
    data = [(0, c.key()) for c in MU4.values()]
    allh = all(lemma_h(j, kc) and one_point(b, j, kc) and mu_fixes(b, j, kc) for j, kc in data)
    check(allh, "b = %d: the four lifts (0, c), c in {1, i, -1, -i}, all satisfy Lemma H, the mirror condition and one point of Div^1" % b)
    distinct = all(not same_class(b, x, y) for x in data for y in data if x != y)
    check(distinct, "b = %d: no two of them are isomorphic: no coordinate change u -> zeta^s u carries one to another" % b)
    x0, x1 = (0, ONE.key()), (0, E.zeta(6).key())
    check(not same_class(b, x0, x1) and lemma_h(*x0) and not lemma_h(*x1) and not one_point(b, *x1),
          "b = %d: (0, 1) and (0, zeta^-1) are not isomorphic; the first satisfies Lemma H and the second gives two points of Div^1" % b)
def quotient_coeffs(a, b, n):
    # the formal solution v of pi - a u = v (pi - b u): v_0 = 1, v_1 = (b - a)/pi, v_j = v_(j-1) b / pi
    v = [ONE, (b - a) * PIINV]
    for _ in range(2, n): v.append(v[-1] * b * PIINV)
    return v
for (na, a), (nb, bb) in ((("1", ONE), ("i", I_)), (("1", ONE), ("zeta^-1", E.zeta(6)))):
    v = quotient_coeffs(a, bb, 4)
    vals = [v2(normQ(x)) for x in v]
    say("   pi - %s u over pi - %s u: 2-adic valuations of the norms of v_0..v_3: %s" % (na, nb, vals))
    check(any(x < 0 for x in vals), "the quotient (pi - %s u)/(pi - %s u) has a coefficient that is not integral at 2, so the two leg ideals differ" % (na, nb))
check(all(pev({0: PI, 1: -c}, ZERO) == PI for c in MU4.values()) and pev({0: PI, 1: -E.zeta(6)}, ZERO) == PI,
      "every one of these crossing lifts has lambda(0) = pi, so each reduces at u = 0 to the crossing F E_z(m) of the walk")

say("\n== 2. The frame names the prime over 2, not a generator of it ==")
class Gq:
    __slots__ = ("x", "y")
    def __init__(s, x, y=0): s.x = Fr(x); s.y = Fr(y)
    def __add__(s, o): return Gq(s.x + o.x, s.y + o.y)
    def __sub__(s, o): return Gq(s.x - o.x, s.y - o.y)
    def __mul__(s, o): return Gq(s.x * o.x - s.y * o.y, s.x * o.y + s.y * o.x)
    def inv(s):
        n = s.x * s.x + s.y * s.y
        return Gq(s.x / n, -s.y / n)
    def __truediv__(s, o): return s * o.inv()
    def __eq__(s, o): return s.x == o.x and s.y == o.y
    def __hash__(s): return hash((s.x, s.y))
    def __repr__(s): return "%s%+si" % (s.x, s.y)
def mm(P, Q): return [[P[r][0] * Q[0][c] + P[r][1] * Q[1][c] for c in range(2)] for r in range(2)]
gpi, gpib, gI = Gq(1, 1), Gq(1, -1), Gq(0, 1)
units = [Gq(1), Gq(0, 1), Gq(-1), Gq(0, -1)]
gens = [Gq(1, 1), Gq(1, -1), Gq(-1, 1), Gq(-1, -1)]
tally = {g: 0 for g in gens}
ok_fact = True
names = {}
for a, bq, cq, d in product((1, -1), repeat=4):
    h = Fr(1, 2)
    F = [[Gq(h * a, h * d), Gq(h * cq, h * bq)], [Gq(-h * cq, h * bq), Gq(h * a, -h * d)]]
    det = F[0][0] * F[1][1] - F[0][1] * F[1][0]
    d1 = F[0][0]; r = F[0][1] / d1; l = F[1][0] / d1; d2 = F[1][1] - l * d1 * r
    L = [[Gq(1), Gq(0)], [l, Gq(1)]]; Dg = [[d1, Gq(0)], [Gq(0), d2]]; U = [[Gq(1), r], [Gq(0), Gq(1)]]
    back = mm(mm(L, Dg), U)
    ok = (det == Gq(1) and d1 * d2 == Gq(1) and l in units and r in units
          and all(back[i][j] == F[i][j] for i in range(2) for j in range(2))
          and (d1 * gpi) in units)
    ok_fact = ok_fact and ok
    g = d1.inv()
    if g in tally: tally[g] += 1
    names[(a, bq, cq, d)] = g
check(ok_fact, "each of the sixteen matrices 1/2(+-I +- i s_x +- i s_y +- i s_z) has determinant 1 and factors as [[1,0],[l,1]] diag(d1, 1/d1) [[1,r],[0,1]] with l, r units of Z[i], and d1 (1 + i) a unit")
say("   the generator 1/d1 named by the factorization, over the sixteen matrices:", {repr(g): n for g, n in tally.items()})
check(all(n == 4 for n in tally.values()) and sum(tally.values()) == 16,
      "1/d1 runs over the four generators 1 + i, 1 - i, -1 + i, -1 - i of the prime over 2, each four times")
F0 = [[Gq(Fr(1, 2), Fr(1, 2)), Gq(Fr(1, 2), Fr(1, 2))], [Gq(Fr(-1, 2), Fr(1, 2)), Gq(Fr(1, 2), Fr(-1, 2))]]
A0 = [[Gq(1), Gq(0)], [gI, Gq(1)]]; B0 = [[Gq(1), Gq(1)], [Gq(0), Gq(1)]]
Dpaper = [[gI / gpi, Gq(0)], [Gq(0), Gq(0, -1) * gpi]]
prod_ok = all(mm(mm(A0, Dpaper), B0)[i][j] == F0[i][j] for i in range(2) for j in range(2))
check(prod_ok and names[(1, 1, 1, 1)] == gpib and gI / gpi == gpib.inv() and Gq(0, -1) * gpi == gpib,
      "the turning unit F0 = A diag(i pi^-1, -i pi) B (the paper's factorization), and diag(i pi^-1, -i pi) = diag(pibar^-1, pibar): its own generator is 1 - i")

say("\n== 3. The base-change clause (BK) ==")
Eu = {0: E.rat(2), 1: E.rat(-2), 2: ONE}
check(peq(pmul({0: -PI, 1: ONE}, {0: -PIBAR, 1: ONE}), Eu), "E(u) = u^2 - 2u + 2 = (u - pi)(u - pibar), the Eisenstein polynomial of pi = 1 + i over W")
check(pev(Eu, PI).is_zero() and pev(Eu, PIBAR).is_zero() and PI == PIBAR * I_,
      "pi and pibar are the zeros of E, and pi = i pibar, so pi/pibar = i")
dirs = dict(fam)
for n, c in MU4.items(): dirs.setdefault(c.key(), n)
eis = [kc for kc in dirs if (PI * PI - E.rat(2) * PI * ofkey(kc) + E.rat(2) * ofkey(kc) * ofkey(kc)).is_zero()]
check(sorted(eis) == sorted([ONE.key(), I_.key()]),
      "among the %d directions (the test family and the units of Z[i]), the zero pi/c of pi - c u is a zero of E exactly for c = 1 and c = i" % len(dirs))
n49 = [normQ(ONE - E.zeta(j)) for j in range(1, 7)]
check(all(x == 49 for x in n49), "1 - zeta^j has norm 49 for j = 1..6: the seventh roots of unity are distinct modulo every prime over 2")
for b in (3, 5):
    bk = [(j, kc) for j in range(7) for kc in dirs if j == 0 and kc in eis]
    good = all(lemma_h(j, kc) and mu_fixes(b, j, kc) and one_point(b, j, kc) for j, kc in bk)
    check(sorted(bk) == sorted([(0, ONE.key()), (0, I_.key())]) and good,
          "b = %d: (BK) holds exactly for (j, c) = (0, 1) and (0, i), and both satisfy Lemma H, the mirror condition and one point of Div^1" % b)
    check(not same_class(b, (0, ONE.key()), (0, I_.key())), "b = %d: the two (BK) lifts are not isomorphic (they are the two embeddings of E)" % b)
check(all(PI.sigma(a) == PI and PIBAR.sigma(a) == PIBAR for a in range(1, 7)), "every letter fixes pi and pibar, and E(u) has rational integer coefficients")
try:
    from sympy import symbols, discriminant, I as sI, expand, cyclotomic_poly, re, im
    X = symbols("x")
    nd = []
    for n in (1, 2, 3):
        dd = expand(discriminant(X ** (2 ** n) - (1 + sI), X))
        nd.append(int(expand(re(dd) ** 2 + im(dd) ** 2)))
    d7 = int(discriminant(cyclotomic_poly(7, X), X))
    say("   norms of disc(x^(2^n) - (1 + i)), n = 1, 2, 3:", nd, "; disc of the seventh cyclotomic polynomial:", d7)
    check(nd == [2 ** 5, 2 ** 19, 2 ** 55] and d7 == -7 ** 5,
          "only primes over 2 divide the discriminants of x^(2^n) - pi, and 7 is the only prime dividing that of Q(zeta_7): the tower Q(i, pi^(1/2^n)) meets Q(zeta_7, i) in Q(i)")
except ImportError:
    check(False, "sympy is needed for the discriminants")

say("\n== 4. One point of Div^1 is a property of the leg ideal, not of the element lambda ==")
LEG = {0: PI, 1: -ONE}
ws = [("1 + zeta u", {0: ONE, 1: E.zeta(1)}), ("1 + (zeta + zeta^-1) u", {0: ONE, 1: E.zeta(1) + E.zeta(6)}),
      ("1 + i u", {0: ONE, 1: I_}), ("1 + zeta u^2", {0: ONE, 2: E.zeta(1)}), ("1 + (1 + i zeta) u", {0: ONE, 1: ONE + I_ * E.zeta(1)})]
expect = {"1 + zeta u": (False, False, False), "1 + (zeta + zeta^-1) u": (True, True, False), "1 + i u": (True, True, True),
          "1 + zeta u^2": (False, False, False), "1 + (1 + i zeta) u": (False, False, False)}
for b in (3, 5):
    k = KOF[b]; D = 2 ** k
    sig = (b, 0, D); MU = (6, 0, 1)
    rows_ok = True
    for name, w in ws:
        lam = pmul(LEG, w)
        units_ok = all(v2(normQ(cf)) == 0 for e2, cf in w.items() if e2 > 0)
        mu_l = act(MU, lam); sig_l = act(sig, lam)
        leg_mu = peq(mu_l, pmul(LEG, act(MU, w)))
        leg_sig = peq(sig_l, pmul({0: PI, D: -ONE}, act(sig, w)))
        one = units_ok and leg_mu and leg_sig
        m_el = peq(mu_l, lam)
        mclass = any(conj((6, 0, 1), sig) == conj((1, s, 1), sig) and peq(act((6, 0, 1), lam), act((1, s, 1), lam)) for s in range(7))
        lclass = all(any(conj((a, 0, 1), sig) == conj((1, s, 1), sig) and peq(act((a, 0, 1), lam), act((1, s, 1), lam)) for s in range(7)) for a in range(2, 7))
        hel = all(peq(act((a, 0, 1), lam), lam) for a in range(2, 7))
        say("   b = %d, lambda = (pi - u)(%s): leg fixed by the mirror and one point %-5s mu(lambda) = lambda %-5s class fixed by the mirror %-5s class fixed by every letter %-5s Lemma H %s"
            % (b, name, one, m_el, mclass, lclass, hel))
        if not (one and (m_el, mclass, hel) == expect[name] and lclass == hel and m_el == mclass): rows_ok = False
    check(rows_ok, "b = %d: for every w the leg (pi - u) is fixed by mu and sigma~ carries it to (pi - u^%d), so the legs are one point of Div^1; mu(lambda) = lambda, the class fixed by the mirror, and Lemma H hold as tabled" % (b, D))
lamc = pmul({0: PI, 1: -I_}, {0: ONE, 1: E.zeta(1)})        # the other embedding: i (pibar - u)(1 + zeta u)
check(peq(pmul({0: PI, 1: -I_}, {0: ONE}), pmul({0: I_}, {0: PIBAR, 1: -ONE})) and peq(act((6, 0, 1), {0: PI, 1: -I_}), {0: PI, 1: -I_})
      and not peq(act((6, 0, 1), lamc), lamc),
      "at the other embedding, lambda = i (pibar - u)(1 + zeta u): the leg (pibar - u) is fixed by the mirror and the element is not")
mono_ok = True; n_neq = 0; cache = {}
for b in (3, 5):
    for j in range(7):
        mu = mu_of(b, j)
        for kc in fam:
            c = ofkey(kc); lam = {0: PI, 1: -c}
            elem_fixed = peq(act(mu, lam), lam)
            ak = kshift(ksig(kc, 6), mu[1])                         # mu(lambda) = pi - a' u
            if ak == kc:
                ideal_fixed = True
            else:
                n_neq += 1
                if (ak, kc) not in cache:
                    a2 = ofkey(ak)
                    js = v2(normQ(c - a2)) // 6 + 1                 # v_js = (c - a') c^(js-1) / pi^js has a norm of negative 2-adic valuation
                    vj = c - a2
                    for _ in range(js - 1): vj = vj * c
                    for _ in range(js): vj = vj * PIINV
                    cache[(ak, kc)] = v2(normQ(vj)) < 0
                ideal_fixed = not cache[(ak, kc)]
            if ideal_fixed != elem_fixed: mono_ok = False
check(mono_ok, "for monomial crossing lifts on the test family, mu fixes the leg ideal exactly when it fixes lambda: whenever mu(lambda) != lambda, the quotient mu(lambda)/lambda has a coefficient not integral at 2 (%d such data over both letters)" % n_neq)

say("\n== 5. Breuil-Kisin heights, the embeddings, and the factorization through phi^k ==")
lam1 = {0: PI, 1: -ONE}; lamb = {0: PIBAR, 1: -ONE}
check(peq(pmul(lam1, lamb), Eu), "lambda lambda-bar = (pi - u)(pibar - u) = E(u): the minuscule lift twisted by lambda-bar has its cokernel killed by E (height one)")
check(pev(lam1, PI).is_zero() and not pev(lam1, PIBAR).is_zero() and pev({0: PI, 1: -I_}, PIBAR).is_zero() and not pev({0: PI, 1: -I_}, PI).is_zero(),
      "the coroot of pi - u sits at u = pi and that of pi - i u at u = pibar: the two embeddings of E")
for b in (3, 5):
    k = KOF[b]; D = 2 ** k
    phik = (pow(2, k, 7), 0, D)
    sig = (b, 0, D)
    check(comp(phik, (6, 0, 1)) == sig and comp(sig, sig) == (pow(4, k, 7), 0, 4 ** k) and comp(phik, phik) == (pow(4, k, 7), 0, 4 ** k),
          "b = %d: in the letter coordinate sigma~ = phi^%d o mu with mu = (6, 0, 1) acting on coefficients only, and sigma~^2 = phi^%d" % (b, k, 2 * k))

say("\n== 6. P6 and the mirror condition: the principle of no choice applied to the lift ==")
eta = -E.zeta(4)
etainv = -E.zeta(3)
check((eta * etainv) == ONE and eta * eta == E.zeta(1), "eta = -zeta^4 is a primitive 14th root of unity with eta^2 = zeta and eta^-1 = -zeta^3")
fix_up_to_dir = [a for a in range(1, 7) if eta.sigma(a) == eta or eta.sigma(a) == etainv]
fix_dir = [a for a in range(1, 7) if eta.sigma(a) == eta]
check(eta.sigma(6) == etainv and fix_up_to_dir == [1, 6] and fix_dir == [1],
      "the mirror carries the phase eta to eta^-1, so E_z(m) to E_z(-m); the letters keeping eta up to direction are exactly 1 and 6, and only 1 keeps it with its direction")
for b in (3, 5):
    k = KOF[b]; D = 2 ** k
    ok_m = ok_g = True; n_m = 0; nfixed = 0
    for j in range(7):
        sig = (b, j, D)
        for kc in fam:
            img = (conj((6, 0, 1), sig)[1], ksig(kc, 6))
            cls = any(conj((1, s, 1), sig)[1] == img[0] and kshift(kc, s) == img[1] for s in range(7))
            if cls != mu_fixes(b, j, kc): ok_m = False
            n_m += cls
    seen = set()
    for j in range(7):
        for kc in fam:
            if (j, kc) in seen: continue
            orb = {(conj((1, s, 1), (b, j, D))[1], kshift(kc, s)) for s in range(7)}
            seen |= orb
            gfix = all((conj((a, 0, 1), (b, j, D))[1], ksig(kc, a)) in orb for a in range(2, 7))
            has_h = any(lemma_h(jj, cc) for jj, cc in orb)
            if gfix != has_h: ok_g = False
            nfixed += gfix
    check(ok_m, "b = %d: the class of a lift is fixed by the mirror exactly when mu fixes lambda, on all %d data (%d such)" % (b, 7 * len(fam), n_m))
    check(ok_g, "b = %d: the class is fixed by every letter exactly when it contains a lift satisfying Lemma H (%d of %d classes)" % (b, nfixed, len(seen) // 7))
    bad = [(j, kc) for j, kc in ((0, E.zeta(6).key()), (1, ONE.key()))]
    check(all(not mu_fixes(b, j, kc) for j, kc in bad) and all(pev({0: PI, 1: -ofkey(kc)}, ZERO) == PI for _, kc in bad),
          "b = %d: the lifts (0, zeta^-1) and (1, 1) fail the mirror condition and reduce to the walk, whose figure satisfies P6" % b)

say("\n== 7. The bridge: the mirror on the line through 1/7 ==")
dig, r, res = [], 1, []
for _ in range(6):
    res.append(r)
    d, r = divmod(10 * r, 7); dig.append(d)
shift_of = {a: next(s for s in range(6) if pow(10, s, 7) == a) for a in range(1, 7)}
check(dig == [1, 4, 2, 8, 5, 7] and shift_of[6] == 3 and all(dig[(kk + 3) % 6] == 9 - dig[kk] for kk in range(6)),
      "1/7 = 0.142857...; the mirror (letter 6) is the shift of the line by three, d -> 9 - d, the map x -> -x on the nine marks (section_9_proposition_9_29_the_mirror_and_the_symmetry_clause.py, Section 7)")

say("\nFAILURES:", len(FAILS))
for f in FAILS: say("  ", f)
