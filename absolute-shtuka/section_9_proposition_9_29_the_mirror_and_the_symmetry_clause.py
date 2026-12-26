#!/usr/bin/env python3
"""
section_9_proposition_9_29_the_mirror_and_the_symmetry_clause.py (24 December 2026). The program decides whether
Lemma H, that the global lift commutes with the letters, follows from the other clauses, and where it does not,
what it adds as a clause of the definition (Proposition 9.29).

Builds on: Proposition 9.29 and subsection 13.3 (the global letter lifts u -> c0 u^(2^k) with c0 in mu_7, and the
Div^1 criterion sigma_b(c) c0 = sigma_(2^k)(c)); version 7, Section 9.9 (Proposition 9.18); Proposition 2.26 (the
figure's symmetries are the identity and the mirror).

Model. R = Z[zeta_7, i][1/7], A = R[[u]], phi = sigma_2 on Z[zeta_7], the identity on i, u -> u^2.
A monomial semilinear endomorphism (a, e, d) of A is sigma_a on R and u -> zeta^e u^d. They compose
as (a, e, d) o (a', e', d') = (a a', a e' + e d', d d'). The letters are (a, 0, 1), phi is (2, 0, 2),
the global letter lifts are (b, j, 2^k), and the coordinate changes are (1, e, 1).
A crossing lift is lambda = pi - c u with pi = 1 + i; (a, e, 1) sends it to pi - sigma_a(c) zeta^e u.

Pinned, all exact:
- the composition law agrees with the action on test elements of R[u];
- among the 28 roots of unity t of R, t^2 = sigma_2(t) exactly for t in mu_7, and a one-term
  perturbation alpha u + t u^(1+r) is never phi-compatible (the cross term 2 alpha t u^(2+r) has
  no partner); the group Gamma = {(a, e, 1)} has order 42, is the affine group of Z/7 and commutes
  with phi; T = {(1, e, 1)} is normal and the letters act on it by multiplication; T has exactly
  7 complements, all conjugate;
- for each letter lift sigma~ = (b, j, 2^k): its centralizer in Gamma is a complement of T, one
  element over each letter; the element over the mirror is mu = (6, -j/b, 1), an involution, and
  sigma~ = phi^k o mu; T acts simply transitively on the seven lifts; only j = 0 commutes with every
  letter;
- for every crossing direction c in a test family closed under the letters and under T (all
  units at both places over 2; its size is printed) and every lift: one point of Div^1 <=> mu fixes lambda
  <=> the mirror lifts to a symmetry of (sigma~, lambda); Lemma H up to isomorphism <=> the whole
  centralizer fixes lambda; T acts freely;
- the 49 monomial data (zeta^j, zeta^l): 7 classes, labelled by delta = zeta^(j + 2bl); one class
  with one point of Div^1, the class of Lemma H; six with two points, permuted simply transitively
  by the letters;
- H^1 of the letters with values in Z/7 vanishes (all 7^6 maps), and on the test family a class
  fixed by every letter contains a lift satisfying Lemma H;
- five independence models, (j, c) = (0, 1), (0, zeta + zeta^-1), (2b, zeta^-1), (0, zeta^-1),
  (1, 1), each reducing to the walk at u = 0;
- through the division of one by seven the letters act on the line as its shifts, the mirror is
  the shift by three (d -> 9 - d, Midy's theorem), and the shifts that extend to a symmetry of the
  nine-mark circle keeping the triangle are exactly the identity and the mirror;
- for c0 = 1 and a direction fixed by the mirror, sigma~(lambda) = phi^k(lambda) exactly, and only
  then.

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

# ---------------- Q(zeta_7)(i), cyclic form (re-implemented here; no import) ----------------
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
ONE, ZERO, I_ = E.rat(1), E.rat(0), E.rat(0, 1)
PI = E.rat(1, 1)

# fast keyed operations: sigma_t and multiplication by zeta^e permute the cyclic coefficients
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

# ---------------- the monoid of monomial semilinear endomorphisms ----------------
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

GAMMA = [(a, e, 1) for a in range(1, 7) for e in range(7)]
T = [(1, e, 1) for e in range(7)]
G = [(a, 0, 1) for a in range(1, 7)]
ID = (1, 0, 1)
KOF = {3: 2, 5: 1}          # least n = 2k: 4 for b = 3, 2 for b = 5

say("== 0. The composition law of the monomial semilinear endomorphisms ==")
p = {0: PI, 1: E.zeta(1) + I_, 2: ONE + E.zeta(3), 3: I_ * E.zeta(5)}
gs = [(a, e, d) for a in (1, 3, 6) for e in (0, 2) for d in (1, 2, 4)]
ok = all(peq(act(comp(g, h), p), act(g, act(h, p))) for g in gs for h in gs)
check(ok, "(a, e, d) o (a', e', d') = (a a', a e' + e d', d d') agrees with the action on a test element of R[u] (324 pairs)")

say("\n== 1. The phi-compatible automorphisms of (R[[u]], (u)) ==")
def root(e, j):
    x = E.zeta(j)
    for _ in range(e): x = x * I_
    return x
sols = [(e, j) for e in range(4) for j in range(7) if root(e, j) * root(e, j) == root(e, j).sigma(2)]
check(sorted(sols) == [(0, j) for j in range(7)], "among the 28 roots of unity t of R, t^2 = sigma_2(t) exactly for the seventh roots of unity")
bad = 0
for jj in range(7):
    al = E.zeta(jj)
    for r in range(1, 13):
        for t in (ONE, I_, E.zeta(1)):
            g = {1: al, 1 + r: t}
            lhs = pmul(g, g)
            rhs = {2 * m: c.sigma(2) for m, c in g.items()}
            if peq(lhs, rhs) or (lhs.get(2 + r, ZERO) - rhs.get(2 + r, ZERO)).is_zero(): bad += 1
check(bad == 0, "u -> alpha u + t u^(1+r) is never phi-compatible: the cross term 2 alpha t u^(2+r) has no partner (alpha in mu_7, r = 1..12, t in {1, i, zeta})")
closed = all(comp(g, h) in GAMMA for g in GAMMA for h in GAMMA)
check(closed and len(set(GAMMA)) == 42, "Gamma = {(a, e, 1)} is closed under composition and has 42 elements")
check(any(comp(g, h) != comp(h, g) for g in GAMMA for h in GAMMA), "Gamma is not abelian")
PHI = (2, 0, 2)
check(all(comp(g, PHI) == comp(PHI, g) for g in GAMMA), "every element of Gamma commutes with phi")
def aff(g):
    a, e, _ = g
    return tuple((a * x + e) % 7 for x in range(7))
def pcomp(s, t): return tuple(s[t[x]] for x in range(7))
check(all(aff(comp(g, h)) == pcomp(aff(g), aff(h)) for g in GAMMA for h in GAMMA)
      and len({aff(g) for g in GAMMA}) == 42, "(a, e) -> (x -> a x + e) is an isomorphism onto the affine group of Z/7")
check(all(conj(g, t) in T for g in GAMMA for t in T), "T = {(1, e, 1)}, the coordinate changes u -> zeta^e u, is normal in Gamma")
check(all(conj((a, 0, 1), (1, e, 1)) == (1, (a * e) % 7, 1) for a in range(1, 7) for e in range(7)),
      "the letters act on T by multiplication: sigma_a tau_e sigma_a^-1 = tau_(a e)")
comps = []
for f in product(range(7), repeat=6):
    H = [(a, f[a - 1], 1) for a in range(1, 7)]
    if all(comp(x, y) in H for x in H for y in H): comps.append(H)
conjs = [sorted(conj((1, s, 1), g) for g in G) for s in range(7)]
check(len(comps) == 7 and all(sorted(H) in conjs for H in comps),
      "T has exactly 7 complements in Gamma, the conjugates of the letters by T (Schur-Zassenhaus: 6 and 7 coprime)")
say("   section 10: the order 42 arises as 7 x 6, the seventh roots of unity times the letters, and is not read.")

say("\n== 2. The letter lifts, their centralizers and the lifted mirror ==")
for b in (3, 5):
    k = KOF[b]; D = 2 ** k
    check((b ** 3) % 7 == 6 and (pow(2, k, 7) * 6) % 7 == b, "b = %d: the mirror sigma_6 = sigma_b^3, and sigma_b = sigma_2^%d sigma_-1" % (b, k))
    allok = True
    for j in range(7):
        sig = (b, j, D)
        cen = [g for g in GAMMA if comp(g, sig) == comp(sig, g)]
        mu = (6, (-j * pow(b, -1, 7)) % 7, 1)
        phik = (pow(2, k, 7), 0, D)
        cond = (len(cen) == 6 and sorted(g[0] for g in cen) == [1, 2, 3, 4, 5, 6]
                and [g for g in cen if g[0] == 6] == [mu] and comp(mu, mu) == ID
                and comp(phik, mu) == sig
                and all(comp(x, y) in cen for x in cen for y in cen))
        allok = allok and cond
    check(allok, "b = %d: for each of the seven lifts, the centralizer in Gamma is a complement of T, its element over the mirror is mu = (6, -j/b, 1), an involution, and sigma~ = phi^%d o mu" % (b, k))
    orbit = sorted({conj(t, (b, 0, D))[1] for t in T})
    check(orbit == list(range(7)), "b = %d: T acts simply transitively on the seven lifts by conjugation, so each is u -> u^%d in a unique coordinate" % (b, D))
    comm = [j for j in range(7) if all(comp(g, (b, j, D)) == comp((b, j, D), g) for g in G)]
    check(comm == [0], "b = %d: only the lift u -> u^%d commutes with every letter" % (b, D))

say("\n== 3. The Div^1 criterion as a statement about the mirror ==")
def normQ(x):
    pr = ONE
    for t in range(1, 7):
        y = x.sigma(t); pr = pr * y * y.ibar()
    assert all(v == 0 for v in pr.a[1:]) and all(v == 0 for v in pr.b)
    return pr.a[0]
base = {"1": ONE, "i": I_, "zeta + zeta^-1": E.zeta(1) + E.zeta(6), "1 + i zeta": ONE + I_ * E.zeta(1),
        "2 + zeta": E.rat(2) + E.zeta(1), "1 + zeta + zeta^2": ONE + E.zeta(1) + E.zeta(2)}
norms = {n: normQ(w) for n, w in base.items()}
say("   norms to Q:", {n: int(v) for n, v in norms.items()})
check(all(v.denominator == 1 and v.numerator % 2 == 1 for v in norms.values()),
      "every base direction has odd norm, so it is a unit at both places over 2 and its leg is a characteristic-zero untilt")
fam = {}
for n, w in base.items():
    kw = w.key()
    for a in range(1, 7):
        for e in range(7):
            fam.setdefault(kshift(ksig(kw, a), e), n)
say("   test family: %d directions, closed under the letters and under T" % len(fam))
check(all(kshift(ksig(c, a), e) in fam for c in fam for a in (3, 6) for e in (1,)), "the family is closed under sigma_3, sigma_6 and zeta")
KONE = ONE.key()
stats = {}
classes = {}
for b in (3, 5):
    k = KOF[b]; D = 2 ** k; t2k = pow(2, k, 7)
    eq1 = eq2 = eq3 = eq4 = free = True
    n_one = n_iso = n_coord = 0
    for j in range(7):
        sig = (b, j, D)
        cen = [g for g in GAMMA if comp(g, sig) == comp(sig, g)]
        mu = (6, (-j * pow(b, -1, 7)) % 7, 1)
        for c in fam:
            one = kshift(ksig(c, b), j) == ksig(c, t2k)
            mufix = kshift(ksig(c, 6), mu[1]) == c
            stab = [g for g in cen if kshift(ksig(c, g[0]), g[1]) == c]
            mirror_sym = any(g[0] == 6 for g in stab)
            h_coord = (j == 0) and all(ksig(c, a) == c for a in range(2, 7))
            h_iso_stab = (len(stab) == 6)
            h_iso_coord = False
            for s in range(7):
                j2 = conj((1, s, 1), sig)[1]; c2 = kshift(c, s)
                if j2 == 0 and all(ksig(c2, a) == c2 for a in range(2, 7)): h_iso_coord = True
            if not (one == mufix == mirror_sym): eq1 = False
            if h_iso_stab != h_iso_coord: eq2 = False
            if h_coord and not h_iso_stab: eq3 = False
            if h_iso_stab and not one: eq4 = False
            if any(kshift(c, s) == c and conj((1, s, 1), sig) == sig for s in range(1, 7)): free = False
            n_one += one; n_iso += h_iso_stab; n_coord += h_coord
    stats[b] = (7 * len(fam), n_one, n_iso, n_coord)
    say("   b = %d: %d data; one point of Div^1: %d; Lemma H up to isomorphism: %d; Lemma H in the given coordinate: %d" % ((b,) + stats[b]))
    check(eq1, "b = %d: one point of Div^1 <=> mu fixes lambda <=> the mirror lifts to a symmetry of (sigma~, lambda), on every datum" % b)
    check(eq2, "b = %d: Lemma H holds in some coordinate <=> the whole centralizer of sigma~ fixes lambda" % b)
    check(eq3 and eq4, "b = %d: Lemma H in the coordinate => Lemma H up to isomorphism => one point of Div^1" % b)
    check(free, "b = %d: T acts freely on the data" % b)
    check(n_one > n_iso, "b = %d: one point of Div^1 holds on data where Lemma H fails even up to isomorphism (%d against %d)" % (b, n_one, n_iso))
    # classes: T-orbits; the letters act on them
    seen = set(); fixed_ok = True; nfixed = 0
    for j in range(7):
        for c in fam:
            if (j, c) in seen: continue
            orb = {(conj((1, s, 1), (b, j, D))[1], kshift(c, s)) for s in range(7)}
            seen |= orb
            gfix = all((conj((a, 0, 1), (b, j, D))[1], ksig(c, a)) in orb for a in range(2, 7))
            has_h = any(jj == 0 and all(ksig(cc, a) == cc for a in range(2, 7)) for jj, cc in orb)
            if gfix != has_h: fixed_ok = False
            nfixed += gfix
    check(fixed_ok, "b = %d: a class fixed by every letter contains a lift satisfying Lemma H, and conversely (%d fixed classes of %d)" % (b, nfixed, len(seen) // 7))

say("\n== 4. The 49 monomial data (c0, c) = (zeta^j, zeta^l) ==")
for b in (3, 5):
    k = KOF[b]; D = 2 ** k; t2k = pow(2, k, 7)
    agree = all(((j + 2 * b * l) % 7 == 0) == (kshift(ksig(E.zeta(l).key(), b), j) == ksig(E.zeta(l).key(), t2k))
                for j in range(7) for l in range(7))
    check(agree, "b = %d: one point of Div^1 exactly when delta = zeta^(j + 2bl) = 1" % b)
    data = [(j, l) for j in range(7) for l in range(7)]
    def tact(s, x): return (conj((1, s, 1), (b, x[0], D))[1], (x[1] + s) % 7)
    def gact(a, x): return (conj((a, 0, 1), (b, x[0], D))[1], (a * x[1]) % 7)
    orbs = []
    for x in data:
        o = frozenset(tact(s, x) for s in range(7))
        if o not in orbs: orbs.append(o)
    lab = {o: {(j + 2 * b * l) % 7 for j, l in o} for o in orbs}
    check(len(orbs) == 7 and all(len(o) == 7 and len(lab[o]) == 1 for o in orbs) and len({min(v) for v in lab.values()}) == 7,
          "b = %d: the 49 data form 7 classes of 7, and delta is a complete invariant of the class" % b)
    one = [o for o in orbs if lab[o] == {0}]
    check(len(one) == 1 and (0, 0) in one[0], "b = %d: exactly one class has one point of Div^1, the class of (c0, c) = (1, 1), which satisfies Lemma H" % b)
    rest = [o for o in orbs if lab[o] != {0}]
    def gorb(o): return frozenset(frozenset(gact(a, x) for x in o) for a in range(1, 7))
    check(all(gorb(o) == frozenset(rest) for o in rest) and all(frozenset(gact(a, x) for x in one[0]) == one[0] for a in range(1, 7)),
          "b = %d: the letters fix the one-point class and permute the six two-point classes simply transitively" % b)
say("   section 10: 49 - 7 = 42 two-point data arise as 7 x 6 and are not read.")

say("\n== 5. H^1 of the letters with values in Z/7 ==")
Gl = [1, 2, 3, 4, 5, 6]
cocyc = []
for f in product(range(7), repeat=6):
    F = dict(zip(Gl, f))
    if all(F[(a * c) % 7] == (F[a] + a * F[c]) % 7 for a in Gl for c in Gl): cocyc.append(f)
cobound = {tuple(((a - 1) * s) % 7 for a in Gl) for s in range(7)}
check(len(cocyc) == 7 and set(cocyc) == cobound, "every 1-cocycle of the letters in Z/7 (multiplication action) is a coboundary: H^1 = 0, 7 cocycles of 7^6 maps")

say("\n== 6. Independence: lifts of the same walk on both sides of Lemma H ==")
models = [("(0, 1), the paper's frame lift", 0, ONE),
          ("(0, zeta + zeta^-1)", 0, E.zeta(1) + E.zeta(6)),
          ("(2b, zeta^-1)", None, E.zeta(6)),
          ("(0, zeta^-1)", 0, E.zeta(6)),
          ("(1, 1), the frame lift with c0 = zeta", 1, ONE)]
for b in (3, 5):
    k = KOF[b]; D = 2 ** k; t2k = pow(2, k, 7)
    rows = []
    for name, j, c in models:
        if j is None: j = (2 * b) % 7
        sig = (b, j, D); kc = c.key()
        h1 = (j == 0)
        h2 = all(ksig(kc, a) == kc for a in range(2, 7))
        cen = [g for g in GAMMA if comp(g, sig) == comp(sig, g)]
        hiso = all(kshift(ksig(kc, g[0]), g[1]) == kc for g in cen)
        one = kshift(ksig(kc, b), j) == ksig(kc, t2k)
        red = (sig[0] == b)          # sigma~ is sigma_b on R, and lambda(0) = pi by construction
        rows.append((h1, h2, hiso, one, red))
        say("   b = %d, (j, c) = %-40s H1 %-5s H2 %-5s H up to isomorphism %-5s one point %-5s reduces to the walk %s" % (b, name, h1, h2, hiso, one, red))
    check([r[0] and r[1] for r in rows] == [True, False, False, False, False]
          and [r[2] for r in rows] == [True, False, True, False, False]
          and [r[3] for r in rows] == [True, True, True, False, False]
          and all(r[4] for r in rows),
          "b = %d: Lemma H holds for the first model only, up to isomorphism for the first and third, one point of Div^1 for the first three; all five reduce to the walk" % b)

say("\n== 7. The letters on the figure: shifts of the line, and the mirror as the one symmetry ==")
dig, r, res = [], 1, []
for _ in range(6):
    res.append(r)
    d, r = divmod(10 * r, 7); dig.append(d)
check(dig == [1, 4, 2, 8, 5, 7] and res == [1, 3, 2, 6, 4, 5], "1/7 = 0.142857...: digits 1 4 2 8 5 7, remainders 1 3 2 6 4 5 (the powers of 10 mod 7)")
shift_of = {a: next(s for s in range(6) if pow(10, s, 7) == a) for a in range(1, 7)}
ok = True
for a in range(1, 7):
    s = shift_of[a]
    for kk in range(6):
        r0, r1 = res[kk], res[(kk + 1) % 6]
        dd = (10 * ((a * r0) % 7) - (a * r1) % 7) // 7
        if dd != dig[(kk + s) % 6]: ok = False
check(ok, "multiplying every remainder by a letter a shifts the line's digits by s(a), the exponent with 10^s = a mod 7")
check(shift_of[6] == 3 and all(dig[(kk + 3) % 6] == 9 - dig[kk] for kk in range(6)),
      "the mirror a = 6 = -1 is the shift by three, and d -> 9 - d on the digits (Midy's theorem), the map x -> -x on the nine marks")
check(sorted(a for a in range(1, 7) if shift_of[a] in (2, 4)) == [2, 4] and pow(2, 3, 7) == 1,
      "the turns by a third (shifts by 2 and 4) are the letters 2 and 4, the decomposition group of 2; the mirror lies outside it and exchanges the two places over 2")
D9 = [(eps, t) for eps in (1, -1) for t in range(9)]
tri = {0, 3, 6}
ext = {}
for s in range(6):
    ext[s] = [(eps, t) for eps, t in D9
              if all(((eps * dig[kk] + t) % 9) == dig[(kk + s) % 6] % 9 for kk in range(6))
              and {(eps * x + t) % 9 for x in tri} == tri]
check(ext[0] == [(1, 0)] and ext[3] == [(-1, 0)] and all(ext[s] == [] for s in (1, 2, 4, 5)),
      "of the six shifts, exactly the identity and the mirror extend to a symmetry of the nine-mark circle keeping the triangle (x -> x and x -> -x)")

say("\n== 8. Under c0 = 1 and a mirror-fixed direction the second leg is exactly the Frobenius translate ==")
for b in (3, 5):
    k = KOF[b]; D = 2 ** k
    phik = (pow(2, k, 7), 0, D)
    ok = True; nfix = 0
    for c in fam:
        cE = E(list(c[0]), list(c[1]))
        lam = {0: PI, 1: -cE}
        same = peq(act((b, 0, D), lam), act(phik, lam))
        mfix = ksig(c, 6) == c
        nfix += mfix
        if same != mfix: ok = False
    check(ok, "b = %d: sigma~(lambda) = phi^%d(lambda) exactly when the direction is fixed by the mirror (%d of %d directions)" % (b, k, nfix, len(fam)))

say("\nFAILURES:", len(FAILS))
for f in FAILS: say("  ", f)
