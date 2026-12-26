"""The canonical lift at levels 9 and 63 (24 December 2026). The program decides whether the returns at levels 9 and
63 are ordinary at the places over 2, builds the canonical lift there as at level 7, and tests clause 5 in the
canonical form: both places, the letter's orbit, Lemma H in class form (Proposition 9.18'', Theorem 9.25, Lemma
9.27, Theorem 9.28).

Builds on: version 7, Propositions 9.1 to 9.3, 9.15, 9.18, 9.19 and 9.24; Proposition 13.1.2(c) and
section_13_1_proposition_13_1_2_the_twist_at_seven_nine_and_sixty_three.py (the family at 63 is the external product
of the Frobenii at 2 of levels 9 and 7, with partial twists over sigma_29 and sigma_37); Proposition 9.18', Theorem
9.25 and section_9_proposition_9_18_prime_the_canonical_lift_over_r_and_the_sign_of_root_33.py (the canonical lift at
level 7, its closed form with sqrt(-231), the local-global theorem, Serre-Tate on the field's terms).  Re-implemented
here; nothing is imported from the other programs.

Model at level 9.  R9 = Z[zeta_9, i][1/3], K9 = Q(zeta_9, i), eta = -zeta_9^5 = zeta_18, E_z(m) = diag(eta^-m, eta^m),
pi = 1 + i, the sixteen third-turn matrices F = A diag(d1, 1/d1) B as at level 7 (entries (+-1 +- i)/2; l, r units;
eps1 = d1 pi and eps2 = 1/(d1 pi) units of Z[i]).  Letters b = 2 (the Frobenius of W(F_64), D = 2) and b = 5 (its
inverse on W(F_64), lifted as phi^5, D = 32).  Unit momenta m modulo 18, prime to 3.  The six-step return V =
(F E_z(m) sigma_b)^6, V_A = A^-1 V A.  K9' = K9(omega), omega^2 = -255, every letter extended to K9' fixing omega.
nu_A = (1 + omega)/16; (s0, 1) spans its eigenline of V_A; kappa0 = C21 sigma_b(s0) + C22, C = B E_z(m) A;
S = (16 V - 1)/omega; e_p = (1 + S)/2.  The place of K9 over 2 is zeta_9 -> x in W(F_64) = Z_2[x]/(x^6 + x^3 + 1);
p is the place of K9' at which omega -> rho, the square root of -255 with rho = -1 mod 2^7.

Pinned, all exact (2-adic quantities modulo 2^160, every valuation read below that precision):
- Section 1, the place over 2: x^6 + x^3 + 1 is irreducible over F_2 (2 has order 6 modulo 9), so K9 has one place
  over 2, with e = 2 and f = 6; sqrt(-3) = 1 + 2 zeta_9^3, negated by the letters 2, 5 and 8 and fixed by 4 and 7;
  rho = -1 mod 2^7; the eigenvalues (1 + rho)/16 and (1 - rho)/16 of the return have 2-adic valuations +3 and -3;
  sqrt 85 = omega/sqrt(-3) maps to rho (1 + 2x^3)/(-3), which lies in W(F_4) and not in Z_2, and the Frobenius of
  W(F_64) negates it; K9' has two places over 2, p and p-bar, each fixed by every letter that fixes omega; nu_A has
  valuation +6 at p and -6 at p-bar (v(pi) = 1);
- Section 2, for both letters, the sixteen third turns and the twelve unit momenta modulo 18 (384 cases; the
  trace and determinant checks on the 192 with m < 9): tr V_A = 1/8, det V_A = 1; det C = 1, C over Z[zeta_9, i],
  pi Y0^-1 over Z[zeta_9, i]; (s0, 1) is a nu_A-eigenvector; C11 sigma_b(s0) + C12 = e pi^2 s0 kappa0;
  S^2 = 1; Y0 sigma_b(S) = S Y0 when the letter fixes omega and -S Y0 when it negates omega; e_p fixes (s0, 1);
- Section 3, the closed forms: C'(L) = C + e s0 kappa0 (L - pi^2) E12 keeps (s0, 1) stable with factor
  eps2 kappa0 L; C' A^-1 E_z(-m) = B_can = [[1 - delta l eta^m, r + delta eta^-m], [0, 1]]; det C' = 1 - e s0
  kappa0 C21 (L - pi^2); X_S(t) = 1/2 [(t + 1/t) + (t - 1/t) S] F E_z(m) has det 1 and X_S(1) = F E_z(m);
- Section 4, valuations at p and p-bar: s0 a unit and kappa0, e s0 kappa0 C21 integral at p; s0 of valuation -2
  at p-bar; e_p integral at both; e_p F E_z(m) of valuation 1 and (1 - e_p) F E_z(m) at least -1 at p, so lambda X_S
  and lambda X_S^-1 are integral there; e_p F E_z(m) of valuation -1 at p-bar; 16 V - 1 divisible neither by 5 nor
  by 17, so S has a pole over 5 and over 17;
- Section 5, Lemma H in class form for the six letters of level 9 (the mirror is 8): sigma_a(s0(m)) = s0(a'm),
  sigma_a(kappa0(m)) = kappa0(a'm), sigma_a(S(m)) = S(a'm), sigma_a(C'(m, L)) = C'(a'm, L), a' = a mod 9 and odd,
  momenta modulo 18; the legs u - pi and u - pi-bar are fixed by every letter;
- Section 6, formal isomorphisms for lambda = pi - u to order u^12, eight configurations: C' to X_S integral at p;
  Proposition 9.18's lift to X_S with a coefficient of negative valuation at p;
- Section 7, Serre-Tate on the field's terms: 8V has trace 1 and determinant 64, discriminant -255 = -3.5.17,
  squarefree and 1 mod 4, so Z[8V] is the maximal order of Q(sqrt -255); 8V integral at p and p-bar; its formal
  lift is the constant 8V for X_S, integral for C', not integral for Proposition 9.18's lift; the slope -3 line of
  Proposition 9.18's lift exists to order u^12, t(0) = 1/s0-bar of valuation 2, t integral at p;
- Section 8, level 63: the Teichmuller lift T of a generator of F_64^x has order 63; the 36 embeddings iota_c:
  zeta_63 -> T^c of Q(zeta_63) into W(F_64)[1/2] fall into six places over 2, the cosets of <2> in (Z/63)^x; within
  a place iota_2c = phi o iota_c, along which sqrt(-7) keeps its image (in Z_2) and sqrt(-3) changes sign, so
  sqrt 33 = omega_7/sqrt(-7) has one value at each place and sqrt 85 = omega_9/sqrt(-3) a value only up to sign;
  three places lie over P+ of K7 and three over P- (by the valuation of theta = zeta_7 + zeta_7^2 + zeta_7^4), and
  with omega_7 -> rho_7 (rho_7 = 5 mod 2^7) sqrt 33 is 1 mod 8 over P+ and 7 mod 8 over P-; 29, 37 and 10 reduce to
  (2, 1), (1, 2) and (1, 3) modulo (9, 7), 29.37 = 2 mod 63, and 29 and 37 have orders 6 and 3; the partial
  Frobenii sigma_29 and sigma_37 have two orbits of three on the six places, the letters sigma_29 and sigma_10 one
  orbit of six; over all 36 embeddings, sigma_10 negates sqrt(-7) and fixes sqrt(-3), sigma_29 negates sqrt(-3) and
  fixes sqrt(-7), and sigma_37 fixes both; the total return V_9 x V_7^2 of the Frobenius at 2 has eigenvalues of
  2-adic valuations -9, -3, 3, 9, six times the Hodge slopes per step (elementary divisors from section_13_1_proposition_13_1_2_the_twist_at_seven_nine_and_sixty_three.py), so level 63
  is ordinary at each of its six places over 2.

History: an earlier draft of Section 8 compared the image of sqrt(-3) at coset representatives of the places and failed
one check, because sqrt(-3) changes sign along the Frobenius within a place; the comparison is now made over all 36
embeddings.  The draft's sentence that sqrt 85 takes each of its two values at three places depended on the choice of
representatives, and is withdrawn.  Sections 1 to 7 ran unchanged in that draft (143 seconds, no failures).

READING, open (may or may not be physics in terms of our current understanding): at level 9 the walk's return is
ordinary as at level 7, its own discriminant -255 takes the place of -231, and the root that changes sign under the
letter, sqrt 85, does so inside the one place (the Frobenius of W(F_64)), where at level 7 sqrt 33 changed sign
between the two places.
"""
import sys
import time
from fractions import Fraction as Fr
from itertools import product
from math import gcd

T0 = time.time()
FAILS = []


def say(*a):
    print(" ".join(str(x) for x in a))
    sys.stdout.flush()


def check(c, label):
    say(("PASS  " if c else "FAIL  ") + label)
    if not c:
        FAILS.append(label)


# ---------------- Q(zeta_9)(i): power basis 1, x, ..., x^5, x^6 = -x^3 - 1 ----------------
def red9(c):
    c = list(c) + [Fr(0)] * max(0, 6 - len(c))
    for k in range(len(c) - 1, 5, -1):
        t = c[k]
        if t:
            c[k - 3] -= t
            c[k - 6] -= t
            c[k] = Fr(0)
    return tuple(c[:6])


class E:
    __slots__ = ("a", "b")

    def __init__(self, a, b=None):
        self.a = red9([Fr(x) for x in a])
        self.b = red9([Fr(x) for x in (b if b is not None else [0] * 6)])

    @staticmethod
    def zeta(j):
        c = [0] * 9
        c[j % 9] = 1
        return E(c)

    @staticmethod
    def rat(q, im=0):
        return E([q] + [0] * 5, [im] + [0] * 5)

    def __add__(s, o):
        return E([x + y for x, y in zip(s.a, o.a)], [x + y for x, y in zip(s.b, o.b)])

    def __neg__(s):
        return E([-x for x in s.a], [-x for x in s.b])

    def __sub__(s, o):
        return s + (-o)

    @staticmethod
    def _m(p, q):
        r = [Fr(0)] * 11
        for i, x in enumerate(p):
            if x:
                for j, y in enumerate(q):
                    if y:
                        r[i + j] += x * y
        return r

    def __mul__(s, o):
        ac, bd, ad, bc = E._m(s.a, o.a), E._m(s.b, o.b), E._m(s.a, o.b), E._m(s.b, o.a)
        return E([x - y for x, y in zip(ac, bd)], [x + y for x, y in zip(ad, bc)])

    def scale(s, q):
        q = Fr(q)
        return E([x * q for x in s.a], [x * q for x in s.b])

    def sigma(s, t):
        def sg(p):
            r = [Fr(0)] * 9
            for j, x in enumerate(p):
                r[(t * j) % 9] += x
            return r
        return E(sg(s.a), sg(s.b))

    def ibar(s):
        return E(s.a, [-x for x in s.b])

    def is_zero(s):
        return all(x == 0 for x in s.a) and all(x == 0 for x in s.b)

    def __eq__(s, o):
        return (s - o).is_zero()

    def is_rational(s):
        return all(x == 0 for x in s.a[1:]) and all(x == 0 for x in s.b)

    def inv(s):
        conj = s.ibar()
        for t in (2, 4, 5, 7, 8):
            y = s.sigma(t)
            conj = conj * y * y.ibar()
        n = s * conj
        assert n.is_rational() and n.a[0] != 0
        return conj.scale(1 / n.a[0])

    def coords(s):
        return list(s.a) + list(s.b)


ONE, ZERO = E.rat(1), E.rat(0)
PI = E.rat(1, 1)
PIBAR = E.rat(1, -1)

# ---------------- K9' = K9(omega), omega^2 = -255 ----------------
W2 = Fr(-255)


class Kp:
    __slots__ = ("x", "y")

    def __init__(s, x, y=None):
        s.x = x
        s.y = y if y is not None else ZERO

    def __add__(s, o):
        return Kp(s.x + o.x, s.y + o.y)

    def __sub__(s, o):
        return Kp(s.x - o.x, s.y - o.y)

    def __neg__(s):
        return Kp(-s.x, -s.y)

    def __mul__(s, o):
        return Kp(s.x * o.x + (s.y * o.y).scale(W2), s.x * o.y + s.y * o.x)

    def scale(s, q):
        return Kp(s.x.scale(q), s.y.scale(q))

    def inv(s):
        n = s.x * s.x - (s.y * s.y).scale(W2)
        ni = n.inv()
        return Kp(s.x * ni, -(s.y * ni))

    def sigma(s, t, fix_omega=True):
        return Kp(s.x.sigma(t), s.y.sigma(t) if fix_omega else -(s.y.sigma(t)))

    def conj_omega(s):
        return Kp(s.x, -s.y)

    def is_zero(s):
        return s.x.is_zero() and s.y.is_zero()

    def __eq__(s, o):
        return (s - o).is_zero()


def K(x):
    return Kp(x)


KONE, KZERO = K(ONE), K(ZERO)
OMEGA = Kp(ZERO, ONE)


def mm(P, Q):
    return [[P[r][0] * Q[0][c] + P[r][1] * Q[1][c] for c in range(2)] for r in range(2)]


def madd(P, Q):
    return [[P[r][c] + Q[r][c] for c in range(2)] for r in range(2)]


def msc(P, z):
    return [[P[r][c] * z for c in range(2)] for r in range(2)]


def msig(P, t, fix_omega=True):
    return [[P[r][c].sigma(t, fix_omega) if isinstance(P[r][c], Kp) else P[r][c].sigma(t) for c in range(2)]
            for r in range(2)]


def meq(P, Q):
    return all(P[r][c] == Q[r][c] for r in range(2) for c in range(2))


def mtr(P):
    return P[0][0] + P[1][1]


def mdet(P):
    return P[0][0] * P[1][1] - P[0][1] * P[1][0]


def toK(P):
    return [[K(P[r][c]) for c in range(2)] for r in range(2)]


def kid():
    return [[KONE, KZERO], [KZERO, KONE]]


ETA = -E.zeta(5)                       # zeta_18


def eta_pow(m):
    m %= 18
    r = ONE
    for _ in range(m):
        r = r * ETA
    return r


def Ez(m):
    return [[eta_pow(-m), ZERO], [ZERO, eta_pow(m)]]


# ---------------- the sixteen third-turn matrices and their factorization ----------------
class Gq:
    __slots__ = ("x", "y")

    def __init__(s, x, y=0):
        s.x, s.y = Fr(x), Fr(y)

    def __mul__(s, o):
        return Gq(s.x * o.x - s.y * o.y, s.x * o.y + s.y * o.x)

    def inv(s):
        n = s.x * s.x + s.y * s.y
        return Gq(s.x / n, -s.y / n)

    def __truediv__(s, o):
        return s * o.inv()

    def __eq__(s, o):
        return s.x == o.x and s.y == o.y

    def toE(s):
        return E.rat(s.x, s.y)


UNITS = [Gq(1), Gq(0, 1), Gq(-1), Gq(0, -1)]
TURNS = []
for sg4 in product((1, -1), repeat=4):
    a_, bq, cq, d_ = sg4
    h = Fr(1, 2)
    F = [[Gq(h * a_, h * d_), Gq(h * cq, h * bq)], [Gq(-h * cq, h * bq), Gq(h * a_, -h * d_)]]
    d1 = F[0][0]
    r = F[0][1] / d1
    l = F[1][0] / d1
    assert l in UNITS and r in UNITS and (d1 * Gq(1, 1)) in UNITS
    TURNS.append(dict(sg=sg4, F=[[F[i][j].toE() for j in range(2)] for i in range(2)],
                      A=[[ONE, ZERO], [l.toE(), ONE]], Ainv=[[ONE, ZERO], [-(l.toE()), ONE]],
                      B=[[ONE, r.toE()], [ZERO, ONE]], d1=d1.toE(), d1inv=d1.inv().toE(),
                      l=l.toE(), r=r.toE()))
LETTERS = [(2, 2), (5, 32)]                   # (b, D): sigma~ = phi (u -> u^2) for b = 2, phi^5 (u -> u^32) for b = 5
MOMENTA = [1, 2, 4, 5, 7, 8]
M18 = [m for m in range(1, 18) if m % 3 != 0]
LETTERS9 = [1, 2, 4, 5, 7, 8]


def aprime(a):
    return a if a % 2 else a + 9


# ---------------- the 2-adic place: W(F_64)[i] = (Z_2[x]/(x^6 + x^3 + 1))[i] modulo 2^NP ----------------
NP = 160
MOD = 1 << NP


def w_red(c):
    c = list(c) + [0] * max(0, 6 - len(c))
    for k in range(len(c) - 1, 5, -1):
        t = c[k]
        if t:
            c[k - 3] -= t
            c[k - 6] -= t
            c[k] = 0
    return tuple(x % MOD for x in c[:6])


def w_mul(a, b):
    c = [0] * 11
    for i in range(6):
        if a[i]:
            for j in range(6):
                if b[j]:
                    c[i + j] += a[i] * b[j]
    return w_red(c)


def w_add(a, b):
    return tuple((x + y) % MOD for x, y in zip(a, b))


def w_sc(a, n):
    return tuple((x * n) % MOD for x in a)


def w_pow(a, n):
    r = (1, 0, 0, 0, 0, 0)
    while n:
        if n & 1:
            r = w_mul(r, a)
        a = w_mul(a, a)
        n >>= 1
    return r


def w_frob(a):
    """the Frobenius of W(F_64): x -> x^2"""
    c = [0] * 11
    for j in range(6):
        c[2 * j] += a[j]
    return w_red(c)


W1 = (1, 0, 0, 0, 0, 0)


def v2int(n):
    n %= MOD
    if n == 0:
        return NP
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    return v


def v2w(a):
    return min(v2int(x) for x in a)


def sqrt2adic(a):
    assert a % 8 == 1
    rr, k = 1, 3
    while k < NP + 2:
        if (rr * rr - a) % (1 << (k + 1)):
            rr += 1 << (k - 1)
        k += 1
    return rr % (1 << (NP + 2))


def embE(z):
    """z in K9 at the place zeta_9 -> x: returns (A, B, k), 2^k z = A + B i, A, B in W(F_64) modulo 2^NP"""
    co = list(z.a) + list(z.b)
    k = max([0] + [(q.denominator & -q.denominator).bit_length() - 1 for q in co])

    def ev(p):
        out = []
        for q in p:
            qq = q * (1 << k)
            assert qq.denominator % 2 == 1
            out.append((qq.numerator * pow(qq.denominator, -1, MOD)) % MOD)
        return tuple(out)
    return ev(z.a), ev(z.b), k


def vplace(z, so):
    """valuation, v(pi) = 1, of z in K9' (or K9) at the place omega -> so * rho"""
    if isinstance(z, E):
        z = K(z)
    Ax, Bx, kx = embE(z.x)
    Ay, By, ky = embE(z.y)
    k = max(kx, ky)
    Ax, Bx = w_sc(Ax, 1 << (k - kx)), w_sc(Bx, 1 << (k - kx))
    Ay, By = w_sc(Ay, 1 << (k - ky)), w_sc(By, 1 << (k - ky))
    A = w_add(Ax, w_sc(Ay, (so * RHO) % MOD))
    B = w_add(Bx, w_sc(By, (so * RHO) % MOD))
    AmB = w_add(A, w_sc(B, MOD - 1))
    va, vb = v2w(AmB), v2w(B)
    if va >= NP - 4 and vb >= NP - 4:
        return (2 * (NP - 4) - 2 * k, False)
    return (min(2 * va, 2 * vb + 1) - 2 * k, True)


def vmin(entries, so):
    return min(vplace(z, so)[0] for z in entries)


say("== 1. The place of K9 = Q(zeta_9, i) over 2, and its two places in K9' = K9(sqrt 85) ==")
irr = [(1, 0), (1, 1), (1, 1, 1), (1, 0, 1, 1), (1, 1, 0, 1)]   # x, x + 1, x^2 + x + 1, x^3 + x + 1, x^3 + x^2 + 1


def polymod2(num, den):
    num = [c % 2 for c in num]
    while len(num) >= len(den):
        if num[0]:
            for i_ in range(len(den)):
                num[i_] ^= den[i_]
        num = num[1:]
    return any(num)


ord2 = min(n for n in range(1, 10) if pow(2, n, 9) == 1)
check(ord2 == 6 and all(polymod2([1, 0, 0, 1, 0, 0, 1], g) for g in irr),
      "x^6 + x^3 + 1 has no factor of degree 1, 2 or 3 over F_2 and 2 has order 6 modulo 9: K9 has one place over 2, "
      "with residue field F_64, e = 2 (from i) and f = 6")
SQ3 = ONE + E.zeta(3).scale(2)
check(SQ3 * SQ3 == E.rat(-3) and all(SQ3.sigma(a) == -SQ3 for a in (2, 5, 8))
      and all(SQ3.sigma(a) == SQ3 for a in (4, 7)),
      "sqrt(-3) = 1 + 2 zeta_9^3 in Z[zeta_9]; the letters 2, 5 and 8 (non-residues mod 3) negate it, 4 and 7 fix it")
r0 = sqrt2adic((-255) % (1 << (NP + 2)))
RHO = r0 % MOD if r0 % 128 == 127 else (-r0) % MOD
check((RHO * RHO + 255) % MOD == 0 and RHO % 128 == 127,
      "-255 = 1 mod 8 has a 2-adic square root rho with rho = -1 mod 2^7")
vnu, vnub = v2int((1 + RHO) % MOD) - 4, v2int((1 - RHO) % MOD) - 4
say("   v_2(1 + rho) - 4 =", vnu, "  v_2(1 - rho) - 4 =", vnub)
check(vnu == 3 and vnub == -3,
      "the eigenvalues (1 + rho)/16 and (1 - rho)/16 of the return have 2-adic valuations +3 and -3")
s3 = (1, 0, 0, 2, 0, 0)                                  # 1 + 2 x^3, the image of sqrt(-3)
inv_m3 = pow(MOD - 3, -1, MOD)
s85 = w_sc(w_sc(s3, RHO), inv_m3)                        # rho / sqrt(-3) = rho sqrt(-3) / (-3)
check(w_mul(s3, s3) == w_sc(W1, MOD - 3) and w_mul(s85, s85) == w_sc(W1, 85)
      and s85[1] == s85[2] == s85[4] == s85[5] == 0 and s85[3] != 0
      and w_frob(s85) == w_sc(s85, MOD - 1),
      "sqrt 85 = omega/sqrt(-3) maps to rho (1 + 2x^3)/(-3), in W(F_4) = Z_2[x^3] and not in Z_2 (85 = 5 mod 8); "
      "the Frobenius of W(F_64), which is the letter 2, sends it to -sqrt 85")
check(85 % 8 == 5 and (-255) % 8 == 1,
      "K9' = K9(sqrt 85) = K9(sqrt -255): sqrt(-255) lies in Q_2, so the place of K9 over 2 splits into two places of "
      "K9', p (omega -> rho) and p-bar (omega -> -rho), each with completion K9_P, e = 2, f = 6; 2 x 12 = 24 = [K9':Q]; "
      "a letter extended to K9' by fixing omega fixes each of them")
PLACES = {"p": 1, "p-bar": -1}
nuA = Kp(E.rat(Fr(1, 16)), E.rat(Fr(1, 16)))
vals_nu = {nm: vplace(nuA, so)[0] for nm, so in PLACES.items()}
say("   valuation of nu_A = (1 + omega)/16 at the two places (v(pi) = 1):", vals_nu)
check(vals_nu == {"p": 6, "p-bar": -6},
      "nu_A = (1 + omega)/16 is the slope +3 eigenvalue (v = +6 in pi) at p and the slope -3 one at p-bar")

say("\n== 2. The return at level 9, its eigenline and the involution S ==")
DATA = {}
ok_tr = ok_conj = ok_eig = ok_id = ok_S2 = ok_Scomm = ok_Santi = ok_detC = ok_M0 = ok_e = True
for (b, D) in LETTERS:
    for ti, TU in enumerate(TURNS):
        for m in M18:
            Fm, A, Ai, B = TU["F"], TU["A"], TU["Ainv"], TU["B"]
            d1, d1i = TU["d1"], TU["d1inv"]
            C = mm(mm(B, Ez(m)), A)
            Y0 = mm([[d1, ZERO], [ZERO, d1i]], C)
            X0 = mm(Fm, Ez(m))
            VA, cur = Y0, Y0
            V, curx = X0, X0
            for _ in range(5):
                cur = msig(cur, b)
                VA = mm(VA, cur)
                curx = msig(curx, b)
                V = mm(V, curx)
            if m in MOMENTA:
                ok_conj = ok_conj and meq(mm(mm(Ai, V), A), VA) and meq(mm(mm(A, Y0), Ai), X0)
                ok_tr = ok_tr and mtr(VA) == E.rat(Fr(1, 8)) and mdet(VA) == ONE
                ok_detC = ok_detC and mdet(C) == ONE and all(
                    q.denominator == 1 for rr in C for z in rr for q in z.coords())
                Ci = [[C[1][1], -C[0][1]], [-C[1][0], C[0][0]]]
                M0 = msc(Y0, PI)
                Y0inv = mm(Ci, [[d1i, ZERO], [ZERO, d1]])
                P2 = msc(Y0inv, PI)
                ok_M0 = ok_M0 and meq(mm(P2, M0), [[PI * PI, ZERO], [ZERO, PI * PI]]) and all(
                    q.denominator == 1 for rr in P2 for z in rr for q in z.coords())
            VAk, Vk, Y0k, Ck, X0k = toK(VA), toK(V), toK(Y0), toK(C), toK(X0)
            if not VA[1][0].is_zero():
                s0 = (nuA - VAk[1][1]) * VAk[1][0].inv()
            else:
                s0 = -(VAk[0][1] * (VAk[0][0] - nuA).inv())
            row1 = (VAk[0][0] - nuA) * s0 + VAk[0][1]
            row2 = VAk[1][0] * s0 + VAk[1][1] - nuA
            ok_eig = ok_eig and row1.is_zero() and row2.is_zero()
            sb = s0.sigma(b)
            kap = Ck[1][0] * sb + Ck[1][1]
            eps1 = TU["d1"] * PI
            eps2 = TU["d1inv"] * PI.inv()
            e = eps2 * eps1.inv()
            ok_id = ok_id and (Ck[0][0] * sb + Ck[0][1]) == K(e * PI * PI) * s0 * kap
            oinv = OMEGA.inv()
            S = [[(VAk[r_][c_].scale(16) - (KONE if r_ == c_ else KZERO)) * oinv for c_ in range(2)]
                 for r_ in range(2)]
            Sst = [[(Vk[r_][c_].scale(16) - (KONE if r_ == c_ else KZERO)) * oinv for c_ in range(2)]
                   for r_ in range(2)]
            if m in MOMENTA:
                ok_S2 = ok_S2 and meq(mm(S, S), kid()) and meq(mm(Sst, Sst), kid())
                ok_Scomm = ok_Scomm and meq(mm(Y0k, msig(S, b)), mm(S, Y0k)) and meq(mm(X0k, msig(Sst, b)),
                                                                                   mm(Sst, X0k))
                ok_Santi = ok_Santi and meq(mm(Y0k, msig(S, b, fix_omega=False)), msc(mm(S, Y0k), K(-ONE)))
                ep = [[(S[r_][c_] + (KONE if r_ == c_ else KZERO)).scale(Fr(1, 2)) for c_ in range(2)]
                      for r_ in range(2)]
                vv = mm(ep, [[s0, KZERO], [KONE, KZERO]])
                ok_e = ok_e and vv[0][0] == s0 and vv[1][0] == KONE
            DATA[(b, ti, m)] = dict(C=C, Ck=Ck, Y0=Y0, Y0k=Y0k, X0=X0, X0k=X0k, VA=VA, V=V, s0=s0, kap=kap,
                                    eps1=eps1, eps2=eps2, e=e, S=S, Sst=Sst)
check(ok_conj and ok_tr, "V_A = A^-1 V A, Y0 = A^-1 F E_z(m) A, tr V_A = 1/8 and det V_A = 1 for both letters, the "
                         "sixteen third turns and the six unit momenta below 9 (192 cases): the return is ordinary, "
                         "its eigenvalues (1 +- sqrt -255)/16 of 2-adic valuations +3 and -3")
check(ok_detC and ok_M0, "det C = 1, C has entries in Z[zeta_9, i], and pi Y0^-1 has entries in Z[zeta_9, i], in the "
                         "same cases: the only denominators of the special fibre's inverse are at 2")
check(ok_eig, "(s0, 1) is an eigenvector of V_A with eigenvalue nu_A = (1 + omega)/16, s0 in K9', for both letters, "
              "sixteen third turns and twelve unit momenta modulo 18 (384 cases)")
check(ok_id, "C11 sigma_b(s0) + C12 = e pi^2 s0 kappa0 exactly, with the letter fixing omega, in all 384 cases: the "
             "eigenline (s0, 1) is stable under Y0 sigma_b with factor eps2 pi kappa0")
check(ok_S2, "S = (16 V - 1)/omega satisfies S^2 = 1 in both bases (Cayley-Hamilton: (16V - 1)^2 = -255)")
check(ok_Scomm, "Y0 sigma_b(S) = S Y0 and F E_z(m) sigma_b(S) = S F E_z(m) when the letter fixes omega: the two "
                "eigenlines of the return are stable under the walk's Frobenius")
check(ok_Santi, "Y0 sigma_b(S) = -S Y0 when the letter negates omega: that extension exchanges the eigenlines, so the "
                "letter is extended by fixing sqrt(-255), and it then sends sqrt 85 to -sqrt 85")
check(ok_e, "e_p = (1 + S)/2 fixes (s0, 1)")

say("\n== 3. The canonical lift at level 9, in the two closed forms ==")
ok_split = ok_Bcan = ok_detCp = ok_XS = True
LVALS = [E.rat(0), E.rat(1), E.rat(2), E.rat(3), PI * PI]
for (b, D) in LETTERS:
    for ti, TU in enumerate(TURNS):
        for m in MOMENTA:
            Dd = DATA[(b, ti, m)]
            Ck, s0, kap, e, eps1, eps2 = Dd["Ck"], Dd["s0"], Dd["kap"], Dd["e"], Dd["eps1"], Dd["eps2"]
            sk = K(e) * s0 * kap
            for L in LVALS:
                dL = sk * K(L - PI * PI)
                Cp = [[Ck[0][0], Ck[0][1] + dL], [Ck[1][0], Ck[1][1]]]
                w = mm([[K(eps1), KZERO], [KZERO, K(eps2 * L)]], mm(Cp, [[s0.sigma(b), KZERO], [KONE, KZERO]]))
                ok_split = ok_split and w[0][0] == K(eps2 * L) * kap * s0 and w[1][0] == K(eps2 * L) * kap
                Bc = mm(mm(Cp, toK(TU["Ainv"])), toK(Ez(-m)))
                ok_Bcan = ok_Bcan and Bc[1][0].is_zero() and Bc[1][1] == KONE and \
                    Bc[0][0] == KONE - dL * K(TU["l"] * eta_pow(m)) and Bc[0][1] == K(TU["r"]) + dL * K(eta_pow(-m))
                ok_detCp = ok_detCp and mdet(Cp) == KONE - sk * Ck[1][0] * K(L - PI * PI)
            Sst, X0k = Dd["Sst"], Dd["X0k"]
            for tq in (Fr(2), Fr(3), Fr(1, 2), Fr(-5, 7)):
                t1, t2 = K(E.rat((tq + 1 / tq) / 2)), K(E.rat((tq - 1 / tq) / 2))
                XS = mm(madd([[t1, KZERO], [KZERO, t1]], msc(Sst, t2)), X0k)
                ok_XS = ok_XS and mdet(XS) == KONE
            ok_XS = ok_XS and meq(mm(madd(kid(), msc(Sst, KZERO)), X0k), X0k)
check(ok_split, "with C'(L) = C + e s0 kappa0 (L - pi^2) E12, diag(eps1, eps2 L) C'(L) (sigma_b(s0), 1) = eps2 kappa0 "
                "L (s0, 1) at L = 0, 1, 2, 3, pi^2 (degree 2 in L = lambda^2), in all 192 cases: the constant line "
                "(s0, 1) is stable with factor eps2 kappa0 lambda, for every leg lambda")
check(ok_Bcan, "C'(L) A^-1 E_z(-m) = [[1 - delta l eta^m, r + delta eta^-m], [0, 1]], delta = e s0 kappa0 (L - pi^2): "
               "the canonical lift at level 9 is Proposition 9.18's lift with B replaced by B_can, equal to B on the "
               "special fibre")
check(ok_detCp, "det C'(L) = 1 - e s0 kappa0 C21 (L - pi^2), equal to 1 on the special fibre")
check(ok_XS, "X_S(t) = 1/2 [(t + 1/t) + (t - 1/t) S] F E_z(m) has determinant 1 at t = 2, 3, 1/2, -5/7 and equals "
             "F E_z(m) at t = 1, in all 192 cases")

say("\n== 4. Valuations at the two places of K9' over 2 ==")
mins = {nm: dict(s0=99, kap=99, skc=99, ep=99, epX=99, cepX=99) for nm in PLACES}
maxs = {nm: dict(s0=-99, epX=-99) for nm in PLACES}
for (b, D) in LETTERS:
    for ti, TU in enumerate(TURNS):
        for m in MOMENTA:
            Dd = DATA[(b, ti, m)]
            s0, kap, e, Ck, Sst, X0k = Dd["s0"], Dd["kap"], Dd["e"], Dd["Ck"], Dd["Sst"], Dd["X0k"]
            ep = [[(Sst[r_][c_] + (KONE if r_ == c_ else KZERO)).scale(Fr(1, 2)) for c_ in range(2)]
                  for r_ in range(2)]
            cep = [[(KONE if r_ == c_ else KZERO) - ep[r_][c_] for c_ in range(2)] for r_ in range(2)]
            epX, cepX = mm(ep, X0k), mm(cep, X0k)
            for nm, so in PLACES.items():
                vs0 = vplace(s0, so)[0]
                mins[nm]["s0"] = min(mins[nm]["s0"], vs0)
                maxs[nm]["s0"] = max(maxs[nm]["s0"], vs0)
                mins[nm]["kap"] = min(mins[nm]["kap"], vplace(kap, so)[0])
                mins[nm]["skc"] = min(mins[nm]["skc"], vplace(K(e) * s0 * kap * Ck[1][0], so)[0])
                mins[nm]["ep"] = min(mins[nm]["ep"], vmin([z for rr in ep for z in rr], so))
                v_epX = vmin([z for rr in epX for z in rr], so)
                mins[nm]["epX"] = min(mins[nm]["epX"], v_epX)
                maxs[nm]["epX"] = max(maxs[nm]["epX"], v_epX)
                mins[nm]["cepX"] = min(mins[nm]["cepX"], vmin([z for rr in cepX for z in rr], so))
for nm in PLACES:
    say("   %-6s min v(s0) %3d, max v(s0) %3d, min v(kappa0) %3d, min v(e s0 kappa0 C21) %3d, min v(e_p) %3d, "
        "min v(e_p X0) %3d, max v(e_p X0) %3d, min v((1 - e_p) X0) %3d" % (
            nm, mins[nm]["s0"], maxs[nm]["s0"], mins[nm]["kap"], mins[nm]["skc"], mins[nm]["ep"],
            mins[nm]["epX"], maxs[nm]["epX"], mins[nm]["cepX"]))
check(mins["p"]["s0"] == 0 and maxs["p"]["s0"] == 0 and mins["p"]["kap"] >= 0 and mins["p"]["skc"] >= 0,
      "at p, s0 is a unit in all 192 cases and kappa0 and e s0 kappa0 C21 are integral: C' is integral there and "
      "det C' is a unit of the power-series ring")
check(maxs["p-bar"]["s0"] == -2 and mins["p-bar"]["s0"] == -2,
      "at p-bar, s0 has valuation -2 in all 192 cases: the explicit lift C' is not integral there")
check(all(mins[nm]["ep"] >= 0 for nm in PLACES),
      "e_p = (1 + S)/2 = [(omega - 1)/2 + 8V]/omega is integral at both places")
check(mins["p"]["epX"] == 1 and maxs["p"]["epX"] == 1 and mins["p"]["cepX"] >= -1,
      "at p, e_p F E_z(m) has valuation 1 and (1 - e_p) F E_z(m) at least -1: lambda X_S = [(lambda^2/pi) e_p + "
      "pi (1 - e_p)] F E_z(m) and lambda X_S^-1 are integral there, and X_S is split")
check(maxs["p-bar"]["epX"] == -1 and mins["p-bar"]["epX"] == -1,
      "at p-bar, e_p F E_z(m) has valuation -1 in every case, so X_S has a pole there: X_S is canonical exactly at p")
nd5 = nd17 = True
for (b, D) in LETTERS:
    for ti, TU in enumerate(TURNS):
        for m in MOMENTA:
            V = DATA[(b, ti, m)]["V"]
            W = [[V[r_][c_].scale(16) - (ONE if r_ == c_ else ZERO) for c_ in range(2)] for r_ in range(2)]
            co = [q for rr in W for z in rr for q in z.coords()]
            nd5 = nd5 and not all((q.numerator * pow(q.denominator, -1, 5)) % 5 == 0 for q in co)
            nd17 = nd17 and not all((q.numerator * pow(q.denominator, -1, 17)) % 17 == 0 for q in co)
check(nd5 and nd17, "16 V - 1 is divisible neither by 5 nor by 17 in Z[zeta_9, i][1/2], in all 192 cases: 5 and 17 "
                    "ramify in K9' = K9(sqrt 85), so S has a pole at a prime over 5 and at one over 17, and the "
                    "basis-free form is a lift over K9' once 5 and 17 are inverted")

say("\n== 5. Lemma H in class form at level 9 ==")
ok_s = ok_k = ok_S = ok_C = True
for (b, D) in LETTERS:
    for ti, TU in enumerate(TURNS):
        for m in MOMENTA:
            Dd = DATA[(b, ti, m)]
            for a in LETTERS9:
                m2 = (aprime(a) * m) % 18
                D2 = DATA[(b, ti, m2)]
                ok_s = ok_s and Dd["s0"].sigma(a) == D2["s0"]
                ok_k = ok_k and Dd["kap"].sigma(a) == D2["kap"]
                ok_S = ok_S and meq(msig(Dd["Sst"], a), D2["Sst"])
                for L in (E.rat(0), E.rat(1)):
                    def Cp(DD):
                        dL = K(DD["e"]) * DD["s0"] * DD["kap"] * K(L - PI * PI)
                        return [[DD["Ck"][0][0], DD["Ck"][0][1] + dL], [DD["Ck"][1][0], DD["Ck"][1][1]]]
                    ok_C = ok_C and meq(msig(Cp(Dd), a), Cp(D2))
free = all(len({(aprime(a) * m) % 18 for a in LETTERS9}) == 6 for m in M18)
check(ok_s and ok_k, "sigma_a(s0(m)) = s0(a'm) and sigma_a(kappa0(m)) = kappa0(a'm) for the six letters a of level 9 "
                     "(a = 8 is the mirror), both letters b, sixteen third turns and six momenta, a'm modulo 18")
check(ok_S, "sigma_a(S(m)) = S(a'm) in the same cases")
check(ok_C, "sigma_a(C'(m, L)) = C'(a'm, L) at L = 0 and 1: sigma_a(X_can(m, lambda)) = X_can(a'm, lambda) for every "
            "leg lambda fixed by sigma_a")
check(free and all(PI.sigma(a) == PI and PIBAR.sigma(a) == PIBAR for a in LETTERS9),
      "the six letters act on the twelve unit momenta modulo 18 without fixed points, and fix the legs u - pi and "
      "u - pi-bar of the base-change clause")

say("\n== 6. Formal isomorphisms at level 9, for lambda = pi - u, to order u^12 ==")
JMAX = 12


def pmat_mul(P, Q):
    out = [None] * (len(P) + len(Q) - 1)
    for i_, Pi in enumerate(P):
        for j_, Qj in enumerate(Q):
            pr = mm(Pi, Qj)
            out[i_ + j_] = pr if out[i_ + j_] is None else madd(out[i_ + j_], pr)
    return out


def formal_Q(M1, M2, D, b, M0inv, J, Q0=None):
    Qs = [Q0 if Q0 is not None else kid()]
    for j in range(1, J + 1):
        acc = [[KZERO, KZERO], [KZERO, KZERO]]
        for n in range(0, j // D + 1):
            if j - n * D < len(M2):
                acc = madd(acc, mm(M2[j - n * D], msig(Qs[n], b)))
        for i_ in range(0, j):
            if j - i_ < len(M1):
                acc = madd(acc, msc(mm(Qs[i_], M1[j - i_]), K(-ONE)))
        Qs.append(mm(acc, M0inv))
    return Qs


CONFIGS = [(2, 0, 1), (2, 5, 2), (2, 10, 4), (2, 15, 5), (5, 0, 1), (5, 6, 7), (5, 9, 8), (5, 15, 4)]
DOF = dict(LETTERS)
ok_can, ok_pr = True, True
SEC7 = []
for (b, ti, m) in CONFIGS:
    D = DOF[b]
    Dd = DATA[(b, ti, m)]
    Ck, Y0k, s0, kap, e, eps1, eps2, S = Dd["Ck"], Dd["Y0k"], Dd["s0"], Dd["kap"], Dd["e"], Dd["eps1"], Dd["eps2"], \
        Dd["S"]
    P1, P2_ = K(PI), K(PI * PI)
    lam2 = [P2_, K(PI.scale(-2)), KONE]
    sk = K(e) * s0 * kap
    E12 = lambda z: [[KZERO, z], [KZERO, KZERO]]
    Cp = [Ck, E12(sk * K(PI.scale(-2))), E12(sk)]
    Cs = [Ck]
    dg = [[[K(eps1), KZERO], [KZERO, K(eps2) * lam2[0]]], [[KZERO, KZERO], [KZERO, K(eps2) * lam2[1]]],
          [[KZERO, KZERO], [KZERO, K(eps2) * lam2[2]]]]
    M1 = pmat_mul(dg, Cp)
    M3 = pmat_mul(dg, Cs)
    eA = [[(S[r_][c_] + (KONE if r_ == c_ else KZERO)).scale(Fr(1, 2)) for c_ in range(2)] for r_ in range(2)]
    eAY = mm(eA, Y0k)
    M2 = [msc(Y0k, P1), msc(eAY, K(E.rat(-2))), msc(eAY, K(PI.inv()))]
    ok0 = meq(M1[0], M2[0]) and meq(M3[0], M2[0])
    Ci = [[Ck[1][1], -Ck[0][1]], [-Ck[1][0], Ck[0][0]]]
    M0inv = msc(mm(Ci, toK([[TURNS[ti]["d1inv"], ZERO], [ZERO, TURNS[ti]["d1"]]])), K(PI.inv()))
    ok0 = ok0 and meq(mm(M2[0], M0inv), kid())
    Q12 = formal_Q(M1, M2, D, b, M0inv, JMAX)
    Q32 = formal_Q(M3, M2, D, b, M0inv, JMAX)
    v12 = [vmin([z for rr in Q12[j] for z in rr], 1) for j in range(1, JMAX + 1)]
    v32 = [vmin([z for rr in Q32[j] for z in rr], 1) for j in range(1, JMAX + 1)]
    say("   letter %d, turn %2d, m = %d: min valuation at p of Q_j, j = 1..%d: canonical -> basis-free %s; "
        "Proposition 9.18 -> basis-free %s" % (b, ti, m, JMAX, v12, v32))
    SEC7.append((b, ti, m, D, M1, M2, M3, M0inv))
    ok_can = ok_can and ok0 and all(v >= 0 for v in v12)
    ok_pr = ok_pr and ok0 and any(v < 0 for v in v32)
check(ok_can, "in the eight configurations the formal isomorphism Q (Q(0) = 1) from C' to X_S has integral "
              "coefficients at p up to u^12: two forms of one lift")
check(ok_pr, "in the same configurations the formal isomorphism from Proposition 9.18's lift to X_S has a coefficient "
             "of negative valuation at p: Proposition 9.18's lift at level 9 is not canonical")

say("\n== 7. Serre-Tate on the field's terms at level 9 ==")
ok_ord = ok_int8 = True
for (b, D) in LETTERS:
    for ti, TU in enumerate(TURNS):
        for m in MOMENTA:
            VA = DATA[(b, ti, m)]["VA"]
            ok_ord = ok_ord and mtr(VA).scale(8) == E.rat(1) and mdet(VA).scale(64) == E.rat(64)
            for nm, so in PLACES.items():
                ok_int8 = ok_int8 and vmin([K(z.scale(8)) for rr in VA for z in rr], so) >= 0
sqf = all(255 % (q * q) for q in range(2, 16))
check(ok_ord and sqf and (-255) % 4 == 1 and ok_int8 and 3 * 5 * 17 == 255,
      "8V has trace 1 and determinant 64 in all 192 cases; its discriminant 1 - 256 = -255 = -3.5.17 is squarefree and "
      "1 mod 4, so Z[8V] is the maximal order of Q(sqrt -255); 8V is integral at p and p-bar")


def ser_mul(f, g, J):
    out = [KZERO] * (J + 1)
    for i_, fi in enumerate(f):
        if fi.is_zero():
            continue
        for j_ in range(0, J + 1 - i_):
            if j_ < len(g) and not g[j_].is_zero():
                out[i_ + j_] = out[i_ + j_] + fi * g[j_]
    return out


def ser_inv(f, J):
    c0i = f[0].inv()
    out = [c0i]
    for j_ in range(1, J + 1):
        acc = KZERO
        for i_ in range(1, j_ + 1):
            if i_ < len(f) and not f[i_].is_zero():
                acc = acc + f[i_] * out[j_ - i_]
        out.append(-(c0i * acc))
    return out


def ser_sig(f, b, D, J):
    out = [KZERO] * (J + 1)
    for n_, fn in enumerate(f):
        if n_ * D <= J:
            out[n_ * D] = fn.sigma(b)
    return out


def ser_add(f, g, J):
    f = list(f) + [KZERO] * (J + 1 - len(f))
    g = list(g) + [KZERO] * (J + 1 - len(g))
    return [f[i_] + g[i_] for i_ in range(J + 1)]


ok_endS = ok_endC = ok_endP = ok_neg = True
for (b, ti, m, D, M1, M2, M3, M0inv) in SEC7:
    E8 = [[K(z.scale(8)) for z in rr] for rr in DATA[(b, ti, m)]["VA"]]
    ES = formal_Q(M2, M2, D, b, M0inv, JMAX, E8)
    EC = formal_Q(M1, M1, D, b, M0inv, JMAX, E8)
    EP = formal_Q(M3, M3, D, b, M0inv, JMAX, E8)
    ok_endS = ok_endS and all(all(z.is_zero() for rr in ES[j] for z in rr) for j in range(1, JMAX + 1))
    vC = [vmin([z for rr in EC[j] for z in rr], 1) for j in range(1, JMAX + 1)]
    vP = [vmin([z for rr in EP[j] for z in rr], 1) for j in range(1, JMAX + 1)]
    ok_endC = ok_endC and all(v >= 0 for v in vC)
    ok_endP = ok_endP and any(v < 0 for v in vP)
    s0 = DATA[(b, ti, m)]["s0"]
    t = [s0.conj_omega().inv()]
    row1 = [M3[j][0] for j in range(len(M3))]
    row2 = [M3[j][1] for j in range(len(M3))]
    for _ in range(7):
        st = ser_sig(t, b, D, JMAX)
        num = ser_add([r_[0] for r_ in row2], ser_mul([r_[1] for r_ in row2], st, JMAX), JMAX)
        den = ser_add([r_[0] for r_ in row1], ser_mul([r_[1] for r_ in row1], st, JMAX), JMAX)
        t = ser_mul(num, ser_inv(den, JMAX), JMAX)
    st = ser_sig(t, b, D, JMAX)
    num = ser_add([r_[0] for r_ in row2], ser_mul([r_[1] for r_ in row2], st, JMAX), JMAX)
    den = ser_add([r_[0] for r_ in row1], ser_mul([r_[1] for r_ in row1], st, JMAX), JMAX)
    fixed = all(z.is_zero() for z in ser_add(ser_mul(t, den, JMAX), [-z for z in num], JMAX))
    vt0 = vplace(t[0], 1)[0]
    vt = ["zero" if t[j].is_zero() else vplace(t[j], 1)[0] for j in range(1, JMAX + 1)]
    say("   letter %d, turn %2d, m = %d: formal lift of 8V, min valuation at p of the u^j coefficients: C' %s; "
        "Proposition 9.18 %s; slope -3 line of Proposition 9.18's lift: v(t0) = %d, v(t_j) %s" % (
            b, ti, m, vC, vP, vt0, vt))
    ok_neg = ok_neg and fixed and vt0 == 2 and all(v == "zero" or v >= 0 for v in vt)
check(ok_endS, "for X_S the formal lift of 8V is the constant 8V: the maximal order of Q(sqrt -255) acts on the "
               "canonical lift at level 9")
check(ok_endC, "for C' the formal lift of 8V is integral at p up to u^12")
check(ok_endP, "for Proposition 9.18's lift the formal lift of 8V has a coefficient of negative valuation at p")
check(ok_neg, "for Proposition 9.18's lift the line (1, t) with t(0) = 1/s0-bar of valuation 2 is stable to order "
              "u^12 and t is integral at p: the slope -3 line lifts, as at level 7")

say("\n== 8. Level 63: the six places of Q(zeta_63, i) over 2, the roots sqrt 33 and sqrt 85, the orbits, ordinarity ==")
# a generator of F_64^x, then its Teichmuller lift
def f64_mul(a, b):
    c = [0] * 11
    for i in range(6):
        if a[i]:
            for j in range(6):
                c[i + j] ^= a[i] & b[j]
    for k in range(10, 5, -1):
        if c[k]:
            c[k - 3] ^= 1
            c[k - 6] ^= 1
            c[k] = 0
    return tuple(c[:6])


def f64_pow(a, n):
    r = (1, 0, 0, 0, 0, 0)
    while n:
        if n & 1:
            r = f64_mul(r, a)
        a = f64_mul(a, a)
        n >>= 1
    return r


gen = None
for cand in product((0, 1), repeat=6):
    if any(cand) and f64_pow(cand, 21) != (1, 0, 0, 0, 0, 0) and f64_pow(cand, 9) != (1, 0, 0, 0, 0, 0):
        gen = cand
        break
TT = tuple(gen)
for _ in range(NP + 4):
    TT = w_pow(TT, 64)
check(w_pow(TT, 63) == W1 and w_pow(TT, 21) != W1 and w_pow(TT, 9) != W1 and tuple(x % 2 for x in TT) == gen,
      "the Teichmuller lift T of a generator %s of F_64^x has order 63 modulo 2^160" % (gen,))
U63 = [c for c in range(1, 63) if gcd(c, 63) == 1]
H2 = [pow(2, j, 63) for j in range(6)]


def rep(c):
    return min((c * h_) % 63 for h_ in H2)


REPS = sorted({rep(c) for c in U63})
check(len(U63) == 36 and len(REPS) == 6 and all(len({(c * h_) % 63 for h_ in H2}) == 6 for c in REPS),
      "(Z/63)^x has 36 elements and <2> has order 6: Q(zeta_63) has 36 embeddings iota_c: zeta_63 -> T^c into "
      "W(F_64)[1/2] and six places over 2, the cosets of <2>, with representatives %s" % REPS)
r7 = sqrt2adic((-231) % (1 << (NP + 2)))
RHO7 = r7 % MOD if r7 % 128 == 5 else (-r7) % MOD
XP = [w_pow((0, 1, 0, 0, 0, 0), t_) for t_ in range(9)]


def images(c):
    """iota_c: zeta_63 -> T^c; the images of theta = zeta_7 + zeta_7^2 + zeta_7^4, sqrt(-7) = 1 + 2 theta,
    sqrt(-3) = 1 + 2 zeta_3 and zeta_9"""
    z7 = w_pow(TT, 9 * c)
    z9 = w_pow(TT, 7 * c)
    z3 = w_pow(TT, 21 * c)
    th = w_add(w_add(z7, w_pow(z7, 2)), w_pow(z7, 4))
    return th, w_add(W1, w_sc(th, 2)), w_add(W1, w_sc(z3, 2)), z9


IMG = {c: images(c) for c in U63}
ok_img = all(IMG[c][0][1:] == (0, 0, 0, 0, 0) and w_mul(IMG[c][1], IMG[c][1]) == w_sc(W1, MOD - 7)
             and w_mul(IMG[c][2], IMG[c][2]) == w_sc(W1, MOD - 3) and IMG[c][3] in XP for c in U63)
check(ok_img, "under all 36 embeddings theta maps into Z_2, sqrt(-7) and sqrt(-3) map to square roots of -7 and -3, "
              "and zeta_9 maps to a power of x")
ok_frob = all(IMG[(2 * c) % 63][1] == IMG[c][1] and IMG[(2 * c) % 63][2] == w_frob(IMG[c][2])
              and IMG[(2 * c) % 63][2] == w_sc(IMG[c][2], MOD - 1) and IMG[(2 * c) % 63][3] == w_frob(IMG[c][3])
              for c in U63)
check(ok_frob, "within a place, iota_2c = phi o iota_c (phi the Frobenius of W(F_64)); sqrt(-7) keeps its image, which "
               "lies in Z_2, and sqrt(-3) changes sign: so sqrt 33 = omega_7/sqrt(-7) has one value at each place, and "
               "sqrt 85 = omega_9/sqrt(-3) has a value only up to sign, fixed by the embedding")
ROWS = {}
for c in REPS:
    th, s7, s3c, z9 = IMG[c]
    res7 = "P+" if v2int(th[0]) == 1 else ("P-" if v2int(th[0]) == 0 else "?")
    sq33 = (RHO7 * pow(s7[0], -1, MOD)) % MOD
    ROWS[c] = dict(res7=res7, t9=XP.index(z9), sq33=sq33 % 8)
    say("   place of c = %2d: restriction to K7 %s, zeta_9 -> x^%d at iota_c, sqrt(-7) -> %d mod 8, sqrt 33 -> %d mod 8"
        % (c, res7, ROWS[c]["t9"], s7[0] % 8, sq33 % 8))
check(sorted(ROWS[c]["res7"] for c in REPS) == ["P+"] * 3 + ["P-"] * 3,
      "three of the six places lie over P+ of K7 and three over P-; all six lie over the one place of K9")
check(all((ROWS[c]["sq33"], ROWS[c]["res7"]) in ((1, "P+"), (7, "P-")) for c in REPS),
      "with omega_7 -> rho_7 (rho_7 = 5 mod 2^7), sqrt 33 is 1 mod 8 at the three places over P+ and 7 mod 8 at the "
      "three over P-, as at level 7")
crt = (29 % 9, 29 % 7, 37 % 9, 37 % 7, 10 % 9, 10 % 7, (29 * 37) % 63)
o29 = min(n for n in range(1, 40) if pow(29, n, 63) == 1)
o37 = min(n for n in range(1, 40) if pow(37, n, 63) == 1)
check(crt == (2, 1, 1, 2, 1, 3, 2) and o29 == 6 and o37 == 3,
      "29, 37 and 10 reduce to (2, 1), (1, 2) and (1, 3) modulo (9, 7); 29.37 = 2 mod 63; 29 has order 6 and 37 "
      "order 3: sigma_29 is level 9's letter 2 and the nine-partial Frobenius, sigma_37 the seven-partial Frobenius, "
      "sigma_10 level 7's letter 3, each acting trivially on the other factor")


def act(c, t_):
    """sigma_t sends the place of iota_c to the place of iota_(c t^-1)"""
    return rep((c * pow(t_, -1, 63)) % 63)


def orbits(gens):
    seen, out = set(), []
    for c in REPS:
        if c in seen:
            continue
        orb, stack = {c}, [c]
        while stack:
            x_ = stack.pop()
            for g_ in gens:
                y_ = act(x_, g_)
                if y_ not in orb:
                    orb.add(y_)
                    stack.append(y_)
        seen |= orb
        out.append(sorted(orb))
    return out


orbF = orbits([29, 37])
orbL = orbits([29, 10])
say("   orbits of the partial Frobenii sigma_29, sigma_37:", orbF, "; of the letters sigma_29, sigma_10:", orbL)
check(sorted(len(o) for o in orbF) == [3, 3] and orbL == [REPS],
      "the partial Frobenii have two orbits of three on the six places, and the letters of levels 9 and 7 one orbit of "
      "six; extended by fixing omega_7 and omega_9, they permute the six places over (p_7, p_9) in the same way")
ok_flip = True
for c in U63:
    for t_, e7, e3 in ((10, -1, 1), (29, 1, -1), (37, 1, 1)):
        ct = (c * t_) % 63
        ok_flip = ok_flip and IMG[ct][1] == w_sc(IMG[c][1], e7 % MOD) and IMG[ct][2] == w_sc(IMG[c][2], e3 % MOD)
check(ok_flip, "over all 36 embeddings, with iota_ct = iota_c o sigma_t: sigma_10 negates sqrt(-7) and fixes sqrt(-3), "
               "sigma_29 negates sqrt(-3) and fixes sqrt(-7), sigma_37 fixes both; so the letters, fixing omega_7 and "
               "omega_9, send sqrt 33 to -sqrt 33 (sigma_10) and sqrt 85 to -sqrt 85 (sigma_29)")
v9 = [v2int((1 + RHO) % MOD) - 4, v2int((1 - RHO) % MOD) - 4]
v7 = [v2int((RHO7 - 5) % MOD) - 4, v2int((-RHO7 - 5) % MOD) - 4]
newton = sorted(a + 2 * b for a in v9 for b in v7)
hodge = sorted(6 * Fr(e9 + 2 * e7, 2) for e9 in (1, -1) for e7 in (1, -1))
say("   2-adic valuations: eigenvalues of V_9", v9, ", of V_7", v7, "; of the total return V_9 x V_7^2", newton,
    "; six times the Hodge slopes per step", [str(h_) for h_ in hodge])
check(sorted(v9) == [-3, 3] and sorted(v7) == [-3, 3] and newton == [-9, -3, 3, 9] and hodge == newton,
      "the total return V_9 x V_7^2 of the Frobenius at 2 at level 63 has eigenvalues of 2-adic valuations -9, -3, 3, 9, "
      "equal to six times the Hodge slopes (e9 + 2 e7)/2 per step, e9, e7 = +-1 (elementary divisors pi^+-1 at 9 and "
      "pi^+-2 at 7, section_13_1_proposition_13_1_2_the_twist_at_seven_nine_and_sixty_three.py): ordinary at each of the six places; the partial returns V_9 x 1 and 1 x V_7 have valuations "
      "+-3")

say("\nFAILURES: %d" % len(FAILS))
say("runtime %.1f s" % (time.time() - T0))
