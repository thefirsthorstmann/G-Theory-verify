"""The canonical lift over R and the sign of root 33 (24 December 2026). With the canonical lift as the clause on the
lift, the program decides whether one lift over R[[u]] is canonical at both places over 2, writes the canonical lift
explicitly, with sqrt 33 where it is needed, and proves for it Lemma H in class form and one point of Div^1 under the
base-change clause, with exact checks (Proposition 9.18', Theorem 9.25, Proposition 9.29).

Builds on: version 7, Propositions 9.18 and 9.19 and Remark 9.23; Proposition 9.18' (the walk is ordinary, the
canonical lift is the split lift, no crossing lift of Proposition 9.18's form is split); Proposition 9.29 and
section_9_proposition_9_29_uniqueness_of_the_crossing_lift_and_the_mirror_as_no_choice.py (the base-change clause BK;
one point of Div^1 is a property of the leg ideal); section_9_proposition_9_29_the_mirror_and_the_symmetry_clause.py
(the letters, the mirror mu = sigma_6 on coefficients).

Model.  R = Z[zeta_7, i][1/7], K = Q(zeta_7, i), eta = -zeta^4 = zeta_14, E_z(m) = diag(eta^-m, eta^m), pi = 1 + i.
A third turn factors as F = A diag(d1, 1/d1) B, A = [[1,0],[l,1]], B = [[1,r],[0,1]], eps1 = d1 pi, eps2 = 1/(d1 pi),
e = eps2/eps1.  In the basis A the walk's crossing is Y0 = diag(d1, 1/d1) C, C = B E_z(m) A, and the six-step return
is V_A = (Y0 sigma_b)^6 = A^-1 V A, V = (F E_z(m) sigma_b)^6.  K' = K(omega), omega^2 = -231, with every letter
extended to K' so as to fix omega.  nu_A = (-5 + omega)/16; (s0, 1) spans the nu_A-eigenline of V_A;
kappa0 = C21 sigma_b(s0) + C22; S = (16 V + 5)/omega; e_p = (1 + S)/2.

Pinned, all exact (the 2-adic ones modulo 2^160, with every valuation read below that precision):
- Section 1, the places over 2: the Teichmuller lift T of a root of x^3 + x + 1 has T^7 = 1; theta = zeta + zeta^2 +
  zeta^4 has 2-adic valuation 1 at P+ (zeta -> T) and 0 at P- (zeta -> T^-1); sqrt(-7) = 1 + 2 theta maps to s+ = 5
  mod 8 at P+ and to -s+ at P-; rho, the root of -231 with rho = 5 mod 2^7, gives eigenvalues (-5 + rho)/16 and
  (-5 - rho)/16 of 2-adic valuations +3 and -3 at both places; sqrt 33 = omega/sqrt(-7) maps to rho/s+ = 1 mod 8 at
  (P+, omega -> rho) and to -rho/s+ at (P-, omega -> rho): the two places of K over 2 ask for one root of -231 and
  for opposite roots of 33; each place of K over 2 splits in K', four places, each with e = 2 and f = 3;
- Section 2, for both letters, all sixteen third-turn matrices and all six momenta (192 cases): V_A = A^-1 V A,
  tr = -5/8, det = 1; (s0, 1) is a nu_A-eigenvector; C11 sigma_b(s0) + C12 = e pi^2 s0 kappa0 exactly, so (s0, 1)
  is stable under Y0 sigma_b; S^2 = 1, Y0 sigma_b(S) = S Y0 when the letter fixes omega and Y0 sigma_b(S) = -S Y0
  when it negates omega; det C = 1 and pi^2 (pi Y0)^-1 has entries in Z[zeta_7, i];
- Section 3, the explicit canonical lift: with C'(L) = C + e s0 kappa0 (L - pi^2) E12, L = lambda^2, the constant
  vector (s0, 1) satisfies diag(eps1, eps2 L) C'(L) (sigma_b(s0), 1) = eps2 kappa0 L (s0, 1) identically in L;
  C'(L) A^-1 E_z(-m) = [[1 - delta l eta^m, r + delta eta^-m], [0, 1]] with delta = e s0 kappa0 (L - pi^2);
  det C' = 1 - e s0 kappa0 C21 (L - pi^2); the basis-free form X_S(t) = 1/2 [(t + 1/t) + (t - 1/t) S] F E_z(m),
  t = lambda/pi, has det 1 and X_S(1) = F E_z(m), and F E_z(m) sigma_b(S) = S F E_z(m);
- Section 4, valuations at the four places over 2, in all 192 cases: s0, kappa0 and e s0 kappa0 C21 are units at
  the two places over p (omega -> rho), s0 has valuation at most -2 at the two over p-bar; e_p is integral at all
  four; e_p F E_z(m) has valuation at least 1 and (1 - e_p) F E_z(m) at least -1 at the places over p, so the lift
  X_S and its inverse are integral there after multiplication by lambda; at the places over p-bar e_p F E_z(m) has
  valuation -1 and X_S is not integral; 16V + 5 is not divisible by 3 or by 11, so S has poles over 3 and 11 and
  the basis-free form is a lift only after 3 and 11 are inverted;
- Section 5, Lemma H in class form, for the six letters (the sixth is the mirror), both letters b, sixteen third
  turns and six momenta: sigma_a(s0(m)) = s0(a'm), sigma_a(kappa0(m)) = kappa0(a'm), sigma_a(S(m)) = S(a'm) and
  sigma_a(C'(m, L)) = C'(a'm, L), with a' = a mod 7 and odd, momenta modulo 14; the legs u - pi and u - pi-bar of
  the base-change clause are fixed by every letter;
- Section 6, the formal isomorphism for lambda = pi - u, to order u^12 and in eight configurations: the unique formal
  Q with Q(0) = 1 that carries the explicit lift C' to the basis-free lift X_S has integral coefficients at the
  places over p, as uniqueness of the canonical lift requires; the one that carries Proposition 9.18's lift to X_S
  has a coefficient of negative valuation there, as Proposition 9.18' requires;
- Section 7, Serre-Tate on the field's terms, in the same eight configurations to order u^12: 8V has trace -5 and
  determinant 64, so Z[8V] is the maximal order of Q(sqrt -231) (discriminant -231, squarefree, 1 mod 4), and 8V
  is integral at the four places; its unique formal lift to an endomorphism is the constant 8V for the basis-free
  lift, is integral at the places over p for the explicit lift C', and has a coefficient of negative valuation
  there for Proposition 9.18's lift; for Proposition 9.18's lift, which is not canonical, the stable line (1, t)
  lifting the slope -3 eigenline exists, t(0) = 1/s0-bar of valuation 2 and t integral at the places over p.

READING, open (may or may not be physics in terms of our current understanding): the lift that adds nothing to the
walk is the identity of the group of lifts; written in the paper's frame it changes one factor of Proposition 9.18,
the upper unipotent B, by a term that vanishes on the special fibre, and the number it needs, the square root of
-231, is the one the walk's own return already carries.
"""
import sys
import time
from fractions import Fraction as Fr
from itertools import product

T0 = time.time()
FAILS = []


def say(*a):
    print(" ".join(str(x) for x in a))
    sys.stdout.flush()


def check(c, label):
    say(("PASS  " if c else "FAIL  ") + label)
    if not c:
        FAILS.append(label)


# ---------------- Q(zeta_7)(i), cyclic form (re-implemented here; no import) ----------------
def nz(c):
    t = c[6]
    return tuple(x - t for x in c) if t else tuple(c)


class E:
    __slots__ = ("a", "b")

    def __init__(self, a, b=None):
        self.a = nz(tuple(Fr(x) for x in a))
        self.b = nz(tuple(Fr(x) for x in (b or [0] * 7)))

    @staticmethod
    def zeta(j):
        c = [0] * 7
        c[j % 7] = 1
        return E(c)

    @staticmethod
    def rat(q, im=0):
        return E([q] + [0] * 6, [im] + [0] * 6)

    def __add__(s, o):
        return E([x + y for x, y in zip(s.a, o.a)], [x + y for x, y in zip(s.b, o.b)])

    def __neg__(s):
        return E([-x for x in s.a], [-x for x in s.b])

    def __sub__(s, o):
        return s + (-o)

    @staticmethod
    def _m(p, q):
        r = [Fr(0)] * 7
        for i, x in enumerate(p):
            if x:
                for j, y in enumerate(q):
                    if y:
                        r[(i + j) % 7] += x * y
        return r

    def __mul__(s, o):
        ac, bd, ad, bc = E._m(s.a, o.a), E._m(s.b, o.b), E._m(s.a, o.b), E._m(s.b, o.a)
        return E([x - y for x, y in zip(ac, bd)], [x + y for x, y in zip(ad, bc)])

    def scale(s, q):
        q = Fr(q)
        return E([x * q for x in s.a], [x * q for x in s.b])

    def sigma(s, t):
        def sg(p):
            r = [Fr(0)] * 7
            for j, x in enumerate(p):
                r[(t * j) % 7] += x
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
        for t in range(2, 7):
            y = s.sigma(t)
            conj = conj * y * y.ibar()
        n = s * conj
        assert n.is_rational() and n.a[0] != 0
        return conj.scale(1 / n.a[0])

    def coords(s):
        return list(s.a[:6]) + list(s.b[:6])


ONE, ZERO = E.rat(1), E.rat(0)
PI = E.rat(1, 1)
PIBAR = E.rat(1, -1)


# ---------------- K' = K(omega), omega^2 = -231 ----------------
W2 = Fr(-231)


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
        n = s.x * s.x - (s.y * s.y).scale(W2)          # x^2 + 231 y^2, in K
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


ETA = -E.zeta(4)                       # zeta_14


def eta_pow(m):
    m %= 14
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

    def __add__(s, o):
        return Gq(s.x + o.x, s.y + o.y)

    def __sub__(s, o):
        return Gq(s.x - o.x, s.y - o.y)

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
LETTERS = [(3, 2), (5, 1)]                    # (b, k): D = 2^k
MOMENTA = range(1, 7)
M14 = [m for m in range(1, 14) if m != 7]


def aprime(a):
    return a if a % 2 else a + 7


# ---------------- the 2-adic places: W(F_8)[i] modulo 2^NP ----------------
NP = 160
MOD = 1 << NP


def w8_mul(a, b):
    c = [0] * 5
    for i in range(3):
        if a[i]:
            for j in range(3):
                c[i + j] += a[i] * b[j]
    c[2] -= c[4]
    c[1] -= c[4]
    c[1] -= c[3]
    c[0] -= c[3]
    return (c[0] % MOD, c[1] % MOD, c[2] % MOD)


def w8_add(a, b):
    return tuple((x + y) % MOD for x, y in zip(a, b))


def w8_sc(a, n):
    return tuple((x * n) % MOD for x in a)


def w8_pow(a, n):
    r = (1, 0, 0)
    while n:
        if n & 1:
            r = w8_mul(r, a)
        a = w8_mul(a, a)
        n >>= 1
    return r


def v2int(n):
    n %= MOD
    if n == 0:
        return NP
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    return v


def v2w8(a):
    return min(v2int(x) for x in a)


T = (0, 1, 0)
for _ in range(NP + 8):
    T = w8_mul(w8_mul(w8_mul(T, T), w8_mul(T, T)), w8_mul(w8_mul(T, T), w8_mul(T, T)))
TP = [w8_pow(T, j) for j in range(7)]


def sqrt2adic(a):
    """the 2-adic square root of a = 1 mod 8, modulo 2^NP (both signs determined up to 2^(NP-1))"""
    assert a % 8 == 1
    rr, k = 1, 3
    big = 1 << (NP + 2)
    while k < NP + 2:
        if (rr * rr - a) % (1 << (k + 1)):
            rr += 1 << (k - 1)
        k += 1
    return rr % big


def embE(z, sz):
    """z in K, embedded at P+ (sz = +1, zeta -> T) or P- (sz = -1, zeta -> T^-1): returns (A, B, k) with
    2^k z = A + B i, A, B in W(F_8) modulo 2^NP"""
    co = list(z.a) + list(z.b)
    k = max([0] + [(q.denominator & -q.denominator).bit_length() - 1 for q in co])
    def ev(p):
        acc = (0, 0, 0)
        for j, q in enumerate(p):
            if q:
                qq = q * (1 << k)
                assert qq.denominator % 2 == 1
                n = (qq.numerator * pow(qq.denominator, -1, MOD)) % MOD
                acc = w8_add(acc, w8_sc(TP[(sz * j) % 7], n))
        return acc
    return ev(z.a), ev(z.b), k


def vplace(z, place):
    """the valuation, normalized by v(pi) = 1, of z in K' (or K) at the place (sz, so): zeta -> T^sz,
    omega -> so * rho.  Returns (v, exact)."""
    sz, so = place
    if isinstance(z, E):
        z = K(z)
    Ax, Bx, kx = embE(z.x, sz)
    Ay, By, ky = embE(z.y, sz)
    k = max(kx, ky)
    Ax, Bx = w8_sc(Ax, 1 << (k - kx)), w8_sc(Bx, 1 << (k - kx))
    Ay, By = w8_sc(Ay, 1 << (k - ky)), w8_sc(By, 1 << (k - ky))
    A = w8_add(Ax, w8_sc(Ay, (so * RHO) % MOD))
    B = w8_add(Bx, w8_sc(By, (so * RHO) % MOD))
    AmB = w8_add(A, w8_sc(B, MOD - 1))
    va, vb = v2w8(AmB), v2w8(B)
    if va >= NP - 4 and vb >= NP - 4:
        return (2 * (NP - 4) - 2 * k, False)
    return (min(2 * va, 2 * vb + 1) - 2 * k, True)


def vmin(entries, place):
    vals = [vplace(z, place) for z in entries]
    return min(v for v, _ in vals)


say("== 1. The places of K = Q(zeta_7, i) over 2, and how they decompose in K' = K(sqrt 33) ==")
check(w8_pow(T, 7) == (1, 0, 0) and tuple(x % 2 for x in T) == (0, 1, 0),
      "the Teichmuller lift T of the root x of x^3 + x + 1 over F_2 has T^7 = 1 modulo 2^160")
th_p = w8_add(w8_add(TP[1], TP[2]), TP[4])
th_m = w8_add(w8_add(TP[6], TP[5]), TP[3])
check(th_p[1] == 0 and th_p[2] == 0 and th_m[1] == 0 and th_m[2] == 0,
      "theta = zeta + zeta^2 + zeta^4 maps into Z_2 at both places (it lies in Q(sqrt -7), where 2 splits)")
tp, tm = th_p[0], th_m[0]
check(v2int(tp) == 1 and v2int(tm) == 0 and (tp + tm + 1) % MOD == 0 and (tp * tp + tp + 2) % MOD == 0,
      "theta has 2-adic valuation 1 at P+ (zeta -> T) and 0 at P- (zeta -> T^-1); theta + theta-bar = -1 and "
      "theta^2 + theta + 2 = 0")
TH = E.zeta(1) + E.zeta(2) + E.zeta(4)
SQ7 = ONE + TH.scale(2)
check(SQ7 * SQ7 == E.rat(-7) and SQ7.sigma(3) == -SQ7 and SQ7.sigma(5) == -SQ7 and SQ7.sigma(2) == SQ7,
      "sqrt(-7) = 1 + 2 theta in Z[zeta_7]; the letters 3 and 5 (non-residues mod 7) send it to -sqrt(-7), the "
      "residues fix it")
sp_ = (1 + 2 * tp) % MOD
sm_ = (1 + 2 * tm) % MOD
check((sp_ * sp_ + 7) % MOD == 0 and sp_ % 8 == 5 and (sp_ + sm_) % MOD == 0,
      "sqrt(-7) maps to s+ = 5 mod 8 at P+ and to -s+ = 3 mod 8 at P-: P+ and P- lie over the two different "
      "primes of Q(sqrt -7) over 2")
r0 = sqrt2adic((-231) % (1 << (NP + 2)))
RHO = r0 % MOD if r0 % 128 == 5 else (-r0) % MOD
check((RHO * RHO + 231) % MOD == 0 and RHO % 128 == 5,
      "-231 = 1 mod 8 has a 2-adic square root rho with rho = 5 mod 2^7")
vnu, vnub = v2int((RHO - 5) % MOD) - 4, v2int((-RHO - 5) % MOD) - 4
say("   v_2(-5 + rho) - 4 =", vnu, "  v_2(-5 - rho) - 4 =", vnub)
check(vnu == 3 and vnub == -3,
      "the eigenvalues of the return, nu = (-5 + rho)/16 and nu-bar = (-5 - rho)/16, have 2-adic valuations +3 and "
      "-3 at both places of K over 2 (they lie in Q_2); the slope -3 eigenvalue is (-5 - rho)/16 at both")
rp = (RHO * pow(sp_, -1, MOD)) % MOD
rm = (RHO * pow(sm_, -1, MOD)) % MOD
check((rp * rp - 33) % MOD == 0 and rp % 8 == 1 and (rp + rm) % MOD == 0 and rm % 8 == 7,
      "sqrt 33 = sqrt(-231)/sqrt(-7) maps to rho/s+ = 1 mod 8 at (P+, omega -> rho) and to -rho/s+ = 7 mod 8 at "
      "(P-, omega -> rho): the two places of K over 2 ask for the same root rho of -231 and for opposite roots of 33")
check(33 % 8 == 1 and (RHO * RHO + 231) % MOD == 0 and E.rat(2) == E.rat(0, -1) * PI * PI
      and all((x ** 3 + x + 1) % 2 == 1 for x in (0, 1)),
      "33 = 1 mod 8, so sqrt 33 lies in Q_2 and each place of K over 2 splits into two places of K': four places "
      "(P+-, p) and (P+-, p-bar), p and p-bar the primes of Q(sqrt -231) over 2 (omega -> rho, omega -> -rho), each "
      "with completion K_P, e = 2 (from i) and f = 3 (x^3 + x + 1 is irreducible over F_2); 4 x 6 = 24 = [K':Q]")
PLACES = {"(P+, p)": (1, 1), "(P-, p)": (-1, 1), "(P+, pbar)": (1, -1), "(P-, pbar)": (-1, -1)}
PP = [PLACES["(P+, p)"], PLACES["(P-, p)"]]
PB = [PLACES["(P+, pbar)"], PLACES["(P-, pbar)"]]
nuA = Kp(E.rat(Fr(-5, 16)), E.rat(Fr(1, 16)))
vals_nu = {name: vplace(nuA, pl)[0] for name, pl in PLACES.items()}
say("   valuation of nu_A = (-5 + omega)/16 at the four places (v(pi) = 1):", vals_nu)
check(vals_nu == {"(P+, p)": 6, "(P-, p)": 6, "(P+, pbar)": -6, "(P-, pbar)": -6},
      "nu_A = (-5 + omega)/16 is the slope +3 eigenvalue (v = +6 in pi) at the two places over p and the slope -3 "
      "one at the two over p-bar")

say("\n== 2. The eigenline of the return, its stability, and the involution S, in all 192 cases ==")
DATA = {}
ok_tr = ok_conj = ok_eig = ok_id = ok_S2 = ok_Scomm = ok_Santi = ok_detC = ok_M0 = ok_e = True
for (b, k) in LETTERS:
    for ti, TU in enumerate(TURNS):
        for m in M14:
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
                ok_tr = ok_tr and mtr(VA) == E.rat(Fr(-5, 8)) and mdet(VA) == ONE
                ok_detC = ok_detC and mdet(C) == ONE and all(
                    q.denominator == 1 for rr in C for z in rr for q in z.coords())
                Ci = [[C[1][1], -C[0][1]], [-C[1][0], C[0][0]]]
                M0 = msc(Y0, PI)
                Y0inv = mm(Ci, [[d1i, ZERO], [ZERO, d1]])
                P2 = msc(Y0inv, PI)                                   # pi^2 (pi Y0)^-1 = pi Y0^-1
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
            lhs = Ck[0][0] * sb + Ck[0][1]
            rhs = K(e * PI * PI) * s0 * kap
            ok_id = ok_id and lhs == rhs
            oinv = OMEGA.inv()
            S = [[(VAk[r_][c_].scale(16) + (K(E.rat(5)) if r_ == c_ else KZERO)) * oinv for c_ in range(2)]
                 for r_ in range(2)]
            Sst = [[(Vk[r_][c_].scale(16) + (K(E.rat(5)) if r_ == c_ else KZERO)) * oinv for c_ in range(2)]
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
check(ok_conj and ok_tr, "V_A = A^-1 V A, Y0 = A^-1 F E_z(m) A, and tr V_A = -5/8, det V_A = 1, in all 192 cases")
check(ok_detC and ok_M0, "det C = 1, C has entries in Z[zeta_7, i], and pi^2 (pi Y0)^-1 = pi Y0^-1 has entries in "
                         "Z[zeta_7, i], in all 96 configurations: the only denominators of the special fibre's "
                         "inverse are at 2")
check(ok_eig, "(s0, 1) is an eigenvector of V_A with eigenvalue nu_A = (-5 + omega)/16, s0 in K', for both letters, "
              "sixteen third turns and twelve momenta modulo 14 (384 cases)")
check(ok_id, "C11 sigma_b(s0) + C12 = e pi^2 s0 kappa0 exactly, kappa0 = C21 sigma_b(s0) + C22, with the letter "
             "fixing omega, in all 384 cases: the eigenline (s0, 1) is stable under Y0 sigma_b, with factor "
             "eps2 pi kappa0")
check(ok_S2, "S = (16 V + 5)/omega satisfies S^2 = 1 in both bases, in all 192 cases (Cayley-Hamilton: "
             "(16V + 5)^2 = -231)")
check(ok_Scomm, "Y0 sigma_b(S) = S Y0 and F E_z(m) sigma_b(S) = S F E_z(m) when the letter fixes omega, in all 192 "
                "cases: the two eigenlines of the return are stable under the walk's Frobenius")
check(ok_Santi, "Y0 sigma_b(S) = -S Y0 when the letter is extended by negating omega (that is, fixing sqrt 33), in "
                "all 192 cases: that extension exchanges the eigenlines, so the letter must fix sqrt(-231) and "
                "send sqrt 33 to -sqrt 33")
check(ok_e, "e_p = (1 + S)/2 fixes (s0, 1): the eigenline of nu_A is the image of e_p")

say("\n== 3. The canonical lift, explicitly: one entry of C changed, or the basis-free form ==")
ok_split = ok_Bcan = ok_detCp = ok_XS = True
LVALS = [E.rat(0), E.rat(1), E.rat(2), E.rat(3), PI * PI]
for (b, k) in LETTERS:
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
            XS1 = mm(madd(kid(), msc(Sst, KZERO)), X0k)
            ok_XS = ok_XS and meq(XS1, X0k)
check(ok_split, "with C'(L) = C + e s0 kappa0 (L - pi^2) E12, diag(eps1, eps2 L) C'(L) (sigma_b(s0), 1) = eps2 kappa0 "
                "L (s0, 1) at L = 0, 1, 2, 3, pi^2 (a polynomial identity of degree 2 in L = lambda^2), in all 192 "
                "cases: the constant line (s0, 1) is stable under lambda^-1 diag(eps1, eps2 lambda^2) C' sigma~ "
                "with factor eps2 kappa0 lambda, for every leg lambda")
check(ok_Bcan, "C'(L) A^-1 E_z(-m) = [[1 - delta l eta^m, r + delta eta^-m], [0, 1]], delta = e s0 kappa0 "
               "(L - pi^2): the canonical lift is A diag(eps1/lambda, eps2 lambda) B_can E_z(m), Proposition 9.18 "
               "with its factor B replaced by B_can, which equals B on the special fibre")
check(ok_detCp, "det C'(L) = 1 - e s0 kappa0 C21 (L - pi^2), equal to 1 on the special fibre")
check(ok_XS, "the basis-free lift X_S(t) = 1/2 [(t + 1/t) + (t - 1/t) S] F E_z(m), t = lambda/pi, has determinant 1 "
             "at t = 2, 3, 1/2, -5/7 and equals F E_z(m) at t = 1, in all 192 cases")

say("\n== 4. Valuations at the four places over 2 ==")
mins = {nm: dict(s0=99, kap=99, skc=99, ep=99, epX=99, cepX=99) for nm in PLACES}
maxs = {nm: dict(s0=-99, epX=-99) for nm in PLACES}
for (b, k) in LETTERS:
    for ti, TU in enumerate(TURNS):
        for m in MOMENTA:
            Dd = DATA[(b, ti, m)]
            s0, kap, e, Ck, Sst, X0k = Dd["s0"], Dd["kap"], Dd["e"], Dd["Ck"], Dd["Sst"], Dd["X0k"]
            ep = [[(Sst[r_][c_] + (KONE if r_ == c_ else KZERO)).scale(Fr(1, 2)) for c_ in range(2)]
                  for r_ in range(2)]
            cep = [[(KONE if r_ == c_ else KZERO) - ep[r_][c_] for c_ in range(2)] for r_ in range(2)]
            epX, cepX = mm(ep, X0k), mm(cep, X0k)
            for nm, pl in PLACES.items():
                vs0 = vplace(s0, pl)[0]
                mins[nm]["s0"] = min(mins[nm]["s0"], vs0)
                maxs[nm]["s0"] = max(maxs[nm]["s0"], vs0)
                mins[nm]["kap"] = min(mins[nm]["kap"], vplace(kap, pl)[0])
                mins[nm]["skc"] = min(mins[nm]["skc"], vplace(K(e) * s0 * kap * Ck[1][0], pl)[0])
                mins[nm]["ep"] = min(mins[nm]["ep"], vmin([z for rr in ep for z in rr], pl))
                v_epX = vmin([z for rr in epX for z in rr], pl)
                mins[nm]["epX"] = min(mins[nm]["epX"], v_epX)
                maxs[nm]["epX"] = max(maxs[nm]["epX"], v_epX)
                mins[nm]["cepX"] = min(mins[nm]["cepX"], vmin([z for rr in cepX for z in rr], pl))
for nm in PLACES:
    say("   %-11s min v(s0) %3d, max v(s0) %3d, min v(kappa0) %3d, min v(e s0 kappa0 C21) %3d, min v(e_p) %3d, "
        "min v(e_p X0) %3d, max v(e_p X0) %3d, min v((1 - e_p) X0) %3d" % (
            nm, mins[nm]["s0"], maxs[nm]["s0"], mins[nm]["kap"], mins[nm]["skc"], mins[nm]["ep"],
            mins[nm]["epX"], maxs[nm]["epX"], mins[nm]["cepX"]))
check(all(mins[nm]["s0"] == 0 and maxs[nm]["s0"] == 0 and mins[nm]["kap"] >= 0 and mins[nm]["skc"] >= 0
          for nm in ("(P+, p)", "(P-, p)")),
      "at the two places over p, s0 is a unit in all 192 cases and kappa0 and e s0 kappa0 C21 are integral: C' "
      "is integral there and det C' is a unit of the power-series ring (constant term 1)")
check(all(maxs[nm]["s0"] <= -2 for nm in ("(P+, pbar)", "(P-, pbar)")),
      "at the two places over p-bar, s0 has valuation at most -2 in all 192 cases: there the eigenline of nu_A is "
      "the slope -3 line, and the explicit lift C' is not integral")
check(all(mins[nm]["ep"] >= 0 for nm in PLACES),
      "e_p = (1 + S)/2 is integral at all four places (16 V = 0 mod pi^2 and rho + 5 = 2 mod 4)")
check(all(mins[nm]["epX"] >= 1 and mins[nm]["cepX"] >= -1 for nm in ("(P+, p)", "(P-, p)")),
      "at the places over p, e_p F E_z(m) has valuation at least 1 and (1 - e_p) F E_z(m) at least -1: lambda X_S "
      "= [(lambda^2/pi) e_p + pi (1 - e_p)] F E_z(m) is integral, and so is lambda X_S^-1, since det X_S = 1")
check(all(maxs[nm]["epX"] <= -1 for nm in ("(P+, pbar)", "(P-, pbar)")),
      "at the places over p-bar, e_p F E_z(m) has valuation at most -1 in every case, so the u^2 coefficient "
      "(1/pi) e_p F E_z(m) of lambda X_S has a pole: X_S is canonical exactly at the two places over p")
nd3 = nd11 = True
for (b, k) in LETTERS:
    for ti, TU in enumerate(TURNS):
        for m in MOMENTA:
            V = DATA[(b, ti, m)]["V"]
            W = [[V[r_][c_].scale(16) + (E.rat(5) if r_ == c_ else ZERO) for c_ in range(2)] for r_ in range(2)]
            co = [q for rr in W for z in rr for q in z.coords()]
            nd3 = nd3 and not all((q.numerator * pow(q.denominator, -1, 3)) % 3 == 0 for q in co)
            nd11 = nd11 and not all((q.numerator * pow(q.denominator, -1, 11)) % 11 == 0 for q in co)
check(nd3 and nd11, "16 V + 5 is divisible neither by 3 nor by 11 in Z[zeta_7, i][1/2], in all 192 cases: since 3 "
                    "and 11 ramify in K' = K(sqrt 33), S = (16V + 5)/omega has a pole at a prime over 3 and at one "
                    "over 11: the basis-free form is a lift over K' only after 3 and 11 are inverted")

say("\n== 5. Lemma H in class form for the explicit canonical lift, and the legs of the base-change clause ==")
ok_s = ok_k = ok_S = ok_C = True
for (b, k) in LETTERS:
    for ti, TU in enumerate(TURNS):
        for m in MOMENTA:
            Dd = DATA[(b, ti, m)]
            for a in range(1, 7):
                m2 = (aprime(a) * m) % 14
                D2 = DATA[(b, ti, m2)]
                ok_s = ok_s and Dd["s0"].sigma(a) == D2["s0"]
                ok_k = ok_k and Dd["kap"].sigma(a) == D2["kap"]
                ok_S = ok_S and meq(msig(Dd["Sst"], a), D2["Sst"])
                for L in (E.rat(0), E.rat(1)):
                    def Cp(DD):
                        dL = K(DD["e"]) * DD["s0"] * DD["kap"] * K(L - PI * PI)
                        return [[DD["Ck"][0][0], DD["Ck"][0][1] + dL], [DD["Ck"][1][0], DD["Ck"][1][1]]]
                    ok_C = ok_C and meq(msig(Cp(Dd), a), Cp(D2))
check(ok_s and ok_k, "sigma_a(s0(m)) = s0(a'm) and sigma_a(kappa0(m)) = kappa0(a'm) for the six letters a (a = 6 is "
                     "the mirror), both letters b, sixteen third turns and six momenta, a'm taken modulo 14")
check(ok_S, "sigma_a(S(m)) = S(a'm) in the same cases: the basis-free lift is carried to the lift of the image walk")
check(ok_C, "sigma_a(C'(m, L)) = C'(a'm, L) at L = 0 and 1 (linear in L): sigma_a(X_can(m, lambda)) = "
            "X_can(a'm, lambda) for every leg lambda fixed by sigma_a")
check(all(PI.sigma(a) == PI and PIBAR.sigma(a) == PIBAR for a in range(1, 7)),
      "the legs u - pi and u - pi-bar of the base-change clause are fixed by the six letters and the mirror: under "
      "it the canonical lifts satisfy Lemma H in class form and, by Proposition 9.29, give one point "
      "of Div^1 at both places")

say("\n== 6. The formal isomorphism to the basis-free lift, for lambda = pi - u, to order u^12 ==")
JMAX = 12


def pmat_mul(P, Q):
    out = [None] * (len(P) + len(Q) - 1)
    for i_, Pi in enumerate(P):
        for j_, Qj in enumerate(Q):
            pr = mm(Pi, Qj)
            out[i_ + j_] = pr if out[i_ + j_] is None else madd(out[i_ + j_], pr)
    return out


def formal_Q(M1, M2, D, b, M0inv, J, Q0=None):
    """the unique Q = Q0 + sum Q_j u^j with Q M1 = M2 sigma~(Q), sigma~ = sigma_b and u -> u^D (Q0 = 1 by
    default; with M1 = M2 and Q0 an endomorphism of the special fibre, the formal lift of that endomorphism)"""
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


CONFIGS = [(3, 0, 1), (3, 5, 2), (3, 10, 4), (3, 15, 6), (5, 0, 1), (5, 6, 3), (5, 9, 5), (5, 15, 6)]
ok_can, ok_pr = True, True
SEC7 = []
for (b, ti, m) in CONFIGS:
    D = 4 if b == 3 else 2
    Dd = DATA[(b, ti, m)]
    Ck, Y0k, s0, kap, e, eps1, eps2, S = Dd["Ck"], Dd["Y0k"], Dd["s0"], Dd["kap"], Dd["e"], Dd["eps1"], Dd["eps2"], \
        Dd["S"]
    P1, P2_ = K(PI), K(PI * PI)
    lam2 = [P2_, K(PI.scale(-2)), KONE]                      # lambda^2 = pi^2 - 2 pi u + u^2
    sk = K(e) * s0 * kap
    E12 = lambda z: [[KZERO, z], [KZERO, KZERO]]
    Cp = [Ck, E12(sk * K(PI.scale(-2))), E12(sk)]           # C' = C + e s0 kappa0 (-2 pi u + u^2) E12
    Cs = [Ck]
    dg = [[[K(eps1), KZERO], [KZERO, K(eps2) * lam2[0]]], [[KZERO, KZERO], [KZERO, K(eps2) * lam2[1]]],
          [[KZERO, KZERO], [KZERO, K(eps2) * lam2[2]]]]
    M1 = pmat_mul(dg, Cp)                                    # lambda Y for the explicit canonical lift
    M3 = pmat_mul(dg, Cs)                                    # lambda Y for Proposition 9.18's lift
    eA = [[(S[r_][c_] + (KONE if r_ == c_ else KZERO)).scale(Fr(1, 2)) for c_ in range(2)] for r_ in range(2)]
    eAY = mm(eA, Y0k)
    M2 = [msc(Y0k, P1), msc(eAY, K(E.rat(-2))), msc(eAY, K(PI.inv()))]   # lambda X_S in the basis A
    ok0 = meq(M1[0], M2[0]) and meq(M3[0], M2[0])
    Ci = [[Ck[1][1], -Ck[0][1]], [-Ck[1][0], Ck[0][0]]]
    M0inv = msc(mm(Ci, toK([[TURNS[ti]["d1inv"], ZERO], [ZERO, TURNS[ti]["d1"]]])), K(PI.inv()))
    ok0 = ok0 and meq(mm(M2[0], M0inv), kid())
    Q12 = formal_Q(M1, M2, D, b, M0inv, JMAX)
    Q32 = formal_Q(M3, M2, D, b, M0inv, JMAX)
    v12 = [min(vmin([z for rr in Q12[j] for z in rr], pl) for pl in PP) for j in range(1, JMAX + 1)]
    v32 = [min(vmin([z for rr in Q32[j] for z in rr], pl) for pl in PP) for j in range(1, JMAX + 1)]
    say("   letter %d, turn %2d, m = %d: min valuation over p of Q_j, j = 1..%d: canonical -> basis-free %s; "
        "Proposition 9.18 -> basis-free %s" % (b, ti, m, JMAX, v12, v32))
    SEC7.append((b, ti, m, D, M1, M2, M3, M0inv))
    ok_can = ok_can and ok0 and all(v >= 0 for v in v12)
    ok_pr = ok_pr and ok0 and any(v < 0 for v in v32)
check(ok_can, "in the eight configurations the formal isomorphism Q (Q(0) = 1) from the explicit lift C' to the "
              "basis-free lift X_S has integral coefficients at both places over p up to u^12, as uniqueness of "
              "the canonical lift requires (they are two forms of one lift)")
check(ok_pr, "in the same configurations the formal isomorphism from Proposition 9.18's lift to X_S has a "
             "coefficient of negative valuation at a place over p: Proposition 9.18's lift is not canonical "
             "(Proposition 9.18'), seen from the other side")

say("\n== 7. Serre-Tate on the field's terms: the endomorphism 8V and the negative line, to order u^12 ==")
ok_ord = ok_int8 = True
for (b, k) in LETTERS:
    for ti, TU in enumerate(TURNS):
        for m in MOMENTA:
            VA = DATA[(b, ti, m)]["VA"]
            ok_ord = ok_ord and mtr(VA).scale(8) == E.rat(-5) and mdet(VA).scale(64) == E.rat(64)
            for nm, pl in PLACES.items():
                ok_int8 = ok_int8 and vmin([K(z.scale(8)) for rr in VA for z in rr], pl) >= 0
sqf = all(231 % (q * q) for q in range(2, 16))
check(ok_ord and sqf and (-231) % 4 == 1 and ok_int8,
      "8V has trace -5 and determinant 64 in all 192 cases; its discriminant 25 - 256 = -231 is squarefree and 1 mod "
      "4, so Z[8V] is the maximal order of Q(sqrt -231); 8V is integral at the four places over 2")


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
    vC = [min(vmin([z for rr in EC[j] for z in rr], pl) for pl in PP) for j in range(1, JMAX + 1)]
    vP = [min(vmin([z for rr in EP[j] for z in rr], pl) for pl in PP) for j in range(1, JMAX + 1)]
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
    vt0 = min(vplace(t[0], pl)[0] for pl in PP)
    vt = ["zero" if t[j].is_zero() else min(vplace(t[j], pl)[0] for pl in PP) for j in range(1, JMAX + 1)]
    say("   letter %d, turn %2d, m = %d: formal lift of 8V, min valuation over p of the u^j coefficients: explicit "
        "lift %s; Proposition 9.18 %s; negative line of Proposition 9.18's lift: v(t0) = %d, v(t_j) %s (zero: the coefficient vanishes)" % (
            b, ti, m, vC, vP, vt0, vt))
    ok_neg = ok_neg and fixed and vt0 >= 2 and all(v == "zero" or v >= 0 for v in vt)
check(ok_endS, "for the basis-free lift the formal lift of 8V is the constant 8V: the maximal order of Q(sqrt -231) "
               "acts on the canonical lift")
check(ok_endC, "for the explicit lift C' the formal lift of 8V is integral at the places over p up to u^12")
check(ok_endP, "for Proposition 9.18's lift the formal lift of 8V has a coefficient of negative valuation at a "
               "place over p: the endomorphism does not lift, as the characterization of the canonical lift by "
               "endomorphisms requires")
check(ok_neg, "for Proposition 9.18's lift, which is not canonical, the line (1, t) with t(0) = 1/s0-bar (valuation "
              "at least 2) is stable to order u^12 and t is integral at the places over p: the slope -3 line "
              "lifts for every lift, the analogue of the unique lifting of the multiplicative part")

say("\nFAILURES: %d" % len(FAILS))
say("runtime %.1f s" % (time.time() - T0))
