"""The group of lifts at level 9 with the letter 2, the two legs, and levels 14 and 18 (24 December 2026). The
program computes the group of lifts at level 9 with the letter 2, its rank and torsion exactly, from the cokernel of
x -> f_N sigma~(x) - f_P x, compares it with the crystalline extensions of the two rank-one pieces, asks which
uniformizer carries the leg, u = pi or u = pi-bar, and treats levels 14 and 18 (Remarks 9.26, 9.31 and 9.33,
Proposition 9.32).

Builds on: version 7, Lemma 6.6, Propositions 9.3, 9.4, 9.15, 9.17 and 9.18; Proposition 9.18'' and
section_9_proposition_9_18_double_prime_the_canonical_lift_at_levels_9_and_63.py (the canonical lift at level 9 in its
closed form with sqrt(-255), Serre-Tate on the field's terms); Remark 9.30 (the group of lifts as
Ext^1(P, N) = lambda^-1 u A / {f_N sigma~(x) - f_P x : x in u A}).  Re-implemented here; nothing is imported.

Model.  Level 9, letter 2: K9 = Q(zeta_9, i), the walk F E_z(m) (sixteen third turns, twelve unit momenta modulo 18),
its return V = (F E_z(m) sigma_2)^6, S = (16 V - 1)/sqrt(-255), e_p = (1 + S)/2.  At the place p over 2 (zeta_9 -> x,
sqrt(-255) -> rho = -1 mod 2^7), O_P = W(F_64)[i], O_F = Z_2[i], pi = 1 + i, sigma~ = (phi, u -> u^2), A = O_P[[u]].
The canonical lift X = [t e_p + t^-1 (1 - e_p)] F E_z(m), t = lambda/pi, lambda = pi - u, acts on a basis vector p of
e_p O_P^2 by f_P = lambda g_P and on n in (1 - e_p) O_P^2 by f_N = lambda^-1 g_N, with g_P, g_N constant units.  The
group of lifts is G = u A / T(u A), T(x) = g_N sigma~(x) - lambda^2 g_P x (the class c multiplied by lambda), an
O_F-module.  For the leg u = pi-bar the canonical lift has g_P' = i g_P and g_N' = -i g_N.

Pinned, all exact (2-adic quantities modulo 2^256, the group computations modulo 2^208):
- Section 1: tr V = 1/8 and det V = 1 (192 cases); S^2 = 1 and F E_z(m) sigma_2(S) = S F E_z(m); complex conjugation
  iota (zeta_9 -> zeta_9^-1, i -> -i) gives iota(F E_z(m)) = Q F E_z(m) Q^-1 with Q = i sigma_y, iota(V) = Q V Q^-1,
  and, extended by fixing sqrt(-255), iota(S) = Q S Q^-1; iota(pi) = pi-bar; at the place over 2 iota is phi^3 on
  W(F_64) and i -> -i, so it commutes with sigma~;
- Section 2: e_p, 1 - e_p and pi F E_z(m) integral at p; a unit column of each gives a basis (p, n); pi F E_z(m) phi(p)
  = (pi alpha) p, pi F E_z(m) phi(n) = (pi beta) n, v(pi alpha) = 2, v(pi beta) = 0; g_P = alpha/pi, g_N = pi beta;
  N(g_P) = (1 + rho) i/128 and N(g_N) = -i (1 - rho)/2 = N(g_P)^-1 (norm from O_P to O_F), (1 + rho)/128 = 1 mod 64;
- Section 3: modulo pi, T is z -> gN z^2 + gP u^2 z on u F_64[[u]]; its kernel is {0, gamma u^2}, gamma = gP/gN mod pi
  (checked on all 4,096 series a1 u + a2 u^2 to order u^5; the recursion of the proof of Proposition 9.32 forces the rest);
- Section 4: the torsion exponent a, by lifting gamma u^2: a = 2 in all 192 cases with the leg u = pi, and a = 2 in
  all 192 with the leg u = pi-bar and its own canonical lift; controls: a = 2 for one leg with the other leg's
  constants and for g_P times 1 + pi^2, 1 + pi^3, 1 + pi^4; a = 1 for g_P times c = 1 + pi zeta_9^3, whose norm is
  1 + pi modulo pi^2; for 24 pairs of random unit constants, a = 2 exactly when N(g_P/g_N) = 1 modulo pi^2 and a = 1
  otherwise; in all 192 cases and both legs the stage-2 obstruction is (0, gP^2/gN modulo pi, *), the class the hand
  proof gives; v_pi(N(g_N)/N(g_P) - 1) = 2 exactly in all 192 cases; every unit of Z_2[i] squares into 1 + pi^2 Z_2[i]
  and (1 + pi)^2 - 1 = 2 + 4i has valuation 2;
- Section 5: the elementary divisors of T on u A / u^(M+1) A over O_F, M = 2, ..., 16, two walks, both legs: length
  12 M; from M = 4 on the nonzero divisors are exactly 2 (once), M - 2 (six times), M (once) and M + 2 (five times),
  the same for both legs; control with lambda in place of lambda^2 (E-height 1), M = 4, 8, 12, 16: exactly 1 (once),
  M - 1 (once), M (five times), rank 6 and torsion O_F/pi;
- Section 6, level 18 (eta = zeta_36 = i zeta_9^7, letters 11 and 5, 384 cases): tr Phi^6 = 1/8, det 1; each step of
  determinant 1 and least valuation -1 at the place over 2, so ordinary; S^2 = 1, F E_z(m) sigma_b(S) = S F E_z(m);
  e_p integral, e_p F E_z(m) of valuation exactly 1, (1 - e_p) F E_z(m) at least -1; C = B E_z(m) A of determinant 1
  over Z[zeta_36] and pi Y0^-1 integral; with the letter 11 (sigma~ = (phi, u -> u^2)) the torsion exponent is 2 in
  four cases;
- Section 7, level 14 (eta = zeta_28 = -i zeta_7^2, letters 3 and 5, 384 cases): tr Phi^6 = -5/8, det 1; ordinary at
  both places over 2; S = (16 Phi^6 + 5)/sqrt(-231), S^2 = 1, stable; at (P+, p) and (P-, p), e_p integral, e_p F E_z(m)
  of valuation exactly 1, (1 - e_p) F E_z(m) at least -1; Proposition 9.18's factors as at 18; complex conjugation at
  levels 7 and 14 carries each walk to Q (walk) Q^-1 and exchanges the two places over 2.

History: eight runs of drafts preceded the placing and hashing of this program.  No check failed in any run.  After the fourth run the label
of the controls in Section 4, which said that the exponent depends on the constants and the leg together, was replaced
by what the run showed (2 in every one of those controls), and the control with norm 1 + pi modulo pi^2 was added;
after the sixth, the random test and the conjugation check at levels 7 and 14; after the seventh, the checks of the hand
proof (the stage-2 obstruction, N(h), the squares of units) and the exact divisor patterns of Section 5, which passed
in the eighth.

READING, open (may or may not be physics in terms of our current understanding): the lifts of the walk at level 9
form twice as many directions as the crystalline extensions of its two pieces are expected to, and the same torsion;
the doubling is the second-order zero of lambda^2 at the leg, the coweight that is not minuscule.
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


# ======================================================================================================================
# Exact fields.  Q(zeta_9)(i) in the power basis 1, x, ..., x^5 with x^6 = -x^3 - 1; Q(zeta_7)(i) in the cyclic form.
# ======================================================================================================================
def red9(c):
    c = list(c) + [Fr(0)] * max(0, 6 - len(c))
    for k in range(len(c) - 1, 5, -1):
        t = c[k]
        if t:
            c[k - 3] -= t
            c[k - 6] -= t
            c[k] = Fr(0)
    return tuple(c[:6])


class E9:
    __slots__ = ("a", "b")

    def __init__(self, a, b=None):
        self.a = red9([Fr(x) for x in a])
        self.b = red9([Fr(x) for x in (b if b is not None else [0] * 6)])

    @staticmethod
    def zeta(j):
        c = [0] * 9
        c[j % 9] = 1
        return E9(c)

    @staticmethod
    def rat(q, im=0):
        return E9([q] + [0] * 5, [im] + [0] * 5)

    def __add__(s, o):
        return E9([x + y for x, y in zip(s.a, o.a)], [x + y for x, y in zip(s.b, o.b)])

    def __neg__(s):
        return E9([-x for x in s.a], [-x for x in s.b])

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
        ac, bd, ad, bc = E9._m(s.a, o.a), E9._m(s.b, o.b), E9._m(s.a, o.b), E9._m(s.b, o.a)
        return E9([x - y for x, y in zip(ac, bd)], [x + y for x, y in zip(ad, bc)])

    def scale(s, q):
        q = Fr(q)
        return E9([x * q for x in s.a], [x * q for x in s.b])

    def sigma(s, t):
        def sg(p):
            r = [Fr(0)] * 9
            for j, x in enumerate(p):
                r[(t * j) % 9] += x
            return r
        return E9(sg(s.a), sg(s.b))

    def ibar(s):
        return E9(s.a, [-x for x in s.b])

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


def nz7(c):
    t = c[6]
    return tuple(x - t for x in c) if t else tuple(c)


class E7:
    __slots__ = ("a", "b")

    def __init__(self, a, b=None):
        self.a = nz7(tuple(Fr(x) for x in a))
        self.b = nz7(tuple(Fr(x) for x in (b or [0] * 7)))

    @staticmethod
    def zeta(j):
        c = [0] * 7
        c[j % 7] = 1
        return E7(c)

    @staticmethod
    def rat(q, im=0):
        return E7([q] + [0] * 6, [im] + [0] * 6)

    def __add__(s, o):
        return E7([x + y for x, y in zip(s.a, o.a)], [x + y for x, y in zip(s.b, o.b)])

    def __neg__(s):
        return E7([-x for x in s.a], [-x for x in s.b])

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
        ac, bd, ad, bc = E7._m(s.a, o.a), E7._m(s.b, o.b), E7._m(s.a, o.b), E7._m(s.b, o.a)
        return E7([x - y for x, y in zip(ac, bd)], [x + y for x, y in zip(ad, bc)])

    def scale(s, q):
        q = Fr(q)
        return E7([x * q for x in s.a], [x * q for x in s.b])

    def sigma(s, t):
        def sg(p):
            r = [Fr(0)] * 7
            for j, x in enumerate(p):
                r[(t * j) % 7] += x
            return r
        return E7(sg(s.a), sg(s.b))

    def ibar(s):
        return E7(s.a, [-x for x in s.b])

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


def make_Kp(Base, W2):
    """K' = K(omega), omega^2 = W2, elements x + y omega with x, y in K"""
    zero = Base.rat(0)

    class Kp:
        __slots__ = ("x", "y")

        def __init__(s, x, y=None):
            s.x = x
            s.y = y if y is not None else zero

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

        def ibar(s):
            """the automorphism i -> -i of K, extended to K' by fixing omega"""
            return Kp(s.x.ibar(), s.y.ibar())

        def is_zero(s):
            return s.x.is_zero() and s.y.is_zero()

        def __eq__(s, o):
            return (s - o).is_zero()
    return Kp


Kp9 = make_Kp(E9, Fr(-255))
Kp7 = make_Kp(E7, Fr(-231))


def mm(P, Q):
    return [[P[r][0] * Q[0][c] + P[r][1] * Q[1][c] for c in range(2)] for r in range(2)]


def madd(P, Q):
    return [[P[r][c] + Q[r][c] for c in range(2)] for r in range(2)]


def msc(P, z):
    return [[P[r][c] * z for c in range(2)] for r in range(2)]


def mmap(P, f):
    return [[f(P[r][c]) for c in range(2)] for r in range(2)]


def meq(P, Q):
    return all(P[r][c] == Q[r][c] for r in range(2) for c in range(2))


def mtr(P):
    return P[0][0] + P[1][1]


def mdet(P):
    return P[0][0] * P[1][1] - P[0][1] * P[1][0]


# ---------------- the sixteen third-turn matrices (entries (+-1 +- i)/2) and Proposition 9.18's factorization -----------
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


UNITS = [Gq(1), Gq(0, 1), Gq(-1), Gq(0, -1)]
TURNS = []
for sg4 in product((1, -1), repeat=4):
    a_, bq, cq, d_ = sg4
    h = Fr(1, 2)
    Fg = [[Gq(h * a_, h * d_), Gq(h * cq, h * bq)], [Gq(-h * cq, h * bq), Gq(h * a_, -h * d_)]]
    d1 = Fg[0][0]
    r_ = Fg[0][1] / d1
    l_ = Fg[1][0] / d1
    assert l_ in UNITS and r_ in UNITS and (d1 * Gq(1, 1)) in UNITS
    TURNS.append(dict(sg=sg4, F=Fg, l=l_, r=r_, d1=d1))


def turn_in(TU, Base):
    g = lambda z: Base.rat(z.x, z.y)
    F = [[g(TU["F"][i][j]) for j in range(2)] for i in range(2)]
    one, zero = Base.rat(1), Base.rat(0)
    A = [[one, zero], [g(TU["l"]), one]]
    B = [[one, g(TU["r"])], [zero, one]]
    D = [[g(TU["d1"]), zero], [zero, g(TU["d1"].inv())]]
    return F, A, B, D


# ======================================================================================================================
# 2-adic arithmetic.  W = W(F_64) = Z_2[x]/(x^6 + x^3 + 1) (x = zeta_9, Frobenius x -> x^2) modulo 2^NP;
# O_P = W[i] as pairs (A, B) = A + B i; O_F = Z_2[i] as pairs of integers; F_64 = F_2[x]/(x^6 + x^3 + 1) as bitmasks.
# ======================================================================================================================
NP = 256
MOD = 1 << NP


def w_red(c, mod=MOD):
    c = list(c) + [0] * max(0, 6 - len(c))
    for k in range(len(c) - 1, 5, -1):
        t = c[k]
        if t:
            c[k - 3] -= t
            c[k - 6] -= t
            c[k] = 0
    return tuple(x % mod for x in c[:6])


def w_mul(a, b, mod=MOD):
    c = [0] * 11
    for i in range(6):
        if a[i]:
            for j in range(6):
                if b[j]:
                    c[i + j] += a[i] * b[j]
    return w_red(c, mod)


def w_add(a, b, mod=MOD):
    return tuple((x + y) % mod for x, y in zip(a, b))


def w_sub(a, b, mod=MOD):
    return tuple((x - y) % mod for x, y in zip(a, b))


def w_sc(a, n, mod=MOD):
    return tuple((x * n) % mod for x in a)


def w_frob(a, mod=MOD):
    c = [0] * 11
    for j in range(6):
        c[2 * j] += a[j]
    return w_red(c, mod)


W0 = (0,) * 6
W1 = (1, 0, 0, 0, 0, 0)


def v2int(n, cap=NP):
    if n == 0:
        return cap
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
        if v >= cap:
            return cap
    return v


def v2w(a, cap=NP):
    return min(v2int(x % (1 << cap), cap) for x in a)


def w_norm(a, mod=MOD):
    r, cur = W1, a
    for _ in range(6):
        r = w_mul(r, cur, mod)
        cur = w_frob(cur, mod)
    return r


def w_inv(a, mod=MOD):
    """inverse of a unit of W: the product of its five conjugates divided by its norm, an odd 2-adic integer"""
    co, cur = W1, w_frob(a, mod)
    for _ in range(5):
        co = w_mul(co, cur, mod)
        cur = w_frob(cur, mod)
    n = w_mul(co, a, mod)
    assert all(x == 0 for x in n[1:]) and n[0] % 2 == 1
    return w_sc(co, pow(n[0], -1, mod), mod)


# O_P = W[i]
def op_mul(p, q, mod=MOD):
    (A, B), (C, D) = p, q
    return (w_sub(w_mul(A, C, mod), w_mul(B, D, mod), mod), w_add(w_mul(A, D, mod), w_mul(B, C, mod), mod))


def op_add(p, q, mod=MOD):
    return (w_add(p[0], q[0], mod), w_add(p[1], q[1], mod))


def op_sub(p, q, mod=MOD):
    return (w_sub(p[0], q[0], mod), w_sub(p[1], q[1], mod))


def op_sc(p, n, mod=MOD):
    return (w_sc(p[0], n, mod), w_sc(p[1], n, mod))


def op_frob(p, mod=MOD):
    return (w_frob(p[0], mod), w_frob(p[1], mod))


def op_val(p, cap=NP):
    """pi-adic valuation of A + B i = (A - B) + B pi, capped near 2 cap"""
    A, B = p
    va, vb = v2w(w_sub(A, B, 1 << cap), cap), v2w(B, cap)
    if va >= cap and vb >= cap:
        return 2 * cap
    return min(2 * va, 2 * vb + 1)


def op_inv(p, mod=MOD):
    A, B = p
    n = w_add(w_mul(A, A, mod), w_mul(B, B, mod), mod)
    ni = w_inv(n, mod)
    return (w_mul(A, ni, mod), w_mul(w_sc(B, mod - 1, mod), ni, mod))


def op_div_pi(p, k=1, mod=MOD):
    """p / pi^k for p of valuation >= k: multiply by pi-bar = 1 - i and halve, k times"""
    for _ in range(k):
        A, B = p
        A2, B2 = w_add(A, B, mod), w_sub(B, A, mod)
        assert all(x % 2 == 0 for x in A2 + B2)
        p = (tuple(x // 2 for x in A2), tuple(x // 2 for x in B2))
    return p


def op_norm(p, mod=MOD):
    r, cur = (W1, W0), p
    for _ in range(6):
        r = op_mul(r, cur, mod)
        cur = op_frob(cur, mod)
    return r


OP1 = (W1, W0)
OP0 = (W0, W0)
OPI = ((1, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0))                    # pi = 1 + i
OPIB = ((1, 0, 0, 0, 0, 0), (MOD - 1, 0, 0, 0, 0, 0))             # pi-bar = 1 - i
OI = (W0, W1)                                                     # i


def sqrt2adic(a, n=NP):
    assert a % 8 == 1
    rr, k = 1, 3
    while k < n + 2:
        if (rr * rr - a) % (1 << (k + 1)):
            rr += 1 << (k - 1)
        k += 1
    return rr % (1 << (n + 2))


r0 = sqrt2adic((-255) % (1 << (NP + 2)))
RHO = r0 % MOD if r0 % 128 == 127 else (-r0) % MOD


def emb9(z):
    """z in K9' = K9(omega) at the place p (zeta_9 -> x, omega -> rho): (A, B, k) with 2^k z = A + B i"""
    def embE(e):
        co = list(e.a) + list(e.b)
        k = max([0] + [(q.denominator & -q.denominator).bit_length() - 1 for q in co])

        def ev(p):
            out = []
            for q in p:
                qq = q * (1 << k)
                assert qq.denominator % 2 == 1
                out.append((qq.numerator * pow(qq.denominator, -1, MOD)) % MOD)
            return tuple(out)
        return ev(e.a), ev(e.b), k
    if isinstance(z, E9):
        z = Kp9(z)
    Ax, Bx, kx = embE(z.x)
    Ay, By, ky = embE(z.y)
    k = max(kx, ky)
    Ax, Bx = w_sc(Ax, 1 << (k - kx)), w_sc(Bx, 1 << (k - kx))
    Ay, By = w_sc(Ay, 1 << (k - ky)), w_sc(By, 1 << (k - ky))
    return w_add(Ax, w_sc(Ay, RHO)), w_add(Bx, w_sc(By, RHO)), k


LOSS = 0


def emb9_int(z):
    """the image in O_P of z, integral at p (asserted); records the precision given up"""
    global LOSS
    A, B, k = emb9(z)
    assert all(x % (1 << k) == 0 for x in A + B), "not integral at p"
    LOSS = max(LOSS, k)
    return (tuple(x >> k for x in A), tuple(x >> k for x in B))


def val9(z):
    A, B, k = emb9(z)
    return op_val((A, B), NP - 8) - 2 * k


# O_F = Z_2[i]: Gaussian integers modulo 2^NW
# F_64 = F_2[x]/(x^6 + x^3 + 1), bitmask in the basis 1, x, ..., x^5 (the reduction of x = zeta_9)
def f_mul(a, b):
    r = 0
    for j in range(6):
        if (b >> j) & 1:
            r ^= a << j
    for k in range(10, 5, -1):
        if (r >> k) & 1:
            r ^= (1 << k) | (1 << (k - 3)) | (1 << (k - 6))
    return r


def f_pow(a, n):
    r = 1
    while n:
        if n & 1:
            r = f_mul(r, a)
        a = f_mul(a, a)
        n >>= 1
    return r


def f_inv(a):
    assert a
    return f_pow(a, 62)


def f_tr(a):
    t, c = 0, a
    for _ in range(6):
        t ^= c
        c = f_mul(c, c)
    assert t in (0, 1)
    return t


def op_res(p):
    """O_P -> O_P/pi = F_64: A + B i -> (A + B) mod 2"""
    s = w_add(p[0], p[1])
    return sum(((x & 1) << j) for j, x in enumerate(s))


def f_lift(a):
    return (tuple((a >> j) & 1 for j in range(6)), W0)


# ======================================================================================================================
say("== 1. Level 9 with the letter 2: the walk, its return, and the involution S (exact, in K9' = K9(sqrt -255)) ==")
# ======================================================================================================================
ONE9, ZERO9 = E9.rat(1), E9.rat(0)
PI9, PIB9 = E9.rat(1, 1), E9.rat(1, -1)
ETA9 = -E9.zeta(5)                                         # zeta_18
M18 = [m for m in range(1, 18) if m % 3 != 0]


def eta9(m):
    m %= 18
    r = ONE9
    for _ in range(m):
        r = r * ETA9
    return r


def Ez9(m):
    return [[eta9(-m), ZERO9], [ZERO9, eta9(m)]]


OM9 = Kp9(ZERO9, ONE9)
K9ONE, K9ZERO = Kp9(ONE9), Kp9(ZERO9)
Q = [[ZERO9, ONE9], [-ONE9, ZERO9]]                         # i sigma_y
Qi = [[ZERO9, -ONE9], [ONE9, ZERO9]]
D9 = {}
ok_tr = ok_S2 = ok_stab = ok_iota = ok_iotaS = ok_iotaV = True
for ti, TU in enumerate(TURNS):
    F, A, B, Dg = turn_in(TU, E9)
    for m in M18:
        X0 = mm(F, Ez9(m))
        V, cur = X0, X0
        for _ in range(5):
            cur = mmap(cur, lambda z: z.sigma(2))
            V = mm(V, cur)
        ok_tr = ok_tr and mtr(V) == E9.rat(Fr(1, 8)) and mdet(V) == ONE9
        oinv = OM9.inv()
        S = [[(Kp9(V[r][c].scale(16)) - (K9ONE if r == c else K9ZERO)) * oinv for c in range(2)] for r in range(2)]
        ok_S2 = ok_S2 and meq(mm(S, S), [[K9ONE, K9ZERO], [K9ZERO, K9ONE]])
        X0k = mmap(X0, Kp9)
        ok_stab = ok_stab and meq(mm(X0k, mmap(S, lambda z: z.sigma(2))), mm(S, X0k))
        iota = lambda z: z.sigma(8).ibar()
        ok_iota = ok_iota and meq(mmap(X0, iota), mm(mm(Q, X0), Qi))
        ok_iotaV = ok_iotaV and meq(mmap(V, iota), mm(mm(Q, V), Qi))
        Qk, Qik = mmap(Q, Kp9), mmap(Qi, Kp9)
        ok_iotaS = ok_iotaS and meq(mmap(S, lambda z: z.sigma(8).ibar()), mm(mm(Qk, S), Qik))
        D9[(ti, m)] = dict(X0=X0, V=V, S=S)
check(ok_tr, "for the letter 2, the sixteen third turns and the twelve unit momenta modulo 18 (192 cases), the return "
             "V = (F E_z(m) sigma_2)^6 has trace 1/8 and determinant 1")
check(ok_S2 and ok_stab, "S = (16 V - 1)/sqrt(-255) satisfies S^2 = 1 and F E_z(m) sigma_2(S) = S F E_z(m), with the "
                         "letter fixing sqrt(-255): the two eigenlines of the return are stable under the walk")
check(ok_iota and ok_iotaV,
      "complex conjugation iota of K9 (zeta_9 -> zeta_9^-1, i -> -i) carries each walk to itself up to the constant "
      "Q = i sigma_y = [[0, 1], [-1, 0]]: iota(F E_z(m)) = Q F E_z(m) Q^-1 and iota(V) = Q V Q^-1, in all 192 cases")
check(ok_iotaS, "extended to K9' by fixing sqrt(-255), iota carries S to Q S Q^-1, so it keeps the idempotent e_p = "
                "(1 + S)/2 up to Q; it sends pi = 1 + i to pi-bar = 1 - i; at the place over 2 it acts on W(F_64) as "
                "phi^3 (8 = 2^3 modulo 9) and on i by i -> -i, so it commutes with sigma~ = (phi, u -> u^2)")
check(pow(2, 3, 9) == 8 and PI9.sigma(8).ibar() == PIB9,
      "8 = 2^3 modulo 9 and iota(pi) = pi-bar")

# ======================================================================================================================
say("\n== 2. The canonical lift at p in its eigenbasis: f_P = lambda g_P and f_N = lambda^-1 g_N with constant g's ==")
# ======================================================================================================================
nuP = Kp9(E9.rat(Fr(1, 16)), E9.rat(Fr(1, 16)))       # (1 + omega)/16, the slope +3 eigenvalue at p
EIG = {}
ok_int = ok_basis = ok_alpha = ok_beta = ok_vals = ok_norm = True
for ti, TU in enumerate(TURNS):
    for m in M18:
        Dd = D9[(ti, m)]
        S, X0 = Dd["S"], Dd["X0"]
        ep = [[(S[r][c] + (K9ONE if r == c else K9ZERO)).scale(Fr(1, 2)) for c in range(2)] for r in range(2)]
        cp = [[(K9ONE if r == c else K9ZERO) - ep[r][c] for c in range(2)] for r in range(2)]
        M0 = [[X0[r][c] * PI9 for c in range(2)] for r in range(2)]          # pi X0, integral
        try:
            epO = [[emb9_int(ep[r][c]) for c in range(2)] for r in range(2)]
            cpO = [[emb9_int(cp[r][c]) for c in range(2)] for r in range(2)]
            M0O = [[emb9_int(M0[r][c]) for c in range(2)] for r in range(2)]
        except AssertionError:
            ok_int = False
            continue
        # a column of e_p with a unit entry spans L+, one of 1 - e_p spans L-
        def unit_col(Mx):
            for c in range(2):
                for r in range(2):
                    if op_val(Mx[r][c], NP - 40) == 0:
                        return [Mx[0][c], Mx[1][c]], r
            return None, None
        p, kp = unit_col(epO)
        n, kn = unit_col(cpO)
        if p is None or n is None:
            ok_basis = False
            continue
        det = op_sub(op_mul(p[0], n[1]), op_mul(p[1], n[0]))
        ok_basis = ok_basis and op_val(det, NP - 40) == 0
        Mp = [op_add(op_mul(M0O[r][0], op_frob(p[0])), op_mul(M0O[r][1], op_frob(p[1]))) for r in range(2)]
        Mn = [op_add(op_mul(M0O[r][0], op_frob(n[0])), op_mul(M0O[r][1], op_frob(n[1]))) for r in range(2)]
        al = op_mul(Mp[kp], op_inv(p[kp]))                  # pi alpha
        be = op_mul(Mn[kn], op_inv(n[kn]))                  # pi beta
        NW = NP - 48
        mw = 1 << NW
        red = lambda z: (tuple(x % mw for x in z[0]), tuple(x % mw for x in z[1]))
        ok_alpha = ok_alpha and all(red(Mp[r]) == red(op_mul(al, p[r])) for r in range(2))
        ok_beta = ok_beta and all(red(Mn[r]) == red(op_mul(be, n[r])) for r in range(2))
        ok_vals = ok_vals and op_val(al, NW) == 2 and op_val(be, NW) == 0
        # g_P = (pi alpha)/pi^2, g_N = pi beta
        gP = op_div_pi(al, 2)
        gN = be
        nP, nN = op_norm(gP), op_norm(gN)
        # expected: N(g_P) = (1 + rho) i / 128, N(g_N) = -i (1 - rho)/2
        k128 = ((1 + RHO) % MOD) >> 7
        expP = (W0, (k128 % MOD,) + (0,) * 5)
        expN = (W0, ((-((1 - RHO) % MOD >> 1)) % MOD,) + (0,) * 5)
        ok_norm = ok_norm and red(nP) == red(expP) and red(nN) == red(expN)
        EIG[(ti, m)] = dict(gP=red(gP), gN=red(gN), p=p, n=n)
check(ok_int, "e_p, 1 - e_p and pi F E_z(m) are integral at p in all 192 cases")
check(ok_basis, "a column of e_p and a column of 1 - e_p with a unit entry form a basis (p, n) of O_P^2, O_P = "
                "W(F_64)[i], in all 192 cases")
check(ok_alpha and ok_beta,
      "pi F E_z(m) phi(p) = (pi alpha) p and pi F E_z(m) phi(n) = (pi beta) n with constants: the canonical lift "
      "X = [t e_p + t^-1 (1 - e_p)] F E_z(m), t = lambda/pi, acts by f_P = lambda g_P on p and by f_N = lambda^-1 g_N on "
      "n, with g_P = alpha/pi and g_N = pi beta constant")
check(ok_vals, "v(pi alpha) = 2 and v(pi beta) = 0: g_P and g_N are units of O_P")
check(ok_norm, "N(g_P) = (1 + rho) i / 128 and N(g_N) = -i (1 - rho)/2 = N(g_P)^-1 in all 192 cases (norm from O_P to "
               "O_F = Z_2[i]); (1 + rho)/128 = 1 mod 64, so N(g_P) = i mod 64")
say("   precision given up in the embeddings: %d bits of %d" % (LOSS, NP))

# working modulus for the group computations
NW = NP - 48
MW = 1 << NW


def w_redw(a):
    return tuple(x % MW for x in a)


PREC_NOTE = "all group computations modulo 2^%d" % NW
say("  ", PREC_NOTE)
check((((1 + RHO) % MOD) >> 7) % 64 == 1 and ((1 + RHO) % MOD) % 128 == 0,
      "(1 + rho)/128 is an odd 2-adic integer congruent to 1 modulo 64")


# ======================================================================================================================
# The operator of the group of lifts.  With lambda = c0 - u (c0 = pi or pi-bar), a lift is an extension of P by N in a
# basis (n, p~): Phi(p~) = f_P p~ + c n, c in lambda^-1 u A, A = O_P[[u]]; p~ -> p~ + x n (x in u A) changes c by
# f_N sigma~(x) - f_P x.  Multiplied by lambda: G = u A / T(u A), T(x) = g_N sigma~(x) - lambda^2 g_P x.
# T is O_F-linear (O_F = Z_2[i] is fixed by phi), so G is an O_F-module.  O_P = O_F[x]/(x^6 + x^3 + 1).
# ======================================================================================================================
def g_val(z, cap):
    a, b = z[0] % (1 << cap), z[1] % (1 << cap)
    if a == 0 and b == 0:
        return 2 * cap
    va = (a & -a).bit_length() - 1 if a else cap
    vb = (b & -b).bit_length() - 1 if b else cap
    m = min(va, vb)
    return 2 * m + 1 if va == vb else 2 * m


def basis_w(j):
    e = [0] * 6
    e[j] = 1
    return tuple(e)


def mult_matrix(g, mod):
    """the O_F-linear map z -> g z on O_P = O_F^6 (basis 1, x, ..., x^5), as a 6 x 6 matrix of Gaussian pairs"""
    A, B = g
    cols = []
    for j in range(6):
        ca, cb = w_mul(A, basis_w(j), mod), w_mul(B, basis_w(j), mod)
        cols.append([(ca[k], cb[k]) for k in range(6)])
    return [[cols[j][k] for j in range(6)] for k in range(6)]


PHI_MAT = [[w_frob(basis_w(j))[k] % MW for j in range(6)] for k in range(6)]   # integer matrix of phi


def gmul(p, q, mod):
    return ((p[0] * q[0] - p[1] * q[1]) % mod, (p[0] * q[1] + p[1] * q[0]) % mod)


def T_matrix(gP, gN, c0, Mtr, height=2, mod=MW):
    """T_M on u A / u^(M+1) A: rows and columns (position k = 1..M) x (coordinate 0..5).
    height 2: T(x) = g_N sigma~(x) - lambda^2 g_P x;  height 1 (control): g_N sigma~(x) - lambda g_P x."""
    MP, MN = mult_matrix(gP, mod), mult_matrix(gN, mod)
    MNphi = [[sum_g([gmul(MN[k][l], (PHI_MAT[l][j], 0), mod) for l in range(6)], mod) for j in range(6)]
             for k in range(6)]
    a, b = c0
    if height == 2:
        coef = [gmul((a, b), (a, b), mod), ((-2 * a) % mod, (-2 * b) % mod), (1, 0)]   # lambda^2 = c0^2 - 2 c0 u + u^2
    else:
        coef = [(a % mod, b % mod), (mod - 1, 0)]                                      # lambda = c0 - u
    n = 6 * Mtr
    T = [[(0, 0)] * n for _ in range(n)]
    for k in range(1, Mtr + 1):
        for d, cf in enumerate(coef):
            j = k - d
            if j < 1:
                continue
            for r in range(6):
                for s in range(6):
                    t = gmul(cf, MP[r][s], mod)
                    x = T[(k - 1) * 6 + r][(j - 1) * 6 + s]
                    T[(k - 1) * 6 + r][(j - 1) * 6 + s] = ((x[0] - t[0]) % mod, (x[1] - t[1]) % mod)
        if k % 2 == 0:
            j = k // 2
            for r in range(6):
                for s in range(6):
                    t = MNphi[r][s]
                    x = T[(k - 1) * 6 + r][(j - 1) * 6 + s]
                    T[(k - 1) * 6 + r][(j - 1) * 6 + s] = ((x[0] + t[0]) % mod, (x[1] + t[1]) % mod)
    return T


def sum_g(lst, mod):
    a = b = 0
    for x in lst:
        a += x[0]
        b += x[1]
    return (a % mod, b % mod)


def snf_vals(Mat, nw):
    """elementary divisors over O_F = Z_2[i] (pi-adic valuations) of a matrix known modulo 2^nw, by full pivoting on
    the least valuation; exact for every divisor below 2 nw (the pivot has the least valuation, so the division
    loses no precision on the remaining entries)."""
    mod = 1 << nw
    A = [row[:] for row in Mat]
    rows, cols = list(range(len(A))), list(range(len(A[0])))
    vals = []
    while rows and cols:
        best = None
        for i in rows:
            Ai = A[i]
            for j in cols:
                z = Ai[j]
                if z[0] or z[1]:
                    v = g_val(z, nw)
                    if best is None or v < best[0]:
                        best = (v, i, j)
                        if v == 0:
                            break
            if best is not None and best[0] == 0:
                break
        if best is None:
            vals += [2 * nw] * min(len(rows), len(cols))
            break
        v, pi_, pj = best
        a, b = A[pi_][pj]
        Np = a * a + b * b
        assert Np % (1 << v) == 0
        Nuinv = pow((Np >> v) % mod, -1, mod)
        prow = A[pi_]
        for i in rows:
            if i == pi_:
                continue
            z = A[i][pj]
            if not (z[0] or z[1]):
                continue
            n0, n1 = z[0] * a + z[1] * b, z[1] * a - z[0] * b          # z * conj(p)
            assert n0 % (1 << v) == 0 and n1 % (1 << v) == 0
            q0, q1 = ((n0 >> v) * Nuinv) % mod, ((n1 >> v) * Nuinv) % mod
            Ai = A[i]
            for j in cols:
                w = prow[j]
                if w[0] or w[1]:
                    x = Ai[j]
                    Ai[j] = ((x[0] - q0 * w[0] + q1 * w[1]) % mod, (x[1] - q0 * w[1] - q1 * w[0]) % mod)
        vals.append(v)
        rows.remove(pi_)
        cols.remove(pj)
    return sorted(vals)


C_PI = (1, 1)
C_PIB = (1, MW - 1)

say("\n== 3. The group of lifts modulo pi and its pi-torsion, from the residues of g_P and g_N ==")
# T modulo pi: z -> gN z^2 + u^2 gP z on u F_64[[u]] (lambda^2 = u^2 mod pi, and phi(z)(u^2) = z(u)^2 in char 2).
ok_res = True
RES = {}
for key, Dd in EIG.items():
    gPb, gNb = op_res(Dd["gP"]), op_res(Dd["gN"])
    ok_res = ok_res and gPb != 0 and gNb != 0
    RES[key] = (gPb, gNb)
gam_set = {f_mul(gp, f_inv(gn)) for (gp, gn) in RES.values()}
say("   residues: %d distinct values of gamma = gP/gN modulo pi over the 192 cases" % len(gam_set))
check(ok_res, "g_P and g_N are units: their residues are nonzero in F_64 in all 192 cases")


def T_mod_pi(z, gPb, gNb, N):
    """(T z) mod pi on positions 0..N-1, z a list of F_64 residues"""
    out = [0] * N
    for k in range(N):
        t = 0
        if k % 2 == 0:
            t ^= f_mul(gNb, f_mul(z[k // 2], z[k // 2]))
        if k >= 2:
            t ^= f_mul(gPb, z[k - 2])
        out[k] = t
    return out


ok_ker = True
for key, (gPb, gNb) in RES.items():
    gam = f_mul(gPb, f_inv(gNb))
    z = [0] * 40
    z[2] = gam
    ok_ker = ok_ker and all(x == 0 for x in T_mod_pi(z, gPb, gNb, 40))
    # no other kernel element supported on u^1..u^4: brute force over the 2-adic residues at u^1 and u^2
    cnt = 0
    for a1 in range(64):
        for a2 in range(64):
            zz = [0, a1, a2] + [0] * 37
            if all(x == 0 for x in T_mod_pi(zz, gPb, gNb, 8)[:6]):
                cnt += 1
    ok_ker = ok_ker and cnt == 2
check(ok_ker, "the kernel of T modulo pi: gamma u^2 (gamma = gP/gN modulo pi) is killed, and among the 4,096 series "
              "a1 u + a2 u^2 exactly 0 and gamma u^2 are killed to order u^5, in all 192 cases (with the recursion "
              "proved for Proposition 9.32: z_j for j >= 3 is forced to 0, so the kernel is {0, gamma u^2}, of order 2)")

# ======================================================================================================================
say("\n== 4. The torsion of the group of lifts: its exponent a, by lifting the kernel element gamma u^2 ==")
# ======================================================================================================================
OPIw = ((1, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0))
OPIBw = ((1, 0, 0, 0, 0, 0), (MW - 1, 0, 0, 0, 0, 0))


def T_series(y, gP, gN, c0op, N, height=2, mod=MW):
    if height == 2:
        lam = [op_mul(c0op, c0op, mod), op_sc(c0op, mod - 2, mod), OP1]
    else:
        lam = [c0op, (w_sc(W1, mod - 1, mod), W0)]
    out = []
    for k in range(N):
        t = OP0
        if k % 2 == 0 and k >= 2:
            t = op_mul(gN, op_frob(y[k // 2], mod), mod)
        s = OP0
        for d, cf in enumerate(lam):
            if k - d >= 0:
                s = op_add(s, op_mul(cf, y[k - d], mod), mod)
        out.append(op_sub(t, op_mul(gP, s, mod), mod))
    return out


def op_pow(p, k, mod=MW):
    r = OP1
    for _ in range(k):
        r = op_mul(r, p, mod)
    return r


def torsion_exponent(gP, gN, c0op, KMAX=24):
    """the least k at which the class of T(y_k)/pi^k in G/pi G is nonzero, y_1 = gamma u^2, y_(k+1) = y_k - pi^k z_k
    with T(z_k) = T(y_k)/pi^k modulo pi.  Returns (a, obstruction, all_checks_ok)."""
    N = 2 * KMAX + 10
    gPb, gNb = op_res(gP), op_res(gN)
    gPi = f_inv(gPb)
    y = [OP0] * N
    y[2] = f_lift(f_mul(gPb, f_inv(gNb)))
    valid = N - 1
    ok = True
    for k in range(1, KMAX + 1):
        Ty = T_series(y[:valid + 1], gP, gN, c0op, valid + 1)
        ok = ok and all(op_val(Ty[j], NW - 8) >= k for j in range(1, valid + 1)) and op_val(Ty[2], NW - 8) >= k
        cb = [0] + [op_res(op_div_pi(Ty[j], k, MW)) for j in range(1, valid + 1)]
        z1 = f_mul(cb[3], gPi)
        obs = (cb[1], cb[2] ^ f_mul(gNb, f_mul(z1, z1)), f_tr(f_mul(f_mul(gNb, cb[4]), f_mul(gPi, gPi))))
        if any(obs):
            return k, obs, ok
        zb = [0] * (valid + 1)
        zb[1] = z1
        target = f_mul(f_mul(gNb, cb[4]), f_mul(gPi, gPi))
        w = [w for w in range(64) if f_mul(w, w) ^ w == target][0]
        zb[2] = f_mul(f_mul(gPb, f_inv(gNb)), w)
        for j in range(3, valid - 1):
            t = cb[j + 2]
            if j % 2 == 0:
                h = zb[(j + 2) // 2]
                t ^= f_mul(gNb, f_mul(h, h))
            zb[j] = f_mul(t, gPi)
        pk = op_pow(OPIw, k)
        for j in range(1, valid - 1):
            if zb[j]:
                y[j] = op_sub(y[j], op_mul(pk, f_lift(zb[j]), MW), MW)
        valid -= 2
    return None, None, ok


A_ALL = {}
ok_lift = True
for key, Dd in EIG.items():
    a, obs, ok = torsion_exponent(Dd["gP"], Dd["gN"], OPIw)
    A_ALL[key] = (a, obs)
    ok_lift = ok_lift and ok
avals = sorted({v[0] for v in A_ALL.values()})
say("   leg u = pi: torsion exponents over the 192 cases:", avals,
    "  obstruction vectors (u^1, u^2-u^3, trace at u^4):", sorted({v[1] for v in A_ALL.values()})[:4])
check(ok_lift, "at every stage T(y_k) = 0 modulo pi^k at every valid position (the lifting is consistent)")
check(avals == [2], "the torsion of the group of lifts with leg u = pi is O_F/pi^2 in all 192 cases: gamma u^2 lifts "
                    "to y_2 with T(y_2) = 0 mod pi^2, and the class of T(y_2)/pi^2 in G/pi G is nonzero")

# leg u = pi-bar: the canonical lift with t = lambda-bar/pi-bar acts by lambda-bar (alpha/pi-bar) and lambda-bar^-1
# (pi-bar beta), so g_P' = (pi/pi-bar) g_P = i g_P and g_N' = (pi-bar/pi) g_N = -i g_N.
OIw = (W0, W1)
OMIw = (W0, w_sc(W1, MW - 1, MW))
A_BAR = {}
A_BAR_OBS = {}
ok_lift2 = True
for key, Dd in EIG.items():
    gP2, gN2 = op_mul(OIw, Dd["gP"], MW), op_mul(OMIw, Dd["gN"], MW)
    a, obs, ok = torsion_exponent(gP2, gN2, OPIBw)
    A_BAR[key] = a
    A_BAR_OBS[key] = obs
    ok_lift2 = ok_lift2 and ok
check(ok_lift2 and sorted(set(A_BAR.values())) == [2],
      "leg u = pi-bar, with the canonical lift for that leg (g_P' = i g_P, g_N' = -i g_N, norms -i(1 + rho)/128 and its "
      "inverse): the torsion is O_F/pi^2 in all 192 cases, as for u = pi")
# the hand proof of Proposition 9.32: with h = g_N/g_P, stage 1 is obstructed exactly when N(h) is not 1 modulo pi^2, and at
# stage 2 the class of T(y_2)/pi^2 is (0, gP^2/gN, *) modulo pi, never zero; the class is independent of the choices
ok_obs = True
for key, Dd in EIG.items():
    gPb, gNb = op_res(Dd["gP"]), op_res(Dd["gN"])
    pred = f_mul(f_mul(gPb, gPb), f_inv(gNb))
    for ob in (A_ALL[key][1], A_BAR_OBS[key]):
        ok_obs = ok_obs and ob[0] == 0 and ob[1] == pred
check(ok_obs, "in all 192 cases and for both legs, the obstruction at stage 2 is (0, gP^2/gN modulo pi, *): its first "
              "two components are those the hand proof gives, so the torsion is O_F/pi^2 by the proof and not only by "
              "the computation")
ok_nh = True
for key, Dd in EIG.items():
    nh = op_mul(op_norm(Dd["gN"], MW), op_inv(op_norm(Dd["gP"], MW), MW), MW)
    ok_nh = ok_nh and op_val(op_sub(nh, OP1, MW), NW - 8) == 2
check(ok_nh, "N(h) = N(g_N)/N(g_P) = -((1 + rho)/128)^-2 satisfies v_pi(N(h) - 1) = 2 exactly in all 192 cases: N(h) is "
             "1 modulo pi^2 and not modulo pi^3")
# the Galois side: every unit of Z_2[i] squares into 1 + pi^2 Z_2[i], and (1 + pi)^2 - 1 has valuation exactly 2
ok_sq = True
minv = 99
for a_ in range(8):
    for b_ in range(8):
        if (a_ + b_) % 2:
            u2 = ((a_ * a_ - b_ * b_ - 1) % 8, (2 * a_ * b_) % 8)
            ok_sq = ok_sq and u2[0] % 2 == 0 and u2[1] % 2 == 0
            vv = g_val(u2, 6)
            minv = min(minv, vv)
check(ok_sq and minv == 2 and g_val(((2 * 2 - 1 - 1) % 8, (2 * 2 * 1) % 8), 6) == 2,
      "every unit u of Z_2[i] has u^2 = 1 modulo pi^2 (all 32 units modulo 8), and (1 + pi)^2 - 1 = 2 + 4i has "
      "valuation 2: on inertia the square of the Lubin-Tate character reaches 1 + pi^2 and no closer, so "
      "H^0(K, (F/O_F)(chi_LT^2 psi)) = O_F/pi^2 whenever psi(Frob) = 1 modulo pi^2")

# controls: the operator with one leg and the other leg's constants (not a canonical lift), and constants of other norms
ctrl = {}
for key in [(0, 1), (5, 2), (10, 4), (15, 5)]:
    Dd = EIG[key]
    gP2, gN2 = op_mul(OIw, Dd["gP"], MW), op_mul(OMIw, Dd["gN"], MW)
    ctrl[("pi, pi-bar's constants", key)] = torsion_exponent(gP2, gN2, OPIw)[0]
    ctrl[("pi-bar, pi's constants", key)] = torsion_exponent(Dd["gP"], Dd["gN"], OPIBw)[0]
    # constants scaled by 1 + pi^3 (norm = 1 mod pi^3, not mod pi^4) and by 1 + pi^2 (norm = 1 mod pi^2)
    for lab, unit in (("g_P (1 + pi^2)", op_add(OP1, op_pow(OPIw, 2))), ("g_P (1 + pi^3)", op_add(OP1, op_pow(OPIw, 3))),
                      ("g_P (1 + pi^4)", op_add(OP1, op_pow(OPIw, 4)))):
        ctrl[(lab, key)] = torsion_exponent(op_mul(unit, Dd["gP"], MW), Dd["gN"], OPIw)[0]
for k_, v_ in sorted(ctrl.items()):
    say("   control %-26s turn %2d m %2d: torsion exponent %s" % (k_[0], k_[1][0], k_[1][1], v_))
check(all(v_ == 2 for v_ in ctrl.values()),
      "controls: the exponent stays 2 for one leg with the other leg's constants and for g_P scaled by 1 + pi^2, "
      "1 + pi^3 and 1 + pi^4 (norm ratios = 1 modulo pi^2)")
# control whose norm ratio is not 1 modulo pi^2: c = 1 + pi zeta_9^3, N(c) = 1 + pi Tr(x^3) = 1 + pi modulo pi^2
cX3 = op_add(OP1, op_mul(OPIw, ((0, 0, 0, 1, 0, 0), W0), MW), MW)
nc = op_norm(cX3, MW)
ok_nc = op_val(op_sub(nc, OP1, MW), NW - 8) == 1
ctrl_b1 = [torsion_exponent(op_mul(cX3, EIG[k]["gP"], MW), EIG[k]["gN"], OPIw)[0] for k in [(0, 1), (5, 2), (10, 4)]]
say("   control g_P (1 + pi zeta_9^3), N(c) - 1 of valuation %d: torsion exponents %s" % (
    op_val(op_sub(nc, OP1, MW), NW - 8), ctrl_b1))
check(ok_nc and ctrl_b1 == [1, 1, 1],
      "control: with g_P scaled by c = 1 + pi zeta_9^3, whose norm is 1 + pi modulo pi^2, the exponent drops to 1, "
      "as the twist chi^2 psi of the pieces would then be 1 modulo pi and not modulo pi^2")

# the hand criterion: a >= 2 exactly when N(g_P/g_N) = 1 modulo pi^2; tested on 24 pairs of random unit constants
import random
rng = random.Random(20261224)


def rand_unit():
    while True:
        g = (tuple(rng.getrandbits(NW) for _ in range(6)), tuple(rng.getrandbits(NW) for _ in range(6)))
        if op_res(g):
            return g


ok_rand = True
n2 = n1 = 0
for _ in range(24):
    gP_, gN_ = rand_unit(), rand_unit()
    hN = op_norm(op_mul(gP_, op_inv(gN_, MW), MW), MW)
    crit = op_val(op_sub(hN, OP1, MW), NW - 8) >= 2
    a_ = torsion_exponent(gP_, gN_, OPIw)[0]
    ok_rand = ok_rand and a_ == (2 if crit else 1)
    n2 += crit
    n1 += not crit
say("   random unit constants: %d pairs with N(g_P/g_N) = 1 mod pi^2, %d without" % (n2, n1))
check(ok_rand and n2 > 0 and n1 > 0,
      "for 24 pairs of random unit constants (any leg u = pi), the torsion exponent is 2 when N(g_P/g_N) = 1 modulo "
      "pi^2 and 1 otherwise: never 3 or more")

# ======================================================================================================================
say("\n== 5. Cross-check on the truncations: elementary divisors of T_M on u A / u^(M+1) A over O_F ==")
# ======================================================================================================================
def nonzero_divs(vals):
    return [v for v in vals if v > 0]


SNF_ROWS = []
ok_len = ok_count = ok_pattern = True
for key in [(0, 1), (7, 5)]:
    Dd = EIG[key]
    for legname, c0, gP, gN in (("pi", C_PI, Dd["gP"], Dd["gN"]),
                                ("pi-bar", C_PIB, op_mul(OIw, Dd["gP"], MW), op_mul(OMIw, Dd["gN"], MW))):
        for Mtr in (2, 4, 6, 8, 10, 12, 14, 16):
            vals = snf_vals(T_matrix(gP, gN, c0, Mtr), NW)
            nzd = nonzero_divs(vals)
            ok_len = ok_len and sum(vals) == 12 * Mtr
            SNF_ROWS.append((key, legname, Mtr, nzd))
            say("   turn %2d m %2d leg %-6s M = %2d: %3d unit divisors; nonzero: %s (sum %d)" % (
                key[0], key[1], legname, Mtr, len(vals) - len(nzd), nzd, sum(vals)))
            if Mtr >= 10:
                ok_count = ok_count and len(nzd) == 13 and nzd.count(2) >= 1
            if Mtr >= 4:
                ok_pattern = ok_pattern and sorted(nzd) == sorted([2] + [Mtr - 2] * 6 + [Mtr] + [Mtr + 2] * 5)
check(ok_len, "the length of coker T_M is 12 M (the diagonal blocks are pi^2 g_P, of determinant pi^12 times a unit)")
check(ok_count, "from M = 10 on, coker T_M has exactly 13 nonzero elementary divisors, one of them 2: twelve growing "
                "with M and the torsion O_F/pi^2, as G = O_F^12 + O_F/pi^2 predicts")
check(ok_pattern, "for M = 4, ..., 16 the nonzero divisors are exactly 2 once, M - 2 six times, M once and M + 2 five "
                  "times, for both walks and both legs")
ctrl1 = []
for Mtr in (4, 8, 12, 16):
    Dd = EIG[(0, 1)]
    vals = snf_vals(T_matrix(Dd["gP"], Dd["gN"], C_PI, Mtr, height=1), NW)
    nzd = nonzero_divs(vals)
    ctrl1.append((Mtr, nzd, sum(vals)))
    say("   control, E-height 1 (lambda in place of lambda^2), M = %2d: nonzero divisors %s (sum %d)" % (Mtr, nzd,
                                                                                                    sum(vals)))
check(all(sorted(n_) == sorted([1, M_ - 1] + [M_] * 5) for (M_, n_, _) in ctrl1),
      "control, E-height 1, M = 4, 8, 12, 16: the nonzero divisors are exactly 1, M - 1 and M five times: rank 6 and "
      "torsion O_F/pi, as the hand count gives for height one")
check(all(len(n_) == len(ctrl1[-1][1]) for (_, n_, _) in ctrl1[1:]) and len(ctrl1[-1][1]) in (6, 7),
      "control: with E-height 1 the number of nonzero divisors stabilizes at %d (six growing, as for a p-divisible "
      "group, plus torsion if present)" % len(ctrl1[-1][1]))

# ======================================================================================================================
say("\n== 6. Level 18: ordinarity at the place over 2, the canonical lift, and the group of lifts with the letter 11 ==")
# ======================================================================================================================
# K18 = Q(zeta_36) = Q(zeta_9, i); eta = zeta_36 = i zeta_9^7; the letter b acts by zeta_36 -> zeta_36^b'' with
# b'' = b mod 18 and b'' = 1 mod 4 (Lemma 6.6): b = 11 -> 29 (zeta_9 -> zeta_9^2, i fixed), b = 5 -> 5 (zeta_9 -> zeta_9^5).
ETA18 = E9.zeta(7) * E9.rat(0, 1)
U36 = [m for m in range(1, 36) if m % 2 and m % 3]


def eta18(m):
    m %= 36
    r = ONE9
    for _ in range(m):
        r = r * ETA18
    return r


ok18_eta = (eta18(4) == E9.zeta(1)) and (eta18(9) == E9.rat(0, 1)) and (eta18(18) == E9.rat(-1))
check(ok18_eta, "zeta_36 = i zeta_9^7: its fourth power is zeta_9, its ninth power i, its 18th power -1")
LET18 = [(11, 2), (5, 5)]                      # (b, t): the letter acts on Q(zeta_9) as zeta_9 -> zeta_9^t, fixing i
ok18_tr = ok18_S = ok18_v = ok18_hodge = ok18_C = True
mins18 = dict(ep=99, epX=99, cepX=99)
maxs18 = dict(epX=-99)
D18 = {}
for (b, t) in LET18:
    for ti, TU in enumerate(TURNS):
        F, A, B, Dg = turn_in(TU, E9)
        for m in U36:
            Ez = [[eta18(-m), ZERO9], [ZERO9, eta18(m)]]
            X0 = mm(F, Ez)
            V, cur = X0, X0
            for _ in range(5):
                cur = mmap(cur, lambda z: z.sigma(t))
                V = mm(V, cur)
            ok18_tr = ok18_tr and mtr(V) == E9.rat(Fr(1, 8)) and mdet(V) == ONE9
            S = [[(Kp9(V[r][c].scale(16)) - (K9ONE if r == c else K9ZERO)) * OM9.inv() for c in range(2)]
                 for r in range(2)]
            X0k = mmap(X0, Kp9)
            ok18_S = ok18_S and meq(mm(S, S), [[K9ONE, K9ZERO], [K9ZERO, K9ONE]]) and \
                meq(mm(X0k, mmap(S, lambda z: z.sigma(t))), mm(S, X0k))
            ep = [[(S[r][c] + (K9ONE if r == c else K9ZERO)).scale(Fr(1, 2)) for c in range(2)] for r in range(2)]
            cp = [[(K9ONE if r == c else K9ZERO) - ep[r][c] for c in range(2)] for r in range(2)]
            if m < 18:
                mins18["ep"] = min(mins18["ep"], min(val9(z) for rr in ep for z in rr))
                vX = min(val9(z) for rr in mm(ep, X0k) for z in rr)
                mins18["epX"] = min(mins18["epX"], vX)
                maxs18["epX"] = max(maxs18["epX"], vX)
                mins18["cepX"] = min(mins18["cepX"], min(val9(z) for rr in mm(cp, X0k) for z in rr))
                ok18_hodge = ok18_hodge and min(val9(z) for rr in X0 for z in rr) == -1 and mdet(X0) == ONE9
                C = mm(mm(B, Ez), A)
                Y0 = mm(Dg, C)
                Y0i = [[Y0[1][1], -Y0[0][1]], [-Y0[1][0], Y0[0][0]]]
                ok18_C = ok18_C and mdet(C) == ONE9 and all(q.denominator == 1 for rr in C for z in rr
                                                            for q in z.coords()) and \
                    all(q.denominator == 1 for rr in Y0i for z in rr for q in (z * PI9).coords())
            if b == 11:
                D18[(ti, m)] = dict(X0=X0, S=S)
check(ok18_tr, "level 18, letters 11 and 5, sixteen third turns, twelve unit momenta modulo 36 (384 cases): the "
               "return Phi^6 has trace 1/8 and determinant 1, the characteristic polynomial of level 9's return "
               "(Lemma 6.6: Phi^6 = -V)")
check(ok18_hodge, "each step F E_z(m) has determinant 1 and least valuation -1 at the place over 2: elementary "
                  "divisors pi^-1 and pi, Hodge slopes -1/2 and 1/2 per step; with the Newton slopes -3 and 3 of the "
                  "return (eigenvalues (1 +- sqrt -255)/16), level 18 is ordinary at its one place over 2")
check(ok18_S, "S = (16 Phi^6 - 1)/sqrt(-255) has S^2 = 1 and F E_z(m) sigma_b(S) = S F E_z(m) in all 384 cases")
say("   level 18 at p: min v(e_p) %d, v(e_p F E_z(m)) from %d to %d, min v((1 - e_p) F E_z(m)) %d" % (
    mins18["ep"], mins18["epX"], maxs18["epX"], mins18["cepX"]))
check(mins18["ep"] >= 0 and mins18["epX"] == 1 and maxs18["epX"] == 1 and mins18["cepX"] >= -1,
      "at p, e_p is integral, e_p F E_z(m) has valuation exactly 1 and (1 - e_p) F E_z(m) at least -1 (both letters, "
      "sixteen turns, six momenta below 18): the closed form X = [t e_p + t^-1 (1 - e_p)] F E_z(m) is a canonical "
      "lift at level 18")
check(ok18_C, "Proposition 9.18's factors at level 18: C = B E_z(m) A has determinant 1 and entries in Z[zeta_36], and "
              "pi Y0^-1 is integral, so the local-global theorem applies with R18 = Z[zeta_9, i][1/3], whose one place "
              "over 2 is that of level 9")
# the group of lifts at 18 with the letter 11 (sigma~ = (phi, u -> u^2), as the letter 2 at level 9)
LOSS18 = 0
a18 = []
for key in [(0, 1), (3, 5), (9, 13), (14, 35)]:
    Dd = D18[key]
    S, X0 = Dd["S"], Dd["X0"]
    ep = [[(S[r][c] + (K9ONE if r == c else K9ZERO)).scale(Fr(1, 2)) for c in range(2)] for r in range(2)]
    cp = [[(K9ONE if r == c else K9ZERO) - ep[r][c] for c in range(2)] for r in range(2)]
    epO = [[emb9_int(z) for z in rr] for rr in ep]
    cpO = [[emb9_int(z) for z in rr] for rr in cp]
    M0O = [[emb9_int(X0[r][c] * PI9) for c in range(2)] for r in range(2)]
    pcol = [[epO[0][c], epO[1][c]] for c in range(2) if min(op_val(epO[0][c], 200), op_val(epO[1][c], 200)) == 0][0]
    ncol = [[cpO[0][c], cpO[1][c]] for c in range(2) if min(op_val(cpO[0][c], 200), op_val(cpO[1][c], 200)) == 0][0]
    kp = 0 if op_val(pcol[0], 200) == 0 else 1
    kn = 0 if op_val(ncol[0], 200) == 0 else 1
    Mp = op_add(op_mul(M0O[kp][0], op_frob(pcol[0])), op_mul(M0O[kp][1], op_frob(pcol[1])))
    Mn = op_add(op_mul(M0O[kn][0], op_frob(ncol[0])), op_mul(M0O[kn][1], op_frob(ncol[1])))
    al, be = op_mul(Mp, op_inv(pcol[kp])), op_mul(Mn, op_inv(ncol[kn]))
    gP = op_div_pi(al, 2)
    red = lambda z: (tuple(x % MW for x in z[0]), tuple(x % MW for x in z[1]))
    a, obs, ok = torsion_exponent(red(gP), red(be), OPIw)
    a18.append(a)
say("   level 18, letter 11, leg u = pi: torsion exponents", a18)
check(a18 == [2, 2, 2, 2], "the group of lifts at level 18 with the letter 11 has torsion O_F/pi^2 in the four cases "
                           "computed, as at level 9 (its rank is 12 by the same count modulo pi)")

# ======================================================================================================================
say("\n== 7. Level 14: ordinarity at the two places over 2 and the canonical lift ==")
# ======================================================================================================================
# K14 = Q(zeta_28) = Q(zeta_7, i); eta = zeta_28 = -i zeta_7^2; b = 3 -> b'' = 17 (zeta_7 -> zeta_7^3, i fixed),
# b = 5 -> 5 (zeta_7 -> zeta_7^5, i fixed).  The places over 2: zeta_7 -> T (P+) and zeta_7 -> T^-1 (P-), T the
# Teichmuller lift in W(F_8) = Z_2[y]/(y^3 + y + 1); K14' = K14(sqrt -231), omega -> rho7 = 5 mod 2^7.
ONE7, ZERO7 = E7.rat(1), E7.rat(0)
PI7 = E7.rat(1, 1)
ETA14 = E7.zeta(2) * E7.rat(0, -1)
U28 = [m for m in range(1, 28) if m % 2 and m % 7]


def eta14(m):
    m %= 28
    r = ONE7
    for _ in range(m):
        r = r * ETA14
    return r


check(eta14(4) == E7.zeta(1) and eta14(7) == E7.rat(0, 1) and eta14(14) == E7.rat(-1),
      "zeta_28 = -i zeta_7^2: its fourth power is zeta_7, its seventh power i, its 14th power -1")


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


TT = (0, 1, 0)
for _ in range(NP + 8):
    TT = w8_pow(TT, 8)
TP = [w8_pow(TT, j) for j in range(7)]
check(w8_pow(TT, 7) == (1, 0, 0) and tuple(x % 2 for x in TT) == (0, 1, 0),
      "the Teichmuller lift T of the root of y^3 + y + 1 has T^7 = 1 modulo 2^%d" % NP)
r7 = sqrt2adic((-231) % (1 << (NP + 2)))
RHO7 = r7 % MOD if r7 % 128 == 5 else (-r7) % MOD
check((RHO7 * RHO7 + 231) % MOD == 0 and RHO7 % 128 == 5, "-231 has a 2-adic square root rho7 = 5 mod 2^7")


def val7(z, sz):
    """valuation (v(pi) = 1) of z in K14' at the place zeta_7 -> T^sz, omega -> rho7"""
    if isinstance(z, E7):
        z = Kp7(z)

    def embE(e):
        co = list(e.a) + list(e.b)
        k = max([0] + [(q.denominator & -q.denominator).bit_length() - 1 for q in co])

        def ev(p):
            acc = (0, 0, 0)
            for j, q in enumerate(p):
                if q:
                    qq = q * (1 << k)
                    assert qq.denominator % 2 == 1
                    acc = w8_add(acc, w8_sc(TP[(sz * j) % 7], (qq.numerator * pow(qq.denominator, -1, MOD)) % MOD))
            return acc
        return ev(e.a), ev(e.b), k
    Ax, Bx, kx = embE(z.x)
    Ay, By, ky = embE(z.y)
    k = max(kx, ky)
    Ax, Bx = w8_sc(Ax, 1 << (k - kx)), w8_sc(Bx, 1 << (k - kx))
    Ay, By = w8_sc(Ay, 1 << (k - ky)), w8_sc(By, 1 << (k - ky))
    A = w8_add(Ax, w8_sc(Ay, RHO7))
    B = w8_add(Bx, w8_sc(By, RHO7))
    AmB = w8_add(A, w8_sc(B, MOD - 1))
    cap = NP - 8
    va = min(v2int(x % (1 << cap), cap) for x in AmB)
    vb = min(v2int(x % (1 << cap), cap) for x in B)
    return min(2 * va, 2 * vb + 1) - 2 * k


OM7 = Kp7(ZERO7, ONE7)
K7ONE, K7ZERO = Kp7(ONE7), Kp7(ZERO7)
LET14 = [(3, 3), (5, 5)]
ok14_tr = ok14_S = ok14_hodge = ok14_C = True
mins14 = {sz: dict(ep=99, epX=99, cepX=99) for sz in (1, -1)}
maxs14 = {sz: dict(epX=-99) for sz in (1, -1)}
for (b, t) in LET14:
    for ti, TU in enumerate(TURNS):
        F, A, B, Dg = turn_in(TU, E7)
        for m in U28:
            Ez = [[eta14(-m), ZERO7], [ZERO7, eta14(m)]]
            X0 = mm(F, Ez)
            V, cur = X0, X0
            for _ in range(5):
                cur = mmap(cur, lambda z: z.sigma(t))
                V = mm(V, cur)
            ok14_tr = ok14_tr and mtr(V) == E7.rat(Fr(-5, 8)) and mdet(V) == ONE7
            S = [[(Kp7(V[r][c].scale(16)) + (Kp7(E7.rat(5)) if r == c else K7ZERO)) * OM7.inv() for c in range(2)]
                 for r in range(2)]
            X0k = mmap(X0, Kp7)
            ok14_S = ok14_S and meq(mm(S, S), [[K7ONE, K7ZERO], [K7ZERO, K7ONE]]) and \
                meq(mm(X0k, mmap(S, lambda z: z.sigma(t))), mm(S, X0k))
            if m < 14:
                ep = [[(S[r][c] + (K7ONE if r == c else K7ZERO)).scale(Fr(1, 2)) for c in range(2)] for r in range(2)]
                cp = [[(K7ONE if r == c else K7ZERO) - ep[r][c] for c in range(2)] for r in range(2)]
                for sz in (1, -1):
                    mins14[sz]["ep"] = min(mins14[sz]["ep"], min(val7(z, sz) for rr in ep for z in rr))
                    vX = min(val7(z, sz) for rr in mm(ep, X0k) for z in rr)
                    mins14[sz]["epX"] = min(mins14[sz]["epX"], vX)
                    maxs14[sz]["epX"] = max(maxs14[sz]["epX"], vX)
                    mins14[sz]["cepX"] = min(mins14[sz]["cepX"], min(val7(z, sz) for rr in mm(cp, X0k) for z in rr))
                    ok14_hodge = ok14_hodge and min(val7(z, sz) for rr in X0 for z in rr) == -1
                ok14_hodge = ok14_hodge and mdet(X0) == ONE7
                C = mm(mm(B, Ez), A)
                Y0 = mm(Dg, C)
                Y0i = [[Y0[1][1], -Y0[0][1]], [-Y0[1][0], Y0[0][0]]]
                ok14_C = ok14_C and mdet(C) == ONE7 and all(q.denominator == 1 for rr in C for z in rr
                                                            for q in z.coords()) and \
                    all(q.denominator == 1 for rr in Y0i for z in rr for q in (z * PI7).coords())
check(ok14_tr, "level 14, letters 3 and 5, sixteen third turns, twelve unit momenta modulo 28 (384 cases): the "
               "return Phi^6 has trace -5/8 and determinant 1, the characteristic polynomial of level 7's return")
check(ok14_hodge, "each step has determinant 1 and least valuation -1 at both places over 2 (Hodge slopes -1/2, 1/2 "
                  "per step); with the Newton slopes -3, 3 of (-5 +- sqrt -231)/16, level 14 is ordinary at both")
check(ok14_S, "S = (16 Phi^6 + 5)/sqrt(-231) has S^2 = 1 and F E_z(m) sigma_b(S) = S F E_z(m) in all 384 cases")
for sz, nm in ((1, "P+"), (-1, "P-")):
    say("   level 14 at (%s, p): min v(e_p) %d, v(e_p F E_z(m)) from %d to %d, min v((1 - e_p) F E_z(m)) %d" % (
        nm, mins14[sz]["ep"], mins14[sz]["epX"], maxs14[sz]["epX"], mins14[sz]["cepX"]))
check(all(mins14[sz]["ep"] >= 0 and mins14[sz]["epX"] == 1 and maxs14[sz]["epX"] == 1 and mins14[sz]["cepX"] >= -1
          for sz in (1, -1)),
      "at both places (P+-, p), e_p is integral, e_p F E_z(m) has valuation exactly 1 and (1 - e_p) F E_z(m) at least "
      "-1 (both letters, sixteen turns, six momenta below 14): the closed form is a lift canonical at both places")
check(ok14_C, "Proposition 9.18's factors at level 14: C = B E_z(m) A has determinant 1 and entries in Z[zeta_28], "
              "and pi Y0^-1 is integral, so the local-global theorem applies with R14 = Z[zeta_7, i][1/7], whose two "
              "places over 2 are those of level 7")

# complex conjugation at levels 7 and 14 (zeta_7 -> zeta_7^-1, i -> -i) also carries each walk to Q (walk) Q^-1
Q7, Q7i = [[ZERO7, ONE7], [-ONE7, ZERO7]], [[ZERO7, -ONE7], [ONE7, ZERO7]]
ETA7 = -E7.zeta(4)


def eta7(m):
    m %= 14
    r = ONE7
    for _ in range(m):
        r = r * ETA7
    return r


ok_i7 = True
for ti, TU in enumerate(TURNS):
    F, A, B, Dg = turn_in(TU, E7)
    for m in [m for m in range(1, 14) if m != 7]:
        X0 = mm(F, [[eta7(-m), ZERO7], [ZERO7, eta7(m)]])
        ok_i7 = ok_i7 and meq(mmap(X0, lambda z: z.sigma(6).ibar()), mm(mm(Q7, X0), Q7i))
    for m in U28:
        X0 = mm(F, [[eta14(-m), ZERO7], [ZERO7, eta14(m)]])
        ok_i7 = ok_i7 and meq(mmap(X0, lambda z: z.sigma(6).ibar()), mm(mm(Q7, X0), Q7i))
check(ok_i7 and all(pow(2, j, 7) != 6 for j in range(3)),
      "at levels 7 and 14 complex conjugation carries each walk F E_z(m) to Q F E_z(m) Q^-1 (sixteen turns, all unit "
      "momenta), sends pi to pi-bar, and exchanges the two places over 2 (6 = -1 is not a power of 2 modulo 7)")

say("\nFAILURES: %d" % len(FAILS))
for f_ in FAILS:
    say("  FAILED:", f_)
say("runtime %.1f s" % (time.time() - T0))
