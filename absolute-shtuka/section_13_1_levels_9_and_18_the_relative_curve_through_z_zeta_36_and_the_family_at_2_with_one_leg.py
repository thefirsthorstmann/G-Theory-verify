"""26 December 2026. Level 9 for the leg space.  The ring Z[zeta_36], its one place over 2, and
the identities and integrality statements from which the family at 2 is built for the letters 2 and 5 at level 9, with
the same checks at level 18 for the letters 11 and 5.

Builds on: version 8 of the paper, Propositions 9.1, 9.3, 9.18'' and Remark 9.26 (the canonical lift at levels 9 and 18),
Definition 13.1.57 to Proposition 13.1.61 (the letter 3 at level 7).  Nothing is imported from the paper's programs or
from earlier programs; the arithmetic is written again here.

Model.  K = Q(zeta_36), z = zeta_36, z^12 = z^6 - 1; i = z^9, zeta_9 = z^4, pi = 1 + i.  K' = K(omega), omega^2 = -255.
sigma_a: z -> z^a.  The letters, extended so that they fix i and omega: at level 9 the letter 2 is sigma_29 and the
letter 5 is sigma_5; at level 18 the letter 11 is sigma_29 and the letter 5 is sigma_5.  The sixteen third-turn matrices
F = (a + i(b sx + c sy + d sz))/2 with signs a, b, c, d.  A crossing is Y = F E_z(m), E_z(m) = diag(eta^-m, eta^m), with
eta = zeta_18 = z^2 and m modulo 18 prime to 3 at level 9, and eta = z and m a unit modulo 36 at level 18.  For a letter
s: V = Y s(Y) s^2(Y) s^3(Y) s^4(Y) s^5(Y), S = (16 V - 1)/omega, e+- = (1 +- S)/2.
The place over 2: O_2 = Z[zeta_36] (x) Z_2 = W(F_64)[i], W(F_64) = Z_2[x]/(x^6 + x^3 + 1), zeta_9 -> x, z -> i x^7,
omega -> rho, the square root of -255 in Z_2 with rho = -1 modulo 128; all 2-adic quantities modulo 2^NP, and
v_pi(A + B i) = min(2 v_2(A - B), 2 v_2(B) + 1).

Pinned, all exact (integers and fractions in K and K'; the 2-adic valuations read below the working precision):
- Part 0, the ring and its place: x^6 + x^3 + 1 is irreducible over F_2 and Phi_36 = (x^6 + x^3 + 1)^2 modulo 2, so
  Z[zeta_36] has one prime over 2, with e = 2 and f = 6; the norm of pi is 2^6 and pi(1 - i) = 2; 2 has order 6 modulo
  9; sigma_29 and sigma_5 fix i, are inverse to each other, have order 6, and sigma_5^5 = sigma_29; sigma_29 raises
  zeta_9 to its square; (1 + 2 zeta_9^3)^2 = -3 and sigma_29 negates it; v_2(1 + rho) = 7 and v_2(1 - rho) = 1;
  the embedding z -> i x^7 is a ring map (the image of z satisfies z^12 - z^6 + 1 = 0) and carries sigma_29 to the
  Frobenius x -> x^2 of W(F_64).
- Part A, for every crossing at level 9 with the letter 2 (16 x 12 = 192) and with the letter 5 (192): det Y = 1;
  pi Y and pi Y^-1 have entries in Z[zeta_36] and Y is not integral at 2; tr V = 1/8 and det V = 1; Y s(V) = V Y;
  S^2 = 1; e+ + e- = 1, e+ e- = 0, tr e+- = 1; Y s(e+-) = e+- Y; with rho the four matrices e+ Y/pi, pi e- Y,
  pi Y^-1 e+ and Y^-1 e-/pi are integral at 2, and so are e+ and e-; each of pi e- Y and pi Y^-1 e+ has an entry that
  is a unit at 2; with -rho the four matrices are not all integral; e+ = (e+ Y/pi)(pi Y^-1).
- Part B, the letter 5 at level 9 through the inverse twist: for Y' = sigma_29(Y)^-1, Y' sigma_29(Y) = 1;
  V' = (Y' sigma_29)^6 equals V^-1; S' = -S; the four matrices for (Y', e'+- = e-+) are integral at 2 with the same
  rho; Y' sigma_29(e'+-) = e'+- Y'; X'(t) = sigma_29(X(t))^-1 for central t, where X(t) = (t e+ + e-/t) Y; and for
  the five crossings of Phi^5: X(t1) s(X)(t2) ... s^4(X)(t5) = (c e+ + e-/c) Q5 with c = t1...t5, Q5 = V Y',
  Q5 sigma_29(e+-) = e+- Q5, and e+ Q5/pi^5, pi^5 e- Q5 integral at 2.
- Part C, the change of generator: (al e+ + e-/al)(c e+ + e-/c) Y = (v c e+ + e-/(v c)) Y (be s(e+) + s(e-)/be)
  holds for al = v be at two samples of central scalars, and fails for al different from v be.
- Part D, level 18, letters 11 and 5 (192 crossings each): the statements of Part A with Phi^6 in place of V.
- Negative controls: the integrality test rejects Y, and rejects the four matrices at -rho.

READING, open (may or may not be physics in terms of our current understanding): none is made here.
"""
import sys
import time
from fractions import Fraction as Fr
from itertools import product
from math import gcd

T0 = time.time()
FAILS = []
NCHECK = [0]


def say(*a):
    print(" ".join(str(x) for x in a))
    sys.stdout.flush()


def check(c, label):
    NCHECK[0] += 1
    say(("PASS  " if c else "FAIL  ") + label)
    if not c:
        FAILS.append(label)


# ------------------------------------------------------------------ K = Q(zeta_36), integer numerators over one denominator
def red36(c):
    """reduce a coefficient list of powers of z modulo z^12 - z^6 + 1"""
    c = list(c)
    for k in range(len(c) - 1, 11, -1):
        t = c[k]
        if t:
            c[k - 6] += t
            c[k - 12] -= t
            c[k] = 0
    c = c[:12] + [0] * max(0, 12 - len(c))
    return c


def norm_el(n, d):
    g = d
    for x in n:
        g = gcd(g, x)
        if g == 1:
            break
    if g > 1:
        n = [x // g for x in n]
        d //= g
    return (tuple(n), d)


def el(coeffs, d=1):
    return norm_el(red36(coeffs), d)


def zpow(j):
    j %= 36
    c = [0] * 36
    c[j] = 1
    return el(c)


ZERO = el([0])
ONE = el([1])


def rat(q):
    q = Fr(q)
    return el([q.numerator], q.denominator)


def add(a, b):
    (an, ad), (bn, bd) = a, b
    return norm_el([x * bd + y * ad for x, y in zip(an, bn)], ad * bd)


def neg(a):
    return (tuple(-x for x in a[0]), a[1])


def sub(a, b):
    return add(a, neg(b))


def mul(a, b):
    (an, ad), (bn, bd) = a, b
    c = [0] * 23
    for p, x in enumerate(an):
        if x:
            for q, y in enumerate(bn):
                if y:
                    c[p + q] += x * y
    return norm_el(red36(c), ad * bd)


def scale(a, q):
    q = Fr(q)
    return norm_el([x * q.numerator for x in a[0]], a[1] * q.denominator)


def sig(a, t):
    c = [0] * 36
    for j, x in enumerate(a[0]):
        if x:
            c[(t * j) % 36] += x
    return norm_el(red36(c), a[1])


def is_zero(a):
    return all(x == 0 for x in a[0])


def eq(a, b):
    return is_zero(sub(a, b))


I_ = zpow(9)
PI = add(ONE, I_)
PIINV = scale(sub(ONE, I_), Fr(1, 2))        # 1/pi = (1 - i)/2


def gauss(x, y):
    return add(rat(x), scale(I_, y))


# ------------------------------------------------------------------ K' = K(omega), omega^2 = -255
W2 = -255


def kmk(x, y=None):
    return (x, y if y is not None else ZERO)


def kadd(a, b):
    return (add(a[0], b[0]), add(a[1], b[1]))


def kneg(a):
    return (neg(a[0]), neg(a[1]))


def ksub(a, b):
    return kadd(a, kneg(b))


def kmul(a, b):
    return (add(mul(a[0], b[0]), scale(mul(a[1], b[1]), W2)), add(mul(a[0], b[1]), mul(a[1], b[0])))


def ksig(a, t):
    """the letter extended to K' so that it fixes omega"""
    return (sig(a[0], t), sig(a[1], t))


def kconj(a):
    """omega -> -omega"""
    return (a[0], neg(a[1]))


def kis_zero(a):
    return is_zero(a[0]) and is_zero(a[1])


KONE, KZERO = kmk(ONE), kmk(ZERO)
OMEGA_INV = (ZERO, rat(Fr(-1, 255)))          # 1/omega = -omega/255


# ------------------------------------------------------------------ 2 x 2 matrices over K'
def M(a, b, c, d):
    return ((a, b), (c, d))


def mmul(P, Q):
    return tuple(tuple(kadd(kmul(P[r][0], Q[0][c]), kmul(P[r][1], Q[1][c])) for c in range(2)) for r in range(2))


def madd(P, Q):
    return tuple(tuple(kadd(P[r][c], Q[r][c]) for c in range(2)) for r in range(2))


def msub(P, Q):
    return tuple(tuple(ksub(P[r][c], Q[r][c]) for c in range(2)) for r in range(2))


def msc(P, z):
    return tuple(tuple(kmul(P[r][c], z) for c in range(2)) for r in range(2))


def msig(P, t):
    return tuple(tuple(ksig(P[r][c], t) for c in range(2)) for r in range(2))


def mconj(P):
    return tuple(tuple(kconj(P[r][c]) for c in range(2)) for r in range(2))


def meq(P, Q):
    return all(kis_zero(ksub(P[r][c], Q[r][c])) for r in range(2) for c in range(2))


def mdet(P):
    return ksub(kmul(P[0][0], P[1][1]), kmul(P[0][1], P[1][0]))


def mtr(P):
    return kadd(P[0][0], P[1][1])


def madj(P):
    """the adjugate; the inverse when det = 1"""
    return M(P[1][1], kneg(P[0][1]), kneg(P[1][0]), P[0][0])


ID = M(KONE, KZERO, KZERO, KONE)


def in_K(P):
    return all(is_zero(P[r][c][1]) for r in range(2) for c in range(2))


def integral_global(P):
    """entries in Z[zeta_36] (for a matrix with entries in K)"""
    return in_K(P) and all(P[r][c][0][1] == 1 for r in range(2) for c in range(2))


def den_is_power_of_two(P):
    for r in range(2):
        for c in range(2):
            d = P[r][c][0][1]
            if d & (d - 1):
                return False
    return in_K(P)


# ------------------------------------------------------------------ the place over 2: W(F_64)[i] modulo 2^NP
NP = 120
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
    for p in range(6):
        if a[p]:
            for q in range(6):
                if b[q]:
                    c[p + q] += a[p] * b[q]
    return w_red(c)


def w_add(a, b):
    return tuple((x + y) % MOD for x, y in zip(a, b))


def w_sub(a, b):
    return tuple((x - y) % MOD for x, y in zip(a, b))


def w_sc(a, n):
    return tuple((x * n) % MOD for x in a)


W0 = (0,) * 6
W1 = (1, 0, 0, 0, 0, 0)
WX = (0, 1, 0, 0, 0, 0)


def w_pow(a, n):
    r = W1
    while n:
        if n & 1:
            r = w_mul(r, a)
        a = w_mul(a, a)
        n >>= 1
    return r


def w_frob(a):
    c = [0] * 11
    for j in range(6):
        c[2 * j] += a[j]
    return w_red(c)


# W[i]: pairs (A, B) = A + B i
def wi_mul(p, q):
    return (w_sub(w_mul(p[0], q[0]), w_mul(p[1], q[1])), w_add(w_mul(p[0], q[1]), w_mul(p[1], q[0])))


def wi_add(p, q):
    return (w_add(p[0], q[0]), w_add(p[1], q[1]))


def wi_sc(p, n):
    return (w_sc(p[0], n), w_sc(p[1], n))


WI1 = (W1, W0)
WII = (W0, W1)
ZIMG = wi_mul(WII, (w_pow(WX, 7), W0))          # z -> i x^7
ZPOW = [WI1]
for _ in range(11):
    ZPOW.append(wi_mul(ZPOW[-1], ZIMG))


def v2int(n):
    n %= MOD
    if n == 0:
        return NP
    return (n & -n).bit_length() - 1


def v2w(a):
    return min(v2int(x) for x in a)


def sqrt_m255():
    """the square root of -255 in Z_2 that is -1 modulo 128, modulo 2^(NP + 1)"""
    r, k = -1, 8                       # r^2 = 1 = -255 modulo 2^8
    while k < NP + 2:
        if (r * r + 255) % (1 << (k + 1)):
            r += 1 << (k - 1)
        k += 1
    assert (r * r + 255) % (1 << (NP + 2)) == 0 and (r + 1) % 128 == 0
    return r % (1 << (NP + 1))


RHO = sqrt_m255()


def emb_K(a):
    """a in K -> (A + B i, k) with a = 2^-k (A + B i) at the place over 2"""
    n, d = a
    k = (d & -d).bit_length() - 1
    odd = d >> k
    inv = pow(odd, -1, MOD)
    acc = (W0, W0)
    for j, x in enumerate(n):
        if x:
            acc = wi_add(acc, wi_sc(ZPOW[j], (x * inv) % MOD))
    return acc, k


def emb(a, rho):
    """a = x + y omega in K' -> (A + B i, k), with omega -> rho"""
    (p, kp), (q, kq) = emb_K(a[0]), emb_K(a[1])
    k = max(kp, kq)
    p = wi_sc(p, 1 << (k - kp))
    q = wi_sc(q, ((1 << (k - kq)) * rho) % MOD)
    return wi_add(p, q), k


def vpi(a, rho):
    """the valuation at the place over 2, in units of pi"""
    (A, B), k = emb(a, rho)
    return min(2 * v2w(w_sub(A, B)), 2 * v2w(B) + 1) - 2 * k


def mval(P, rho):
    return min(vpi(P[r][c], rho) for r in range(2) for c in range(2))


VCAP = 2 * (NP - 30)                 # a valuation above this is not read


# ------------------------------------------------------------------ the third turns and the crossings
def third_turns():
    out = []
    for a, b, c, d in product((1, -1), repeat=4):
        h = Fr(1, 2)
        F = M(kmk(gauss(h * a, h * d)), kmk(gauss(h * c, h * b)), kmk(gauss(-h * c, h * b)), kmk(gauss(h * a, -h * d)))
        out.append(((a, b, c, d), F))
    return out


TURNS = third_turns()
KPI, KPIINV = kmk(PI), kmk(PIINV)


def Ez(eta_exp, m):
    return M(kmk(zpow(-eta_exp * m)), KZERO, KZERO, kmk(zpow(eta_exp * m)))


def step6(Y, t):
    V, Yk = Y, Y
    for _ in range(5):
        Yk = msig(Yk, t)
        V = mmul(V, Yk)
    return V


def idempotents(V):
    S = msc(msub(msc(V, kmk(rat(16))), ID), OMEGA_INV)
    ep = msc(madd(ID, S), kmk(rat(Fr(1, 2))))
    em = msc(msub(ID, S), kmk(rat(Fr(1, 2))))
    return S, ep, em


def four(Y, ep, em):
    Yi = madj(Y)
    return [msc(mmul(ep, Y), KPIINV), msc(mmul(em, Y), KPI), msc(mmul(Yi, ep), KPI), msc(mmul(Yi, em), KPIINV)]


def X_of(t, ep, em, Y):
    """X = (t e+ + e-/t) Y for a central scalar t in Q(i), given as a pair of fractions"""
    tk = kmk(gauss(*t))
    n = t[0] * t[0] + t[1] * t[1]
    tinv = kmk(gauss(Fr(t[0]) / n, -Fr(t[1]) / n))
    return mmul(madd(msc(ep, tk), msc(em, tinv)), Y)


# ================================================================== Part 0
say("Part 0: the ring Z[zeta_36] and its place over 2")


def f2_mulmod(a, b, f, deg):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a >> deg & 1:
            a ^= f
    return r


F9 = 0b1001001                                   # x^6 + x^3 + 1
# irreducible of degree 6 over F_2: x^(2^6) = x modulo f, and gcd(x^(2^k) - x, f) = 1 for k = 2 and 3


def f2_polygcd(a, b):
    while b:
        while a and a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length() - b.bit_length())
        a, b = b, a
    return a


xs = [0b10]
for _ in range(6):
    xs.append(f2_mulmod(xs[-1], xs[-1], F9, 6))
check(xs[6] == 0b10 and f2_polygcd(F9, xs[1] ^ 0b10) == 1 and f2_polygcd(F9, xs[2] ^ 0b10) == 1
      and f2_polygcd(F9, xs[3] ^ 0b10) == 1,
      "0.1 x^6 + x^3 + 1 is irreducible over F_2 (x^64 = x, and no common factor with x^2 - x, x^4 - x, x^8 - x)")
# Phi_36 = x^12 - x^6 + 1 = (x^6 + x^3 + 1)^2 modulo 2
sq = 0
for p in range(7):
    if F9 >> p & 1:
        for q in range(7):
            if F9 >> q & 1:
                sq ^= 1 << (p + q)
check(sq == (1 << 12 | 1 << 6 | 1), "0.2 Phi_36 = x^12 - x^6 + 1 is (x^6 + x^3 + 1)^2 modulo 2: one prime over 2, e = 2, f = 6")
check(sorted(pow(2, k, 9) for k in range(1, 7)) == [1, 2, 4, 5, 7, 8] and pow(2, 6, 9) == 1 and pow(2, 3, 9) != 1
      and pow(2, 2, 9) != 1, "0.3 2 has order 6 modulo 9")
nrm = ONE
units36 = [a for a in range(36) if gcd(a, 36) == 1]
for a in units36:
    nrm = mul(nrm, sig(PI, a))
check(len(units36) == 12 and eq(nrm, rat(64)) and eq(mul(PI, sub(ONE, I_)), rat(2)) and eq(mul(PI, PI), scale(I_, 2)),
      "0.4 the norm of pi = 1 + i is 2^6, pi (1 - i) = 2 and pi^2 = 2i: (2) = (pi)^2 and Z[zeta_36]/(pi) has 64 elements")
check(eq(mul(PI, PIINV), ONE), "0.5 1/pi = (1 - i)/2")
check(eq(sig(I_, 29), I_) and eq(sig(I_, 5), I_) and (29 * 5) % 36 == 1 and pow(29, 6, 36) == 1 and pow(29, 2, 36) != 1
      and pow(29, 3, 36) != 1 and pow(5, 6, 36) == 1 and pow(5, 2, 36) != 1 and pow(5, 3, 36) != 1 and pow(5, 5, 36) == 29
      and 29 % 9 == 2 and 5 % 9 == 5 and 29 % 18 == 11,
      "0.6 sigma_29 and sigma_5 fix i, are inverse to each other, have order 6, sigma_5^5 = sigma_29; 29 = 2 mod 9 = 11 mod 18")
Z9 = zpow(4)
check(eq(sig(Z9, 29), mul(Z9, Z9)) and eq(sig(Z9, 5), zpow(20)), "0.7 sigma_29(zeta_9) = zeta_9^2 and sigma_5(zeta_9) = zeta_9^5")
R3 = add(ONE, scale(zpow(12), 2))
check(eq(mul(R3, R3), rat(-3)) and eq(sig(R3, 29), neg(R3)) and eq(sig(R3, 5), neg(R3)),
      "0.8 (1 + 2 zeta_9^3)^2 = -3, and the letters 2 and 5 negate this square root of -3")
check((RHO * RHO + 255) % MOD == 0 and (RHO + 1) % 128 == 0 and v2int(1 + RHO) == 7 and v2int(1 - RHO) == 1,
      "0.9 rho^2 = -255 in Z_2, rho = -1 modulo 128, v_2(1 + rho) = 7 and v_2(1 - rho) = 1")
z12 = ZPOW[11]
z12 = wi_mul(z12, ZIMG)
z6 = ZPOW[6]
check(wi_add(wi_add(z12, wi_sc(z6, MOD - 1)), WI1) == (W0, W0),
      "0.10 z -> i x^7 is a ring map from Z[zeta_36] to W(F_64)[i] (its image is a root of z^12 - z^6 + 1)")
ok = True
for j in range(12):
    lhs = emb_K(sig(zpow(j), 29))[0]
    A, B = ZPOW[j]
    ok = ok and lhs == (w_frob(A), w_frob(B))
check(ok, "0.11 the embedding carries sigma_29 to the Frobenius x -> x^2 of W(F_64), with i fixed")
check(vpi(kmk(PI), RHO) == 1 and vpi(kmk(rat(2)), RHO) == 2 and vpi(kmk(R3), RHO) == 0 and vpi((ZERO, ONE), RHO) == 0,
      "0.12 v_pi(pi) = 1, v_pi(2) = 2, and sqrt(-3) and omega are units at the place over 2")
say("      elapsed %.1f s" % (time.time() - T0))


# ================================================================== Parts A and D
def run_level(tag, eta_exp, momenta, letters, do_inverse_twist):
    """tag: '9' or '18'; letters: list of (name, t); returns dict of data for later parts"""
    keep = {}
    for name, t in letters:
        cnt = dict(n=0, det=0, glob=0, notint=0, trV=0, comm=0, S2=0, idem=0, ecomm=0, four=0, eint=0, exact=0,
                   other=0, fact=0, vmin=[], inv=0)
        for (sg, F) in TURNS:
            for m in momenta:
                Y = mmul(F, Ez(eta_exp, m))
                Yi = madj(Y)
                cnt["n"] += 1
                cnt["det"] += kis_zero(ksub(mdet(Y), KONE))
                cnt["glob"] += (integral_global(msc(Y, KPI)) and integral_global(msc(Yi, KPI))
                                and den_is_power_of_two(Y))
                cnt["notint"] += (mval(Y, RHO) == -1 and not integral_global(Y))
                V = step6(Y, t)
                cnt["trV"] += (kis_zero(ksub(mtr(V), kmk(rat(Fr(1, 8))))) and kis_zero(ksub(mdet(V), KONE)) and in_K(V))
                cnt["comm"] += meq(mmul(Y, msig(V, t)), mmul(V, Y))
                S, ep, em = idempotents(V)
                cnt["S2"] += meq(mmul(S, S), ID)
                cnt["idem"] += (meq(madd(ep, em), ID) and meq(mmul(ep, em), msub(ID, ID))
                                and kis_zero(ksub(mtr(ep), KONE)) and kis_zero(ksub(mtr(em), KONE))
                                and kis_zero(mdet(ep)) and kis_zero(mdet(em)))
                cnt["ecomm"] += (meq(mmul(Y, msig(ep, t)), mmul(ep, Y)) and meq(mmul(Y, msig(em, t)), mmul(em, Y)))
                fm = four(Y, ep, em)
                vals = [mval(P, RHO) for P in fm]
                cnt["four"] += all(0 <= v <= VCAP for v in vals)
                cnt["vmin"].append(tuple(vals))
                cnt["eint"] += (0 <= mval(ep, RHO) <= VCAP and 0 <= mval(em, RHO) <= VCAP)
                cnt["exact"] += (vals[1] == 0 and vals[2] == 0)
                vals_other = [mval(P, (-RHO) % MOD) for P in fm]
                cnt["other"] += (min(vals_other) < 0)
                cnt["fact"] += meq(ep, mmul(fm[0], msc(Yi, KPI)))
                keep[(name, sg, m)] = (Y, V, S, ep, em)
        n = cnt["n"]
        L = "level %s, letter %s, %d crossings: " % (tag, name, n)
        check(cnt["det"] == n, L + "det Y = 1")
        check(cnt["glob"] == n, L + "pi Y and pi Y^-1 have entries in Z[zeta_36], and the denominators of Y are powers of 2")
        check(cnt["notint"] == n, L + "Y is not integral at 2 (least valuation -1)")
        check(cnt["trV"] == n, L + "the six-step product has trace 1/8 and determinant 1, with entries in Q(zeta_36)")
        check(cnt["comm"] == n, L + "Y s(V) = V Y")
        check(cnt["S2"] == n, L + "S^2 = 1 for S = (16 V - 1)/omega")
        check(cnt["idem"] == n, L + "e+ + e- = 1, e+ e- = 0, tr e+- = 1, det e+- = 0")
        check(cnt["ecomm"] == n, L + "Y s(e+-) = e+- Y, the letter fixing omega")
        check(cnt["four"] == n, L + "e+ Y/pi, pi e- Y, pi Y^-1 e+ and Y^-1 e-/pi are integral at 2 for rho = -1 mod 128")
        check(cnt["eint"] == n, L + "e+ and e- are integral at 2 for rho")
        check(cnt["exact"] == n, L + "pi e- Y and pi Y^-1 e+ each have an entry that is a unit at 2")
        check(cnt["other"] == n, L + "with -rho in place of rho the four matrices are not all integral")
        check(cnt["fact"] == n, L + "e+ = (e+ Y/pi)(pi Y^-1)")
        say("      distinct valuation patterns of the four matrices at rho: %s" % sorted(set(cnt["vmin"])))
        say("      elapsed %.1f s" % (time.time() - T0))
    return keep


M9 = [m for m in range(1, 18) if m % 3]
say("Part A: level 9, letters 2 (sigma_29) and 5 (sigma_5), 16 third turns, 12 momenta modulo 18")
KEEP9 = run_level("9", 2, M9, [("2", 29), ("5", 5)], True)

# ================================================================== Part B
say("Part B: the letter 5 at level 9 through the inverse twist, and the five crossings of Phi^5")
TS = [(Fr(3), Fr(0)), (Fr(1, 5), Fr(2)), (Fr(-2, 7), Fr(1, 3)), (Fr(5), Fr(-1)), (Fr(1), Fr(4, 3))]
cnt = dict(n=0, inv=0, vinv=0, sneg=0, four=0, ecomm=0, exact=0, xinv=0, five=0, q5=0, q5comm=0, q5int=0, xdet=0)
for (sg, F) in TURNS:
    for m in M9:
        Y, V, S, ep, em = KEEP9[("5", sg, m)]
        cnt["n"] += 1
        Yp = madj(msig(Y, 29))                              # Y' = sigma_29(Y)^-1
        cnt["inv"] += meq(mmul(Yp, msig(Y, 29)), ID)
        Vp = step6(Yp, 29)
        cnt["vinv"] += meq(mmul(Vp, V), ID)
        Sp, epp, emp = idempotents(Vp)
        cnt["sneg"] += (meq(Sp, msc(S, kmk(rat(-1)))) and meq(epp, em) and meq(emp, ep))
        fm = four(Yp, epp, emp)
        vals = [mval(P, RHO) for P in fm]
        cnt["four"] += all(0 <= v <= VCAP for v in vals)
        cnt["exact"] += (vals[1] == 0 and vals[2] == 0)
        cnt["ecomm"] += (meq(mmul(Yp, msig(epp, 29)), mmul(epp, Yp)) and meq(mmul(Yp, msig(emp, 29)), mmul(emp, Yp)))
        t = TS[cnt["n"] % len(TS)]
        X = X_of(t, ep, em, Y)
        Xp = X_of(t, epp, emp, Yp)
        cnt["xdet"] += (kis_zero(ksub(mdet(X), KONE)) and kis_zero(ksub(mdet(Xp), KONE))
                        and meq(X_of((Fr(1), Fr(0)), ep, em, Y), Y))
        cnt["xinv"] += meq(mmul(Xp, msig(X, 29)), ID)
        # the five crossings of Phi^5 = Q5 sigma_29, Q5 = Y s(Y) s^2(Y) s^3(Y) s^4(Y), s = sigma_5
        Q5, Yk = Y, Y
        prod5, c = X_of(TS[0], ep, em, Y), kmk(gauss(*TS[0]))
        epk, emk = ep, em
        for k in range(1, 5):
            Yk = msig(Yk, 5)
            epk, emk = msig(epk, 5), msig(emk, 5)
            Q5 = mmul(Q5, Yk)
            prod5 = mmul(prod5, X_of(TS[k], epk, emk, Yk))
            c = kmul(c, kmk(gauss(*TS[k])))
        cnt["q5"] += meq(Q5, mmul(V, Yp))
        cnt["q5comm"] += (meq(mmul(Q5, msig(ep, 29)), mmul(ep, Q5)) and meq(mmul(Q5, msig(em, 29)), mmul(em, Q5)))
        # c e+ + e-/c with 1/c computed from the norm in Q(i)
        cr, ci = Fr(1), Fr(0)
        for k in range(5):
            a_, b_ = TS[k]
            cr, ci = cr * a_ - ci * b_, cr * b_ + ci * a_
        ncn = cr * cr + ci * ci
        cinv = kmk(gauss(cr / ncn, -ci / ncn))
        cnt["five"] += (meq(prod5, mmul(madd(msc(ep, c), msc(em, cinv)), Q5)) and kis_zero(ksub(kmul(c, cinv), KONE)))
        p5 = kmk(mul(mul(PI, PI), mul(mul(PI, PI), PI)))
        p5inv = kmk(mul(mul(PIINV, PIINV), mul(mul(PIINV, PIINV), PIINV)))
        Q5i = madj(Q5)
        v5 = [mval(msc(mmul(ep, Q5), p5inv), RHO), mval(msc(mmul(em, Q5), p5), RHO),
              mval(msc(mmul(Q5i, ep), p5), RHO), mval(msc(mmul(Q5i, em), p5inv), RHO)]
        cnt["q5int"] += all(0 <= v <= VCAP for v in v5)
n = cnt["n"]
L = "level 9, letter 5, %d crossings: " % n
check(cnt["inv"] == n, L + "Y' sigma_29(Y) = 1 for Y' = sigma_29(Y)^-1, so that (Y sigma_5)^-1 = Y' sigma_29")
check(cnt["vinv"] == n, L + "V' = (Y' sigma_29)^6 is the inverse of V")
check(cnt["sneg"] == n, L + "S' = -S, e'+ = e- and e'- = e+")
check(cnt["four"] == n, L + "e'+ Y'/pi, pi e'- Y', pi Y'^-1 e'+ and Y'^-1 e'-/pi are integral at 2 for the same rho")
check(cnt["exact"] == n, L + "pi e'- Y' and pi Y'^-1 e'+ each have an entry that is a unit at 2")
check(cnt["ecomm"] == n, L + "Y' sigma_29(e'+-) = e'+- Y'")
check(cnt["xdet"] == n, L + "det X(t) = det X'(t) = 1 and X(1) = Y")
check(cnt["xinv"] == n, L + "X'(t) sigma_29(X(t)) = 1 at central samples t: X' = sigma_29(X)^-1")
check(cnt["q5"] == n, L + "Q5 = Y s(Y) s^2(Y) s^3(Y) s^4(Y) equals V Y', so Phi^5 = V Phi^-1")
check(cnt["q5comm"] == n, L + "Q5 sigma_29(e+-) = e+- Q5")
check(cnt["five"] == n, L + "X(t1) s(X)(t2) s^2(X)(t3) s^3(X)(t4) s^4(X)(t5) = (c e+ + e-/c) Q5, c = t1 t2 t3 t4 t5")
check(cnt["q5int"] == n, L + "e+ Q5/pi^5, pi^5 e- Q5, pi^5 Q5^-1 e+ and Q5^-1 e-/pi^5 are integral at 2")
say("      elapsed %.1f s" % (time.time() - T0))

# ================================================================== Part C
say("Part C: the change of generator, at two samples of central scalars and one control")
SAMPLES = [(Fr(7), Fr(5), Fr(3)), (Fr(-2, 9), Fr(11, 4), Fr(13))]
cnt = dict(n=0, ok=0, ctl=0)
for name, t in [("2", 29), ("5", 5)]:
    for (sg, F) in TURNS:
        for m in M9:
            Y, V, S, ep, em = KEEP9[(name, sg, m)]
            if name == "5":                                 # the inverse twist, a twist with sigma_29
                Y = madj(msig(Y, 29))
                ep, em = em, ep
            tt = 29
            cnt["n"] += 1
            good, ctl = True, True
            for (c, v, be) in SAMPLES:
                for al, want in ((v * be, True), (v * be + 1, False)):
                    g = madd(msc(ep, kmk(rat(al))), msc(em, kmk(rat(1 / al))))
                    lhs = mmul(g, mmul(madd(msc(ep, kmk(rat(c))), msc(em, kmk(rat(1 / c)))), Y))
                    gphi = madd(msc(msig(ep, tt), kmk(rat(be))), msc(msig(em, tt), kmk(rat(1 / be))))
                    rhs = mmul(mmul(madd(msc(ep, kmk(rat(v * c))), msc(em, kmk(rat(1 / (v * c))))), Y), gphi)
                    if want:
                        good = good and meq(lhs, rhs)
                    else:
                        ctl = ctl and not meq(lhs, rhs)
            cnt["ok"] += good
            cnt["ctl"] += ctl
check(cnt["ok"] == cnt["n"] and cnt["n"] == 384,
      "level 9, both letters, 384 crossings: g_v X(xi) = X(v xi) phi_A(g_v) at two samples with alpha = v phi(alpha)")
check(cnt["ctl"] == cnt["n"], "level 9, both letters, 384 crossings: the identity fails when alpha is not v phi(alpha) (control)")
say("      elapsed %.1f s" % (time.time() - T0))

# ================================================================== Part D
M18 = [m for m in range(36) if gcd(m, 36) == 1]
say("Part D: level 18, letters 11 (sigma_29) and 5 (sigma_5), 16 third turns, 12 unit momenta modulo 36")
KEEP18 = run_level("18", 1, M18, [("11", 29), ("5", 5)], False)

# ================================================================== negative controls
say("Negative controls")
Y0 = mmul(TURNS[0][1], Ez(2, 1))
check(mval(Y0, RHO) < 0, "the integrality test rejects a crossing Y")
Y, V, S, ep, em = KEEP9[("2", TURNS[0][0], 1)]
check(min(mval(P, RHO) for P in four(Y, em, ep)) < 0, "the integrality test rejects the four matrices with e+ and e- exchanged")
check(not meq(mmul(Y, msig(ep, 5)), mmul(ep, Y)), "Y sigma_5(e+) = e+ Y fails for a crossing of the letter 2 (the letter matters)")

say("")
say("CHECKS: %d   FAILS: %d   elapsed %.1f s" % (NCHECK[0], len(FAILS), time.time() - T0))
for f in FAILS:
    say("  FAILED: " + f)
