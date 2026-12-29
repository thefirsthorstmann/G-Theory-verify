"""26 December 2026. At levels 9 and 18, for the letter 5, the displacement of the standard
lattice at the place over 2 under the two lifts of the structure at 2: the inverse twist Phi^-1 (the lift k = -1) and
the fifth power Phi^5 (the lift k = 5), and under the step Phi^6.

Builds on: version 8 of the paper, Definition 4.1 (the structure at p is Phi^k, with the least displacement taken over
the lifts of k), Propositions 9.2 and 9.3, Lemma 9.5 and Corollary 9.6; section_13_1_levels_9_and_18_the_relative_curve_through_z_zeta_36_and_the_family_at_2_with_one_leg, whose arithmetic and
definitions are copied here line for line (lines 49 to 63 and 66 to 459 of that program).  Nothing is imported.

Model.  As in that program.  For a crossing Y = F E_z(m) with the letter 5 (sigma_5; its inverse is sigma_29, the
Frobenius at 2): Phi = Y sigma_5; Phi^-1 = Y' sigma_29 with Y' = sigma_29(Y)^-1; Phi^5 = Q5 sigma_29 with
Q5 = Y sigma_5(Y) sigma_5^2(Y) sigma_5^3(Y) sigma_5^4(Y); Phi^6 = V.  A semilinear map g sigma carries the standard
lattice O_2^2 to g O_2^2.  For g of determinant 1 whose entries have least valuation -a at the place over 2, in units
of pi, the elementary divisors of g are pi^-a and pi^a, and the distance from the standard lattice to its image is
2a in the tree; one coroot is a distance of 2.

Pinned, all exact (the 2-adic valuations read below the working precision), in each of the 192 crossings at each level:
- det Y' = 1 and the least valuation of the entries of Y' is -1: Phi^-1 moves the standard lattice by one coroot;
- det Q5 = 1, Q5 = V Y', and the least valuation of the entries of Q5 is -5: Phi^5 moves it by five coroots;
- the least valuation of the entries of V is -6: the step moves it by six coroots, the eigenvalue gap of
  Proposition 9.3;
- pi^5 e- Q5 and pi^5 Q5^-1 e+ each have an entry that is a unit at 2, and e+ Q5/pi^5 and Q5^-1 e-/pi^5 are integral.
- Control: the valuation routine gives +1 for pi, +2 for 2 and -5 for pi^-5.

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


# ================================================================== the displacements
def kpow(a, n):
    r = KONE
    for _ in range(n):
        r = kmul(r, a)
    return r


KPI5, KPIINV5 = kpow(KPI, 5), kpow(KPIINV, 5)
say("Control")
check(vpi(KPI, RHO) == 1 and vpi(kmk(rat(2)), RHO) == 2 and vpi(KPIINV5, RHO) == -5 and kis_zero(ksub(kmul(KPI5, KPIINV5), KONE)),
      "the valuation at the place over 2 is 1 at pi, 2 at 2 and -5 at pi^-5")


def run(tag, eta_exp, momenta):
    n = 0
    c = dict(Yp=0, Q5=0, detQ=0, V=0, rel=0, unit=0, integ=0)
    pat = set()
    for sg, Fm in TURNS:
        for m in momenta:
            n += 1
            Y = mmul(Fm, Ez(eta_exp, m))
            Yp = madj(msig(Y, 29))                      # Y' = sigma_29(Y)^-1, since det Y = 1
            Q5, Yk = Y, Y
            for _ in range(4):
                Yk = msig(Yk, 5)
                Q5 = mmul(Q5, Yk)
            V = mmul(Q5, msig(Yk, 5))                   # V = Q5 sigma_5^5(Y)
            S, ep, em = idempotents(V)
            vY, vQ, vV = mval(Yp, RHO), mval(Q5, RHO), mval(V, RHO)
            pat.add((vY, vQ, vV))
            c["Yp"] += (vY == -1 and kis_zero(ksub(mdet(Yp), KONE)) and meq(mmul(Yp, msig(Y, 29)), ID))
            c["detQ"] += kis_zero(ksub(mdet(Q5), KONE))
            c["Q5"] += (vQ == -5)
            c["V"] += (vV == -6 and meq(V, step6(Y, 5)))
            c["rel"] += meq(Q5, mmul(V, Yp))
            Q5i = madj(Q5)
            a1 = msc(mmul(ep, Q5), KPIINV5)             # e+ Q5 / pi^5
            a2 = msc(mmul(em, Q5), KPI5)                # pi^5 e- Q5
            a3 = msc(mmul(Q5i, ep), KPI5)               # pi^5 Q5^-1 e+
            a4 = msc(mmul(Q5i, em), KPIINV5)            # Q5^-1 e- / pi^5
            vals = [mval(P, RHO) for P in (a1, a2, a3, a4)]
            c["integ"] += all(0 <= v <= VCAP for v in vals)
            c["unit"] += (vals[1] == 0 and vals[2] == 0)
    L = "level %s, letter 5, %d crossings: " % (tag, n)
    check(n == 192 and c["Yp"] == n, L + "det Y' = 1 and the least valuation of Y' = sigma_29(Y)^-1 is -1 (Phi^-1: one coroot)")
    check(c["detQ"] == n and c["rel"] == n, L + "det Q5 = 1 and Q5 = V Y'")
    check(c["Q5"] == n, L + "the least valuation of Q5 is -5 (Phi^5: five coroots)")
    check(c["V"] == n, L + "the least valuation of the step V is -6 (six coroots), V the six-step product")
    check(c["integ"] == n, L + "e+ Q5/pi^5, pi^5 e- Q5, pi^5 Q5^-1 e+ and Q5^-1 e-/pi^5 are integral at 2")
    check(c["unit"] == n, L + "pi^5 e- Q5 and pi^5 Q5^-1 e+ each have an entry that is a unit at 2")
    say("      distinct triples (least valuation of Y', of Q5, of V): %s" % sorted(pat))
    say("      elapsed %.1f s" % (time.time() - T0))


M9 = [m for m in range(1, 18) if m % 3]
M18 = [m for m in range(36) if gcd(m, 36) == 1]
say("Level 9, the letter 5")
run("9", 2, M9)
say("Level 18, the letter 5")
run("18", 1, M18)

say("")
say("CHECKS: %d   FAILS: %d   elapsed %.1f s" % (NCHECK[0], len(FAILS), time.time() - T0))
for f in FAILS:
    say("  FAILED: " + f)
sys.exit(1 if FAILS else 0)
