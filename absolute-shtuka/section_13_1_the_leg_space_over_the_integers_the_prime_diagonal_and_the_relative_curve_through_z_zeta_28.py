"""The leg space over the integers: the prime diagonal, the datum's family at 2 glued to Z[zeta_28] at the infinity
end (a Milnor square), the Newton slopes that exclude the zero end, and the graph shifts of the first step of the
route (25-26 December 2026).

The question: the leg space over Z is left open by Propositions 13.1.45 to 13.1.47 of Section 13.1;
whether it can be constructed, or proved not to exist, or else which smallest statement remains
open, by which route, and what would settle it.

Builds on: Section 13.1 (Definition 13.1.1, Propositions 13.1.6, 13.1.10 and 13.1.15, Lemma 13.1.11, Remark 13.1.17,
Propositions 13.1.45 to 13.1.47); the program of Definition 13.1.8 (the arithmetic of Q(zeta_28), the sixteen third
turns, the walks, V, S = (16V + 5)/omega with omega^2 = -231) and the program of Propositions 13.1.45 to 13.1.47.

Pinned, all exact (Fractions in Q(zeta_28) and in Q(zeta_28, omega); sympy over GF(2); integers):
- A. For the 96 walks with the letter 3 (sigma_3 = sigma_17 on Q(zeta_28), which fixes i): Y = F E_z(m) and
  the two-step Q = Y sigma_17(Y) have determinant 1 and coordinates whose denominators are powers of 2; pi Y and
  2Q are integral, Y and pi Q are not 2-integral. So Q lies in GL_2(Z[zeta_28][1/2]): the datum is an
  isomorphism at every odd place, the places over 7 included, and it is modified over 2.
- B. e+- = (1 +- S)/2 satisfy e+ + e- = 1, e+ e- = 0, tr e+- = 1, det e+- = 0 and Y sigma_17(e+-) = e+- Y.
  For each walk exactly one of the two square roots of -231 in Z_2 makes the eight matrices e+ Y/pi, pi e- Y,
  pi Y^-1 e+, Y^-1 e-/pi, e+ Q/pi^2, pi^2 e- Q, pi^2 Q^-1 e+ and Q^-1 e-/pi^2 integral at 2; the other root
  exchanges e+ and e-. With that root, lambda X(u), lambda X(u)^-1, lambda1 lambda2 Z(u1, u2) and
  lambda1 lambda2 Z(u1, u2)^-1 have 2-integral polynomial entries, so the family has its legs at lambda = 0 only,
  and at u = 0 it is Y, respectively Q.
- C. Z[zeta_28]/(pi) = F_8 x F_8. 8V has characteristic polynomial w^2 + 5w + 64 and V = Q sigma_9(Q)
  sigma_9^2(Q) with sigma_9^3 = 1, for all 96 walks; so the eigenvalues of V have 2-adic valuations 3 and -3.
  Q sigma_9(e+-) = e+- Q.
- D. The nine geometric pairs over (P+, P-) lie three each on Gamma_3, Gamma_5 and Gamma_6. With P- identified
  with P+ by complex conjugation the Frobenius shifts are 2, 1 and 0 (Proposition 9.29's k = 2 and k = 1, and
  the mirror); relative to the base point (zeta, zeta^3) they differ from these by one constant; psi_2 x 1 maps
  Gamma_3 to Gamma_5 to Gamma_6 to Gamma_3 and lowers the shift by one.
- E. Two distinct primes below 100 satisfy a p + b q = 1; every odd residue is a unit modulo 2^n for n <= 16.
- F. alpha_N = prod_{k<N} phi^k(c), c = (1 - x1)(1 - x2), phi(x) = pi x^2, satisfies c phi(alpha_N) = alpha_{N+1}
  for N <= 4 (the identification near the infinity end).

READING, open (may or may not be physics in terms of our current understanding): none is made here.
"""

from fractions import Fraction as Fr
from itertools import product as iproduct

import sympy as sp

FAILS = []


def check(cond, label):
    print(("PASS  " if cond else "FAIL  ") + label)
    if not cond:
        FAILS.append(label)


# ---------------------------------- arithmetic of Q(zeta_28) (as in the program of Definition 13.1.8)
TT = sp.symbols('T')
PHI = [int(c) for c in reversed(sp.Poly(sp.cyclotomic_poly(28, TT), TT).all_coeffs())]
DEG = len(PHI) - 1


def red(c):
    c = list(c)
    while len(c) > DEG:
        lead_ = c.pop()
        if lead_:
            base = len(c) - DEG
            for k in range(DEG):
                c[base + k] -= lead_ * PHI[k]
    return c + [Fr(0)] * (DEG - len(c))


def el(d):
    c = [Fr(0)] * 28
    for e, v in d.items():
        c[e % 28] += Fr(v)
    return red(c)


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def neg(a):
    return [-x for x in a]


def scal(q, a):
    return [Fr(q) * x for x in a]


def mul(a, b):
    c = [Fr(0)] * (2 * DEG)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] += x * y
    return red(c)


def aut(a, e):
    c = [Fr(0)] * 28
    for j, x in enumerate(a):
        if x:
            c[(e * j) % 28] += x
    return red(c)


def iszero(a):
    return all(x == 0 for x in a)


def odd_den(a):
    return all(x.denominator % 2 == 1 for x in a)


def integral(a):
    return all(x.denominator == 1 for x in a)


def pow2_den(a):
    return all((x.denominator & (x.denominator - 1)) == 0 for x in a)


def v2den(a):
    m = 0
    for x in a:
        d = x.denominator
        k = 0
        while d % 2 == 0:
            d //= 2
            k += 1
        m = max(m, k)
    return m


ONE, ZERO = el({0: 1}), el({})
I_ = el({7: 1})
PI = el({0: 1, 7: 1})
PIinv = el({0: Fr(1, 2), 7: Fr(-1, 2)})
PI2 = el({7: 2})
PI2inv = el({7: Fr(-1, 2)})
W2 = Fr(-231)

print("== 0. the ring Z[zeta_28] and pi = 1 + i")
check(mul(PI, PIinv) == ONE and mul(PI, PI) == PI2 and mul(PI2, PI2inv) == ONE,
      "pi (1 - i)/2 = 1, pi^2 = 2i, (2i)(-i/2) = 1 in Q(zeta_28), with i = zeta_28^7")
check(aut(I_, 17) == I_ and aut(I_, 9) == I_ and aut(PI, 17) == PI,
      "sigma_17 (the letter 3) and sigma_9 = sigma_17^2 fix i, hence pi")
check(pow(9, 3, 28) == 1 and (17 * 17) % 28 == 9 and 17 % 7 == 3 and 9 % 7 == 2,
      "sigma_9^3 = 1 on Q(zeta_28); sigma_17 restricts to sigma_3 on Q(zeta_7), sigma_9 to the Frobenius sigma_2")


# ------------------------------------------------------------------ elements a + b omega of Q(zeta_28, omega)
def P_(x, y=None):
    return (x, ZERO if y is None else y)


def qadd(p, q):
    return (add(p[0], q[0]), add(p[1], q[1]))


def qsub(p, q):
    return (sub(p[0], q[0]), sub(p[1], q[1]))


def qmul(p, q):
    return (add(mul(p[0], q[0]), scal(W2, mul(p[1], q[1]))), add(mul(p[0], q[1]), mul(p[1], q[0])))


def qscal(x, p):
    return (mul(x, p[0]), mul(x, p[1]))


def qaut(p, e):
    return (aut(p[0], e), aut(p[1], e))


def qzero(p):
    return iszero(p[0]) and iszero(p[1])


def mm(X, Y):
    return [[qadd(qmul(X[r][0], Y[0][c]), qmul(X[r][1], Y[1][c])) for c in range(2)] for r in range(2)]


def msc(x, X):
    return [[qscal(x, X[r][c]) for c in range(2)] for r in range(2)]


def maut(X, e):
    return [[qaut(x, e) for x in row] for row in X]


def meq(X, Y):
    return all(qzero(qsub(X[r][c], Y[r][c])) for r in range(2) for c in range(2))


def madd(X, Y):
    return [[qadd(X[r][c], Y[r][c]) for c in range(2)] for r in range(2)]


def mdet(X):
    return qsub(qmul(X[0][0], X[1][1]), qmul(X[0][1], X[1][0]))


def madj(X):
    return [[X[1][1], (neg(X[0][1][0]), neg(X[0][1][1]))], [(neg(X[1][0][0]), neg(X[1][0][1])), X[0][0]]]


def mtr(X):
    return qadd(X[0][0], X[1][1])


def no_omega(X):
    return all(iszero(X[r][c][1]) for r in range(2) for c in range(2))


IDM = [[P_(ONE), P_(ZERO)], [P_(ZERO), P_(ONE)]]
ZM = [[P_(ZERO), P_(ZERO)], [P_(ZERO), P_(ZERO)]]
TURNS = [a for a in iproduct((1, -1), repeat=4)]
MOMENTA = [1, 3, 5, 9, 11, 13]


def third_turn(signs):
    a0, a1, a2, a3 = signs
    sxm = [[ZERO, ONE], [ONE, ZERO]]
    sym = [[ZERO, neg(I_)], [I_, ZERO]]
    szm = [[ONE, ZERO], [ZERO, neg(ONE)]]
    Idm = [[ONE, ZERO], [ZERO, ONE]]
    out = [[ZERO, ZERO], [ZERO, ZERO]]
    for sg, Mx, wi in ((a0, Idm, False), (a1, sxm, True), (a2, sym, True), (a3, szm, True)):
        for r in range(2):
            for c in range(2):
                v = mul(I_, Mx[r][c]) if wi else Mx[r][c]
                out[r][c] = add(out[r][c], scal(Fr(sg, 2), v))
    return [[P_(x) for x in row] for row in out]


def Ez(m):
    return [[P_(el({(-2 * m) % 28: 1})), P_(ZERO)], [P_(ZERO), P_(el({(2 * m) % 28: 1}))]]


# the two square roots of -231 in Z_2, to precision 2^K
K = 96
t = 1
for k in range(3, K):
    if (t * t + 231) % (2 ** (k + 1)):
        t += 2 ** (k - 1)
check(t % 2 == 1 and (t * t + 231) % (2 ** K) == 0,
      "t^2 = -231 modulo 2^96 with t odd; t and -t approximate the two square roots of -231 in Z_2 modulo 2^95")


def ev_t(p, tt):
    """a + b omega at omega = tt, an integer congruent to a 2-adic square root of -231 modulo 2^95."""
    return add(p[0], scal(tt, p[1]))


def mint_at(X, tt):
    """X integral at every place over 2 of Q(zeta_28) under omega -> the root congruent to tt; exact as long as the
    omega-coordinates have 2-denominators below 2^90 (asserted)."""
    for r in range(2):
        for c in range(2):
            assert v2den(X[r][c][1]) < 90
            if not odd_den(ev_t(X[r][c], tt)):
                return False
    return True


def m_pow2(X):
    return all(pow2_den(X[r][c][0]) and pow2_den(X[r][c][1]) for r in range(2) for c in range(2))


def m_integral(X):
    return all(integral(X[r][c][0]) and integral(X[r][c][1]) for r in range(2) for c in range(2))


def m_odd(X):
    return all(odd_den(X[r][c][0]) and odd_den(X[r][c][1]) for r in range(2) for c in range(2))


OMEGA_INV = (ZERO, el({0: Fr(-1, 231)}))
half = el({0: Fr(1, 2)})

# ------------------------------------------------------------------ A, B, C over the 96 walks with the letter 3
print("== A. the datum's crossing Y and two-step Q over Z[zeta_28][1/2], for the 96 walks with the letter 3")
okA1 = okA2 = okA3 = okA4 = True
okB1 = okB2 = True
sign_counts = {+1: 0, -1: 0, 0: 0, 2: 0}
okBsame = True
okC1 = okC2 = okC3 = True
nwalks = 0
for signs in TURNS:
    F = third_turn(signs)
    for m in MOMENTA:
        nwalks += 1
        Y = mm(F, Ez(m))
        Q = mm(Y, maut(Y, 17))
        V0, cur = IDM, Y
        for _ in range(6):
            V0 = mm(V0, cur)
            cur = maut(cur, 17)
        # A
        if not (qzero(qsub(mdet(Y), P_(ONE))) and qzero(qsub(mdet(Q), P_(ONE)))):
            okA1 = False
        if not (m_pow2(Y) and m_pow2(Q) and no_omega(Y) and no_omega(Q)):
            okA2 = False
        if not (m_integral(msc(PI, Y)) and m_integral(msc(el({0: 2}), Q))
                and m_integral(msc(el({0: 2}), madj(Q)))):
            okA3 = False
        if m_odd(Y) or m_odd(msc(PI, Q)):
            okA4 = False
        # B
        S = [[qmul(OMEGA_INV, qadd((scal(16, V0[r][c][0]), scal(16, V0[r][c][1])),
                                   P_(el({0: 5})) if r == c else P_(ZERO))) for c in range(2)] for r in range(2)]
        Pp = [[qadd((mul(half, S[r][c][0]), mul(half, S[r][c][1])), P_(half) if r == c else P_(ZERO))
               for c in range(2)] for r in range(2)]
        Pm = [[qsub(P_(half) if r == c else P_(ZERO), (mul(half, S[r][c][0]), mul(half, S[r][c][1])))
               for c in range(2)] for r in range(2)]
        if not (meq(madd(Pp, Pm), IDM) and meq(mm(Pp, Pm), ZM) and meq(mm(Pm, Pp), ZM)
                and qzero(qsub(mtr(Pp), P_(ONE))) and qzero(qsub(mtr(Pm), P_(ONE)))
                and qzero(mdet(Pp)) and qzero(mdet(Pm))):
            okB1 = False
        if not (meq(mm(Y, maut(Pp, 17)), mm(Pp, Y)) and meq(mm(Y, maut(Pm, 17)), mm(Pm, Y))):
            okB2 = False
        Yi, Qi = madj(Y), madj(Q)
        Xmats = [msc(PIinv, mm(Pp, Y)), msc(PI, mm(Pm, Y)), msc(PI, mm(Yi, Pp)), msc(PIinv, mm(Yi, Pm))]
        Zmats = [msc(PI2inv, mm(Pp, Q)), msc(PI2, mm(Pm, Q)), msc(PI2, mm(Qi, Pp)), msc(PI2inv, mm(Qi, Pm))]
        good = []
        for sg in (+1, -1):
            okx = all(mint_at(X, sg * t) for X in Xmats)
            okz = all(mint_at(X, sg * t) for X in Zmats)
            if okx != okz:
                okBsame = False
            if okx and okz:
                good.append(sg)
        if len(good) == 1:
            sign_counts[good[0]] += 1
        elif len(good) == 0:
            sign_counts[0] += 1
        else:
            sign_counts[2] += 1
        # C
        tr8 = scal(8, mtr(V0)[0])
        det8 = scal(64, mdet(V0)[0])
        if not (no_omega(V0) and tr8 == el({0: -5}) and det8 == el({0: 64})):
            okC1 = False
        if not meq(V0, mm(mm(Q, maut(Q, 9)), maut(Q, 81 % 28))):
            okC2 = False
        if not (meq(mm(Q, maut(Pp, 9)), mm(Pp, Q)) and meq(mm(Q, maut(Pm, 9)), mm(Pm, Q))):
            okC3 = False

check(nwalks == 96, "96 walks: 16 third turns times the momenta 1, 3, 5, 9, 11, 13")
check(okA1, "det Y = det Q = 1 for all 96 walks")
check(okA2, "Y and Q have coordinates (power basis of Z[zeta_28], its ring of integers) with denominators powers of 2")
check(okA3, "pi Y, 2Q and 2 adj(Q) = 2 Q^-1 are integral: Q lies in GL_2(Z[zeta_28][1/2])")
check(okA4, "Y and pi Q are not 2-integral: the crossing and the two-step are modified over 2")

print("== B. the idempotents and the legs of the family at 2")
check(okB1, "e+ + e- = 1, e+ e- = e- e+ = 0, tr e+- = 1, det e+- = 0: complementary idempotents of rank one")
check(okB2, "Y sigma_17(e+-) = e+- Y for all 96 walks, so X(u1) sigma_17(X)(u2) = (c e+ + c^-1 e-) Q, c = lambda1 lambda2/pi^2")
check(okBsame, "for each walk and each square root of -231, the four matrices of X and the four of Z are integral together or not")
check(sign_counts[0] == 0 and sign_counts[2] == 0 and sign_counts[+1] + sign_counts[-1] == 96,
      "for each walk exactly one square root of -231 in Z_2 makes e+ Y/pi, pi e- Y, pi Y^-1 e+, Y^-1 e-/pi, e+ Q/pi^2, "
      "pi^2 e- Q, pi^2 Q^-1 e+ and Q^-1 e-/pi^2 integral at 2 (counts: root t %d, root -t %d)"
      % (sign_counts[+1], sign_counts[-1]))
print("      With that root lambda X(u) = lambda^2 (e+ Y/pi) + pi e- Y and lambda1 lambda2 Z(u1, u2) = (lambda1 lambda2)^2 (e+ Q/pi^2)")
print("      + pi^2 e- Q, with their adjugates, have 2-integral polynomial entries; at u = 0 they are pi Y and pi^2 Q.")

print("== C. the zero end and the infinity end")
GF2 = sp.GF(2)
p28 = sp.Poly(sp.cyclotomic_poly(28, TT), TT, domain=GF2)
p7 = sp.Poly(TT ** 7 + 1, TT, domain=GF2)
g = sp.gcd(p28, p7)
fac = sp.factor_list(g.as_expr(), modulus=2)[1]
check(g == sp.Poly(sp.cyclotomic_poly(7, TT), TT, domain=GF2)
      and sorted(sp.Poly(f, TT).degree() for f, _ in fac) == [3, 3],
      "Z[zeta_28]/(pi) = F_2[T]/(Phi_28, T^7 + 1) = F_2[T]/(Phi_7) = F_8 x F_8, (T^3+T+1)(T^3+T^2+1): the places P+ and P-")
check(okC1, "8V has characteristic polynomial w^2 + 5w + 64 for all 96 walks (no omega part)")
check((5 % 2 == 1) and sp.multiplicity(2, 64) == 6,
      "Newton polygon of w^2 + 5w + 64 at 2: the roots have valuations 0 and 6 (5 is a unit), so V = 8V/8 has eigenvalues "
      "of valuations -3 and 3")
check(okC2, "V = Q sigma_9(Q) sigma_9^2(Q) = Phi_2^3, a linear map since sigma_9^3 = 1")
check(okC3, "Q sigma_9(e+-) = e+- Q: the identification h = alpha e+ + alpha^-1 e- intertwines Q sigma_9 with Z(u1, u2) phi")

# ------------------------------------------------------------------ D. graph shifts in GF(8)
print("== D. the graphs through (P+, P-) and their Frobenius shifts")


def gmul8(a, b):
    r = 0
    for k in range(3):
        if (b >> k) & 1:
            r ^= a << k
    for k in (4, 3):
        if (r >> k) & 1:
            r ^= 0b1011 << (k - 3)
    return r


def gpow8(a, n):
    r = 1
    for _ in range(n % 7):
        r = gmul8(r, a)
    return r


zeta = 2
check((gpow8(zeta, 3) ^ zeta ^ 1) == 0 and gpow8(zeta, 7) == 1, "zeta = x is a root of T^3 + T + 1 in F_8 = F_2[x]/(x^3+x+1)")
z3 = gpow8(zeta, 3)
check((gmul8(gmul8(z3, z3), z3) ^ gmul8(z3, z3) ^ 1) == 0, "zeta^3 is a root of T^3 + T^2 + 1 (the place P-)")
onG = {}
shift_base = {}
for s in range(3):
    for tt_ in range(3):
        xp = gpow8(zeta, 2 ** s)
        xm = gpow8(zeta, 3 * 2 ** tt_)
        a_s = [a for a in range(1, 7) if gpow8(xp, a) == xm]
        assert len(a_s) == 1
        a = a_s[0]
        onG.setdefault(a, []).append((s, tt_))
        shift_base.setdefault(a, set()).add((tt_ - s) % 3)
check(sorted(onG) == [3, 5, 6] and all(len(v) == 3 for v in onG.values()),
      "the nine geometric pairs (zeta^(2^s), zeta^(3 2^t)) over (P+, P-) lie three each on Gamma_3, Gamma_5, Gamma_6")
jconj = {a: [j for j in range(3) if (-a) % 7 == pow(2, j, 7)][0] for a in (3, 5, 6)}
check(jconj == {3: 2, 5: 1, 6: 0},
      "with P- identified with P+ by complex conjugation (zeta -> zeta^-1), Gamma_a is the graph of Frob^j with -a = 2^j mod 7: "
      "j = 2, 1, 0 for a = 3, 5, 6, which are Proposition 9.29's k = 2 (letter 3) and k = 1 (letter 5), and the mirror")
check(all(len(v) == 1 for v in shift_base.values()) and len({(list(shift_base[a])[0] - jconj[a]) % 3 for a in (3, 5, 6)}) == 1,
      "relative to the base point (zeta, zeta^3) the shift on Gamma_a is constant, %s, and differs from the conjugation "
      "labelling by one constant: the identification of the residue fields is a choice, and the shifts are 2, 1, 0 up to it"
      % ({a: list(shift_base[a])[0] for a in (3, 5, 6)}))
check({a: (4 * a) % 7 for a in (3, 5, 6)} == {3: 5, 5: 6, 6: 3}
      and all((jconj[(4 * a) % 7] - jconj[a]) % 3 == 2 for a in (3, 5, 6)),
      "psi_2 x 1 maps Gamma_a to Gamma_(4a): 3 -> 5 -> 6 -> 3, lowering the shift by one (2 -> 1 -> 0 -> 2)")

# ------------------------------------------------------------------ E. the prime diagonal, arithmetic part
print("== E. the prime diagonal: arithmetic facts used in the proof")
primes = list(sp.primerange(2, 100))
okE1 = True
for p in primes:
    for q in primes:
        if p < q:
            gg, a_, b_ = sp.gcdex(p, q)
            if not (a_ * p + b_ * q == 1):
                okE1 = False
check(okE1, "for distinct primes p, q < 100 there are integers a, b with a p + b q = 1 (so p and q are never both "
      "topologically nilpotent in a nonzero separated ring)")
check(all(pow(u, -1, 2 ** n) * u % 2 ** n == 1 for n in range(1, 17) for u in range(1, 2 ** n, 2)),
      "every odd residue is a unit modulo 2^n, n <= 16: W_n(F_2) = Z/2^n, the case of Remark 13.1.17")

# ------------------------------------------------------------------ F. the identification near the infinity end
print("== F. the identification near the infinity end")
x1, x2 = sp.symbols('x1 x2')
PIs = 1 + sp.I


def phi(expr):
    return sp.expand(expr.subs({x1: PIs * x1 ** 2, x2: PIs * x2 ** 2}, simultaneous=True))


c_ = sp.expand((1 - x1) * (1 - x2))
alphas = [sp.Integer(1)]
cur = c_
for N in range(1, 6):
    alphas.append(sp.expand(alphas[-1] * cur))
    cur = phi(cur)
check(all(sp.expand(c_ * phi(alphas[N]) - alphas[N + 1]) == 0 for N in range(0, 5)),
      "alpha_N = prod_{k<N} phi^k(c) with c = (1 - x1)(1 - x2), x_j = u_j/pi, phi(x_j) = pi x_j^2: c phi(alpha_N) = alpha_(N+1), N <= 4")
check(all(alphas[N].subs({x1: 0, x2: 0}) == 1 for N in range(6)),
      "alpha_N = 1 at x1 = x2 = 0: the identification is the identity at the infinity end, where [a_j] = 0")

print()
print("FAILS:", len(FAILS))
for f_ in FAILS:
    print("  ", f_)
