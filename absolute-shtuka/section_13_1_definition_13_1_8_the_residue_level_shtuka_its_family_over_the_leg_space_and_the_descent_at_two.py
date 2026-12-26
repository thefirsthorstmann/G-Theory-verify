"""The residue-level shtuka over S x C, its family over the leg space, and the descent at 2
(24 December 2026).

The program builds the residue-level shtuka over S x C for the datum (Definition 13.1.8) and derives from Varshavsky,
arXiv:math/0205130 v2, Proposition 2.16, read at source, that the legs move in a family: what the legs move over and
whether anything lives over Z (Proposition 13.1.9), and the descent at 2 from D^2 to B (Proposition 13.1.10).

Builds on: version 7, Section 10 (C = P^1 over F_2 with coordinate T, S = Spec F_64, the legs x+ in
P+ = V(T^3+T+1) and x- in P- = V(T^3+T^2+1), x- = sigma_3(x+) on the chord 1-4, Remark 10.8); the twist
Phi = F E_z(a) sigma_b with F0 = (1/2)(1 + i sx + i sy + i sz) (Definition 4.1, Proposition 10.5); section_13_1_proposition_13_1_7_the_canonical_lift_on_the_toric_line_keeps_its_leg_at_two_within_the_class.py (the
walk's step V0, S = (16 V0 + 5)/omega, omega^2 = -231); the family N = t P+ W + t^-1 P- W over D^2 (subsection 13.2).

Checks, all exact (sympy over Z and GF(2), hand-written GF(64) = F_2[u]/(u^6+u^3+1), Fractions in Q(zeta_28)):
- A. pi F0 = i N0 with N0 = [[1,1],[i,-i]], 2 = -i pi^2, i = 1 + pi mod 2; the lattice F0 O^2 equals
  pi^-1 (O(1,i) + pi^2 O^2); under Z[i]/2 = F_2[e]/e^2 (i -> 1 + e, pi -> e) its line is spanned by (1, 1+e).
  On the residue side M1(t) = [[1, 1/t],[1, 1 + 1/t]] has determinant 1, value [[1,0],[1,1]] at t = oo, and
  t M1 spans t^-1-times the same line modulo t^2. The invariant d of the line (1, 1 + d e) is listed for all
  sixteen third turns.
- B. The family M(T; s1, s2) = M1(T - s2) M1(T - s1) over Z[s1, s2] and over GF(2): determinant 1; at most
  simple poles along T = s1 and T = s2; residue matrices at both graphs nonzero at every point off the
  diagonal; on the diagonal a pole of order exactly 2; value at T = oo equal to [[1,0],[2,1]] over Z, I mod 2.
- C. In GF(64): a root zeta of T^3+T+1, zeta^3 and zeta^6 roots of T^3+T^2+1, the digit labels; the datum's
  residue shtuka M1(T - zeta^3) M1(T - zeta) with its checks over GF(64)(T).
- D. The six-fold Frobenius composite over F_64: relative position at each of the six points of V(Phi_7),
  its value at oo, and whether its trace lies in F_2(T).
- E. Admissibility of (alpha, alpha), the relative dimension sum <2 rho, omega_i>, |GL_2(F_2)|.
- F. The descent at 2: for the 192 walks, 8 V0 is 2-integral and P+- = (1 +- S)/2 are 2-integral orthogonal
  idempotents; for the 96 walks with b = 3, W phi(P+-) = P+- W with W = Y sigma_b(Y), phi = sigma_9 on Q(zeta_28).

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


# ---------------------------------------------------------------- A. the third turn's lattice modulo pi^2
print("== A. the datum's third-turn lattice at a place over 2, modulo pi^2, and its residue counterpart")
I = sp.I
PI = 1 + I
Id2 = sp.eye(2)
sx = sp.Matrix([[0, 1], [1, 0]])
sy = sp.Matrix([[0, -I], [I, 0]])
sz = sp.Matrix([[1, 0], [0, -1]])


def turn(a):
    return (a[0] * Id2 + a[1] * I * sx + a[2] * I * sy + a[3] * I * sz) / 2


F0 = turn((1, 1, 1, 1))
N0 = sp.Matrix([[1, 1], [I, -I]])
check(sp.simplify(F0.det() - 1) == 0, "det F0 = 1")
check(sp.simplify(PI * F0 - I * N0) == sp.zeros(2), "pi F0 = i N0 with N0 = [[1,1],[i,-i]]")
check(sp.expand(2 + I * PI ** 2) == 0, "2 = -i pi^2, so Z[i]/2 = Z[i]/pi^2")
check(sp.expand(I - (1 + PI)) == -2, "i = 1 + pi - 2, so i = 1 + pi modulo 2")


def gauss_int(z):
    z = sp.nsimplify(sp.simplify(sp.expand(z)))
    re, im = z.as_real_imag()
    return bool(re.is_integer and im.is_integer)


C = PI * F0  # columns generate pi F0 O^2
gens2 = [sp.Matrix([1, I]), sp.Matrix([PI ** 2, 0]), sp.Matrix([0, PI ** 2])]
# pi F0 O^2 inside O(1,i) + pi^2 O^2: write each column of C in the generators (1,i), pi^2 e2
B2 = sp.Matrix([[1, 0], [I, PI ** 2]])  # basis (1,i), (0,pi^2) of O(1,i)+pi^2 O^2 (pi^2 e1 = pi^2 (1,i) - i pi^2 e2... )
inc1 = all(gauss_int(x) for col in range(2) for x in (B2.inv() * C[:, col]))
check(sp.expand(sp.Matrix([PI ** 2, 0]) - (PI ** 2 * sp.Matrix([1, I]) - I * sp.Matrix([0, PI ** 2]))) == sp.zeros(2, 1),
      "pi^2 e1 = pi^2 (1,i) - i (0,pi^2), so (1,i), (0,pi^2) is a basis of O(1,i) + pi^2 O^2")
inc2 = all(gauss_int(x) for v in gens2 for x in (C.inv() * v))
check(inc1 and inc2, "F0 O^2 = pi^-1 (O(1,i) + pi^2 O^2): both inclusions with Gaussian-integer coefficients")


def red2(z):
    """Z[i] -> F_2[e]/e^2, i -> 1 + e: a + b i -> (a + b) + b e, as a pair (c0, c1) mod 2."""
    z = sp.expand(z)
    a, b = int(sp.re(z)), int(sp.im(z))
    return ((a + b) % 2, b % 2)


check(red2(PI) == (0, 1) and red2(2) == (0, 0) and red2(I * I) == (1, 0), "the reduction is a ring map: pi -> e, 2 -> 0, i^2 -> 1 = -1")


def line_d(P):
    """P = pi F for a third turn F: its columns modulo pi^2 span a free line (1, 1 + d e); return d."""
    cols = [[red2(P[r, c]) for r in range(2)] for c in range(2)]
    ds = set()
    for (x0, x1), (y0, y1) in cols:
        # (x0 + x1 e, y0 + y1 e) with x0 = y0 = 1: normalize by (x0 + x1 e)^-1 = 1 + x1 e
        if x0 != 1 or y0 != 1:
            return None
        ds.add((y1 + x1) % 2)
    return ds.pop() if len(ds) == 1 else None


d0 = line_d(PI * F0)
check(d0 == 1, "F0: the line of pi F0 modulo pi^2 is spanned by (1, 1 + e), d = 1")
TURNS = [a for a in iproduct((1, -1), repeat=4)]
dvals = {a: line_d(PI * turn(a)) for a in TURNS}
check(all(v in (0, 1) for v in dvals.values()), "all sixteen third turns: pi F has unit entries, rank one modulo pi, a free line modulo pi^2")
n1 = sum(1 for v in dvals.values() if v == 1)
print("REPORT  third turns with d = 1:", n1, "of 16; with d = 0:", 16 - n1)
print("REPORT  d = [a0 = a3] + [a1 = -a2] mod 2 holds for all 16:",
      all(dvals[a] == (int(a[0] == a[3]) + int(a[1] == -a[2])) % 2 for a in TURNS))

T, t, w, s1, s2, s = sp.symbols('T t w s1 s2 s')


def M1(x):
    return sp.Matrix([[1, 1 / x], [1, 1 + 1 / x]])


m1 = M1(t)
check(sp.simplify(m1.det()) == 1, "M1(t) = [[1, 1/t],[1, 1 + 1/t]] has determinant 1 (over Z, hence over F_2)")
check(sp.simplify(m1.subs(t, 1 / w).subs(w, 0)) == sp.Matrix([[1, 0], [1, 1]]), "M1 is regular at t = oo with value [[1,0],[1,1]]")
tm1 = (t * m1).applyfunc(sp.expand)
check(sp.Poly(sp.expand(tm1.det()), t, modulus=2) == sp.Poly(t ** 2, t, modulus=2), "det(t M1) = t^2 modulo 2")
# modulo t^2 over F_2: columns (t, t) = t (1, 1+t) - (0, t^2) and (1, 1+t)
c1 = sp.Matrix([t, t])
c2 = sp.Matrix([1, 1 + t])
check(tm1[:, 0] == c1 and tm1[:, 1] == c2 and sp.expand(c1 - t * c2 + sp.Matrix([0, t ** 2])) == sp.zeros(2, 1),
      "t M1 has columns (t, t) = t (1, 1+t) - (0, t^2) and (1, 1+t): t M1 spans F[[t]](1, 1+t) + t^2 F[[t]]^2")
print("REPORT  residue side: M1(t) O^2 = t^-1 (O(1, 1+t) + t^2 O^2), the image of F0 O^2 under pi -> t, i -> 1 + t")

# ---------------------------------------------------------------- B. the family over the leg space
print("== B. the family M(T; s1, s2) = M1(T - s2) M1(T - s1) over Z[s1, s2] and modulo 2")
M = (M1(T - s2) * M1(T - s1)).applyfunc(sp.cancel)
check(sp.cancel(M.det()) == 1, "det M = 1 over Z[s1, s2] (identically in T)")
Nz = ((T - s1) * (T - s2) * M).applyfunc(sp.cancel)
check(all(sp.denom(sp.together(x)) == 1 for x in Nz),
      "(T - s1)(T - s2) M has polynomial entries in Z[T, s1, s2]: at most simple poles along each graph")
Minf = M.subs(T, 1 / w).applyfunc(sp.cancel).subs(w, 0)
check(Minf == sp.Matrix([[1, 0], [2, 1]]), "M at T = oo equals [[1,0],[2,1]] over Z")
check(Minf.applyfunc(lambda x: x % 2) == sp.eye(2), "M at T = oo equals I modulo 2: the standard level structure at oo is preserved")
R1 = ((T - s1) * M).applyfunc(sp.cancel).subs(T, s1).applyfunc(sp.cancel)
R2 = ((T - s2) * M).applyfunc(sp.cancel).subs(T, s2).applyfunc(sp.cancel)
print("REPORT  residue matrix at T = s1:", R1.tolist())
print("REPORT  residue matrix at T = s2:", R2.tolist())
check(sp.Poly(sp.cancel((s1 - s2) * R1[1, 1]), s1, s2, modulus=2) == sp.Poly(1, s1, s2, modulus=2),
      "at T = s1 the residue has the entry 1/(s1 - s2), a unit off the diagonal: relative position exactly the coroot there")
check(R2[0, 0] == 1 or sp.cancel(R2[0, 0]) == 1, "at T = s2 the residue has the entry 1: relative position exactly the coroot there")
Md = (M1(T - s) * M1(T - s)).applyfunc(sp.cancel)
Rd = ((T - s) ** 2 * Md).applyfunc(sp.cancel).subs(T, s).applyfunc(lambda x: sp.cancel(x) % 2)
check(Rd == sp.Matrix([[0, 1], [0, 1]]),
      "on the diagonal s1 = s2 = s: (T - s)^2 M at T = s is [[0,1],[0,1]] mod 2, a pole of order exactly 2: twice the coroot")
# reductions modulo 2 of the entries of (T - s1)(T - s2) M
N2 = [[sp.Poly(Nz[r, c], T, s1, s2, modulus=2).as_expr() for c in range(2)] for r in range(2)]
print("REPORT  (T - s1)(T - s2) M modulo 2:", N2)

# ---------------------------------------------------------------- C. GF(64) and the datum's residue shtuka
print("== C. GF(64) = F_2[u]/(u^6 + u^3 + 1), the legs, and the datum's residue shtuka")
MOD = 0b1001001  # u^6 + u^3 + 1 = Phi_9 over F_2


def gmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 0b1000000:
            a ^= MOD
    return r


def gpow(a, n):
    r = 1
    for _ in range(n):
        r = gmul(r, a)
    return r


nonzero = range(1, 64)
check(all(any(gmul(a, b) == 1 for b in nonzero) for a in nonzero), "every nonzero element of F_2[u]/(u^6+u^3+1) is invertible: it is GF(64)")
U = 0b10
check(gpow(U, 9) == 1 and gpow(U, 3) != 1, "u has order 9: S = V(Phi_9) = Spec F_64 is level 9's point over 2")


def ev(poly, x):  # poly as list of F_2 coefficients, low degree first
    r = 0
    for c in reversed(poly):
        r = gmul(r, x) ^ c
    return r


Pplus = [1, 1, 0, 1]   # T^3 + T + 1
Pminus = [1, 0, 1, 1]  # T^3 + T^2 + 1
rootsP = [x for x in nonzero if ev(Pplus, x) == 0]
rootsM = [x for x in nonzero if ev(Pminus, x) == 0]
check(len(rootsP) == 3 and len(rootsM) == 3, "T^3+T+1 and T^3+T^2+1 each have three roots in F_64")
zeta = min(rootsP)
check(gpow(zeta, 7) == 1 and zeta != 1, "zeta, a root of T^3+T+1, is a primitive 7th root of unity")
check(sorted(gpow(zeta, k) for k in (1, 2, 4)) == sorted(rootsP), "P+ = {zeta, zeta^2, zeta^4}: one Frobenius orbit")
check(sorted(gpow(zeta, k) for k in (3, 6, 5)) == sorted(rootsM), "P- = {zeta^3, zeta^6, zeta^5}: x- = sigma_3(x+) = zeta^3 and the mirror zeta^6 = zeta^-1 lie on P-")
digit = {r: (10 * r) // 7 for r in range(1, 7)}
check(sorted(digit[r] for r in (1, 2, 4)) == [1, 2, 5] and sorted(digit[r] for r in (3, 6, 5)) == [4, 7, 8],
      "digits d(r) = floor(10 r/7): P+ carries {1,2,5}, P- carries {4,7,8}; (zeta, zeta^3) is the chord 1-4")

# polynomials over GF(64): lists low degree first


def padd_(a, b):
    n = max(len(a), len(b))
    a = a + [0] * (n - len(a))
    b = b + [0] * (n - len(b))
    return trim([x ^ y for x, y in zip(a, b)])


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def pmul_(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] ^= gmul(x, y)
    return trim(r)


def pev(a, x):
    r = 0
    for c in reversed(a):
        r = gmul(r, x) ^ c
    return r


def mmul(X, Y):
    return [[padd_(pmul_(X[r][0], Y[0][c]), pmul_(X[r][1], Y[1][c])) for c in range(2)] for r in range(2)]


def N1(c):  # (T - c) M1(T - c) over GF(64), char 2: [[T + c, 1], [T + c, T + c + 1]]
    return [[[c, 1], [1]], [[c, 1], [c ^ 1, 1]]]


def pdet(X):
    return padd_(pmul_(X[0][0], X[1][1]), pmul_(X[0][1], X[1][0]))


Nd = mmul(N1(gpow(zeta, 3)), N1(zeta))
Dd = pmul_([zeta, 1], [gpow(zeta, 3), 1])
check(pdet(Nd) == pmul_(Dd, Dd), "datum's residue shtuka M = M1(T - zeta^3) M1(T - zeta): det N = D^2, so det M = 1")
check(any(pev(Nd[r][c], zeta) for r in range(2) for c in range(2)), "N(zeta) != 0: pole of order exactly 1 at x+, relative position the coroot")
check(any(pev(Nd[r][c], gpow(zeta, 3)) for r in range(2) for c in range(2)), "N(zeta^3) != 0: pole of order exactly 1 at x-, relative position the coroot")
check(all(len(Nd[r][c]) <= 3 for r in range(2) for c in range(2)) and
      [[(Nd[r][c] + [0, 0, 0])[2] for c in range(2)] for r in range(2)] == [[1, 0], [0, 1]],
      "M = N/D with deg N <= 2 = deg D and leading coefficient I: M(oo) = I")

# ---------------------------------------------------------------- D. the six-fold Frobenius composite
print("== D. the six-fold Frobenius composite over F_64")
frob = lambda x: gmul(x, x)
Mk = [[[1], [0]], [[0], [1]]]
Dk = [1]
cur = (zeta, gpow(zeta, 3))
for j in range(6):
    a, b = cur
    Mk = mmul(mmul(N1(b), N1(a)), Mk)  # tau^j(M) on the left
    Dk = pmul_(Dk, pmul_([a, 1], [b, 1]))
    cur = (frob(a), frob(b))
check(pdet(Mk) == pmul_(Dk, Dk), "det of the six-fold composite is 1")
pts = [gpow(zeta, k) for k in range(1, 7)]
vD = {}
for p in pts:
    # valuation of Dk at p
    q, v = Dk, 0
    while pev(q, p) == 0:
        # divide by (T - p)
        n = len(q) - 1
        out = [0] * n
        acc = 0
        for i in range(n, 0, -1):
            acc = gmul(acc, p) ^ q[i]
            out[i - 1] = acc
        q = trim(out)
        v += 1
    vD[p] = v
check(all(v == 2 for v in vD.values()), "each of the six points of V(Phi_7) carries two of the twelve modifications")
exact2 = all(any(pev(Mk[r][c], p) for r in range(2) for c in range(2)) for p in pts)
check(exact2, "at each of the six points the composite has a pole of order exactly 2: the two coroots add, relative position twice the coroot")
lead = [[(Mk[r][c] + [0] * 13)[12] for c in range(2)] for r in range(2)]
check(all(len(Mk[r][c]) <= 13 for r in range(2) for c in range(2)) and lead == [[1, 0], [0, 1]],
      "the six-fold composite equals I at T = oo")
tr = padd_(Mk[0][0], Mk[1][1])
check(all(x in (0, 1) for x in tr), "the trace of the six-fold composite lies in F_2(T) (numerator over F_2, denominator Phi_7(T)^2)")
print("REPORT  trace numerator over F_2, low degree first:", tr)
phi7sq = [1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1]  # (T^6+...+1)^2 = T^12 + T^10 + ... + 1 over F_2
check(Dk == phi7sq, "the denominator of the six-fold composite is Phi_7(T)^2 = (T^3+T+1)^2 (T^3+T^2+1)^2")

# ---------------------------------------------------------------- E. admissibility and dimension
print("== E. hypotheses of Varshavsky's Proposition 2.16 that are arithmetic")
alpha = (1, -1)
tot = (2 * alpha[0], 2 * alpha[1])
check(tot[0] + tot[1] == 0 and tot[0] % 1 == 0, "sum of the coweights (2,-2) lies in Z(1,-1) = X_*(T^sc): (alpha, alpha) is admissible; its class in pi_1(GL_2) = Z is 0")
check(alpha[0] - alpha[1] == 2, "<2 rho, alpha> = 2 for GL_2, so the open stratum has relative dimension 2 + 2 = 4 over the leg space")
gl2f2 = sum(1 for a, b, c, d in iproduct(range(2), repeat=4) if (a * d - b * c) % 2)
check(gl2f2 == 6, "|GL_2(F_2)| = 6, the Galois group of FBun_D over FBun for D = {oo}")

# ---------------------------------------------------------------- F. the descent at 2: integrality and intertwining
print("== F. the descent at 2: the idempotents P+- are 2-integral and intertwined by W")
Z = sp.symbols('z')
PHI = [int(c) for c in reversed(sp.Poly(sp.cyclotomic_poly(28, Z), Z).all_coeffs())]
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


ONE, ZERO = el({0: 1}), el({})
I_ = el({7: 1})
W2 = Fr(-231)


def P_(x, y=None):
    return (x, ZERO if y is None else y)


def qadd(p, q):
    return (add(p[0], q[0]), add(p[1], q[1]))


def qsub(p, q):
    return (sub(p[0], q[0]), sub(p[1], q[1]))


def qmul(p, q):
    return (add(mul(p[0], q[0]), scal(W2, mul(p[1], q[1]))), add(mul(p[0], q[1]), mul(p[1], q[0])))


def qaut(p, e):
    return (aut(p[0], e), aut(p[1], e))


def qzero(p):
    return iszero(p[0]) and iszero(p[1])


def qint2(p):
    """x + y omega = (x - y) + 2 y theta, theta = (1 + omega)/2: 2-integral iff both coordinates are."""
    x, y = p
    return odd_den(sub(x, y)) and odd_den(scal(2, y))


def mm(X, Y):
    return [[qadd(qmul(X[r][0], Y[0][c]), qmul(X[r][1], Y[1][c])) for c in range(2)] for r in range(2)]


def maut(X, e):
    return [[qaut(x, e) for x in row] for row in X]


def meq(X, Y):
    return all(qzero(qsub(X[r][c], Y[r][c])) for r in range(2) for c in range(2))


IDM = [[P_(ONE), P_(ZERO)], [P_(ZERO), P_(ONE)]]
ZM = [[P_(ZERO), P_(ZERO)], [P_(ZERO), P_(ZERO)]]
SIG = {3: 17, 5: 5}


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


MOMENTA = [1, 3, 5, 9, 11, 13]
OMEGA_INV = (ZERO, el({0: Fr(-1, 231)}))
th_ok = sp.expand(((1 + sp.sqrt(-231)) / 2) ** 2 - (1 + sp.sqrt(-231)) / 2 + 58) == 0
check(th_ok and (-231) % 8 == 1, "theta = (1 + omega)/2 is a root of x^2 - x + 58 (discriminant -231, odd), and -231 = 1 mod 8, so omega lies in Z_2")
ok8 = okP = okId = okW = True
n3 = 0
for signs in TURNS:
    F = third_turn(signs)
    for m in MOMENTA:
        FE = mm(F, Ez(m))
        for b in (3, 5):
            e = SIG[b]
            V0, cur_ = IDM, FE
            for _ in range(6):
                V0 = mm(V0, cur_)
                cur_ = maut(cur_, e)
            if not all(odd_den(scal(8, V0[r][c][0])) and iszero(V0[r][c][1]) for r in range(2) for c in range(2)):
                ok8 = False
            S = [[qmul(OMEGA_INV, qadd((scal(16, V0[r][c][0]), scal(16, V0[r][c][1])), P_(el({0: 5})) if r == c else P_(ZERO)))
                  for c in range(2)] for r in range(2)]
            half = el({0: Fr(1, 2)})
            Pp = [[qadd((mul(half, S[r][c][0]), mul(half, S[r][c][1])), P_(half) if r == c else P_(ZERO)) for c in range(2)] for r in range(2)]
            Pm = [[qsub(P_(half) if r == c else P_(ZERO), (mul(half, S[r][c][0]), mul(half, S[r][c][1]))) for c in range(2)] for r in range(2)]
            if not all(qint2(X[r][c]) for X in (Pp, Pm) for r in range(2) for c in range(2)):
                okP = False
            if not (meq(mm(Pp, Pp), Pp) and meq(mm(Pm, Pm), Pm) and meq(mm(Pp, Pm), ZM)
                    and meq([[qadd(Pp[r][c], Pm[r][c]) for c in range(2)] for r in range(2)], IDM)
                    and not meq(Pp, ZM) and not meq(Pm, ZM)):
                okId = False
            if b == 3:
                n3 += 1
                Wm = mm(FE, maut(FE, e))
                ph = (e * e) % 28
                if not (meq(mm(Wm, maut(Pp, ph)), mm(Pp, Wm)) and meq(mm(Wm, maut(Pm, ph)), mm(Pm, Wm))):
                    okW = False
check(ok8, "192 walks: 8 V0 has 2-integral coordinates in the power basis of Z[zeta_28] (V0 has no omega part)")
check(okP, "192 walks: P+ = (1 + S)/2 and P- = (1 - S)/2 are 2-integral at every place over 2 of Q(zeta_28, omega)")
check(okId, "192 walks: P+ and P- are nonzero orthogonal idempotents with P+ + P- = 1")
check(okW and n3 == 96, "96 walks with b = 3: W sigma_9(P+-) = P+- W, W = Y sigma_3(Y), sigma_9 = sigma_3^2 acting as phi on W(F_8)[i]")
check((17 * 17) % 28 == 9 and 9 % 7 == 2 and 9 % 4 == 1, "sigma_3^2 = sigma_9: zeta_7 -> zeta_7^2 (Frobenius of W(F_8)) and i -> i")

print()
print("FAILS:", len(FAILS))
for f in FAILS:
    print("  ", f)
