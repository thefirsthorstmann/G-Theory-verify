#!/usr/bin/env python3
"""The two legs at level 7 under complex conjugation, and the walk's return characterizes the canonical lift
(24-25 December 2026).

Part A settles the choice between the legs u = pi and u = pibar at level 7 (Proposition 9.34). Part B checks that
the formal lift of 8V has no denominator exactly on the canonical lift (Theorem 9.35).

Conventions (Propositions 9.18, 9.18' and 9.32, and Theorem 9.25):
  - n = 28 for levels 7 and 14, n = 36 for levels 9 and 18; z = zeta_n, i = z^(n/4), pi = 1 + i, pibar = 1 - i.
  - E(m) = diag(z^(-s m), z^(s m)) with s = 2 at levels 7 and 9 (eta = zeta_14, zeta_18) and s = 1 at 14 and 18.
  - letters as exponents on z: level 7 and 14: b = 3 -> 17, b = 5 -> 5; level 9 and 18: b = 2 (or 11) -> 29, b = 5 -> 5.
  - complex conjugation c: z -> z^(n-1).  Q = [[0, 1], [-1, 0]].
  - the walk's step X0 = F E(m); the return V = X0 s(X0) ... s^5(X0), with s the letter.
  - the crossing lift of Proposition 9.18 with lambda = pi - u:
        X(u) = A diag(d1 / (1 - u/pi), (1 - u/pi) / d1) B E(m),  F = A diag(d1, 1/d1) B (LDU),  sigma~(u) = u^D,
    D = 4 for the letter 3 at level 7, D = 2 for the letter 5 at level 7 and for the letter 2 at level 9.
  - the formal lift of 8V to a lift X: the unique series Et = sum E_n u^n over K with E_0 = 8V and Et X = X sigma~(Et).

Part A (Proposition 9.34). Exact checks in Q(zeta_n), all walks:
  A1  c commutes with every letter; c(F) = Q F Q^-1 for the sixteen third turns; c(E(m)) = Q E(m) Q^-1; c(pi) = pibar;
  A2  c(V) = Q V Q^-1 for every walk, hence c(S) = Q S Q^-1 and c(P+-) = Q P+- Q^-1 when c is extended by omega -> omega;
      X0 s(V) = V X0, hence X0 s(P) = P X0 (the slope lines are carried by the step);
  A3  at n = 28 c exchanges the two places over 2 (the factors T^3+T+1 and T^3+T^2+1 of Phi_7 mod 2 are reciprocal);
      at n = 36 c fixes the one place over 2 and acts there as the cube of the Frobenius (2^3 = -1 mod 9);
  A4  at n = 28 the automorphisms that fix a place over 2 and send i to -i are z -> z^e, e in {11, 15, 23}; none of them
      carries any walk to its own Q-conjugate: each carries the walk m to the Q-conjugate of the walk m* = -e m, an odd
      number of the letter's steps along the same orbit.
Part B (Theorem 9.35). Exact checks in Q(zeta_n) and Q(zeta_n, omega):
  B1  8V commutes with the step of the special fibre: 8V X0 = X0 s(8V);
  B2  on the canonical lift in closed form, X_can = [t P + t^-1 (1 - P)] X0 with t = 1 - u/pi, the formal lift of 8V is
      the constant 8V: the recursion gives E_n = 0 for n = 1, ..., NMAX (both idempotents, a sample of walks);
  B3  on the crossing lift of Proposition 9.18, the formal lift of 8V has a coefficient that is not integral at 2, in
      every walk: the first such order and the 2-adic size of its denominator are tabulated.
The proofs by hand are those of Proposition 9.34 and Theorem 9.35; the program checks the identities they use and
the two directions on the lifts that the paper names.

READING, open (may or may not be physics in terms of our current understanding): none is drawn here.
"""
import sys
import time
from fractions import Fraction as Fr
from itertools import product as iproduct

import sympy as sp

T0 = time.time()
FAILS = []


def check(cond, label):
    print(("PASS  " if cond else "FAIL  ") + label)
    if not cond:
        FAILS.append(label)


class Cyc:
    """Q(zeta_n) on the power basis 1, z, ..., z^(d-1); Z[zeta_n] is Z[z], so 2-integrality is read on coordinates."""

    def __init__(self, n):
        self.n = n
        Z = sp.symbols('z')
        self.PHI = [int(c) for c in reversed(sp.Poly(sp.cyclotomic_poly(n, Z), Z).all_coeffs())]
        self.d = len(self.PHI) - 1
        self.ZERO = self.el({})
        self.ONE = self.el({0: 1})
        self.I = self.el({n // 4: 1})

    def red(self, c):
        c = list(c)
        d = self.d
        while len(c) > d:
            lead = c.pop()
            if lead:
                base = len(c) - d
                for k in range(d):
                    c[base + k] -= lead * self.PHI[k]
        return tuple(c + [Fr(0)] * (d - len(c)))

    def el(self, dct):
        c = [Fr(0)] * self.n
        for e, v in dct.items():
            c[e % self.n] += Fr(v)
        return self.red(c)

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(x - y for x, y in zip(a, b))

    def neg(self, a):
        return tuple(-x for x in a)

    def sc(self, q, a):
        q = Fr(q)
        return tuple(q * x for x in a)

    def mul(self, a, b):
        c = [Fr(0)] * (2 * self.d)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        c[i + j] += x * y
        return self.red(c)

    def aut(self, a, e):
        c = [Fr(0)] * self.n
        for j, x in enumerate(a):
            if x:
                c[(e * j) % self.n] += x
        return self.red(c)

    def iszero(self, a):
        return all(x == 0 for x in a)

    def int2(self, a):
        return all(x.denominator % 2 == 1 for x in a)

    def den2(self, a):
        """largest power of 2 dividing a denominator of a coordinate (0 when a is 2-integral)."""
        best = 0
        for x in a:
            dn, k = x.denominator, 0
            while dn % 2 == 0:
                dn //= 2
                k += 1
            best = max(best, k)
        return best

    def inv(self, a):
        """inverse through the norm: a^-1 = (prod of the other conjugates) / N(a)."""
        units = [e for e in range(1, self.n) if sp.gcd(e, self.n) == 1]
        prod = self.ONE
        for e in units[1:]:
            prod = self.mul(prod, self.aut(a, e))
        N = self.mul(a, prod)
        assert all(x == 0 for x in N[1:]), "norm not rational"
        return self.sc(1 / N[0], prod)


# 2 x 2 matrices over a ring given by (add, mul)
def mm(R, X, Y):
    return [[R.add(R.mul(X[r][0], Y[0][c]), R.mul(X[r][1], Y[1][c])) for c in range(2)] for r in range(2)]


def madd(R, X, Y):
    return [[R.add(X[r][c], Y[r][c]) for c in range(2)] for r in range(2)]


def msub(R, X, Y):
    return [[R.sub(X[r][c], Y[r][c]) for c in range(2)] for r in range(2)]


def msc(R, q, X):
    return [[R.sc(q, X[r][c]) for c in range(2)] for r in range(2)]


def mlmul(R, a, X):
    return [[R.mul(a, X[r][c]) for c in range(2)] for r in range(2)]


def maut(R, X, e):
    return [[R.aut(X[r][c], e) for c in range(2)] for r in range(2)]


def meq(R, X, Y):
    return all(R.iszero(R.sub(X[r][c], Y[r][c])) for r in range(2) for c in range(2))


def mzero(R, X):
    return all(R.iszero(X[r][c]) for r in range(2) for c in range(2))


def mtr(R, X):
    return R.add(X[0][0], X[1][1])


def mdet(R, X):
    return R.sub(R.mul(X[0][0], X[1][1]), R.mul(X[0][1], X[1][0]))


def mint2(R, X):
    return all(R.int2(X[r][c]) for r in range(2) for c in range(2))


def mden2(R, X):
    return max(R.den2(X[r][c]) for r in range(2) for c in range(2))


class Quad:
    """K' = K(omega), omega^2 = W2, elements (x, y) = x + y omega with x, y in K."""

    def __init__(self, K, W2):
        self.K, self.W2 = K, Fr(W2)
        self.ZERO = (K.ZERO, K.ZERO)
        self.ONE = (K.ONE, K.ZERO)

    def add(self, p, q):
        return (self.K.add(p[0], q[0]), self.K.add(p[1], q[1]))

    def sub(self, p, q):
        return (self.K.sub(p[0], q[0]), self.K.sub(p[1], q[1]))

    def sc(self, q, p):
        return (self.K.sc(q, p[0]), self.K.sc(q, p[1]))

    def mul(self, p, q):
        K = self.K
        return (K.add(K.mul(p[0], q[0]), K.sc(self.W2, K.mul(p[1], q[1]))), K.add(K.mul(p[0], q[1]), K.mul(p[1], q[0])))

    def aut(self, p, e):          # the letter or conjugation extended to K' by omega -> omega
        return (self.K.aut(p[0], e), self.K.aut(p[1], e))

    def iszero(self, p):
        return self.K.iszero(p[0]) and self.K.iszero(p[1])


def lift(Kq, X):
    return [[(X[r][c], Kq.K.ZERO) for c in range(2)] for r in range(2)]


LEVELS = {
    # level: (n, s, momenta, {letter: (exponent on z, D)}, trace of V, W2 = omega^2, constant c0 with S = (16V + c0)/omega)
    7: (28, 2, [m for m in range(14) if m % 2 == 1 and m % 7 != 0], {3: (17, 4), 5: (5, 2)}, Fr(-5, 8), -231, 5),
    14: (28, 1, [m for m in range(28) if m % 2 == 1 and m % 7 != 0], {3: (17, 4), 5: (5, 2)}, Fr(-5, 8), -231, 5),
    9: (36, 2, [m for m in range(18) if m % 3 != 0], {2: (29, 2), 5: (5, 32)}, Fr(1, 8), -255, -1),
    18: (36, 1, [m for m in range(36) if m % 2 == 1 and m % 3 != 0], {11: (29, 2), 5: (5, 32)}, Fr(1, 8), -255, -1),
}
TURNS = list(iproduct((1, -1), repeat=4))
FIELDS = {28: Cyc(28), 36: Cyc(36)}


def third_turn(K, signs):
    a0, a1, a2, a3 = signs
    I, O, Z = K.I, K.ONE, K.ZERO
    sx = [[Z, O], [O, Z]]
    sy = [[Z, K.neg(I)], [I, Z]]
    sz = [[O, Z], [Z, K.neg(O)]]
    Id = [[O, Z], [Z, O]]
    out = [[Z, Z], [Z, Z]]
    for sg, Mx, wi in ((a0, Id, False), (a1, sx, True), (a2, sy, True), (a3, sz, True)):
        for r in range(2):
            for c in range(2):
                v = K.mul(I, Mx[r][c]) if wi else Mx[r][c]
                out[r][c] = K.add(out[r][c], K.sc(Fr(sg, 2), v))
    return out


def Em(K, s, m):
    return [[K.el({(-s * m) % K.n: 1}), K.ZERO], [K.ZERO, K.el({(s * m) % K.n: 1})]]


def Qm(K):
    return [[K.ZERO, K.ONE], [K.neg(K.ONE), K.ZERO]]


def Qinv(K):
    return [[K.ZERO, K.neg(K.ONE)], [K.ONE, K.ZERO]]


def ret(K, X0, e):
    V, cur = [[K.ONE, K.ZERO], [K.ZERO, K.ONE]], X0
    for _ in range(6):
        V = mm(K, V, cur)
        cur = maut(K, cur, e)
    return V


print("Proposition 9.34 and Theorem 9.35: the two legs at level 7 under complex conjugation, and the formal lift of 8V")
print()
# ================================================================================================ Part A
print("== A. Proposition 9.34: complex conjugation and the two legs")
for lev in (7, 14, 9, 18):
    n, s, MOM, LET, trV, W2, c0 = LEVELS[lev]
    K = FIELDS[n]
    c = n - 1
    Q, Qi = Qm(K), Qinv(K)
    pi = K.add(K.ONE, K.I)
    pib = K.sub(K.ONE, K.I)
    zz = K.el({1: 1})
    ok_comm = all(K.aut(K.aut(zz, e), c) == K.aut(K.aut(zz, c), e) for e, _ in LET.values())
    ok_pi = K.aut(pi, c) == pib
    ok_F = all(meq(K, maut(K, third_turn(K, t), c), mm(K, mm(K, Q, third_turn(K, t)), Qi)) for t in TURNS)
    ok_E = all(meq(K, maut(K, Em(K, s, m), c), mm(K, mm(K, Q, Em(K, s, m)), Qi)) for m in MOM)
    check(ok_comm and ok_pi and ok_F and ok_E,
          "level %d: c = (z -> z^%d) commutes with the letters, sends pi to pibar, and c(F) = Q F Q^-1 for the 16 third turns, "
          "c(E(m)) = Q E(m) Q^-1 for the %d momenta" % (lev, c, len(MOM)))
    ok_V = ok_tr = ok_det = ok_step = True
    nw = 0
    for t in TURNS:
        F = third_turn(K, t)
        for m in MOM:
            X0 = mm(K, F, Em(K, s, m))
            for b, (e, D) in LET.items():
                V = ret(K, X0, e)
                nw += 1
                ok_tr &= mtr(K, V) == K.el({0: trV})
                ok_det &= mdet(K, V) == K.ONE
                ok_V &= meq(K, maut(K, V, c), mm(K, mm(K, Q, V), Qi))
                ok_step &= meq(K, mm(K, X0, maut(K, V, e)), mm(K, V, X0))
    check(ok_tr and ok_det, "level %d: in all %d walks the return V has trace %s and determinant 1" % (lev, nw, trV))
    check(ok_V, "level %d: c(V) = Q V Q^-1 in all %d walks; extended by omega -> omega, c(S) = Q S Q^-1 and c(P+-) = Q P+- Q^-1, "
          "since S = (16V %+d)/omega" % (lev, nw, c0))
    check(ok_step, "level %d: X0 s(V) = V X0 in all %d walks, so X0 s(P) = P X0: the step carries each slope line to itself" % (lev, nw))
# A3: the places
T = sp.symbols('T')
f1 = sp.Poly(T**3 + T + 1, T, modulus=2)
f2 = sp.Poly(T**3 + T**2 + 1, T, modulus=2)
recip = sp.Poly(sp.expand(T**3 * (T**3 + T + 1).subs(T, 1 / T)), T, modulus=2)
phi7 = sp.Poly(sp.cyclotomic_poly(7, T), T, modulus=2)
check(recip == f2 and sp.Poly(f1.as_expr() * f2.as_expr(), T, modulus=2) == phi7,
      "n = 28: Phi_7 = (T^3+T+1)(T^3+T^2+1) mod 2, and the two factors are reciprocal, so zeta_7 -> zeta_7^-1, hence c, "
      "exchanges the two places over 2")
check(sp.Poly(sp.cyclotomic_poly(9, T), T, modulus=2).is_irreducible and pow(2, 3, 9) == 8,
      "n = 36: Phi_9 is irreducible mod 2 (one place over 2), and 2^3 = 8 = -1 mod 9, so c fixes the place and acts on its "
      "residue field F_64 as the cube of the Frobenius")
# A4: the decomposition group at a place over 2 for n = 28
K = FIELDS[28]
Q, Qi = Qm(K), Qinv(K)
decomp = [e for e in range(28) if sp.gcd(e, 28) == 1 and (e % 7) in (1, 2, 4)]
swap_i = [e for e in decomp if e % 4 == 3]
check(sorted(decomp) == [1, 9, 11, 15, 23, 25] and sorted(swap_i) == [11, 15, 23],
      "n = 28: the decomposition group of a place over 2 is {1, 9, 11, 15, 23, 25}; its elements sending i to -i are 11, 15, 23")
for lev in (7, 14):
    n, s, MOM, LET, trV, W2, c0 = LEVELS[lev]
    mod = 14 if lev == 7 else 28
    ok_none = ok_star = True
    stars = set()
    for t in TURNS:
        F = third_turn(K, t)
        for m in MOM:
            X0 = mm(K, F, Em(K, s, m))
            for e in swap_i:
                img = maut(K, X0, e)
                ok_none &= not meq(K, img, mm(K, mm(K, Q, X0), Qi))
                mstar = (-e * m) % mod
                ok_star &= meq(K, img, mm(K, mm(K, Q, mm(K, F, Em(K, s, mstar))), Qi))
                stars.add((e, (mstar * pow(m, -1, mod)) % mod))
    check(ok_none and ok_star,
          "level %d: none of z -> z^11, z^15, z^23 carries any walk to its Q-conjugate; each carries the walk m to the "
          "Q-conjugate of the walk -e m, with -e m / m in %s" % (lev, sorted(set(r for _, r in stars))))
b3 = [pow(3, k, 14) for k in range(6)]
b5 = [pow(5, k, 14) for k in range(6)]
check({13, 5, 3} == {b3[1], b3[3], b3[5]} == {b5[1], b5[3], b5[5]},
      "level 7: the ratios 3, 5, 13 mod 14 are exactly the odd powers of each letter (3^1, 3^3, 3^5 and 5^1, 5^3, 5^5), so "
      "the image is the walk moved an odd number of steps, which the letter carries to the other place over 2")
print("   time %.1f s" % (time.time() - T0))
print()
# ================================================================================================ Part B
print("== B. Theorem 9.35: the formal lift of 8V")
NMAX = 6


def ldu(K, F):
    d1 = F[0][0]
    d1i = K.inv(d1)
    r = K.mul(F[0][1], d1i)
    l = K.mul(F[1][0], d1i)
    A = [[K.ONE, K.ZERO], [l, K.ONE]]
    B = [[K.ONE, r], [K.ZERO, K.ONE]]
    return A, B, d1, d1i, r, l


def crossing_coeffs(K, F, E, nmax):
    """X(u) = A diag(d1/(1 - u/pi), (1 - u/pi)/d1) B E, coefficients X_0 .. X_nmax."""
    A, B, d1, d1i, r, l = ldu(K, F)
    pi = K.add(K.ONE, K.I)
    pii = K.inv(pi)
    out = []
    pw = K.ONE
    for b in range(nmax + 1):
        a11 = K.mul(d1, pw)
        a22 = d1i if b == 0 else (K.neg(K.mul(pii, d1i)) if b == 1 else K.ZERO)
        Dg = [[a11, K.ZERO], [K.ZERO, a22]]
        out.append(mm(K, mm(K, mm(K, A, Dg), B), E))
        pw = K.mul(pw, pii)
    return out, (A, B, d1, r, l)


def formal_lift(R, Xs, E0, e, D, nmax, Xinv):
    """E_n with sum_{a+b=n} E_a X_b = sum_{b + D c = n} X_b s(E_c); returns the list E_0 .. E_nmax."""
    Es = [E0]
    for n_ in range(1, nmax + 1):
        rhs = [[R.ZERO, R.ZERO], [R.ZERO, R.ZERO]]
        for c_ in range(0, n_ // D + 1):
            b_ = n_ - D * c_
            if 0 <= b_ < len(Xs):
                rhs = madd(R, rhs, mm(R, Xs[b_], maut(R, Es[c_], e)))
        for a_ in range(0, n_):
            rhs = msub(R, rhs, mm(R, Es[a_], Xs[n_ - a_]))
        Es.append(mm(R, rhs, Xinv))
    return Es


def adj(R, X):
    return [[X[1][1], R.sc(-1, X[0][1])], [R.sc(-1, X[1][0]), X[0][0]]]


summary = []
for lev, b in ((7, 3), (7, 5), (9, 2)):
    n, s, MOM, LET, trV, W2, c0 = LEVELS[lev]
    K = FIELDS[n]
    e, D = LET[b]
    Kq = Quad(K, W2)
    ok_comm8 = ok_ldu = ok_unit = True
    ok_can = True
    first = {}
    dens = {}
    nw = 0
    for ti, t in enumerate(TURNS):
        F = third_turn(K, t)
        for mi, m in enumerate(MOM):
            E = Em(K, s, m)
            Xs, (A, B, d1, r, l) = crossing_coeffs(K, F, E, NMAX)
            X0 = Xs[0]
            nw += 1
            ok_ldu &= meq(K, X0, mm(K, F, E))
            pi = K.add(K.ONE, K.I)
            u1 = K.mul(d1, pi)
            ok_unit &= K.int2(u1) and K.int2(K.inv(u1)) and K.int2(r) and K.int2(l)
            V = ret(K, X0, e)
            E0 = msc(K, 8, V)
            ok_comm8 &= meq(K, mm(K, E0, X0), mm(K, X0, maut(K, E0, e)))
            X0inv = adj(K, X0)           # det X0 = 1
            Es = formal_lift(K, Xs, E0, e, D, NMAX, X0inv)
            fn = next((k for k in range(1, NMAX + 1) if not mint2(K, Es[k])), None)
            first[fn] = first.get(fn, 0) + 1
            if fn is not None:
                dens[mden2(K, Es[fn])] = dens.get(mden2(K, Es[fn]), 0) + 1
            # B2 on a sample: the canonical closed form, both idempotents
            if mi < 2 and ti % 4 == 0:
                S = [[(K.ZERO, K.sc(Fr(1, W2), x)) for x in row] for row in madd(K, msc(K, 16, V), [[K.el({0: c0}), K.ZERO], [K.ZERO, K.el({0: c0})]])]
                for sgn in (1, -1):
                    P = [[Kq.sc(Fr(1, 2), Kq.add(Kq.ONE if r_ == c_ else Kq.ZERO, Kq.sc(sgn, S[r_][c_]))) for c_ in range(2)] for r_ in range(2)]
                    Pc = msub(Kq, lift(Kq, [[K.ONE, K.ZERO], [K.ZERO, K.ONE]]), P)
                    X0q = lift(Kq, X0)
                    pii = Kq.K.inv(pi)
                    Xc = []
                    for bb in range(NMAX + 1):
                        # t = 1 - u/pi, t^-1 = sum (u/pi)^j
                        tc = Kq.ONE if bb == 0 else ((K.neg(pii), K.ZERO) if bb == 1 else Kq.ZERO)
                        tic = (K.ONE, K.ZERO)
                        for _ in range(bb):
                            tic = Kq.mul(tic, (pii, K.ZERO))
                        Mb = madd(Kq, [[Kq.mul(tc, P[r_][c_]) for c_ in range(2)] for r_ in range(2)],
                                  [[Kq.mul(tic, Pc[r_][c_]) for c_ in range(2)] for r_ in range(2)])
                        Xc.append(mm(Kq, Mb, X0q))
                    Esc = formal_lift(Kq, Xc, lift(Kq, E0), e, D, NMAX, lift(Kq, X0inv))
                    ok_can &= all(mzero(Kq, Esc[k]) for k in range(1, NMAX + 1))
    check(ok_ldu and ok_unit, "level %d, letter %d: F = A diag(d1, 1/d1) B with l, r and d1 pi units at 2, in all %d walks" % (lev, b, nw))
    check(ok_comm8, "level %d, letter %d: 8V X0 = X0 s(8V) in all %d walks (8V is an endomorphism of the special fibre)" % (lev, b, nw))
    check(ok_can, "level %d, letter %d: on the canonical closed form [t P + t^-1 (1 - P)] X0 the formal lift of 8V is the constant 8V "
          "(E_n = 0 for n = 1..%d), for both idempotents, in a sample of 8 walks" % (lev, b, NMAX))
    check(None not in first, "level %d, letter %d: on the crossing lift of Proposition 9.18 the formal lift of 8V has a coefficient "
          "that is not integral at 2, in every one of the %d walks; first such order: %s; 2-adic denominator at that order: %s"
          % (lev, b, nw, dict(sorted((k, v) for k, v in first.items() if k is not None)), dict(sorted(dens.items()))))
    summary.append((lev, b, nw, first, dens))
    print("   time %.1f s" % (time.time() - T0))

print()
print("FAILS %d" % len(FAILS))
for f in FAILS:
    print("  " + f)
print("time %.1f s" % (time.time() - T0))
