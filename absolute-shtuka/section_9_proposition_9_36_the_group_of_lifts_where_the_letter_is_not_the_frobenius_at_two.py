#!/usr/bin/env python3
"""The group of lifts where the letter is not the Frobenius at 2 (24-25 December 2026).

The program computes the structure of the group of lifts at levels 7 and 14, for the letters 3 and 5, and for the
letter 5 at levels 9 and 18 (Proposition 9.36); level 9 with the letter 2 is the control.

Setting (Proposition 9.32). In the eigenbasis of
the canonical lift the Frobenius acts on the line of positive slope by lambda g_P and on the line of negative slope by
lambda^-1 g_N, with g_P, g_N constant units of O = R (x) Z_2 and lambda = pi - u. Multiplication by lambda identifies the
group of lifts with a fixed leg with

    G = u A / T(u A),   T(x) = g_N s~(x) - lambda^2 g_P x,   A = O[[u]],  s~ = (s on O, u -> u^D).

Here O = Z_2[z]/Phi_n(z), n = 28 at levels 7 and 14 (O = W(F_8)[i] x W(F_8)[i], the two places over 2) and n = 36 at
levels 9 and 18 (O = W(F_64)[i]); s is the letter's lift, z -> z^e, of order 6 on O with fixed ring O_F = Z_2[i]:
    level 7, 14, letter 3: e = 17, D = 4;  letter 5: e = 5, D = 2;
    level 9, 18, letter 2 (11): e = 29, D = 2 (the case of Proposition 9.32, the control);  letter 5: e = 5, D = 32.

Proposition 9.36, proved by hand: for D = 2, G = O_F^12 + O_F/pi^a with a = min(2, v_pi(N(h) - 1)),
h = g_N/g_P and N the product of the six conjugates under s; for D >= 4, G = O_F^12 with no torsion. Over Z_2,
O_F/pi^2 = (Z/2)^2 and O_F/pi = Z/2, so the torsion shows as two, one or no elementary divisors of valuation 1 that do
not move as the truncation grows, while the free part shows as twenty-four divisors that grow.

Pinned, exact (integers modulo 2^64, far above every valuation that occurs):
  A  the letter matrices: s^6 = 1 on O, s(i) = i, and the fixed module of s is Z_2 + Z_2 i, for the four (n, e);
  B  for each (n, e) and several pairs of units (g_P, g_N), the 2-adic elementary divisors of T on u A / u^(M+1) A for
     two truncations M (10 and 12; 34 and 36 for D = 32, so that the term in u^32 enters): the number of divisors of valuation 1 common to both is
     2 when D = 2 and a = 2, 1 when D = 2 and a = 1, and 0 when D >= 4; the others grow, and their number is 24;
  C  the walk: rho^2 = -231 (level 7) and -255 (level 9) in Z_2 with nu = (-5 + rho)/16, resp. (1 + rho)/16, of valuation
     3; k = nu/8 is odd and v_2(1 + k^2) = 1, so N(h) = -k^-2 has v_pi(N(h) - 1) = 2 and a = 2.

READING, open (may or may not be physics in terms of our current understanding): none is drawn here.
"""
import random
import time

import sympy as sp

T0 = time.time()
FAILS = []
KB = 64
MOD = 1 << KB


def check(cond, label):
    print(("PASS  " if cond else "FAIL  ") + label)
    if not cond:
        FAILS.append(label)


def v2(x):
    x %= MOD
    if x == 0:
        return KB
    k = 0
    while x % 2 == 0:
        x //= 2
        k += 1
    return k


class Ring:
    def __init__(self, n):
        Z = sp.symbols('z')
        self.n = n
        self.PHI = [int(c) for c in reversed(sp.Poly(sp.cyclotomic_poly(n, Z), Z).all_coeffs())]
        self.d = len(self.PHI) - 1
        self.iexp = n // 4

    def red(self, c):
        c = list(c)
        d = self.d
        while len(c) > d:
            lead = c.pop()
            if lead:
                base = len(c) - d
                for k in range(d):
                    c[base + k] -= lead * self.PHI[k]
        c = c + [0] * (d - len(c))
        return [x % MOD for x in c]

    def mono(self, j):
        c = [0] * (j + 1)
        c[j] = 1
        return self.red(c)

    def mul(self, a, b):
        c = [0] * (2 * self.d)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        c[i + j] += x * y
        return self.red(c)

    def aut(self, a, e):
        out = [0] * self.d
        for j, x in enumerate(a):
            if x:
                m = self.mono((e * j) % self.n)
                out = [(o + x * y) % MOD for o, y in zip(out, m)]
        return out

    def mulmat(self, g):           # columns: g z^j
        cols = [self.mul(g, self.mono(j)) for j in range(self.d)]
        return [[cols[j][r] for j in range(self.d)] for r in range(self.d)]

    def autmat(self, e):
        cols = [self.mono((e * j) % self.n) for j in range(self.d)]
        return [[cols[j][r] for j in range(self.d)] for r in range(self.d)]

    def el(self, dct):
        c = [0] * self.n
        for e, v in dct.items():
            c[e % self.n] += v
        return self.red(c)

    def add(self, a, b):
        return [(x + y) % MOD for x, y in zip(a, b)]

    def sub(self, a, b):
        return [(x - y) % MOD for x, y in zip(a, b)]


def matmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) % MOD for j in range(p)] for i in range(n)]


def is_unit(Rg, g):
    """g is a unit at every place over 2 iff its norm to Q is odd, iff its multiplication matrix is invertible mod 2."""
    M = [[x % 2 for x in row] for row in Rg.mulmat(g)]
    n = len(M)
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, n) if M[i][c]), None)
        if piv is None:
            return False
        M[r], M[piv] = M[piv], M[r]
        for i in range(n):
            if i != r and M[i][c]:
                M[i] = [(x + y) % 2 for x, y in zip(M[i], M[r])]
        r += 1
    return True


def tnorm(Rg, g, e):
    out = Rg.el({0: 1})
    cur = g
    for _ in range(6):
        out = Rg.mul(out, cur)
        cur = Rg.aut(cur, e)
    return out


def elem_divs(M):
    """2-adic elementary divisors (valuations) of an integer matrix modulo 2^KB, by full pivoting on least valuation."""
    A = [[x % MOD for x in row] for row in M]
    n = len(A)
    vals = []
    rows = list(range(n))
    cols = list(range(n))
    for step in range(n):
        best = None
        for ii in range(step, n):
            row = A[rows[ii]]
            for jj in range(step, n):
                x = row[cols[jj]]
                if x:
                    vv = v2(x)
                    if best is None or vv < best[0]:
                        best = (vv, ii, jj)
                        if vv == 0:
                            break
            if best is not None and best[0] == 0:
                break
        if best is None:
            vals.extend([KB] * (n - step))
            break
        vv, ii, jj = best
        rows[step], rows[ii] = rows[ii], rows[step]
        cols[step], cols[jj] = cols[jj], cols[step]
        pr = A[rows[step]]
        p = pr[cols[step]]
        w = p >> vv
        winv = pow(w, -1, MOD)
        vals.append(vv)
        for ii in range(step + 1, n):
            r_ = A[rows[ii]]
            a = r_[cols[step]]
            if a:
                f = ((a >> vv) * winv) % MOD
                for jj in range(step, n):
                    c_ = cols[jj]
                    if pr[c_]:
                        r_[c_] = (r_[c_] - f * pr[c_]) % MOD
    return vals


def T_matrix(Rg, e, D, gP, gN, M):
    d = Rg.d
    pi = Rg.el({0: 1, Rg.iexp: 1})
    pi2 = Rg.mul(pi, pi)
    two_pi = [(2 * x) % MOD for x in pi]
    S = Rg.autmat(e)
    blocks = {}
    mN = matmul(Rg.mulmat(gN), S)
    mP0 = Rg.mulmat(Rg.mul(pi2, gP))
    mP1 = Rg.mulmat(Rg.mul(two_pi, gP))
    mP2 = Rg.mulmat(gP)
    big = [[0] * (d * M) for _ in range(d * M)]

    def put(k, j, B, sign):
        for r in range(d):
            for c in range(d):
                big[(k - 1) * d + r][(j - 1) * d + c] = (big[(k - 1) * d + r][(j - 1) * d + c] + sign * B[r][c]) % MOD
    for j in range(1, M + 1):
        if D * j <= M:
            put(D * j, j, mN, 1)
        put(j, j, mP0, -1)
        if j + 1 <= M:
            put(j + 1, j, mP1, 1)
        if j + 2 <= M:
            put(j + 2, j, mP2, -1)
    return big


print("Proposition 9.36: the group of lifts where the letter is not the Frobenius at 2")
print()
CASES = [
    ("level 7 and 14, letter 5", 28, 5, 2),
    ("level 7 and 14, letter 3", 28, 17, 4),
    ("level 9, letter 2, and level 18, letter 11 (the case of Proposition 9.32, control)", 36, 29, 2),
    ("level 9 and 18, letter 5", 36, 5, 32),
]
RINGS = {28: Ring(28), 36: Ring(36)}
print("== A. the letter's lift on O")
for name, n, e, D in CASES:
    Rg = RINGS[n]
    S = Rg.autmat(e)
    P = [[1 if r == c else 0 for c in range(Rg.d)] for r in range(Rg.d)]
    pw = []
    for k in range(7):
        pw.append(P)
        P = matmul(P, S)
    order6 = pw[6] == [[1 if r == c else 0 for c in range(Rg.d)] for r in range(Rg.d)] and all(pw[k] != pw[0] for k in range(1, 6))
    ii = Rg.el({Rg.iexp: 1})
    fixes_i = Rg.aut(ii, e) == ii
    # fixed vectors: kernel of S - 1 over Q has dimension 2 (spanned by 1 and i)
    Mq = sp.Matrix([[S[r][c] - (1 if r == c else 0) for c in range(Rg.d)] for r in range(Rg.d)])
    Mq = Mq.applyfunc(lambda x: x if x < MOD // 2 else x - MOD)
    ker = Mq.nullspace()
    check(order6 and fixes_i and len(ker) == 2, "%s: s = (z -> z^%d) has order 6 on O, fixes i, and its fixed space has rank 2 (O_F = Z_2[i]); D = %d" % (name, e, D))
print()
print("== B. elementary divisors of T on u A / u^(M+1) A")
random.seed(20261224)


def rand_unit(Rg):
    while True:
        g = [random.randint(-3, 3) for _ in range(Rg.d)]
        g = [x % MOD for x in g]
        if is_unit(Rg, g):
            return g


def vpi_diff(Rg, NgN, NgP):
    dlt = Rg.sub(NgN, NgP)
    a, b = dlt[0], dlt[Rg.iexp]
    others = all(x == 0 for k, x in enumerate(dlt) if k not in (0, Rg.iexp))
    a = a if a < MOD // 2 else a - MOD
    b = b if b < MOD // 2 else b - MOD
    if a == 0 and b == 0:
        return KB, others
    return v2(a * a + b * b), others


for name, n, e, D in CASES:
    Rg = RINGS[n]
    one = Rg.el({0: 1})
    ii = Rg.el({Rg.iexp: 1})
    pairs = [(one, one), (one, ii)]
    want = {0: 0, 1: 0, 2: 0}
    tries = 0
    while len(pairs) < 6 and tries < 400:
        tries += 1
        gP, gN = rand_unit(Rg), rand_unit(Rg)
        vv, _ = vpi_diff(Rg, tnorm(Rg, gN, e), tnorm(Rg, gP, e))
        cls = min(2, vv)
        if want[cls] < 2:
            want[cls] += 1
            pairs.append((gP, gN))
    Ms = (10, 12) if D <= 4 else (34, 36)    # for D = 32 the truncation must pass u^32 for the Frobenius term to enter
    for gP, gN in pairs:
        NgP, NgN = tnorm(Rg, gP, e), tnorm(Rg, gN, e)
        vv, in_OF = vpi_diff(Rg, NgN, NgP)
        a_pred = min(2, vv) if D == 2 else 0
        res = {}
        for M in Ms:
            vals = elem_divs(T_matrix(Rg, e, D, gP, gN, M))
            res[M] = sorted(x for x in vals if x > 0)
        stuck = [x for x in res[Ms[0]] if x == 1]
        stuck2 = [x for x in res[Ms[1]] if x == 1]
        grow0 = [x for x in res[Ms[0]] if x > 1]
        grow1 = [x for x in res[Ms[1]] if x > 1]
        ok = (in_OF and len(stuck) == len(stuck2) == (2 if a_pred == 2 else (1 if a_pred == 1 else 0))
              and len(grow0) == len(grow1) == 24 and sum(grow1) > sum(grow0))
        check(ok, "%s: v_pi(N(g_N) - N(g_P)) = %s, predicted torsion %s; divisors of valuation 1 at M = %d, %d: %d, %d; growing: %d, %d "
              "(sums %d -> %d)" % (name, vv if vv < KB else "inf", ("O_F/pi^%d" % a_pred) if a_pred else "none", Ms[0], Ms[1],
                                   len(stuck), len(stuck2), len(grow0), len(grow1), sum(grow0), sum(grow1)))
    print("   time %.1f s" % (time.time() - T0))
print()
print("== C. the walk's norm")


def sqrt2(a, nb=KB):
    """a square root of a = 1 mod 8 in Z/2^nb, by Hensel lifting."""
    x = 1
    for k in range(3, nb):
        if (x * x - a) % (1 << (k + 1)):
            x += 1 << (k - 1)
    assert (x * x - a) % (1 << nb) == 0 or (x * x - a) % (1 << (nb - 1)) == 0
    return x % (1 << nb)


for lev, W2, c0 in ((7, -231, -5), (9, -255, 1)):
    r0 = sqrt2(W2 % MOD)
    roots = [r0, (-r0) % MOD]
    good = [r for r in roots if v2((c0 + r) % MOD) == 7]
    ok = len(good) == 1
    if ok:
        rho = good[0]
        k = ((c0 + rho) % MOD) >> 7
        ok = k % 2 == 1 and v2(1 + k * k) == 1
    check(ok, "level %d: rho^2 = %d in Z_2; nu = (%d + rho)/16 has 2-adic valuation 3 for exactly one root; k = nu/8 is odd and "
          "v_2(1 + k^2) = 1, so N(h) = -k^-2 gives v_pi(N(h) - 1) = 2 and a = 2" % (lev, W2, c0))
print()
print("FAILS %d" % len(FAILS))
for f in FAILS:
    print("  " + f)
print("time %.1f s" % (time.time() - T0))
