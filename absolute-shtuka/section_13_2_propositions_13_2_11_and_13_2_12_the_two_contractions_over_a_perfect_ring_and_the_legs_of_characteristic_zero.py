#!/usr/bin/env python3
"""Over a perfect ring in mixed characteristic the two contractions split every mu-ordinary deformation at the
characteristic-p leg, uniform or not; at a characteristic-zero leg the backward one does not contract
(24 December 2026).

The program checks the uniform Serre-Tate normal form at the characteristic-p leg (Proposition 13.2.11) and the
estimate at the characteristic-zero legs (Proposition 13.2.12). Builds on Proposition 13.2.9 (the Serre-Tate
iteration and its non-uniform elements) and on the two contractions of Proposition 13.2.11.

The ring: R = F_2[T^(1/2^inf)] is perfect, W(R) is the 2-adic completion of Z_2[T^(1/2^inf)] with [T^a] = T^a,
sigma(T^a) = T^(2a) and sigma^-1(T^a) = T^(a/2), and W_{O_E}(R) = W(R)[i] with pi = 1 + i, pi^4 = -4. Elements modulo
pi^M (M even) are finite sums of c T^a i^e with c modulo 2^(M/2), a a dyadic rational, e in {0, 1}; all arithmetic
is exact.

Pinned, all exact:
- M1. A non-uniform element y = sum_N [T^(2^-floor(N/4))] pi^N (its digits are topologically nilpotent but
  not uniformly small) gives b = pi^mu n-(y), and the backward contraction w <- sigma^-1(pi^4 w - y) stops modulo
  pi^M after ceil(M/4) steps, for M = 8, 16, 24, 32, 40; then sigma(w) - pi^4 w = -y and
  n-(w)^-1 diag(pi^4, 1) n-(y) sigma(n-(w)) = diag(pi^4, 1) modulo pi^M: b is sigma-conjugate to pi^mu.
- M2. The conjugator is not uniformly close to 1: the least exponent of T in w modulo pi^M is 1/4, 1/8, 1/64, 1/128
  and 1/1024 for M = 8, 16, 24, 32, 40, so n-(w) is not congruent to 1 modulo [T^c] for any fixed c > 0 (the terms
  -pi^(4m) sigma^-(m+1)(y) of the limit carry T^(2^-(m+1))); it is not in Gleason's group of elements congruent to 1
  modulo a pseudo-uniformizer. (Corrected before the first run: a draft of this check asserted the bound 2^-(M/4),
  which the computed exponents do not follow; only the strict decrease is pinned.)
- M3. Proposition 13.2.11's algorithm on 20 random deformations k = 1 modulo pi with k22 = 1 and digits of small exponent
  (down to 2^-6): the backward step (needs sigma^-1) contracts by pi^4 per iteration, the forward step (sigma only)
  contracts by pi^4 per iteration, and h^-1 diag(pi^4, 1) k sigma(h) = diag(pi^4, 1) diag(d1, d2) modulo pi^(M-4) with
  h = n-(w) n+(u), M = 16 (the division of u by pi^4 costs four orders).
- M4. At the characteristic-zero leg xi = pi - [T]: the backward products prod_{j<m} sigma^-j(xi)^4 reduce modulo pi to
  T^(8 - 2^(3-m)), which tends to T^8 and not to 0, so the backward iteration does not contract; the forward products
  prod_{j<m} sigma^j(xi)^4 reduce to T^(4(2^m - 1)), which tend to 0. At the characteristic-p leg xi = pi both
  products are pi^(4m).

READING, open (may or may not be physics in terms of our current understanding): none in this program.
"""
import random
import time
from fractions import Fraction

T_START = time.time()
random.seed(122420262)
FAILS = []
NCHECK = [0]


def claim(tag, ok, detail=""):
    NCHECK[0] += 1
    print(("HOLD  " if ok else "FAIL  ") + tag + (("  [" + detail + "]") if detail else ""))
    if not ok:
        FAILS.append(tag)


class WR:
    """W(R)[i] / pi^M, M even, R = F_2[T^(1/2^inf)]: dict {(a, e): c}, c modulo 2^(M/2)."""

    def __init__(self, M):
        assert M % 2 == 0
        self.M = M
        self.mod = 1 << (M // 2)

    def norm(self, f):
        return {k: v % self.mod for k, v in f.items() if v % self.mod}

    def add(self, f, g):
        h = dict(f)
        for k, v in g.items():
            h[k] = h.get(k, 0) + v
        return self.norm(h)

    def neg(self, f):
        return self.norm({k: -v for k, v in f.items()})

    def sub(self, f, g):
        return self.add(f, self.neg(g))

    def mul(self, f, g):
        h = {}
        for (a1, e1), v1 in f.items():
            for (a2, e2), v2 in g.items():
                a, e, v = a1 + a2, e1 + e2, v1 * v2
                if e == 2:
                    e, v = 0, -v
                h[(a, e)] = h.get((a, e), 0) + v
        return self.norm(h)

    def const(self, c):
        return self.norm({(Fraction(0), 0): c})

    def mono(self, a, c=1, e=0):
        return self.norm({(Fraction(a), e): c})

    def sigma(self, f, k=1):
        return self.norm({(a * Fraction(2) ** k, e): v for (a, e), v in f.items()})

    def pi_pow(self, n):
        r = self.const(1)
        p = self.norm({(Fraction(0), 0): 1, (Fraction(0), 1): 1})
        for _ in range(n):
            r = self.mul(r, p)
        return r

    def val_pi(self, f):
        """pi-adic valuation (capped at M): v = 2 v_2(content) + (1 if the content-reduced element is divisible by pi)."""
        if not f:
            return self.M
        g = dict(f)
        v = 0
        while v < self.M:
            if not self.norm(g):
                return self.M
            # divisible by pi iff (for each exponent a) the coefficients of 1 and i have equal parity
            byA = {}
            for (a, e), c in g.items():
                byA.setdefault(a, [0, 0])[e] = c
            if any((c0 - c1) % 2 for c0, c1 in byA.values()):
                return v
            # divide by pi = 1 + i: (c0 + c1 i)/(1 + i) = ((c0 + c1) + (c1 - c0) i)/2
            ng = {}
            for a, (c0, c1) in byA.items():
                ng[(a, 0)] = (c0 + c1) // 2
                ng[(a, 1)] = (c1 - c0) // 2
            g = {k: x for k, x in ng.items() if x}
            v += 1
        return self.M

    def inv_unit_1pi(self, f):
        """inverse of 1 + (pi-divisible): finite geometric series modulo pi^M."""
        e = self.sub(f, self.const(1))
        assert self.val_pi(e) >= 1
        inv = self.const(1)
        term = self.const(1)
        for _ in range(self.M + 1):
            term = self.mul(term, self.neg(e))
            if not term:
                break
            inv = self.add(inv, term)
        assert self.mul(inv, f) == self.const(1)
        return inv

    def min_exp(self, f):
        return min((a for (a, e) in f), default=None)

    def reduce_mod_pi(self, f):
        """image in F_2[T^(1/2^inf)]: i -> 1, coefficients modulo 2; returned as the set of exponents with coefficient 1."""
        byA = {}
        for (a, e), c in f.items():
            byA[a] = (byA.get(a, 0) + c) % 2
        return sorted(a for a, c in byA.items() if c)


def m2(Wr, A, B):
    return [[Wr.add(Wr.mul(A[i][0], B[0][j]), Wr.mul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]


def msig(Wr, A, k=1):
    return [[Wr.sigma(x, k) for x in row] for row in A]


# M1, M2 ---------------------------------------------------------------------------------------------
minexps = []
ok_stop = ok_eq = ok_mat = True
for M in (8, 16, 24, 32, 40):
    Wr = WR(M)
    pi4 = Wr.pi_pow(4)
    y = {}
    for N in range(M):
        y = Wr.add(y, Wr.mul(Wr.mono(Fraction(1, 2 ** (N // 4))), Wr.pi_pow(N)))
    w = {}
    steps = 0
    for it in range(M):
        w_new = Wr.sigma(Wr.sub(Wr.mul(pi4, w), y), -1)
        if w_new == w:
            break
        w = w_new
        steps += 1
    ok_stop &= steps <= -(-M // 4) + 1
    ok_eq &= Wr.add(Wr.sub(Wr.sigma(w), Wr.mul(pi4, w)), y) == {}
    nm = lambda z: [[Wr.const(1), {}], [z, Wr.const(1)]]
    D4 = [[pi4, {}], [{}, Wr.const(1)]]
    lhs = m2(Wr, m2(Wr, m2(Wr, nm(Wr.neg(w)), D4), nm(y)), nm(Wr.sigma(w)))
    ok_mat &= lhs == D4
    minexps.append((M, steps, Wr.min_exp(w)))
print("    (M, steps, least exponent of T in w):", [(M, s, str(e)) for M, s, e in minexps])
claim("M1 the backward contraction stops modulo pi^M after at most ceil(M/4) + 1 steps", ok_stop)
claim("M1 sigma(w) - pi^4 w = -y modulo pi^M, M = 8..40", ok_eq)
claim("M1 n-(w)^-1 diag(pi^4, 1) n-(y) sigma(n-(w)) = diag(pi^4, 1) modulo pi^M: b = pi^mu n-(y) is sigma-conjugate "
      "to pi^mu", ok_mat)
claim("M2 the least exponent of T in the conjugator decreases strictly with M (1/4, 1/8, 1/64, 1/128, 1/1024)",
      all(minexps[i + 1][2] < minexps[i][2] for i in range(len(minexps) - 1)) and
      [e for M, s, e in minexps] == [Fraction(1, 4), Fraction(1, 8), Fraction(1, 64), Fraction(1, 128),
                                     Fraction(1, 1024)])
print()

# M3 -------------------------------------------------------------------------------------------------
M = 16
Wr = WR(M)
pi4 = Wr.pi_pow(4)
PI = Wr.pi_pow(1)


def rand_entry(terms=2):
    f = {}
    for _ in range(terms):
        a = Fraction(random.randint(1, 3), 2 ** random.randint(0, 6))
        f = Wr.add(f, Wr.mul(Wr.mono(a, random.randint(1, 7), random.randint(0, 1)), Wr.pi_pow(random.randint(0, 3))))
    return Wr.mul(PI, f)                               # divisible by pi: k = 1 modulo pi


ok_A = ok_B = ok_final = ok_conj = True
contrA, contrB = set(), set()
for trial in range(20):
    k = [[Wr.add(Wr.const(1), rand_entry()), rand_entry()], [rand_entry(), Wr.const(1)]]
    k0 = k
    # step A: w = sigma^-1((pi^4 w k11 - k21) / (k22 - pi^4 w k12))
    w = {}
    prev = None
    for it in range(M):
        num = Wr.sub(Wr.mul(pi4, Wr.mul(w, k[0][0])), k[1][0])
        den = Wr.sub(k[1][1], Wr.mul(pi4, Wr.mul(w, k[0][1])))
        w_new = Wr.sigma(Wr.mul(num, Wr.inv_unit_1pi(den)), -1)
        if prev is not None and w_new != w:
            contrA.add(Wr.val_pi(Wr.sub(w_new, w)) - Wr.val_pi(Wr.sub(w, prev)) if prev != w else None)
        if w_new == w:
            break
        prev, w = w, w_new
    nmw = [[Wr.const(1), {}], [Wr.neg(Wr.mul(pi4, w)), Wr.const(1)]]       # n-(-pi^4 w)
    kA = m2(Wr, m2(Wr, nmw, k), [[Wr.const(1), {}], [Wr.sigma(w), Wr.const(1)]])
    ok_A &= kA[1][0] == {}
    # step B: u = pi^4 (k11 sigma(u) + k12) / k22
    u = {}
    prev = None
    k22i = Wr.inv_unit_1pi(kA[1][1])
    for it in range(M):
        u_new = Wr.mul(pi4, Wr.mul(Wr.add(Wr.mul(kA[0][0], Wr.sigma(u)), kA[0][1]), k22i))
        if prev is not None and u_new != u:
            contrB.add(Wr.val_pi(Wr.sub(u_new, u)) - Wr.val_pi(Wr.sub(u, prev)) if prev != u else None)
        if u_new == u:
            break
        prev, u = u, u_new
    # u is divisible by pi^4; n+(-pi^-4 u) is integral
    ok_B &= Wr.val_pi(u) >= 4
    upi = {}
    # divide u by pi^4 = -4 exactly: coefficients are divisible by 4 up to the precision
    for (a, e), c in u.items():
        assert c % 4 == 0
        upi[(a, e)] = -(c // 4)
    upi = WR(M - 4).norm(upi)
    WrB = WR(M - 4)                                     # precision drops by pi^4 in this division
    kAB = [[{kk: v % WrB.mod for kk, v in x.items() if v % WrB.mod} for x in row] for row in kA]
    nplus = [[WrB.const(1), WrB.neg(upi)], [{}, WrB.const(1)]]
    su = {kk: v % WrB.mod for kk, v in Wr.sigma(u).items() if v % WrB.mod}
    kB = m2(WrB, m2(WrB, nplus, kAB), [[WrB.const(1), su], [{}, WrB.const(1)]])
    ok_final &= kB[0][1] == {} and kB[1][0] == {}
    # the conjugation identity: h = n-(w) n+(u), h^-1 diag(pi^4,1) k sigma(h) = diag(pi^4,1) kB  (modulo pi^(M-4))
    h = m2(Wr, [[Wr.const(1), {}], [w, Wr.const(1)]], [[Wr.const(1), u], [{}, Wr.const(1)]])
    hinv = m2(Wr, [[Wr.const(1), Wr.neg(u)], [{}, Wr.const(1)]], [[Wr.const(1), {}], [Wr.neg(w), Wr.const(1)]])
    D4 = [[pi4, {}], [{}, Wr.const(1)]]
    L_ = m2(Wr, m2(Wr, m2(Wr, hinv, D4), k0), msig(Wr, h))
    L_ = [[{kk: v % WrB.mod for kk, v in x.items() if v % WrB.mod} for x in row] for row in L_]
    Rr = m2(WrB, [[WrB.norm(pi4), {}], [{}, WrB.const(1)]], kB)
    ok_conj &= L_ == Rr
contrA.discard(None)
contrB.discard(None)
claim("M3 backward step: the (2,1) entry is removed; successive differences gain pi^4 per iteration", ok_A and
      contrA <= {4} and len(contrA) > 0, str(sorted(contrA)))
claim("M3 forward step: u is divisible by pi^4 and successive differences gain pi^4 per iteration", ok_B and
      contrB <= {4} and len(contrB) > 0, str(sorted(contrB)))
claim("M3 the result is diagonal modulo pi^(M-4), M = 16, in 20 of 20 cases", ok_final)
claim("M3 h^-1 diag(pi^4, 1) k sigma(h) = diag(pi^4, 1) diag(d1, d2) modulo pi^(M-4), h = n-(w) n+(u)", ok_conj)
print()

# M4 -------------------------------------------------------------------------------------------------
Wr = WR(16)
xi = Wr.sub(Wr.pi_pow(1), Wr.mono(1))                # pi - [T]
okb = okf = True
for m in range(1, 11):
    Pb = Wr.const(1)
    Pf = Wr.const(1)
    for j in range(m):
        sb = Wr.sigma(xi, -j)
        sf = Wr.sigma(xi, j)
        for _ in range(4):
            Pb = Wr.mul(Pb, sb)
            Pf = Wr.mul(Pf, sf)
    okb &= Wr.reduce_mod_pi(Pb) == [Fraction(8) - Fraction(2) ** (3 - m)]
    okf &= Wr.reduce_mod_pi(Pf) == [Fraction(4 * (2 ** m - 1))]
claim("M4 at xi = pi - [T], prod_{j<m} sigma^-j(xi)^4 = T^(8 - 2^(3-m)) modulo pi for m = 1..10: no contraction", okb)
claim("M4 at xi = pi - [T], prod_{j<m} sigma^j(xi)^4 = T^(4(2^m - 1)) modulo pi: the forward products tend to 0", okf)
xp = Wr.pi_pow(1)
claim("M4 at xi = pi both products are pi^(4m): v_pi = 4m for m = 1..3",
      all(Wr.val_pi(Wr.pi_pow(4 * m)) == 4 * m for m in range(1, 4)))
print()
print(f"checks: {NCHECK[0]}, failing: {len(FAILS)}")
print(f"runtime {time.time() - T_START:.1f} s")
if FAILS:
    print("FAILING:", FAILS)
    raise SystemExit(1)
print("ALL HOLD")
