#!/usr/bin/env python3
"""27 December 2026. Labellings, pairs of levels, and the turning unit as M1 at t = pi.

Pinned, all exact:
- on the digits, level 9's Frobenius is level 7's followed by the exchange (4 5) (Proposition 10.4);
- of the 720 bijections of the units mod 7 with the units mod 9, 54 give "one exchange", 18 of them the exchange (4 5);
- the mirror quotient gives a bijection kappa of mirror pairs; 8 bijections cover it; for each, level 9's Frobenius
  is level 7's followed by an odd number of mirror exchanges: 6 with one, 2 with three; the digit bijection covers
  kappa exactly when zeta = omega + 1/omega; the bijection built from the quadratic character turns level 9's
  Frobenius into the letter 5 at level 7;
- pairs of odd levels up to 99: where the facts of Proposition 10.1 hold; where "one exchange" holds for some bijection;
- F0 = M1(pi) g0 with g0 = [[1, pi], [-1, -i]] of determinant 1; which third turns have F O^2 = M1(pi) O^2."""
import itertools, math
from fractions import Fraction as Fr
FAILS = 0; CHECKS = 0
def ok(c, msg=""):
    global FAILS, CHECKS
    CHECKS += 1
    if not c: FAILS += 1; print("FAIL", msg)
U7, U9 = [1, 2, 3, 4, 5, 6], [1, 2, 4, 5, 7, 8]
dig = {r: (10 * r) // 7 for r in U7}
print("Section 1. The digits")
ok(sorted(dig.values()) == U9, "digits of 1/7 in base ten are the units mod 9")
F9 = {d: (2 * d) % 9 for d in U9}
def conj(b):  # b: U7 -> U9 ; b F7 b^-1 on U9
    return {b[r]: b[(2 * r) % 7] for r in U7}
def delta(b):  # F9 o (b F7 b^-1)^-1 as a permutation of U9
    P = conj(b); Pinv = {v: k for k, v in P.items()}
    return {d: F9[Pinv[d]] for d in U9}
def moved(p): return sorted(d for d in U9 if p[d] != d)
ok(moved(delta(dig)) == [4, 5], "F9 = (4 5) o F7 on the digits")
print("Section 2. The 720 bijections")
one = four5 = 0
for perm in itertools.permutations(U9):
    b = dict(zip(U7, perm)); m = moved(delta(b))
    if len(m) == 2: one += 1; four5 += (m == [4, 5])
print("  one exchange:", one, " with the exchange (4 5):", four5); ok(one == 54 and four5 == 18, "54 and 18")
print("Section 3. The mirror quotient on labels, in F_64 = F_2[w]/(w^6 + w^3 + 1)")
def pm(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    while r.bit_length() > 6: r ^= 0b1001001 << (r.bit_length() - 7)
    return r
def pw(a, e):
    r = 1
    for _ in range(e % 63): r = pm(r, a)
    return r
w = 2
def kappa_ok(zeta, b):  # does b^-1 : U9 -> U7 carry the pair of w^d to the pair containing j(w^d) ?
    binv = {v: k for k, v in b.items()}
    return all((pw(w, d) ^ pw(w, 9 - d)) in (pw(zeta, binv[d]), pw(zeta, 7 - binv[d])) for d in U9)
z = w ^ pw(w, 8); roots_plus = [z, pw(z, 2), pw(z, 4)]
ok([kappa_ok(zz, dig) for zz in roots_plus] == [True, False, False], "digit labelling covers kappa exactly when zeta = w + 1/w")
cover = [dict(zip(U7, perm)) for perm in itertools.permutations(U9) if kappa_ok(z, dict(zip(U7, perm)))]
cnt = {}
for b in cover:
    m = moved(delta(b)); ok(all(delta(b)[d] in (d, 9 - d) for d in U9) and (len(m) // 2) % 2 == 1, "odd number of mirror exchanges")
    cnt[len(m) // 2] = cnt.get(len(m) // 2, 0) + 1
print("  bijections covering kappa:", len(cover), " by number of mirror exchanges:", cnt)
ok(len(cover) == 8 and cnt == {1: 6, 3: 2}, "8 = 6 + 2")
chi = {1: 1, 4: 1, 7: 1, 2: -1, 5: -1, 8: -1}       # the quadratic character modulo 9
can = {}                                            # beta_can^-1 : U7 -> U9, w^d -> j(w^d)^chi(d)
for d in U9:
    t = pw(w, d) ^ pw(w, 9 - d); t = t if chi[d] == 1 else pw(t, 6)
    can[next(r for r in U7 if pw(z, r) == t)] = d
ok(sorted(can) == U7 and kappa_ok(z, can), "beta_can is a bijection covering kappa")
ok(all(can[(5 * r) % 7] == F9[can[r]] for r in U7), "under beta_can level 9's Frobenius is the letter 5 = -2 at level 7")
print("Section 4. Pairs of odd levels up to 99")
def order(n): return next(k for k in range(1, n) if pow(2, k, n) == 1)
tot = lambda n: sum(1 for k in range(1, n + 1) if math.gcd(k, n) == 1)
L = list(range(3, 100, 2)); f1 = []; f1m = []; f2 = []
for N1 in L:
    for N2 in L:
        if N1 == N2: continue
        o1, o2 = order(N1), order(N2)
        if o2 % o1 == 0: f1.append((N1, N2))
        if o2 == 2 * o1 and pow(2, o1, N2) == N2 - 1: f1m.append((N1, N2))
        if tot(N1) == 2 * o1 and tot(N2) == o2 == 2 * o1: f2.append((N1, N2))
print("  legs of N1 are points over the residue field of N2 (ord N1 divides ord N2):", len(f1), "of", len(L) * (len(L) - 1), "ordered pairs")
print("  and the map is the quotient by a Frobenius power equal to the mirror of N2:", len(f1m), "pairs; with N1 = 7:", [p for p in f1m if p[0] == 7])
print("  two cycles of length f at N1, one of length 2f at N2 (one exchange for some bijection):", f2)
ok((7, 9) in f1 and (7, 9) in f1m and (7, 9) in f2, "(7, 9) in each family")
print("Section 5. The turning unit as an elementary modification at t = pi")
class G:  # Gaussian rationals
    def __init__(s, a, b=0): s.a, s.b = Fr(a), Fr(b)
    def __add__(s, o): return G(s.a + o.a, s.b + o.b)
    def __sub__(s, o): return G(s.a - o.a, s.b - o.b)
    def __mul__(s, o): return G(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a)
    def inv(s): n = s.a * s.a + s.b * s.b; return G(s.a / n, -s.b / n)
    def __eq__(s, o): return s.a == o.a and s.b == o.b
    def integral(s): return s.a.denominator == 1 and s.b.denominator == 1
def mm(A, B): return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in (0, 1)] for i in (0, 1)]
pi, I, one, zero = G(1, 1), G(0, 1), G(1), G(0); h = G(Fr(1, 2))
M1pi = [[one, pi.inv()], [one, one + pi.inv()]]; g0 = [[one, pi], [G(-1), G(0, -1)]]
F0 = [[h * G(1, 1), h * G(1, 1)], [h * G(-1, 1), h * G(1, -1)]]
ok(mm(M1pi, g0) == F0, "F0 = M1(pi) g0"); ok(g0[0][0] * g0[1][1] - g0[0][1] * g0[1][0] == one, "det g0 = 1")
M1inv = [[one + pi.inv(), G(-1) * pi.inv()], [G(-1), one]]
same = 0; ls = {}
for e0, e1, e2, e3 in itertools.product((1, -1), repeat=4):
    Ft = [[h * G(e0, e3), h * G(e2, e1)], [h * G(-e2, e1), h * G(e0, -e3)]]
    gF = mm(M1inv, Ft); integral = all(v.integral() for row in gF for v in row); same += integral
    l = Ft[1][0] * Ft[0][0].inv(); key = (int(l.a), int(l.b)); ls[key] = ls.get(key, 0) + 1
    ok(integral == (key in ((0, 1), (0, -1))), "F O^2 = M1(pi) O^2 exactly when l = i or -i")
print("  third-turn matrices with F O^2 = M1(pi) O^2:", same, "of 16;  values of l = F21/F11 (re, im):", ls)
print("CHECKS:", CHECKS, " FAILS:", FAILS)
