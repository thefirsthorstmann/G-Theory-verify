"""27 December 2026. The program section_13_6_lemma_13_6_18_the_commuting_twists_over_a_second_frobenius_and_the_two_levels_as_disjoint_subschemes with
all sixteen third-turn matrices in Part A (58,176 cases in convention A); everything else is that program unchanged.

Its text follows. 27 December 2026. An independent
recomputation.

Part A (the scope of Lemmas 13.6.17 and 13.6.18). For G = F diag(s^-a, s^a) and a 2 x 2 matrix M of Laurent polynomials
  over Q(i), "M psi_p commutes with G psi_r" is   eps^a M(s) F diag(s^(-pa), s^(pa)) = F diag(s^-a, s^a) M(s^r),
  with psi_r(s) = s^r and psi_p(s) = eps s^p. By Lemma 13.6.18 the exponents of M lie in [-E, E],
  E = floor((p+1)|a|/(r-1)). The system is linear in the coefficients of M, with entries in Z[i] after
  multiplication by 2. It is reduced modulo the prime P = 998244353 with i -> a square root of -1: full column
  rank modulo P proves that M = 0 is the only solution over Q(i) (a nonzero solution scales to a primitive one,
  which survives reduction). A rank defect modulo P proves nothing and is reported as such.
  Box: r in 2..13 and 38, 47, 59, 101; p in 2..16 and 17, 19, 23, 29, 31, p not a power of r; a in +-1..+-6;
  F one of two third-turn matrices. Convention A: eps = 1. Convention B (only r odd, p even): eps = -1, the lift
  of the Frobenius at 2 to the coordinate s = zeta_2N (psi_2(s) = -s^2).
  Controls: for p = r the twist itself, M = G, solves the system.
Part B. The levels 7 and 9 are disjoint closed subschemes of the torus over Z[i]: exact Bezout identity
  A Phi_28 + B Phi_36 = 1 with A, B in Z[w] (so any two structures at the two levels are restrictions of one
  structure on the torus, by the Chinese remainder theorem).
"""
import sys, time
from fractions import Fraction

P = 998244353
I = pow(3, (P - 1) // 4, P); assert I * I % P == P - 1
def gauss(z): return (z[0] + z[1] * I) % P                       # (re, im) -> F_P
def Fmat(e0, e1, e2, e3):                                        # 2F, entries in Z[i]
    return [[gauss((e0, e1)), gauss((e2, e3))], [gauss((-e2, e3)), gauss((e0, -e1))]]

def rank_of_system(F2, r, p, a, eps, want_solution=None):
    E = ((p + 1) * abs(a)) // (r - 1)
    col = lambda e, j, k: ((e + E) * 4 + 2 * j + k)              # unknown M_e[j][k]
    ncol = 4 * (2 * E + 1)
    sg = 1 if (eps == 1 or a % 2 == 0) else P - 1                # eps^a
    lo = -max(E + p * abs(a), r * E + abs(a)); hi = -lo
    pivots = {}; rank = 0; residual_ok = True
    for n in range(lo, hi + 1):
        for j in (0, 1):
            for k in (0, 1):
                row = {}
                # left: eps^a (M_e F)[j][k] with e = n + pa for k = 0 and e = n - pa for k = 1
                e = n + p * a if k == 0 else n - p * a
                if -E <= e <= E:
                    for m in (0, 1):
                        c = col(e, j, m); row[c] = (row.get(c, 0) + sg * F2[m][k]) % P
                # right: minus (F E_mm M_e)[j][k], e = (n + a)/r for m = 0 and (n - a)/r for m = 1
                for m in (0, 1):
                    num = n + a if m == 0 else n - a
                    if num % r == 0 and -E <= num // r <= E:
                        c = col(num // r, m, k); row[c] = (row.get(c, 0) - F2[j][m]) % P
                row = {c: v for c, v in row.items() if v}
                if want_solution is not None:
                    tot = sum(v * want_solution.get(c, 0) for c, v in row.items()) % P
                    residual_ok = residual_ok and tot == 0
                while row:
                    c = min(row)
                    if c in pivots:
                        f = row[c]; pr = pivots[c]
                        for cc, vv in pr.items():
                            nv = (row.get(cc, 0) - f * vv) % P
                            if nv: row[cc] = nv
                            else: row.pop(cc, None)
                    else:
                        inv = pow(row[c], P - 2, P)
                        pivots[c] = {cc: vv * inv % P for cc, vv in row.items()}; rank += 1
                        break
    return rank, ncol, E, residual_ok

t0 = time.time()
F_A = Fmat(1, 1, 1, 1); F_B = Fmat(-1, 1, -1, 1)
import itertools
ALL16 = [Fmat(*e) for e in itertools.product((1, -1), repeat=4)]
rs = list(range(2, 14)) + [38, 47, 59, 101]
ps = list(range(2, 17)) + [17, 19, 23, 29, 31]
def is_power(p, r):
    x = r
    while x < p: x *= r
    return x == p
print("Part A. Commuting twists M psi_p for G psi_r")
tot = {"A": [0, 0, 0], "B": [0, 0, 0]}          # cases, full rank, cases with (p+1)|a| >= r-1
per_r = {}
for r in rs:
    for p in ps:
        if is_power(p, r): continue
        for a in list(range(-6, 0)) + list(range(1, 7)):
            for F2 in ALL16:
                for conv, eps in (("A", 1), ("B", -1)):
                    if conv == "B" and not (r % 2 == 1 and p % 2 == 0): continue
                    rank, ncol, E, _ = rank_of_system(F2, r, p, a, eps)
                    tot[conv][0] += 1; tot[conv][1] += rank == ncol
                    tot[conv][2] += (p + 1) * abs(a) >= r - 1
                    if conv == "A": per_r[r] = per_r.get(r, 0) + 1
                    if rank != ncol and tot[conv][0] - tot[conv][1] <= 10:
                        print("   rank defect modulo P: conv %s r=%d p=%d a=%d E=%d rank %d of %d" % (conv, r, p, a, E, rank, ncol))
    print("   r = %3d done, %.0f s" % (r, time.time() - t0), flush=True)
print("   cases per r (convention A):", per_r)
for conv in ("A", "B"):
    c = tot[conv]
    print("   convention %s: %d cases, full column rank (only M = 0) in %d; of the cases, %d have (p+1)|a| >= r-1"
          % (conv, c[0], c[1], c[2]))
# controls: p = r, M = G solves the system (M_e: exponent -a in column 0, +a in column 1; scaled by 2)
ok_controls = True
for r in (3, 5, 2, 47):
    for a in (1, -2, 3):
        for F2 in (F_A, F_B):
            E = ((r + 1) * abs(a)) // (r - 1); sol = {}
            for j in (0, 1):
                sol[(-a + E) * 4 + 2 * j + 0] = F2[j][0]; sol[(a + E) * 4 + 2 * j + 1] = F2[j][1]
            rank, ncol, E, res = rank_of_system(F2, r, r, a, 1, want_solution=sol)
            ok_controls = ok_controls and res and rank < ncol
print("   controls (p = r: M = G is a solution and the rank is not full):", "hold" if ok_controls else "FAIL")

print("Part B. The levels 7 and 9 on the torus")
def cyclo(n):
    import math
    def pmul(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b): out[i + j] += x * y
        return out
    def pdiv(a, b):
        a = a[:]; q = [0] * (len(a) - len(b) + 1)
        for k in range(len(q) - 1, -1, -1):
            q[k] = Fraction(a[k + len(b) - 1]) / b[-1]
            for j, y in enumerate(b): a[k + j] -= q[k] * y
        assert not any(a); return q
    num = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0: num = pdiv(num, cyclo(d))
    return [int(x) for x in num]
def trim(a):
    while a and a[-1] == 0: a = a[:-1]
    return a
def padd(a, b, s=1):
    out = [Fraction(0)] * max(len(a), len(b))
    for i, x in enumerate(a): out[i] += x
    for i, x in enumerate(b): out[i] += s * x
    return trim(out)
def pmulq(a, b):
    if not a or not b: return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): out[i + j] += x * y
    return trim(out)
def pdivmod(a, b):
    a = a[:]; q = [Fraction(0)] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and a:
        k = len(a) - len(b); c = a[-1] / b[-1]; q[k] = c
        a = trim([x - c * (b[i - k] if 0 <= i - k < len(b) else 0) for i, x in enumerate(a)])
    return trim(q), a
ok_b = True
for m, n in ((14, 18), (28, 36), (7, 9), (7, 63), (9, 63)):
    f = [Fraction(x) for x in cyclo(m)]; g = [Fraction(x) for x in cyclo(n)]
    r0, r1, s0, s1, u0, u1 = f, g, [Fraction(1)], [], [], [Fraction(1)]
    while r1:
        q, rem = pdivmod(r0, r1)
        r0, r1, s0, s1, u0, u1 = r1, rem, s1, padd(s0, pmulq(q, s1), -1), u1, padd(u0, pmulq(q, u1), -1)
    c = r0[0]; assert len(r0) == 1
    A = [x / c for x in s0]; B = [x / c for x in u0]
    assert padd(pmulq(A, f), pmulq(B, g)) == [Fraction(1)]
    integral = all(x.denominator == 1 for x in A + B)
    print("   Phi_%d, Phi_%d: Bezout coefficients integral (the two levels are disjoint over Z): %s" % (m, n, integral))
    ok_b = ok_b and (integral == (m in (14, 28) or (m, n) == (7, 9)))
good = tot["A"][0] == tot["A"][1] and tot["B"][0] == tot["B"][1] and tot["A"][0] == 58176 and ok_controls and ok_b
print("ALL CHECKS HOLD" if good else "SEE THE LINES ABOVE: not every check holds")
sys.exit(0 if good else 1)
