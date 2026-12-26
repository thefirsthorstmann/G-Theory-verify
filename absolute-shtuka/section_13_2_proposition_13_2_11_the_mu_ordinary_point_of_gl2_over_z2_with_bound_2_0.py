"""The mu-ordinary point of GL_2 over Z_2 with the bound (2, 0) (25 December 2026).

Exact checks for Proposition 13.2.11(iii) (Parts A to D) and for the proof of Proposition 13.2.52, which
Proposition 13.2.53 uses (Part E): GL_2 over Z_2, the bound (2, 0), and its mu-ordinary point b1 = diag(4, 1).
Builds on the proof of Proposition 13.2.11(i) and (ii).  Exact arithmetic throughout: Fractions, and residues
modulo 2^N in W(F_2) = Z_2 and in W(F_4) = Z_2[omega], omega^2 + omega + 1 = 0, with sigma(omega) = omega^2.

Pinned, all exact:
- A. For b = b1 k and g = n-(w), sigma-conjugation gives b1 k' with
  k'_21 = k_21 + k_22 s - 4 w (k_11 + k_12 s), s = sigma(w); so the lower left entry is cleared
  exactly when s = F(w) = (4 w k_11 - k_21)/(k_22 - 4 w k_12), and
  F(w) - F(w') = 4 det(k) (w - w')/((k_22 - 4 w k_12)(k_22 - 4 w' k_12)).  Both are identities of
  rational functions, checked at 400 random rational points in independent variables.
- B. For k' upper triangular and g = n+(x), the upper right entry of n+(-x/4) k' n+(sigma x) is
  k'_11 sigma(x) + k'_12 - (x/4) k'_22, checked the same way.
- C. Over W(F_4) modulo 2^24, for 60 random k in GL_2 with k_22 a unit, the iteration
  w -> sigma^-1(F(w)) gains two binary digits per step and is stable after at most 13
  iterations (12 to reach the fixed point modulo 2^24 and one to detect it); the second
  iteration x -> 4 (k'_11 sigma(x) + k'_12)/k'_22 behaves the same way; the fixed point x is
  4 times an element of A; and the result is b1 diag(t1, t2) with t1, t2 units.  (The first
  draft of this check compared the upper right entry with itself, a tautology; it was replaced
  by the fixed-point condition before the first run.)
- D. Over Z_2 modulo 2^12, for 2000 random k in GL_2: the entries of b1 k b1 have least
  valuation 0 and determinant of valuation 4 exactly when k_22 is a unit, and least valuation
  at least 1 otherwise; so b1 k b1 lies in K diag(16, 1) K exactly when k_22 is a unit.
- E. The lattices L with 4 L0 in L in L0 and [L0 : L] = q^2, for W(F_q), q = 2 and 4, number
  1 + q + q^2; those not in 2 L0 (relative position (2, 0)) number q + q^2; and those containing
  an element beta e1 + e2 (the Hermite locus a = 2, the perfection of A^2 with the two
  Teichmueller digits of beta modulo 4 as coordinates, through b1 L0 at beta = 0) number q^2.

READING, open (may or may not be physics in terms of our current understanding): none.
"""
import random
import sys
import time
from fractions import Fraction as Fr
from itertools import product

T0 = time.time()
CHECKS = []


def claim(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print(("HOLD  " if ok else "FAIL  ") + name + ("  " + detail if detail else ""))


def mat(a, b):
    return [[a[0][0] * b[0][0] + a[0][1] * b[1][0], a[0][0] * b[0][1] + a[0][1] * b[1][1]],
            [a[1][0] * b[0][0] + a[1][1] * b[1][0], a[1][0] * b[0][1] + a[1][1] * b[1][1]]]


def part_a_b(rng):
    ok_a1 = ok_a2 = ok_b = True
    for _ in range(400):
        k11, k12, k21, k22, w, w2, s, x, sx = (Fr(rng.randint(-50, 50), rng.randint(1, 30)) for _ in range(9))
        b1 = [[4, 0], [0, 1]]
        g_inv = [[1, 0], [-w, 1]]
        sg = [[1, 0], [s, 1]]
        k = [[k11, k12], [k21, k22]]
        left = mat(mat(g_inv, b1), mat(k, sg))
        kp = mat([[Fr(1, 4), 0], [0, 1]], left)  # b1^-1 * left
        ok_a1 &= kp[1][0] == k21 + k22 * s - 4 * w * (k11 + k12 * s)
        d1, d2 = k22 - 4 * w * k12, k22 - 4 * w2 * k12
        if d1 != 0 and d2 != 0:
            F1 = (4 * w * k11 - k21) / d1
            F2 = (4 * w2 * k11 - k21) / d2
            det = k11 * k22 - k12 * k21
            ok_a2 &= F1 - F2 == 4 * det * (w - w2) / (d1 * d2)
        kpu = [[k11, k12], [0, k22]]
        prod_ = mat(mat([[1, -x / 4], [0, 1]], kpu), [[1, sx], [0, 1]])
        ok_b &= prod_[0][1] == k11 * sx + k12 - (x / 4) * k22 and prod_[1][0] == 0
    claim("A  sigma-conjugation by n-(w): the lower left entry is k21 + k22 s - 4w(k11 + k12 s)", ok_a1, "400 random rational points")
    claim("A  F(w) - F(w') = 4 det(k)(w - w')/((k22 - 4wk12)(k22 - 4w'k12))", ok_a2, "400 random rational points")
    claim("B  n+(-x/4) k' n+(sigma x) has upper right entry k'11 sigma(x) + k'12 - (x/4) k'22", ok_b, "400 random rational points")


# W(F_4) modulo 2^N: pairs (a, b) = a + b*omega, omega^2 = -1 - omega
N = 24
MOD = 1 << N


def add(u, v):
    return ((u[0] + v[0]) % MOD, (u[1] + v[1]) % MOD)


def sub(u, v):
    return ((u[0] - v[0]) % MOD, (u[1] - v[1]) % MOD)


def mul(u, v):
    a, b = u
    c, d = v
    # (a + b w)(c + d w) = ac + (ad + bc) w + bd w^2, w^2 = -1 - w
    return ((a * c - b * d) % MOD, (a * d + b * c - b * d) % MOD)


def scal(n, u):
    return ((n * u[0]) % MOD, (n * u[1]) % MOD)


def sigma(u):
    a, b = u  # a + b w -> a + b w^2 = (a - b) - b w
    return ((a - b) % MOD, (-b) % MOD)


def sigma_inv(u):
    return sigma(u)  # sigma has order 2 on W(F_4)


def norm(u):
    return mul(u, sigma(u))[0]


def inv(u):
    n = norm(u)
    if n % 2 == 0:
        raise ZeroDivisionError
    ninv = pow(n, -1, MOD)
    s = sigma(u)
    return ((s[0] * ninv) % MOD, (s[1] * ninv) % MOD)


def val(u):
    a, b = u
    if a == 0 and b == 0:
        return N
    v = 0
    while a % 2 == 0 and b % 2 == 0:
        a //= 2
        b //= 2
        v += 1
    return v


def part_c(rng):
    ok_all, max_steps1, max_steps2 = True, 0, 0
    one, zero = (1, 0), (0, 0)
    for _ in range(60):
        while True:
            k11, k12, k21, k22 = [(rng.randrange(MOD), rng.randrange(MOD)) for _ in range(4)]
            det = sub(mul(k11, k22), mul(k12, k21))
            if norm(det) % 2 == 1 and norm(k22) % 2 == 1:
                break
        # first contraction: w -> sigma^-1(F(w)), F(w) = (4 w k11 - k21)/(k22 - 4 w k12)
        w, steps = zero, 0
        for steps in range(1, 40):
            Fw = mul(sub(scal(4, mul(w, k11)), k21), inv(sub(k22, scal(4, mul(w, k12)))))
            w_new = sigma_inv(Fw)
            if w_new == w:
                break
            w = w_new
        max_steps1 = max(max_steps1, steps)
        s = sigma(w)
        # k' = n-(-4w) k n-(sigma w)
        kp11 = add(k11, mul(k12, s))
        kp12 = k12
        kp21 = sub(add(k21, mul(k22, s)), scal(4, mul(w, add(k11, mul(k12, s)))))
        kp22 = sub(k22, scal(4, mul(w, k12)))
        ok = kp21 == zero
        # second contraction: x -> 4 (k'11 sigma(x) + k'12)/k'22
        x, steps2 = zero, 0
        for steps2 in range(1, 40):
            x_new = scal(4, mul(add(mul(kp11, sigma(x)), kp12), inv(kp22)))
            if x_new == x:
                break
            x = x_new
        max_steps2 = max(max_steps2, steps2)
        y = mul(add(mul(kp11, sigma(x)), kp12), inv(kp22))  # x/4, an element of A
        # the upper right entry k'11 sigma(x) + k'12 - y k'22 vanishes exactly when x = 4y
        ok &= x == scal(4, y) and norm(kp11) % 2 == 1 and norm(kp22) % 2 == 1
        ok_all &= ok
    claim("C  over W(F_4) mod 2^24: both contractions converge and leave b1 diag(t1, t2), t1, t2 units", ok_all,
          f"60 random k; steps to stabilize at most {max_steps1} and {max_steps2} (expected 12 or 13)")
    claim("C  each step gains two binary digits: at most ceil(24/2) + 1 = 13 steps", max_steps1 <= 13 and max_steps2 <= 13)


def v2(n, cap):
    if n == 0:
        return cap
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    return v


def part_d(rng):
    M = 12
    MODD = 1 << M
    ok = True
    counts = [0, 0]
    for _ in range(2000):
        while True:
            k = [[rng.randrange(MODD) for _ in range(2)] for _ in range(2)]
            if (k[0][0] * k[1][1] - k[0][1] * k[1][0]) % 2 == 1:
                break
        m = [[16 * k[0][0] % MODD, 4 * k[0][1] % MODD], [4 * k[1][0] % MODD, k[1][1] % MODD]]
        minv = min(v2(e, M) for row in m for e in row)
        detv = v2((m[0][0] * m[1][1] - m[0][1] * m[1][0]) % MODD, M)
        unit = k[1][1] % 2 == 1
        counts[unit] += 1
        if unit:
            ok &= minv == 0 and detv == 4
        else:
            ok &= minv >= 1
    claim("D  b1 k b1 has entries of least valuation 0 and determinant of valuation 4 exactly when k22 is a unit",
          ok, f"2000 random k mod 2^12: {counts[1]} with k22 a unit, {counts[0]} without")


def part_e():
    for q in (2, 4):
        # W(F_q)/4 as pairs (a, b) mod 4 with omega for q = 4; elements of (W/4)^2
        if q == 2:
            elems = [(a, 0) for a in range(4)]
        else:
            elems = [(a, b) for a in range(4) for b in range(4)]

        def m4(u, v):
            a, b = u
            c, d = v
            return ((a * c - b * d) % 4, (a * d + b * c - b * d) % 4)

        def a4(u, v):
            return ((u[0] + v[0]) % 4, (u[1] + v[1]) % 4)

        vecs = [(u, v) for u in elems for v in elems]

        # the submodule generated by g1, g2 is W g1 + W g2, the set of sums of the two cyclic modules
        cyc = {g: frozenset((m4(c, g[0]), m4(c, g[1])) for c in elems) for g in vecs}
        cyc_sets = sorted(set(cyc.values()), key=lambda s: sorted(s))
        subs = set()
        for C1 in cyc_sets:
            for C2 in cyc_sets:
                L = frozenset((a4(x[0], y[0]), a4(x[1], y[1])) for x in C1 for y in C2)
                if len(L) == q * q:  # index q^2 in (W/4)^2 of order q^4
                    subs.add(L)
        two = [v for v in vecs if all(x % 2 == 0 for x in v[0] + v[1])]
        not_in_2 = [L for L in subs if not L <= frozenset(two)]
        a2 = [L for L in subs if any(v[1] == (1, 0) for v in L)]
        origin = [L for L in a2 if ((0, 0), (1, 0)) in L]
        claim(f"E  q = {q}: lattices between 4L0 and L0 of index q^2 number 1 + q + q^2", len(subs) == 1 + q + q * q, f"{len(subs)}")
        claim(f"E  q = {q}: those of relative position (2, 0) number q + q^2", len(not_in_2) == q + q * q, f"{len(not_in_2)}")
        claim(f"E  q = {q}: the Hermite locus a = 2 has q^2 points, b1 L0 among them", len(a2) == q * q and len(origin) == 1, f"{len(a2)}")


def main():
    rng = random.Random(20261225)
    part_a_b(rng)
    part_c(rng)
    part_d(rng)
    part_e()
    nfail = sum(1 for _, ok in CHECKS if not ok)
    print(f"checks: {len(CHECKS)}, failed: {nfail}, time {time.time() - T0:.1f} s")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
