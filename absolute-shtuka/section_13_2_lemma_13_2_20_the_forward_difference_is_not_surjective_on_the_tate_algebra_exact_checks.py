"""The forward difference is not surjective on the Tate algebra: exact checks for Lemma 13.2.20
(25 December 2026).

Builds on subsection 13.2: Proposition 13.2.19(ii) and step (b) of the route after Problem 13.2.21 (on Stein
fibres the cancellation works; the lemma concerns bounded pieces).

Statement. Let C be a complete algebraically closed extension of Q_p, C<z> the Tate algebra of the closed
unit disc with the Gauss norm, and (Delta g)(z) = g(z + 1) - g(z). Write (z)_n = z(z - 1)...(z - n + 1).
The element
    f = sum_{k >= 1} p^k (z)_{p^(2k) - 1}
lies in Z_p<z> (each (z)_n is monic with integer coefficients, Gauss norm 1), and f is not of the form
Delta h with h in C<z>. Proof (that of Lemma 13.2.20): Delta (z)_{n+1} = (n + 1) (z)_n, so on Mahler coefficients
Delta shifts a_{n+1} -> a_n; the Mahler coefficients of f are b_n = p^k n! at n = p^(2k) - 1 and 0
otherwise; an antidifference h would have a_n / n! = p^(-k) at n = p^(2k), of absolute value p^k,
whereas every h = sum c_m z^m in C<z> has a_n / n! = sum_{m >= n} c_m S(m, n) (Stirling numbers of the
second kind, integers), so |a_n / n!| <= sup_{m >= n} |c_m| -> 0.

Pinned, all exact (integers and fractions only):
- (z)_n is monic with integer coefficients for every n used (Gauss norm 1);
- Delta (z)_n = n (z)_{n-1}, checked by an exact Taylor shift for n = 1..40 and for n = p^(2k);
- the truncations f_K = sum_{k <= K} p^k (z)_{p^(2k) - 1} and g_K = sum_{k <= K} p^(-k) (z)_{p^(2k)}
  satisfy Delta g_K = f_K exactly; f_K has Gauss norm at most 1/p, g_K has Gauss norm exactly p^K
  (its top coefficient is p^(-K)); any antidifference of f_K differs from g_K by a constant;
  p = 2 with K = 1..4 (degree up to 256), p = 3 with K = 1..3 (degree up to 729), p = 5 with K = 1, 2;
- the Mahler coefficients of g_K, computed from its values at 0..deg, are p^(-k) (p^(2k))! at
  n = p^(2k) and 0 elsewhere, so |a_n / n!| = p^k there;
- the Stirling identity a_n / n! = sum_{m >= n} c_m S(m, n) on 40 polynomials of degree up to 24 with
  random rational coefficients (seeded), S(m, n) integers.

READING, open (may or may not be physics in terms of our current understanding): none in this program.
The role of the lemma in the route (the non-vanishing of a cohomology group of a bounded piece of
BC(B_dR+/xi^2)) is step (b) of the route after Problem 13.2.21, not proved here.
"""

import random
import sys
import time
from fractions import Fraction
from math import comb, factorial

T0 = time.time()
CHECKS = []


def claim(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print(("HOLD  " if ok else "FAIL  ") + name + ("  " + detail if detail else ""))


def vp(x, p):
    """p-adic valuation of a nonzero rational."""
    x = Fraction(x)
    assert x != 0
    v = 0
    a, b = x.numerator, x.denominator
    while a % p == 0:
        a //= p
        v += 1
    while b % p == 0:
        b //= p
        v -= 1
    return v


def falling(n):
    """Coefficients c[0..n] of (z)_n = z(z-1)...(z-n+1), lowest degree first."""
    c = [1]
    for j in range(n):
        new = [0] * (len(c) + 1)
        for i, a in enumerate(c):
            if a:
                new[i + 1] += a
                new[i] -= j * a
        c = new
    return c


def add(P, Q):
    n = max(len(P), len(Q))
    return [(P[i] if i < len(P) else 0) + (Q[i] if i < len(Q) else 0) for i in range(n)]


def scale(P, s):
    return [s * a for a in P]


def taylor_shift_by_one(P):
    """Coefficients of P(z + 1)."""
    n = len(P)
    out = [0] * n
    for m, a in enumerate(P):
        if a:
            for i in range(m + 1):
                out[i] += a * comb(m, i)
    return out


def delta(P):
    Q = taylor_shift_by_one(P)
    D = [Q[i] - P[i] for i in range(len(P))]
    while len(D) > 1 and D[-1] == 0:
        D.pop()
    return D


def trim(P):
    P = list(P)
    while len(P) > 1 and P[-1] == 0:
        P.pop()
    return P


def gauss_min_val(P, p):
    return min(vp(a, p) for a in P if a != 0)


def evaluate(P, x):
    s = 0
    for a in reversed(P):
        s = s * x + a
    return s


def main():
    # 1. falling factorials: Delta (z)_n = n (z)_{n-1}, monic, integral
    ok_small = all(trim(delta(falling(n))) == trim(scale(falling(n - 1), n)) for n in range(1, 41))
    claim("Delta (z)_n = n (z)_{n-1} for n = 1..40 (exact Taylor shift)", ok_small)

    plan = {2: 4, 3: 3, 5: 2}
    FF = {}
    for p, K in plan.items():
        for k in range(1, K + 1):
            for n in (p ** (2 * k) - 1, p ** (2 * k)):
                if n not in FF:
                    FF[n] = falling(n)
    mon = all(FF[n][-1] == 1 and all(isinstance(a, int) for a in FF[n]) for n in FF)
    claim("(z)_n monic with integer coefficients (Gauss norm 1) for every n used", mon,
          f"n in {sorted(FF)}")
    ok_big = True
    for p, K in plan.items():
        for k in range(1, K + 1):
            n = p ** (2 * k)
            if trim(delta(FF[n])) != trim(scale(FF[n - 1], n)):
                ok_big = False
    claim("Delta (z)_n = n (z)_{n-1} at n = p^(2k) for the plan", ok_big)

    # 2. the truncations f_K and g_K
    print()
    print("  p  K   deg g_K   min v_p(f_K)   min v_p(g_K)   Gauss norm of g_K")
    for p, K in plan.items():
        f = [0]
        g = [Fraction(0)]
        for k in range(1, K + 1):
            f = add(f, scale(FF[p ** (2 * k) - 1], p ** k))
            g = add(g, scale([Fraction(a) for a in FF[p ** (2 * k)]], Fraction(1, p ** k)))
            dg = delta(g)
            same = trim([Fraction(a) for a in dg]) == trim([Fraction(a) for a in f])
            vf = gauss_min_val(f, p)
            vg = gauss_min_val(g, p)
            top = g[-1]
            claim(f"p = {p}, K = {k}: Delta g_K = f_K exactly", same)
            claim(f"p = {p}, K = {k}: Gauss norm of f_K <= 1/p (min v_p >= 1)", vf >= 1, f"min v_p = {vf}")
            claim(f"p = {p}, K = {k}: Gauss norm of g_K = p^{k} (min v_p = -{k}, top coefficient p^-{k})",
                  vg == -k and top == Fraction(1, p ** k), f"min v_p = {vg}")
            print(f"  {p}  {k}   {len(g) - 1:7d}   {vf:12d}   {vg:12d}   {p}^{-vg}")
    # 3. antidifference unique up to constants (kernel of Delta on polynomials)
    rng = random.Random(20261225)
    ker_ok = True
    for _ in range(30):
        d = rng.randint(1, 12)
        P = [Fraction(rng.randint(-9, 9), rng.randint(1, 9)) for _ in range(d + 1)]
        if P[-1] == 0:
            P[-1] = Fraction(1)
        D = delta(P)
        # degree drops by exactly one, top coefficient d * P[d]
        if not (len(D) == d and D[-1] == d * P[-1]):
            ker_ok = False
    claim("Delta lowers degree by exactly one with top coefficient n c_n (kernel = constants)", ker_ok)

    # 4. Mahler coefficients of g_K from values at 0..deg
    print()
    for p, K in ((2, 4), (3, 2), (5, 1)):
        g = [Fraction(0)]
        for k in range(1, K + 1):
            g = add(g, scale([Fraction(a) for a in FF[p ** (2 * k)]], Fraction(1, p ** k)))
        deg = len(g) - 1
        # values g(j) = sum_k p^-k j!/(j - p^(2k))! for j >= p^(2k)
        vals = []
        for j in range(deg + 1):
            s = Fraction(0)
            for k in range(1, K + 1):
                n = p ** (2 * k)
                if j >= n:
                    s += Fraction(factorial(j) // factorial(j - n), p ** k)
            vals.append(s)
        # check against direct evaluation at a few points
        ev_ok = all(evaluate(g, j) == vals[j] for j in (0, 1, deg // 2, deg))
        # finite differences at 0
        row = list(vals)
        mahler = [row[0]]
        for n in range(1, deg + 1):
            row = [row[i + 1] - row[i] for i in range(len(row) - 1)]
            mahler.append(row[0])
        expect = [Fraction(0)] * (deg + 1)
        for k in range(1, K + 1):
            n = p ** (2 * k)
            expect[n] = Fraction(factorial(n), p ** k)
        ok_m = ev_ok and mahler == expect
        vals_ratio = [vp(mahler[p ** (2 * k)] / factorial(p ** (2 * k)), p) for k in range(1, K + 1)]
        claim(f"p = {p}, K = {K}: Mahler coefficients of g_K are p^-k (p^2k)! at n = p^2k, 0 elsewhere", ok_m,
              f"v_p(a_n / n!) at n = p^2k: {vals_ratio}")

    # 5. Stirling identity a_n / n! = sum_{m >= n} c_m S(m, n)
    M = 24
    S = [[0] * (M + 1) for _ in range(M + 1)]
    S[0][0] = 1
    for m in range(1, M + 1):
        for n in range(1, m + 1):
            S[m][n] = n * S[m - 1][n] + S[m - 1][n - 1]
    st_ok = True
    for _ in range(40):
        d = rng.randint(0, M)
        c = [Fraction(rng.randint(-50, 50), rng.choice([1, 2, 3, 4, 5, 7, 8, 9, 25, 27])) for _ in range(d + 1)]
        vals = [evaluate(c, j) for j in range(d + 1)]
        row = list(vals)
        mah = [row[0]]
        for n in range(1, d + 1):
            row = [row[i + 1] - row[i] for i in range(len(row) - 1)]
            mah.append(row[0])
        for n in range(d + 1):
            rhs = sum(c[m] * S[m][n] for m in range(n, d + 1))
            if mah[n] != factorial(n) * rhs:
                st_ok = False
    claim("Stirling identity a_n/n! = sum_{m>=n} c_m S(m,n) on 40 random polynomials of degree <= 24", st_ok)

    print()
    nfail = sum(1 for _, ok in CHECKS if not ok)
    print(f"checks: {len(CHECKS)}, failed: {nfail}, time {time.time() - T0:.1f} s")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
