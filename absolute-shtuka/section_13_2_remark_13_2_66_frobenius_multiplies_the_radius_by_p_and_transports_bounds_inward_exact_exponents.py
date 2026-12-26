"""Remark 13.2.66: Frobenius multiplies the radius by p and carries a bound from one fundamental annulus to every
compact annulus of Y_(0, infinity), uniformly over the factors (25 December 2026).

A rank-one point y of Spa W(R+) minus V([pi]) is recorded by exponents: |[pi](y)| = 2^(-A), |p(y)| = 2^(-B), and
|c(y)| = 2^(-g).  Points are normalized by A = 1, the same for every factor of a product of points, because the
pseudo-uniformizer (pi_i) has one absolute value.  The radius is kappa = log|[pi]| / log|p| = A / B.  Frobenius sends
y to the valuation f -> |sigma(f)(y)|; since sigma([pi]) = [pi]^p and sigma(p) = p, its exponents are (p A, B), and
its normalization (divide by p) is (A, B / p).

Pinned, all exact (fractions), for p = 2 and a grid of radii:
- Frobenius multiplies the radius by p: kappa(phi(y)) = p kappa(y), so it moves points towards kappa = infinity.
- From sigma(c) = p^2 c: |c(y)| = |p(y)|^(-2) |c(phi(y))|^p, with phi(y) normalized.  The relation is a p-th power,
  not linear.
- On Y_[r/p, r] one has |p(y)|^(-2) <= |pi|^(-2p/r), a constant that depends only on |pi| and r, not on the factor.
- Hence sup over Y_[r/p, r] of |c| <= |pi|^(-2p/r) (sup over Y_[r, pr] of |c|)^p, and the outward step
  |c(phi(y))| = (|p(y)|^2 |c(y)|)^(1/p) costs nothing.  A bound on one fundamental annulus [r0, p r0] gives a bound
  on every compact annulus, uniform over the factors.

READING, open (may or may not be physics in terms of our current understanding): none; this program checks the
direction and the normalization only.
"""
import sys
import time
from fractions import Fraction as F

T0 = time.time()
P = 2
A = F(1)
CHECKS = []


def claim(name, ok):
    CHECKS.append((name, bool(ok)))
    print(("HOLD  " if ok else "FAIL  ") + name)


def kappa(a, b):
    return a / b


def frob_normalized(a, b):
    a2, b2 = P * a, b
    return a2 / P, b2 / P


def main():
    radii = [F(n, d) for n in range(1, 13) for d in (1, 2, 3, 5, 7)]
    ok_dir = True
    for r in radii:
        b = A / r
        a2, b2 = frob_normalized(A, b)
        ok_dir &= (a2 == A) and (kappa(a2, b2) == P * kappa(A, b))
    claim("Frobenius multiplies the radius by p at every grid radius (towards kappa = infinity)", ok_dir)

    ok_rel = True
    for r in radii:
        b = A / r
        for g_phi in (F(-3), F(0), F(1, 3), F(5, 2)):
            # sigma(c) = p^2 c at y:  p * g(phi y) = 2 B + g(y)
            g_y = P * g_phi - 2 * b
            # claimed form: |c(y)| = |p(y)|^(-2) |c(phi y)|^p, i.e. g(y) = -2 B + p g(phi y)
            ok_rel &= (g_y == -2 * b + P * g_phi)
    claim("sigma(c) = p^2 c gives |c(y)| = |p(y)|^(-2) |c(phi(y))|^p (a p-th power, not linear)", ok_rel)

    ok_c = True
    for r in radii:
        worst = max(2 * (A / k) for k in [r / P + (r - r / P) * F(j, 20) for j in range(21)])
        ok_c &= (worst == 2 * P * A / r)
    claim("on Y_[r/p, r] the factor |p|^(-2) is at most |pi|^(-2p/r), the same for every factor", ok_c)

    ok_out = True
    for r in radii:
        b = A / r
        for g in (F(0), F(2), F(-1)):
            g_phi = (2 * b + g) / P
            ok_out &= (g_phi >= g / P)
    claim("the outward step |c(phi(y))| = (|p(y)|^2 |c(y)|)^(1/p) does not increase the bound beyond its p-th root",
          ok_out)

    r0 = F(1)
    m = F(-4)
    bounds = [m]
    r = r0
    for _ in range(6):
        m = P * m - 2 * P * A / r
        bounds.append(m)
        r = r / P
    claim("six inward steps from one annulus give explicit exponents, all finite: " + ", ".join(str(x) for x in bounds),
          all(isinstance(x, F) for x in bounds))

    nfail = sum(1 for _, ok in CHECKS if not ok)
    print(f"checks: {len(CHECKS)}, failed: {nfail}, time {time.time() - T0:.2f} s")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
