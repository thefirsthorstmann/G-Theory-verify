"""Checks the valuations at 3 in Section 11, in the paragraph on a root beta of 8x^6 - x^3 + 8 that follows the proof of
Proposition 11.6, of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

The statement. At level 9 the paragraph adjoins to the coefficients a root beta of f(x) = 8x^6 - x^3 + 8. It states that
modulo 3 the polynomial f is -(x - 1)^6; that after the substitution x = 1 + u its Newton polygon at 3 is one segment,
from (0, 1) to (6, 0); that 3 is therefore totally ramified in Q(beta) and v3(r - 1) = 1/6 for every root r of f; that
v3(beta^3 - 1) = 1/2, beta^3 being a root of h(y) = 8y^2 - y + 8; and that every root tau(beta) has
v3(tau(beta) - beta^3) = 1/6 < 1, so that no extension of psi_3 to these coefficients reduces to the cube map modulo 3.
Here v3 is the valuation at 3, normalized by v3(3) = 1, extended to an algebraic closure of Q_3.

The method. Exact integer and rational arithmetic, in two ways. First way, the Newton polygons: the coefficients of
f(1 + u) and of h(1 + z) are computed by the binomial theorem, with their valuations at 3, and the lower convex hull of
the points (j, v3(c_j)) is formed. A single segment from (0, 1) to (n, 0) means that all n roots have valuation 1/n;
since the denominator of 1/n is the degree n, each root generates a totally ramified extension of Q_3 of degree n. The
congruence modulo 3 and the identity f(x) = h(x^3) are checked coefficient by coefficient. The valuation of
tau(beta) - beta^3 = (tau(beta) - 1) - (beta^3 - 1) is then the smaller of 1/6 and 1/2, since they differ; beta is
integral at 3, the leading coefficient 8 being prime to 3. Second way, the norms: the product of r - 1 over the six
roots r of f is f(1)/8 = 15/8, and the product of r^3 - 1 is (h(1)/8)^3 = (15/8)^3. sympy's prime decomposition
(sympy.polys.numberfields.primes.prime_decomp) of 3 in Q(gamma), gamma = 2 beta a root of the monic integral polynomial
x^6 - x^3 + 64 = 8 f(x/2), finds one prime above 3, with e = 6 and f = 1. So every embedding of Q(beta) into an
algebraic closure of Q_3 gives the same valuation, and the valuation of an element is that of its norm divided by 6: it
is 1/6 for beta - 1 and 3/6 = 1/2 for beta^3 - 1. For tau(beta) - beta^3, the product of r_i - r_j^3 over all 36 pairs
of roots is the cube of the product of f(s)/8 over the two roots s of h, computed from the remainder of f modulo h; its
valuation is 6 = 36 x 1/6, as it must be when every difference has valuation 1/6. The program prints the coefficients,
valuations, hulls and norms, then HOLDS or FAILS for each of seven statements and the count. It exits with status 0
exactly when all seven hold, and with status 1 otherwise.

Command line: python3 section_11_the_valuations_of_beta_at_3.py. Runtime about one second.
"""
import sys
from fractions import Fraction as Fr
from math import comb

F = [8, 0, 0, -1, 0, 0, 8]      # f(x) = 8 - x^3 + 8x^6, coefficients from x^0 upward
H = [8, -1, 8]                  # h(y) = 8 - y + 8y^2


def v3(q):
    """The valuation at 3 of a nonzero rational number."""
    q = Fr(q)
    n, d, v = q.numerator, q.denominator, 0
    while n % 3 == 0:
        n //= 3; v += 1
    while d % 3 == 0:
        d //= 3; v -= 1
    return v


def shift(c):
    """The coefficients of c(1 + u), from u^0 upward."""
    return [sum(c[k] * comb(k, j) for k in range(j, len(c))) for j in range(len(c))]


def lower_hull(points):
    """The vertices of the lower convex hull of the points, from left to right; points on a segment are dropped."""
    hull = []
    for p in sorted(points):
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append(p)
    return hull


def newton(c):
    """The coefficients, their valuations at 3 and the vertices of the Newton polygon at 3."""
    vals = [v3(a) if a else None for a in c]
    return vals, lower_hull([(j, vals[j]) for j in range(len(c)) if c[j]])


def polyrem(a, b):
    """The remainder of a modulo b, both lists of coefficients from the constant term upward."""
    a = [Fr(t) for t in a]
    while len(a) >= len(b):
        q = a[-1] / b[-1]; s = len(a) - len(b)
        for k in range(len(b)):
            a[s + k] -= q * b[k]
        a.pop()
    return a


ok = {}

# the congruence modulo 3, and f(x) = h(x^3)
power6 = [comb(6, j) * (-1) ** (6 - j) for j in range(7)]               # (x - 1)^6
congruent = all((F[j] + power6[j]) % 3 == 0 for j in range(7))
print("f + (x - 1)^6 =", [F[j] + power6[j] for j in range(7)], "(from x^0 upward); every coefficient divisible by 3:",
      congruent)
ok["8x^6 - x^3 + 8 is -(x - 1)^6 modulo 3"] = congruent
composed = [0] * 7
for k, a in enumerate(H):
    composed[3 * k] = a
ok["8x^6 - x^3 + 8 = h(x^3) with h(y) = 8y^2 - y + 8, so beta^3 is a root of h"] = composed == F

# first way: the Newton polygons at 3
g = shift(F)
gv, gh = newton(g)
print("f(1 + u) =", g, "(from u^0 upward); valuations at 3:", gv, "; lower hull:", gh)
one_segment_f = gh == [(0, 1), (6, 0)]
slope_f = Fr(gh[0][1] - gh[-1][1], gh[-1][0] - gh[0][0])          # minus the slope: the valuation of every root
ok["after x = 1 + u the Newton polygon of 8x^6 - x^3 + 8 at 3 is one segment, from (0, 1) to (6, 0)"] = one_segment_f
k = shift(H)
kv, kh = newton(k)
print("h(1 + z) =", k, "(from z^0 upward); valuations at 3:", kv, "; lower hull:", kh)
one_segment_h = kh == [(0, 1), (2, 0)]
slope_h = Fr(kh[0][1] - kh[-1][1], kh[-1][0] - kh[0][0])
first_ramified = one_segment_f and slope_f.denominator == len(F) - 1
first_f = one_segment_f and slope_f == Fr(1, 6)
first_h = one_segment_h and slope_h == Fr(1, 2)
print("first way: every root r of f has v3(r - 1) = %s, with denominator %d = the degree: %s; every root s of h has "
      "v3(s - 1) = %s" % (slope_f, slope_f.denominator, first_ramified, slope_h))

# second way: the norms, with the prime decomposition of 3 in Q(2 beta)
norm_f = Fr(sum(F), F[-1])                     # product of r - 1 over the roots of f, = f(1)/8
norm_h3 = Fr(sum(H), H[-1]) ** 3               # product of r^3 - 1 over the roots of f, = (h(1)/8)^3
print("norm of beta - 1:", norm_f, "valuation", v3(norm_f), "| norm of beta^3 - 1:", norm_h3, "valuation", v3(norm_h3))
try:
    import sympy as sp
    from sympy.polys.numberfields.primes import prime_decomp
    x = sp.symbols("x")
    T = sp.Poly(x**6 - x**3 + 64, x)
    monic = sp.expand(8 * sum(a * (x / 2) ** j for j, a in enumerate(F))) == T.as_expr()
    primes = prime_decomp(3, T=T)
    decomposition = [(p.e, p.f) for p in primes]
    second_ramified = monic and T.is_irreducible and decomposition == [(6, 1)]
    print("x^6 - x^3 + 64 = 8 f(x/2):", monic, "| irreducible:", T.is_irreducible,
          "| primes above 3 in Q(2 beta), (e, f):", decomposition)
except ImportError as error:
    second_ramified = False
    print("the prime decomposition could not run:", error)
second_f = second_ramified and Fr(v3(norm_f), 6) == Fr(1, 6)
second_h = second_ramified and Fr(v3(norm_h3), 6) == Fr(1, 2)
print("second way: v3(r - 1) = %s and v3(beta^3 - 1) = %s for every embedding"
      % (Fr(v3(norm_f), 6), Fr(v3(norm_h3), 6)))
ok["3 is totally ramified in Q(beta) (first way: the slope 1/6 has the degree as denominator; second way: one prime "
   "above 3, e = 6, f = 1)"] = first_ramified and second_ramified
ok["v3(r - 1) = 1/6 for every root r of 8x^6 - x^3 + 8 (Newton polygon; norm 15/8 over 6)"] = first_f and second_f
ok["v3(beta^3 - 1) = 1/2 (Newton polygon of 8(1 + z)^2 - (1 + z) + 8 from (0, 1) to (2, 0); norm (15/8)^3 over 6)"] = \
    first_h and second_h

# every root tau(beta) has v3(tau(beta) - beta^3) = 1/6 < 1
integral = v3(F[-1]) == 0 and all(a == 0 or v3(Fr(a, F[-1])) >= 0 for a in F)
first_diff = min(slope_f, slope_h) if slope_f != slope_h else None
r0, r1 = polyrem(F, H)                          # f(s) = r0 + r1 s at each root s of h
s_sum, s_prod = Fr(-H[1], H[2]), Fr(H[0], H[2])
prod_f_at_s = r1 * r1 * s_prod + r0 * r1 * s_sum + r0 * r0
all_pairs = (prod_f_at_s / Fr(F[-1]) ** 2) ** 3  # product of r_i - r_j^3 over the 36 pairs
print("f modulo h: %s + %s s; product of f(s)/8 over the roots of h: %s, valuation %d; product of the 36 differences "
      "r_i - r_j^3: valuation %d (36 x 1/6 = 6)" % (r0, r1, prod_f_at_s / 64, v3(prod_f_at_s / 64), v3(all_pairs)))
print("beta is integral at 3:", integral, "| v3(tau(beta) - beta^3) =", first_diff, "for every root tau(beta)")
ok["every root tau(beta) has v3(tau(beta) - beta^3) = 1/6 < 1 (ultrametric; product of the 36 differences, valuation "
   "6), so no extension of psi_3 reduces to the cube map modulo 3"] = \
    integral and first_diff == Fr(1, 6) and first_diff < 1 and v3(all_pairs) == 6

for name, value in ok.items():
    print(("HOLDS - " if value else "FAILS - ") + name)
print(sum(ok.values()), "of", len(ok), "hold")
sys.exit(0 if all(ok.values()) else 1)
