"""27 December 2026. The algebra of the case delta = 3 on O(1) + O over F2, checked with symbols.

Setting (text after Proposition 13.1.55zd): xi = f1/w1 = x T^-2 + T^-3 + y T^-4 + 0 T^-5 + z T^-6 + ..., that is
xi_1 = 0, xi_2 = x, xi_3 = 1, xi_4 = y, xi_5 = 0, xi_6 = z, over F2. Pinned, all exact, with x, y, z symbols:
  1. w1 = T^3 + p1 T^2 + p2 T + p3 with p2 = y^2 + x z, p1 = y + x p2, p3 = z + y p2, and f1 = x T + 1 + p1 x,
     give w1 * (the series above) = f1 up to order T^-4 (the first three recurrences).
  2. w2 = x^2 T^2 + x T + 1 + x y satisfies f1 w2 = 1 modulo w1, so the resultant of w1 and w2 is 1 and the
     coefficient of T^2 in w2 is x^2.
  3. With the images under psi_1 written xh = x + b, yh = y + s^2 b, zh = z + s^4 b + c (the relations for
     j = 2, 4 and the modified relation for j = 6; r1 = 0, r1' = b), and zeta = b/(T - s)^2, the matrix
     A1 = W (I + zeta N0^T) psi_1(W)^-1 has: (T - s)^2 A1 polynomial; upper right entry with value c at
     infinity; diagonal entries with value 1 at infinity; and lower left entry b^2/T + O(T^-2).
So the lower left entry is O(T^-2), the condition of O(1) + O, exactly when b = 0.
"""
import sympy as sp

T, x, y, z, b, s, c = sp.symbols("T x y z b s c")
GENS = (T, x, y, z, b, s, c)


def P(e):
    return sp.Poly(sp.expand(e), *GENS, modulus=2)


def build(x, y, z):
    p2 = y**2 + x*z
    p1 = y + x*p2
    p3 = z + y*p2
    w1 = T**3 + p1*T**2 + p2*T + p3
    f1 = x*T + 1 + p1*x
    w2 = x**2*T**2 + x*T + 1 + x*y
    q, r = P(f1*w2 + 1).div(P(w1))                 # f1 w2 - 1 = f2 w1 (w1 is monic in T, the first generator)
    assert is_zero(r), "f1 w2 is not 1 modulo w1"
    return P(w1), P(f1), P(w2), q


def is_zero(p):
    """Zero test read from the terms (the library's own test misreported a zero in the third run)."""
    return not any(cf != 0 for m, cf in p.terms())


def deg_T(p):
    """Degree in T read from the non-zero terms (Poly.degree misreported it for one product; see the debug file)."""
    return max([m[0] for m, cf in p.terms() if cf != 0], default=-1)


if __name__ == "__main__":
    w1, f1, w2, f2 = build(x, y, z)
    # 1. w1 * (x T^-2 + T^-3 + y T^-4 + 0 T^-5 + z T^-6) = f1 + O(T^-4): multiply by T^6 and compare.
    series = P(x*T**4 + T**3 + y*T**2 + z)
    diff = w1*series + f1*P(T**6)
    print("1. degree in T of T^6 (w1 xi - f1), must be at most 2:", deg_T(diff))
    assert deg_T(diff) <= 2
    print("2. f1 w2 = 1 modulo w1: True; w2 =", w2.as_expr())
    assert is_zero(f1*w2 + f2*w1 + P(1))

    w1h, f1h, w2h, f2h = build(x + b, y + s**2*b, z + s**4*b + c)
    u2 = P((T + s)**2)                              # (T - s)^2 over F2
    # A1 = [[f1 + zeta w1, w1], [f2 + zeta w2, w2]] . [[w2h, w1h], [f2h, f1h]]   (signs are + over F2)
    a11 = (u2*f1 + P(b)*w1)*w2h + u2*w1*f2h         # (T - s)^2 times the entries of A1
    a12 = (u2*f1 + P(b)*w1)*w1h + u2*w1*f1h
    a21 = (u2*f2 + P(b)*w2)*w2h + u2*w2*f2h
    a22 = (u2*f2 + P(b)*w2)*w1h + u2*w2*f1h
    print("3. degrees in T of (T - s)^2 A1, entries 11, 12, 21, 22:", [deg_T(e) for e in (a11, a12, a21, a22)])
    REST = GENS[1:]
    Q = lambda e: sp.Poly(sp.expand(e), *REST, modulus=2)
    lead = lambda e, k: Q(sum(cf * sp.Mul(*[g**n for g, n in zip(REST, m[1:])])
                              for m, cf in e.terms() if m[0] == k)).as_expr()
    print("   coefficient of T^2 in entries 11, 12, 22:", lead(a11, 2), "|", lead(a12, 2), "|", lead(a22, 2))
    print("   coefficient of T^1 in entry 21:", lead(a21, 1))
    assert deg_T(a11) == 2 and deg_T(a22) == 2 and deg_T(a12) <= 2 and deg_T(a21) <= 1
    assert lead(a11, 2) == 1 and lead(a22, 2) == 1 and lead(a12, 2) == c
    assert lead(a21, 1) == b**2
    det = a11*a22 + a12*a21
    residue = det + u2*u2
    print("   non-zero terms of det((T - s)^2 A1) - (T - s)^4:", sum(1 for m, cf in residue.terms() if cf != 0))
    assert is_zero(residue), "det A1 is not 1"
    print("   det A1 = 1: True")
    print("ALL CHECKS PASSED: the lower left entry of A1 is b^2/T + O(T^-2)")
