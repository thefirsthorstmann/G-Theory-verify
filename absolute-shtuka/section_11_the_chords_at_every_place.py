"""Checks Proposition 11.5 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 5,
doi:10.5281/zenodo.25237675 (the identifier of all versions).

The statement. At each level N of Definition 6.2, 7, 9, 14 and 18 (the N with phi(N) = 6, Proposition 6.3), and for
(c) at every N up to 60, let zeta = exp(2 pi i/N). The chord from the reference mark to mark k, in units of the radius,
is 1 - zeta^k, and its order is m = N/gcd(N, k). Sizes at p are those of the extension to Q(zeta_N) of the p-adic
absolute value with |p|_p = 1/p.
(a) The N - 1 chords from one mark multiply to N, an identity in Z[zeta_N], so the product has the size of N at every
    place.
(b) The norm of a chord of order m is Phi_m(1): p when m = p^a with a >= 1, and 1 for every other m > 1, so a chord
    whose order is not a prime power is a unit. When m = p^a, Phi_m(x + 1) is Eisenstein at p, so p is totally
    ramified in Q(zeta_m), and (1 - zeta_m)^phi(m) is p times a unit. The size of each chord at p is derived from its
    computed norm: p^(-1/phi(m)) when m is a power of p, and 1 otherwise, a chord being an algebraic integer.
(c) At each prime p dividing N, the chords of order exactly p^a contribute exactly 1/p, for each a from 1 to the
    exponent v of p in N. The chords to the marks of the regular polygon of p^v marks through the reference mark
    multiply to p^v, and the other chords to N/p^v.
(d) On nine marks, (1 - z)(1 - z^4)(1 - z^7) = 1 - z^3 and (1 - z^2)(1 - z^5)(1 - z^8) = 1 - z^6 modulo Phi_9(z): the
    triangle's chords are the relative norms of the hexad's from Q(zeta_9) to Q(zeta_3). A hexad chord has degree 6 and
    a triangle chord degree 2, so no rational expression in the triangle's chords is a hexad chord; a hexad chord h is
    recovered from the triangle chord t = 1 - zeta^3 by a cube root, (1 - h)^3 = 1 - t, for h = 1 - zeta^u, u = 1, 4, 7.
(e) The hexad's chords are the images of the first chord 1 - zeta under zeta -> zeta^u, u a unit mod 9, the Frobenius
    at every prime p = u mod 9 (requirement (5)); the Frobenius at 2 alone generates them, in the order 1, 2, 4, 8, 7,
    5, and they multiply to Phi_9(1) = 3. The hexad's six drawn lines have together the 3-adic size 3^(-7/3).
(f) At levels 14 and 18 the prime 2 is unramified, and its Frobenius acts on the marks as x -> 9x and x -> 11x.

Exact arithmetic throughout: integer polynomials reduced modulo the cyclotomic polynomial, resultants for norms, and
fractions for the exponents of the sizes. The levels of Definition 6.2 are recomputed for every N up to 10000.

Runs under pytest, or on its own, printing HOLDS or FAILS for each check. Exit status 0 when every check holds.
Runtime under fifteen seconds.
"""
from fractions import Fraction
from math import gcd

from sympy import Poly, cyclotomic_poly, factorint, resultant, symbols, totient

x = symbols("x")
LEVELS = [7, 9, 14, 18]


def phi_poly(m):
    return Poly(cyclotomic_poly(m, x), x)


def reduce_mod(p, n):
    return p.rem(phi_poly(n))


def chord(n, k):
    """1 - zeta_n^k as an integer polynomial in zeta_n, reduced modulo Phi_n."""
    return reduce_mod(Poly(1 - x**k, x), n)


def order(n, k):
    return n // gcd(n, k)


def prime_power(m):
    f = factorint(m)
    return (next(iter(f)), f[next(iter(f))]) if len(f) == 1 else None


def norm_of_chord(n, k):
    """Norm from Q(zeta_m) to Q of 1 - zeta_n^k, with m its order: the resultant of Phi_m and 1 - x^u."""
    m = order(n, k)
    u = k // gcd(n, k)
    return int(resultant(cyclotomic_poly(m, x), 1 - x**u, x))


def eisenstein_at(m, p):
    """Phi_m(x + 1) is Eisenstein at p: every lower coefficient divisible by p, the constant term divisible by p only once."""
    c = Poly(cyclotomic_poly(m, x).subs(x, x + 1), x).all_coeffs()
    return c[0] == 1 and all(ci % p == 0 for ci in c[1:]) and c[-1] % p == 0 and c[-1] % (p * p) != 0


def size_exponent(n, k, p):
    """The exponent e with |1 - zeta_n^k| = p^(-e) at every place above p, for the extension of the p-adic absolute
    value with |p|_p = 1/p. Derived from the computed norm, not assumed: when the norm is prime to p, the chord, an
    algebraic integer, has size 1 at every place above p; when p divides it, Phi_m(x + 1) is checked to be Eisenstein
    at p, so p is totally ramified in Q(zeta_m), there is one place above p, of local degree phi(m), and e is the
    p-adic valuation of the norm divided by phi(m)."""
    m = order(n, k)
    nm, vp = abs(norm_of_chord(n, k)), 0
    while nm % p == 0:
        nm //= p
        vp += 1
    if vp == 0:
        return Fraction(0)
    assert eisenstein_at(m, p), (n, k, p)
    return Fraction(vp, int(totient(m)))


def test_the_levels_are_the_n_with_six_units_up_to_10000():
    assert [n for n in range(1, 10001) if totient(n) == 6] == LEVELS


def test_the_chords_from_one_mark_multiply_to_the_level():
    for n in LEVELS:
        prod = Poly(1, x)
        for k in range(1, n):
            prod = reduce_mod(prod * chord(n, k), n)
        assert prod == Poly(n, x), n


def test_the_norm_of_a_chord_is_the_cyclotomic_polynomial_at_one():
    for n in LEVELS:
        for k in range(1, n):
            m = order(n, k)
            assert norm_of_chord(n, k) == int(cyclotomic_poly(m, x).subs(x, 1)), (n, k)


def test_a_chord_whose_order_is_not_a_prime_power_is_a_unit():
    for n in LEVELS:
        for k in range(1, n):
            if prime_power(order(n, k)) is None:
                assert abs(norm_of_chord(n, k)) == 1, (n, k)


def test_p_is_totally_ramified_where_the_order_is_a_power_of_p():
    # Phi_(p^a)(x + 1) is Eisenstein at p: every lower coefficient divisible by p, the constant term exactly p.
    for n in LEVELS:
        for m in {order(n, k) for k in range(1, n)}:
            pp = prime_power(m)
            if pp:
                p = pp[0]
                c = Poly(cyclotomic_poly(m, x).subs(x, x + 1), x).all_coeffs()
                assert c[0] == 1 and all(ci % p == 0 for ci in c[1:]) and c[-1] == p, m


def test_the_first_chord_to_the_power_phi_m_is_p_times_a_unit():
    for n in LEVELS:
        for m in {order(n, k) for k in range(1, n)}:
            pp = prime_power(m)
            if pp:
                p, f = pp[0], int(totient(m))
                power = reduce_mod(Poly((1 - x) ** f, x), m)
                assert all(ci % p == 0 for ci in power.all_coeffs()), m
                eps = Poly([ci // p for ci in power.all_coeffs()], x)
                assert abs(int(resultant(cyclotomic_poly(m, x), eps.as_expr(), x))) == 1, m


def test_at_each_prime_the_sizes_multiply_to_the_size_of_the_level():
    for n in LEVELS:
        for p in [q for q in range(2, 100) if all(q % d for d in range(2, q))]:
            total = sum(size_exponent(n, k, p) for k in range(1, n))
            assert total == factorint(n).get(p, 0), (n, p)


def test_each_order_p_to_the_a_contributes_exactly_one_over_p():
    for n in LEVELS:
        for p, e in factorint(n).items():
            for a in range(1, e + 1):
                contrib = sum(size_exponent(n, k, p) for k in range(1, n) if order(n, k) == p**a)
                assert contrib == 1, (n, p, a)


def test_the_triangle_and_the_hexad_each_carry_one_three():
    tri = reduce_mod(chord(9, 3) * chord(9, 6), 9)
    hexad = Poly(1, x)
    for k in (1, 2, 4, 5, 7, 8):
        hexad = reduce_mod(hexad * chord(9, k), 9)
    assert tri == Poly(3, x) and hexad == Poly(3, x)


def test_the_triangles_chords_are_products_of_three_hexad_chords():
    a = reduce_mod(chord(9, 1) * chord(9, 4) * chord(9, 7), 9)
    b = reduce_mod(chord(9, 2) * chord(9, 5) * chord(9, 8), 9)
    assert a == chord(9, 3) and b == chord(9, 6)


def test_no_hexad_chord_lies_in_the_field_of_the_triangles_chords():
    # The degree of 1 - zeta_9^k over Q is the degree of Q(zeta_m), m its order: 6 for the hexad, 2 for the triangle.
    for k in (1, 2, 4, 5, 7, 8):
        assert int(totient(order(9, k))) == 6
    for k in (3, 6):
        assert int(totient(order(9, k))) == 2
    # And the minimal polynomial of 1 - zeta_9 is irreducible of degree 6: Phi_9(1 - y).
    mp = Poly(cyclotomic_poly(9, x).subs(x, 1 - x), x)
    assert mp.degree() == 6 and len(mp.factor_list()[1]) == 1


def test_the_hexad_is_the_frobenius_orbit_of_the_first_chord():
    units = [u for u in range(1, 9) if gcd(u, 9) == 1]
    assert sorted({(u * 1) % 9 for u in units}) == [1, 2, 4, 5, 7, 8]
    walk, r = [], 1
    for _ in range(6):
        walk.append(r)
        r = 2 * r % 9
    assert walk == [1, 2, 4, 8, 7, 5] and r == 1
    assert int(cyclotomic_poly(9, x).subs(x, 1)) == 3


def test_every_prime_beyond_two_three_and_seven_is_carried_by_no_level():
    carried = {p for n in LEVELS for p in factorint(n)}
    assert carried == {2, 3, 7}


def test_the_polygon_of_p_to_the_v_marks_through_the_reference_mark_carries_the_p_part():
    for n in sorted(set(LEVELS) | set(range(2, 61))):
        for p, v in factorint(n).items():
            q = n // p**v
            inside = {j * q for j in range(1, p**v)}
            prod_in, prod_out = Poly(1, x), Poly(1, x)
            for k in range(1, n):
                if k in inside:
                    prod_in = reduce_mod(prod_in * chord(n, k), n)
                else:
                    prod_out = reduce_mod(prod_out * chord(n, k), n)
            assert prod_in == Poly(p**v, x) and prod_out == Poly(q, x), (n, p)


def test_a_hexad_chord_is_recovered_from_a_triangle_chord_by_a_cube_root():
    for u in (1, 4, 7):
        assert reduce_mod(Poly((1 - chord(9, u).as_expr())**3, x), 9) == reduce_mod(Poly(1, x) - chord(9, 3), 9), u


def test_the_drawn_hexad_lines_have_three_adic_size_three_to_the_minus_seven_thirds():
    line = [1, 4, 2, 8, 5, 7, 1]
    e = sum(size_exponent(9, (b - a) % 9, 3) for a, b in zip(line, line[1:]))
    assert e == Fraction(7, 3) and e.denominator != 1


def test_the_frobenius_at_two_acts_as_nine_x_at_fourteen_and_eleven_x_at_eighteen():
    def lifts(n):
        return [j for j in range(1, n) if gcd(j, n) == 1
                and all(c % 2 == 0 for c in reduce_mod(Poly(x**j - x**2, x), n).all_coeffs())]
    assert lifts(14) == [9] and lifts(18) == [11]


if __name__ == "__main__":
    import sys
    checks = [f for name, f in list(globals().items()) if name.startswith("test_") and callable(f)]
    failed = 0
    for check in checks:
        try:
            check()
            print("HOLDS", check.__name__)
        except AssertionError:
            failed += 1
            print("FAILS", check.__name__)
    print("%d of %d checks hold" % (len(checks) - failed, len(checks)))
    sys.exit(1 if failed else 0)
