"""Checks the exact statements of the front matter of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026),
version 3, doi:10.5281/zenodo.25237675, other than Proposition O, which
front_matter_the_reference_mark_is_the_one_frobenius_fixed_mark_through_every_level.py checks.

The constants. The defining constants of the International System, exact (reference [41] of the paper):
h = 6.626 070 15 x 10^-34 J s, c = 299 792 458 m/s and the caesium frequency 9 192 631 770 Hz. The 2022 CODATA
recommended values (reference [44]): the unified atomic mass unit 1.660 539 068 92(52) x 10^-27 kg, the atomic mass
unit-hertz relationship 2.252 342 721 85(70) x 10^23 Hz, and the proton, neutron and electron masses
1.007 276 466 5789(83) u, 1.008 664 916 06(40) u and 5.485 799 090 441(97) x 10^-4 u. The arithmetic is exact, in
sympy and in Python fractions, except where floating point is named.

- The product formula (in "What an absolute shtuka must be and what it cannot be"): on N evenly spaced marks the
  chords from one mark to the other N - 1, against a radius of 1, multiply to N exactly, since the product of
  1 - zeta^k over k = 1, ..., N - 1 is N in Z[zeta_N] (N from 2 to 60); on nine marks the eight chords multiply
  to 9 (also in floating point, within 1e-12). N, the factor at the real place, times |N|_p over the primes p
  dividing N is 1 (N to 2000), and |9|_3 = 1/9.
- The measured figure (in "The logical definition and the argument of this paper on those terms"): against a radius
  of 1 the chords of the nine-mark figure are algebraic of degree 6, except the triangle's side, sqrt 3, of degree 2.
  Every ratio of two chords lies in the real field of the ninths, of degree 3; no chord against the radius lies in it;
  every chord against the radius lies in the real field of the thirty-sixths, of degree 6; no whole number of ninths
  is a quarter turn. The triangle 9-3-6 and the line 1-4-2-8-5-7 are nine straight lines of two lengths, seven
  spanning three ninths of the turn and two spanning two ninths; the ratio of the two lengths has degree 3 (exact)
  and equals 1 + 2cos(4 pi/9) (floating point, within 1e-14).
- Step 2 (in "From the return to a physical unit", as are steps 3 to 5): the residues prime to 9 are 1, 2, 4, 5, 7
  and 8, and doubling runs through them in one cycle, 1, 2, 4, 8, 7, 5. Adding 3 has three orbits, {0, 3, 6},
  {1, 4, 7} and {2, 5, 8}; the vector's marks, the top mark read as 0 with 3 and 6, are exactly the residues not
  prime to 9, the orbit of 0. Every multiplication fixes 0. Beside step 2: the line 1-4-2-8-5-7 steps by x4, x5, x4,
  x4, x5, x4, so its order is the orbit of no single multiplication, and in particular not the doubling cycle.
- Step 3: a phase turning at the rate a per turn returns to itself at a full turn for every whole a from -4 to 4; the
  rate 1/2 gives -1, and the rate 1/3 a cube root of unity (exact) lying more than 1 from 1 (floating point). No rate
  p/q in lowest terms with q from 2 to 36 returns: at every residue 0 < p < q the phase lies more than 0.17 from 1
  (floating point). The rates k/9 give the nine ninth roots of unity, each with ninth power 1 (exact), any two more
  than 0.68 apart (floating point).
- Step 4: the mass whose frequency is the caesium frequency, h dnu_Cs / c^2, is a rational number fixed by the
  defining constants, between 6.7772 x 10^-41 kg and 6.7773 x 10^-41 kg.
- Step 5: the frequency m_u c^2 / h computed from the CODATA mass agrees with the CODATA atomic mass unit-hertz
  relationship within one standard uncertainty, and is between 2.450 x 10^13 and 2.451 x 10^13 caesium periods per
  period. Six protons, six neutrons and six electrons come to between 12.0989 u and 12.0990 u, more than the 12 u of
  the carbon-12 atom.

Runs under pytest, or on its own, printing HOLDS or FAILS for each check. Exit status 0 when every check holds.
Runtime about six seconds.
"""
import cmath
from fractions import Fraction as F
from itertools import combinations
from math import gcd

from sympy import I, Rational, Symbol, cos, degree, exp, minimal_polynomial, pi, sin, sqrt, simplify, to_number_field
from sympy.polys.polyerrors import IsomorphismFailed

x = Symbol("x")
CHORD = {k: 2 * sin(k * pi / 9) for k in range(1, 5)}   # chord across k ninths of a turn, radius 1
NINTHS = 2 * cos(2 * pi / 9)                           # generates the real field of the ninths
THIRTY_SIXTHS = 2 * cos(2 * pi / 36)                   # generates the real field of the thirty-sixths

H = F("6.62607015e-34")          # J s, exact (SI)
C = 299792458                    # m/s, exact (SI)
DNU_CS = 9192631770              # Hz, exact (SI)
M_U_KG = F("1.66053906892e-27")  # kg, CODATA 2022
NU_U = F("2.25234272185e23")     # Hz, CODATA 2022 atomic mass unit-hertz relationship
U_NU_U = F("0.00000000070e23")   # its standard uncertainty
M_P = F("1.0072764665789")       # u, CODATA 2022
M_N = F("1.00866491606")         # u, CODATA 2022
M_E = F("5.485799090441e-4")     # u, CODATA 2022


def inside(expr, theta):
    try:
        to_number_field(expr, theta)
        return True
    except IsomorphismFailed:
        return False


def test_the_chords_against_the_radius_have_degree_six_except_the_triangles_side():
    assert simplify(CHORD[3] - sqrt(3)) == 0
    assert {k: degree(minimal_polynomial(c, x), x) for k, c in CHORD.items()} == {1: 6, 2: 6, 3: 2, 4: 6}


def test_chords_against_chords_need_the_ninths_and_chords_against_the_radius_the_thirty_sixths():
    assert degree(minimal_polynomial(NINTHS, x), x) == 3
    assert degree(minimal_polynomial(THIRTY_SIXTHS, x), x) == 6
    assert all(inside(CHORD[b] / CHORD[a], NINTHS) for a, b in combinations(CHORD, 2))
    assert not any(inside(c, NINTHS) for c in CHORD.values())
    assert all(inside(c, THIRTY_SIXTHS) for c in CHORD.values())
    assert [k for k in range(1, 9) if 4 * k == 9] == []


def test_the_unit_the_scalar_and_the_vector_on_the_nine_marks():
    assert [r for r in range(9) if gcd(r, 9) == 1] == [1, 2, 4, 5, 7, 8]
    cycle, r = [1], 2
    while r != 1:
        cycle.append(r)
        r = 2 * r % 9
    assert cycle == [1, 2, 4, 8, 7, 5]
    assert sorted((t + 3) % 9 for t in (0, 3, 6)) == [0, 3, 6]
    assert all(m * 0 % 9 == 0 for m in range(9))


def test_the_order_of_the_line_is_the_orbit_of_no_single_multiplication():
    line = [1, 4, 2, 8, 5, 7]
    steps = [next(m for m in range(1, 9) if line[i] * m % 9 == line[(i + 1) % 6]) for i in range(6)]
    assert steps == [4, 5, 4, 4, 5, 4]


def test_a_phase_returns_at_a_full_turn_exactly_when_its_rate_is_whole():
    assert all(exp(2 * pi * I * k) == 1 for k in range(-4, 5))
    assert exp(2 * pi * I * Rational(1, 2)) == -1
    w = exp(2 * pi * I * Rational(1, 3))
    assert abs(complex(w) - 1) > 1 and simplify(w ** 3 - 1) == 0
    assert min(abs(cmath.exp(2j * cmath.pi * p / q) - 1)
               for q in range(2, 37) for p in range(1, q) if gcd(p, q) == 1) > 0.17
    roots = [cmath.exp(2j * cmath.pi * k / 9) for k in range(9)]
    assert min(abs(a - b) for a, b in combinations(roots, 2)) > 0.68
    assert all(simplify(exp(2 * pi * I * Rational(k, 9)) ** 9 - 1) == 0 for k in range(9))


def test_the_mass_of_the_caesium_frequency_is_fixed_by_the_defining_constants():
    m = H * DNU_CS / C ** 2
    assert F("6.7772e-41") < m < F("6.7773e-41")


def test_the_dalton_frequency_agrees_with_nist_and_counts_caesium_periods():
    assert abs(M_U_KG * C ** 2 / H - NU_U) <= U_NU_U
    assert F("2.450e13") <= NU_U / DNU_CS < F("2.451e13")


def test_binding_makes_carbon_twelve_lighter_than_its_free_parts():
    free = 6 * (M_P + M_N + M_E)
    assert free > 12
    assert F("12.0989") < free < F("12.0990")


def test_the_chords_from_one_mark_multiply_to_the_number_of_marks():
    """On N evenly spaced marks the chords from one mark to the other N - 1, against a radius of 1,
    multiply to N exactly, since the product of 1 - zeta^k over k = 1, ..., N - 1 is N in Z[zeta]; on nine marks the
    eight chords multiply to 9. N, the factor at the real place, times |N|_p over the primes p dividing N is 1."""
    from sympy import Poly, cyclotomic_poly, factorint
    for n in range(2, 61):
        phi = Poly(cyclotomic_poly(n, x), x)
        product = Poly(1, x)
        for k in range(1, n):
            product = (product * Poly(1 - x**k, x)).rem(phi)
        assert product == Poly(n, x)
    nine = 1.0
    for k in range(1, 9):
        nine *= abs(1 - cmath.exp(2j * cmath.pi * k / 9))
    assert abs(nine - 9) < 1e-12

    def abs_p(n, p):
        v = 0
        while n % p == 0:
            n //= p
            v += 1
        return F(1, p**v)

    assert abs_p(9, 3) == F(1, 9)
    for n in range(2, 2001):
        total = F(n)
        for p in factorint(n):
            total *= abs_p(n, p)
        assert total == 1


def test_the_vectors_marks_are_exactly_the_residues_not_prime_to_nine():
    """Step 2: adding a third of a turn has three orbits, so it alone does not single out the vector; the vector's
    marks, the top mark 9 read as 0 with 3 and 6, are exactly the residues not prime to 9, the top mark's orbit."""
    from math import gcd
    orbits = {frozenset((a + 3 * k) % 9 for k in range(3)) for a in range(9)}
    assert orbits == {frozenset({0, 3, 6}), frozenset({1, 4, 7}), frozenset({2, 5, 8})}
    vector = {9 % 9, 3, 6}
    assert vector == {a for a in range(9) if gcd(a, 9) > 1}
    assert vector == {(0 + 3 * k) % 9 for k in range(3)}


def test_the_figures_nine_lines_have_two_lengths_irrational_against_each_other():
    """The measured figure: the triangle 9-3-6 and the line 1-4-2-8-5-7 are nine lines of two lengths, seven spanning
    three ninths and two spanning two ninths; their ratio 1 + 2cos(4 pi/9) has degree 3, and against the radius the
    two lengths have degrees 2 and 6."""
    from sympy import sin, cos, pi, minimal_polynomial, Symbol
    x = Symbol("x")
    triangle, line = [9, 3, 6, 9], [1, 4, 2, 8, 5, 7, 1]
    spans = [min((q - p) % 9, (p - q) % 9) for seq in (triangle, line) for p, q in zip(seq, seq[1:])]
    assert sorted(spans) == [2, 2] + [3] * 7
    ratio = sin(pi / 3) / sin(2 * pi / 9)
    assert minimal_polynomial(ratio, x).as_poly().degree() == 3
    assert abs(float(ratio - (1 + 2 * cos(4 * pi / 9)))) < 1e-14
    assert minimal_polynomial(2 * sin(pi / 3), x).as_poly().degree() == 2
    assert minimal_polynomial(2 * sin(2 * pi / 9), x).as_poly().degree() == 6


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
