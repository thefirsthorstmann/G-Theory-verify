"""Checks Proposition 6.8 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 6,
doi:10.5281/zenodo.25237675 (the identifier of all versions).

The statement. Let N >= 3. For every frame, letter and starting unit, the twist F E_z(a) sigma_b of the division at
level N carries the bundle's lattice at each place of its base above an odd prime onto the bundle's lattice at the image
place. At a place above a prime that the base inverts, where the datum has no lattice of its own, it carries the lattice
of the coordinates onto itself, so it fixes a vertex of the Bruhat-Tits tree there and its least displacement is zero.
No crossing at a place above an odd prime is a leg, at any level.

The proof rests on the facts checked here.
(a) The binary octahedral group has 48 elements; up to sign they are the 24 frames of Section 5, the rotations of the
    cube in SU(2).
(b) For every one of the 24 frames, twice each entry is an algebraic integer (its minimal polynomial over Q is monic)
    and the determinant is 1. At a place above an odd prime, where 2 is a unit, every frame is therefore integral with
    unit determinant.
(c) For each of the eight third turns, (1 + i) times each entry is a unit of Z[i]: each entry has valuation -1 at the
    prime 1 + i above 2, where the legs lie (Proposition 6.7), and is a unit at every odd prime.
(d) The entries of the axial rotation E_z(m) = diag(zeta_2N^(-m), zeta_2N^m), zeta_2N = exp(i pi/N), are roots of unity,
    units at every place, for every m modulo 2N at the levels 7, 9, 14 and 18.
(e) phi(N) = 6 exactly at N = 7, 9, 14 and 18 for N <= 10000, and 2 phi(N)^2 >= N at every such N, the bound that
    excludes phi(N) = 6 above N = 72; these levels have the prime factors 2, 3 and 7 alone.
The letter sigma_b is a ring automorphism and carries the integers of the completion at a place onto those at its image
place; with (b) and (d) this gives the statement at every level N >= 3.

Exact arithmetic throughout: the entries as algebraic numbers, integrality from the minimal polynomial over Q, the
units of Z[i] by membership in {1, -1, i, -i}.

Runs under pytest, or on its own, printing HOLDS or FAILS for each check. Exit status 0 when every check holds.
Runtime under ten seconds.
"""
from itertools import product

import sympy as sp

x, I = sp.Symbol("x"), sp.I
HALF, R = sp.Rational(1, 2), 1 / sp.sqrt(2)
LEVELS = (7, 9, 14, 18)


def binary_octahedral():
    group = set()
    for k in range(4):
        for s in (1, -1):
            q = [sp.Integer(0)] * 4
            q[k] = sp.Integer(s)
            group.add(tuple(q))
    for signs in product((HALF, -HALF), repeat=4):
        group.add(tuple(signs))
    for a, b in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]:
        for sa, sb in product((R, -R), repeat=2):
            q = [sp.Integer(0)] * 4
            q[a], q[b] = sa, sb
            group.add(tuple(q))
    return group


def up_to_sign(q):
    for c in q:
        if c != 0:
            return q if c > 0 else tuple(-t for t in q)


def matrix(q):
    return sp.Matrix([[q[0] + q[1] * I, q[2] + q[3] * I], [-q[2] + q[3] * I, q[0] - q[1] * I]])


GROUP = binary_octahedral()
FRAMES = sorted({up_to_sign(q) for q in GROUP}, key=str)
THIRD_TURNS = [q for q in FRAMES if all(abs(c) == HALF for c in q)]


def is_algebraic_integer(a):
    return sp.Poly(sp.minimal_polynomial(sp.expand(a), x), x).LC() == 1


def test_the_binary_octahedral_group_has_48_elements_and_24_frames_up_to_sign():
    assert len(GROUP) == 48 and len(FRAMES) == 24


def test_every_frame_has_twice_each_entry_an_algebraic_integer_and_determinant_one():
    for q in FRAMES:
        m = matrix(q)
        assert all(is_algebraic_integer(2 * e) for e in m)
        assert sp.simplify(m.det() - 1) == 0


def test_each_entry_of_a_third_turn_is_a_unit_of_z_i_divided_by_one_plus_i():
    assert len(THIRD_TURNS) == 8
    units = {sp.Integer(1), sp.Integer(-1), I, -I}
    for q in THIRD_TURNS:
        assert all(sp.expand((1 + I) * e) in units for e in matrix(q))


def test_the_entries_of_the_axial_rotation_are_units_at_the_four_levels():
    for n in LEVELS:
        for m in range(2 * n):
            for e in (sp.exp(-I * sp.pi * m / n), sp.exp(I * sp.pi * m / n)):
                p = sp.Poly(sp.minimal_polynomial(e, x), x)
                assert p.LC() == 1 and abs(p.TC()) == 1


def test_phi_is_six_exactly_at_7_9_14_18_up_to_10000():
    assert [n for n in range(1, 10001) if sp.totient(n) == 6] == list(LEVELS)
    assert all(2 * sp.totient(n) ** 2 >= n for n in range(1, 10001))


def test_the_admitted_levels_have_the_prime_factors_2_3_7_alone():
    assert all(set(sp.factorint(n)) <= {2, 3, 7} for n in LEVELS)


if __name__ == "__main__":
    import sys
    tests = [(k, v) for k, v in list(globals().items()) if k.startswith("test_") and callable(v)]
    failed = 0
    for name, f in tests:
        try:
            f()
            print("HOLDS", name)
        except AssertionError:
            failed += 1
            print("FAILS", name)
    print(f"{len(tests) - failed} of {len(tests)} hold")
    sys.exit(1 if failed else 0)
