#!/usr/bin/env python3
"""
Coefficients, counts, gluings and density: the computations behind Theorems 13.1.23, 13.1.28 and 13.1.33,
Corollary 13.1.25 and Propositions 13.1.39 and 13.1.42 (25 December 2026).

The program makes the computations that the text of these statements cites.

An earlier run of a draft of this program passed 15 of its 17 checks; the two that failed were mistakes of the
draft, not of the statements: one compared polynomial objects of different domains (the product M1(t)^2 A M1(t)^2
printed as A modulo 2), and one expected a pole of order two for M1(t)^4, which has a pole of order four, as
Corollary 13.1.25 states. Both checks are corrected here. Run it with plain python3 under nice -n 10, from the folder
that holds section_13_1_commuting_partial_twists_bounded_by_two_alpha.py.

Builds on: section_13_1_commuting_partial_twists_bounded_by_two_alpha.py (the census of separated twists over F_2, whose functions box, twists, commute and swap are loaded
from that file in this folder, unchanged); section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py (Theorem 13.1.28); Corollary 13.1.25.

Pinned, all exact:
 Section 1 (Theorem 13.1.28). For the matrix M of Theorem 13.1.28 with d in place of delta and X, X', Y, Y' generic: the
   coefficient of d^7 in det M is 2 (tr X - tr Y); for X and Y of trace zero, the coefficient of d^6 is
   tr(X Y) + 2 (tr X' + det X) + 2 (tr Y' + det Y).
 Section 2 (Theorem 13.1.23). Over F_2, the twists of section_13_1_commuting_partial_twists_bounded_by_two_alpha.py, Section 4: X of trace zero and the entries x'11, x'12, x'21 of X' of
   degree at most two, x'22 = x'11 + det X: 436 per leg, 12,778 commuting pairs, 871 with one twist I; those with
   x'22 also of degree at most two (388 per leg): the counts of their commuting pairs are 12,682 and 775.
 Section 3 (Corollary 13.1.25). M1(t) = A + N/t with A = [[1, 0], [1, 1]] and N = [[0, 1], [0, 1]], N^2 = N; M1(t)^2 =
   A^2 + (A N + N A)/t + N/t^2; the simple-pole coefficient (A N + N A) A^-2 of M1(t)^2 A^-2 has determinant 1, over Z
   and modulo 2, so it is not square-zero, and neither is any constant conjugate of it; over F_2,
   M1(t)^2 A M1(t)^2 = A, while M1(t)^4 has a pole of order four in 1/t.
 Section 4 (the case of Proposition 13.1.42). Over F_2, X0 = s1 [[1, 1], [0, 1]] and X0' = s1^2 (C - I) + s1 X0 with C = [[0, 1], [1, 1]] satisfy the
   determinant conditions, A0 = s1^2 C, det C = 1 and tr C = 1, so C is not unipotent.
 Section 5 (Theorem 13.1.33 and Proposition 13.1.39). For s1 not 0 or 1, the vectors (s1, s1^2, s1^3) and (s1^2, s1^4, s1^6), which give gamma(s1) and
   gamma(s1^2) for gamma of degree three without constant term, are linearly independent, and so are (s1, s1^2) and
   (s1^2, s1^4) for degree two, and (1, s1) and (1, s1^2) for an unknown entry of degree one.

READING, open (may or may not be physics in terms of our current understanding): none is made here.
"""
import sys
import time
import traceback
import importlib.util
import sympy as sp

START = time.time()
FAILURES = 0
CHECKS = 0
ERRORS = 0
HERE = __file__.rsplit('/', 1)[0] if '/' in __file__ else '.'


def check(label, ok):
    global FAILURES, CHECKS
    CHECKS += 1
    ok = bool(ok)
    if not ok:
        FAILURES += 1
    print(('  ok    ' if ok else '  FAIL  ') + label, flush=True)


def say(text=''):
    print(text, flush=True)


def guarded(section):
    global ERRORS
    try:
        section()
    except Exception:
        ERRORS += 1
        say('  ERROR  the section stopped here; traceback:')
        say(traceback.format_exc())
    say('  (%.1f s)' % (time.time() - START))


I2 = sp.eye(2)


def blk(rows):
    return sp.Matrix(sp.BlockMatrix(rows))


def section1():
    say('Section 1. The coefficients of d^7 and d^6 in det M (Theorem 13.1.28).')
    d = sp.Symbol('d')
    X = sp.Matrix(2, 2, sp.symbols('x1:5'))
    Xp = sp.Matrix(2, 2, sp.symbols('p1:5'))
    Y = sp.Matrix(2, 2, sp.symbols('y1:5'))
    Yp = sp.Matrix(2, 2, sp.symbols('q1:5'))

    def Mmat(X, Xp, Y, Yp):
        return blk([[d * I2 + X - Y, -I2, I2], [Xp - Yp, d * I2 - Y, d * I2 + X], [d * Xp, d**2 * I2 - d * Y + Yp, -Xp]])
    P = sp.Poly(sp.expand(Mmat(X, Xp, Y, Yp).det(method='berkowitz')), d)
    check('det M is monic of degree 8 in d, and its coefficient of d^7 is 2 (tr X - tr Y) for generic X, X\', Y, Y\'',
          P.degree() == 8 and P.LC() == 1 and sp.expand(P.coeff_monomial(d**7) - 2 * (X.trace() - Y.trace())) == 0)
    X0 = X.subs(X[1, 1], -X[0, 0])
    Y0 = Y.subs(Y[1, 1], -Y[0, 0])
    P0 = sp.Poly(sp.expand(Mmat(X0, Xp, Y0, Yp).det(method='berkowitz')), d)
    c6 = sp.expand(P0.coeff_monomial(d**6))
    check('for X and Y of trace zero, the coefficient of d^7 vanishes and that of d^6 is tr(X Y) + 2 (tr X\' + det X) '
          '+ 2 (tr Y\' + det Y)', sp.expand(P0.coeff_monomial(d**7)) == 0
          and sp.expand(c6 - ((X0 * Y0).trace() + 2 * (Xp.trace() + X0.det()) + 2 * (Yp.trace() + Y0.det()))) == 0)


def load_the_program_of_lemma_13_1_22():
    spec = importlib.util.spec_from_file_location('section_13_1_commuting_partial_twists_bounded_by_two_alpha', HERE + '/section_13_1_commuting_partial_twists_bounded_by_two_alpha.py')
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def section2():
    say('Section 2. The census of separated twists over F_2 (Theorem 13.1.23).')
    r = load_the_program_of_lemma_13_1_22()
    TW1 = r.twists(r.box(2, 0))
    deg = lambda f: max((i for i, j in r.bits(f)), default=-1)
    small = [A for A in TW1 if deg(A[1][3]) <= 2]
    say('  twists per leg: %d; with x\'22 of degree at most two: %d' % (len(TW1), len(small)))
    check('436 twists per leg in the box of Theorem 13.1.23', len(TW1) == 436)
    check('in that box x\'22 = x\'11 + det X, and some twists have x\'22 of degree above two',
          all(A[1][3] == A[1][0] ^ (r.clmul(A[0][0], A[0][0]) ^ r.clmul(A[0][1], A[0][2])) for A in TW1)
          and any(deg(A[1][3]) > 2 for A in TW1))
    for name, T1 in (('the box of Theorem 13.1.23', TW1), ('every entry of degree at most two', small)):
        T2 = [tuple(tuple(r.swap(x) for x in M) for M in A) for A in T1]
        nc = nt = 0
        for A1 in T1:
            t1 = A1[0] == r.FZERO and A1[1] == r.FZERO
            for A2 in T2:
                if r.commute(A1, A2):
                    nc += 1
                    if t1 or (A2[0] == r.FZERO and A2[1] == r.FZERO):
                        nt += 1
        say('  %s: %d commuting pairs, %d with one twist I' % (name, nc, nt))
        if name == 'the box of Theorem 13.1.23':
            check('the box of Theorem 13.1.23: 12,778 commuting pairs, 871 with one twist I', nc == 12778 and nt == 871)
        else:
            check('every entry of degree at most two: 12,682 commuting pairs, 775 with one twist I', nc == 12682 and nt == 775)


def section3():
    say('Section 3. The factors of Corollary 13.1.25(b) and a gluing.')
    t, u = sp.symbols('t u')
    A = sp.Matrix([[1, 0], [1, 1]])
    N = sp.Matrix([[0, 1], [0, 1]])
    M1 = sp.Matrix([[1, 1 / t], [1, 1 + 1 / t]])
    check('M1(t) = A + N/t and N^2 = N', (M1 - (A + N / t)).applyfunc(sp.simplify) == sp.zeros(2, 2) and N * N == N)
    check('M1(t)^2 = A^2 + (A N + N A)/t + N/t^2',
          (M1 * M1 - (A * A + (A * N + N * A) / t + N / t**2)).applyfunc(sp.simplify) == sp.zeros(2, 2))
    R = (A * N + N * A) * (A * A).inv()
    check('the simple-pole coefficient (A N + N A) A^-2 = %s of M1(t)^2 A^-2 has determinant 1, so it is not square-zero, '
          'over Z and modulo 2' % list(R), R.det() == 1 and (R.det() % 2) == 1)
    P = sp.Matrix(2, 2, sp.symbols('pa pb pc pd'))
    check('a constant conjugate of it has determinant 1 as well: det(P R adj P) = det(P)^2 det R',
          sp.expand((P * R * P.adjugate()).det() - P.det()**2 * R.det()) == 0)
    Mu = A + N * u
    prod = (Mu * Mu * A * Mu * Mu).applyfunc(lambda e: sp.Poly(sp.expand(e), u, modulus=2).as_expr())
    check('over F_2, M1(t)^2 A M1(t)^2 = A, with u = 1/t: the product glued by A has no pole on the diagonal',
          prod == A)
    prod0 = (Mu * Mu * Mu * Mu).applyfunc(lambda e: sp.Poly(sp.expand(e), u, modulus=2))
    check('over F_2, without the gluing, M1(t)^4 has a pole of order four in u = 1/t (relative position 4 alpha), the '
          'restriction of Phi2 to the diagonal', max(prod0[i, j].degree() for i in range(2) for j in range(2)) == 4)


def section4():
    say('Section 4. An example over F_2 with A0 = s1^2 C and C not unipotent (the case of Proposition 13.1.42).')
    s1 = sp.Symbol('s1')
    M = sp.Matrix([[1, 1], [0, 1]])
    C = sp.Matrix([[0, 1], [1, 1]])
    X0 = s1 * M
    Xp0 = s1**2 * (C - I2) + s1 * X0
    z2 = lambda e: sp.Poly(sp.expand(e), s1, modulus=2).is_zero
    dets = [X0.trace(), Xp0.trace() + X0.det(), (X0 * Xp0).trace(), Xp0.det()]
    check('over F_2: tr X0 = 0, tr X0\' = -det X0, tr(X0 X0\') = 0 and det X0\' = 0', all(z2(e) for e in dets))
    A0 = s1**2 * I2 - s1 * X0 + Xp0
    check('A0 = s1^2 C with det C = 1 and tr C = 1 over F_2, so (C - I)^2 is not zero',
          all(z2(e) for e in (A0 - s1**2 * C)) and C.det() % 2 == 1 and C.trace() % 2 == 1
          and not all(int(e) % 2 == 0 for e in (C - I2) ** 2))


def section5():
    say('Section 5. The density behind the checks for gamma of degree three (Theorem 13.1.33 and Proposition 13.1.39).')
    s1 = sp.Symbol('s1')
    m3 = sp.Matrix([[s1, s1**2, s1**3], [s1**2, s1**4, s1**6]])
    minors3 = [sp.factor(m3[:, [i, j]].det()) for i, j in ((0, 1), (0, 2), (1, 2))]
    say('  2 x 2 minors for degree three: %s' % minors3)
    check('degree three without constant term: a 2 x 2 minor is s1^4 (s1 - 1), non-zero for s1 not 0 or 1',
          sp.expand(minors3[0] - s1**4 * (s1 - 1)) == 0)
    m2 = sp.Matrix([[s1, s1**2], [s1**2, s1**4]])
    check('degree two without constant term: the determinant is s1^4 (s1 - 1)', sp.expand(m2.det() - s1**4 * (s1 - 1)) == 0)
    m1 = sp.Matrix([[1, s1], [1, s1**2]])
    check('an unknown entry of degree one: (1, s1) and (1, s1^2) have determinant s1 (s1 - 1)',
          sp.expand(m1.det() - s1 * (s1 - 1)) == 0)


def main():
    say('Theorems 13.1.23, 13.1.28 and 13.1.33, Corollary 13.1.25, Propositions 13.1.39 and 13.1.42: coefficients, counts, gluings and density.')
    say('python %s, sympy %s' % (sys.version.split()[0], sp.__version__))
    for section in (section1, section2, section3, section4, section5):
        guarded(section)
    say()
    say('%d checks, %d failed, %d sections stopped by an error; %.1f s'
        % (CHECKS, FAILURES, ERRORS, time.time() - START))
    sys.exit(0 if FAILURES == 0 and ERRORS == 0 else 1)


if __name__ == '__main__':
    main()
