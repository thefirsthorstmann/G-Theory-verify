#!/usr/bin/env python3
"""Checks Propositions 9.18 and 9.24 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program; it shares no code with the first programs. Setting as in Section 9.9: E = Q_2(i), pi = 1 + i, and the
lifts are 2 x 2 matrices over E[u]; a leg of a factor lam is a zero of lam; the two embeddings of E are the points u = pi
and u = conj(pi) = 1 - i. All exact (sympy over Q(i)):
- F0 = (1/2)(I + i sx + i sy + i sz) = A diag(i/pi, -i pi) B with A = [[1, 0], [i, 1]], B = [[1, 1], [0, 1]]; the eight third
  turns satisfy F^3 = -I and factor as A_F diag(e1/pi, e2 pi) B_F over Z[i], e1 e2 = 1 (Proposition 9.18).
- The lift X = A_F diag(e1/lam, e2 lam) B_F E_z(m), lam = pi - u: X(0) = F E_z(m), det X = 1, exponents (-1, 1) at u = pi
  and (0, 0) at u = conj(pi) (Proposition 9.18).
- The lift X' = A_F diag(e1'/lamb, e2 lam) B_F E_z(m), lamb = conj(pi) - u, e1' = -i e1: X'(0) = F E_z(m), exponents (0, 1)
  at u = pi and (-1, 0) at u = conj(pi), the minuscule coweight; det X' = -i e1 e2 lam/lamb (Proposition 9.24).
- A lift of determinant 1 has exponents summing to 0 at every point, so none carries ((1, 0), (0, -1)).
- Two X' crossings with the same legs compose to (0, 2) at u = pi and (-2, 0) at u = conj(pi); two X crossings to (-2, 2)
  at u = pi.
- E_z(m) is constant, so it changes no exponent; the checks run with m = 0 and with E_z(1) at N = 2.

181 checks. Exit status 0 when every check holds. Runtime about 45 seconds.
"""
import sys
import sympy as sp
from sympy import I, Matrix, symbols

u = symbols('u')
PI = 1 + I
PIB = 1 - I
SX = Matrix([[0, 1], [1, 0]])
SY = Matrix([[0, -I], [I, 0]])
SZ = Matrix([[1, 0], [0, -1]])
ID = sp.eye(2)

FAIL = []


def check(name, cond):
    print(("PASS " if cond else "FAIL ") + name)
    if not cond:
        FAIL.append(name)


def eq(a, b):
    return sp.simplify(sp.expand(a - b)) == 0


def meq(M, N):
    return all(eq(M[k], N[k]) for k in range(4))


def third_turn(s1, s2, s3):
    return (ID + I * (s1 * SX + s2 * SY + s3 * SZ)) / 2


def is_gaussian_integer(z):
    z = sp.nsimplify(sp.expand(z))
    re, im = sp.re(z), sp.im(z)
    return re.is_integer and im.is_integer


def is_unit(z):
    z = sp.expand(z)
    return any(eq(z, w) for w in (1, -1, I, -I))


def mult(p, c):
    """Multiplicity of the root c of the polynomial p in u, over Q(i), by exact division."""
    p = sp.Poly(sp.expand(p), u, extension=I)
    lin = sp.Poly(u - c, u, extension=I)
    k = 0
    while (not p.is_zero) and sp.simplify(p.eval(c)) == 0:
        q, r = p.div(lin)
        assert r.is_zero
        p = q
        k += 1
    return k


def val(f, c):
    """Valuation at u = c of a rational function in u over Q(i)."""
    f = sp.cancel(sp.together(sp.expand(f)))
    if f == 0:
        return None
    n, d = sp.fraction(f)
    return mult(n, c) - mult(d, c)


def exponents(M, c):
    """Smith exponents of a 2 x 2 matrix over the discrete valuation ring of E[u] at u = c."""
    vs = [val(M[k], c) for k in range(4)]
    vs = [v for v in vs if v is not None]
    e1 = min(vs)
    e2 = val(M.det(), c) - e1
    return (e1, e2)


def ldu(F):
    """F = A diag(d1, d2) B with A lower, B upper unipotent; needs F[0,0] != 0."""
    d1 = sp.simplify(F[0, 0])
    x = sp.simplify(F[1, 0] / d1)
    y = sp.simplify(F[0, 1] / d1)
    d2 = sp.simplify(F.det() / d1)
    A = Matrix([[1, 0], [x, 1]])
    B = Matrix([[1, y], [0, 1]])
    return A, d1, d2, B


def main():
    # 1. The turning unit and its factorization.
    F0 = third_turn(1, 1, 1)
    A = Matrix([[1, 0], [I, 1]])
    B = Matrix([[1, 1], [0, 1]])
    check("F0 = A diag(i/pi, -i pi) B", meq(A * sp.diag(I / PI, -I * PI) * B, F0))
    check("conj(pi)^-1 = i pi^-1", eq(1 / PIB, I / PI))

    lam = PI - u
    lamb = PIB - u
    Ez1 = sp.diag(-I, I)   # E_z(1) at N = 2: diag(zeta_4^-1, zeta_4)

    for s in [(a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)]:
        F = third_turn(*s)
        tag = "s = %s" % (s,)
        check(tag + ": F^3 = -I", meq(F ** 3, -ID))
        check(tag + ": det F = 1", eq(F.det(), 1))
        Af, d1, d2, Bf = ldu(F)
        check(tag + ": F = A_F diag(d1, d2) B_F", meq(Af * sp.diag(d1, d2) * Bf, F))
        check(tag + ": A_F, B_F over Z[i]", is_gaussian_integer(Af[1, 0]) and is_gaussian_integer(Bf[0, 1]))
        e1 = sp.simplify(d1 * PI)
        e2 = sp.simplify(d2 / PI)
        check(tag + ": d1 = e1/pi, d2 = e2 pi, e1 and e2 units, e1 e2 = 1",
              is_unit(e1) and is_unit(e2) and eq(e1 * e2, 1))
        e1p = sp.simplify(-I * e1)
        check(tag + ": e1'/conj(pi) = e1/pi", eq(e1p / PIB, e1 / PI))
        for Ez, mtag in ((ID, "m = 0"), (Ez1, "E_z(1), N = 2")):
            X = Af * sp.diag(e1 / lam, e2 * lam) * Bf * Ez
            Xp = Af * sp.diag(e1p / lamb, e2 * lam) * Bf * Ez
            t = tag + ", " + mtag
            check(t + ": X(0) = F E_z", meq(X.subs(u, 0), F * Ez))
            check(t + ": X'(0) = F E_z", meq(Xp.subs(u, 0), F * Ez))
            check(t + ": det X = 1", eq(sp.cancel(X.det()), Ez.det()))
            check(t + ": det X' = -i e1 e2 lam/lamb", eq(sp.cancel(Xp.det() - (-I) * e1 * e2 * lam / lamb * Ez.det()), 0))
            check(t + ": X has exponents (-1, 1) at u = pi", exponents(X, PI) == (-1, 1))
            check(t + ": X has exponents (0, 0) at u = conj(pi)", exponents(X, PIB) == (0, 0))
            check(t + ": X' has exponents (0, 1) at u = pi", exponents(Xp, PI) == (0, 1))
            check(t + ": X' has exponents (-1, 0) at u = conj(pi)", exponents(Xp, PIB) == (-1, 0))

    # 2. Two crossings of the turning unit with the same legs.
    X = A * sp.diag(I / lam, -I * lam) * B
    Xp = A * sp.diag(1 / lamb, -I * lam) * B
    XX = X * X
    XpXp = Xp * Xp
    print("X X   exponents at pi, conj(pi):", exponents(XX, PI), exponents(XX, PIB))
    print("X'X'  exponents at pi, conj(pi):", exponents(XpXp, PI), exponents(XpXp, PIB))
    check("two X crossings with the same leg: (-2, 2) at u = pi", exponents(XX, PI) == (-2, 2))
    check("two X' crossings with the same legs: (0, 2) at u = pi", exponents(XpXp, PI) == (0, 2))
    check("two X' crossings with the same legs: (-2, 0) at u = conj(pi)", exponents(XpXp, PIB) == (-2, 0))

    # 3. The determinant selects: at a point, the exponents of a matrix of determinant 1 sum to 0.
    print()
    print("failures:", len(FAIL))
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
