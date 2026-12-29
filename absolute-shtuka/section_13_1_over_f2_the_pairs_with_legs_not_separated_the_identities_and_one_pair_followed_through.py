"""28 December 2026. Exact checks of the identities that Theorem 13.1.55zg and Proposition
13.1.55zc(d) use, and one pair over F2 chosen independently, followed through Proposition 13.1.55k,
Lemma 13.1.55d(c), Lemma 13.1.55s and Corollary 13.1.55w.

Part 1, identities.
  (i)   char 2: det of the 3 x 3 Hankel matrix of xi_1..xi_5 = xi1 xi3 xi5 + xi3^3 + xi1 xi4^2 + xi5 xi2^2.
  (ii)  char 2, 13.1.55zg: with xi = (0, x, 1, y, 0, z), p2 = y^2 + xz, p1 = y + x p2, p3 = z + y p2:
        w1 xi has no terms T^-1, T^-2, T^-3, f1 = xT + 1 + p1 x, and f1 (x^2T^2 + xT + 1 + xy) = 1 + x^3 w1.
  (iii) over Q, 13.1.55zg, delta = 2: f1 (xi1 T - xi2) - D - xi1^2 w1 = xi1 (xi3 + p1 xi2 + p2 xi1).
  (iv)  over Q, the residue at T = s1 of the first twist of Proposition 13.1.55k(b) is
        sigma [[m, 2 s1 + eps + eps^], [0, -m]], eps = e - gamma m (used in 13.1.55zc(d)); for one choice.
Part 2, over F2: gamma = s1^3, e = s2^3, m = s2^2 + s2 (in the list of 13.1.55v: e(0) = 0, e(1) = 1).
Part 3, over F2: Lemma 13.1.55d(c) for e = 0, m = s2 returns the b* of Proposition 13.1.54.
"""
import sympy as sp
T, s1, s2, U = sp.symbols('T s1 s2 U')

def z2(expr):
    """True when the polynomial expr vanishes modulo 2."""
    expr = sp.expand(expr)
    if expr == 0:
        return True
    return sp.Poly(expr, *sorted(expr.free_symbols, key=str), modulus=2).is_zero

def z2m(M):
    return all(z2(x) for x in M)

def part1():
    x1, x2, x3, x4, x5 = sp.symbols('x1:6')
    H = sp.Matrix([[x1, x2, x3], [x2, x3, x4], [x3, x4, x5]])
    print("(i)  Hankel determinant formula in characteristic 2:",
          z2(H.det() - (x1*x3*x5 + x3**3 + x1*x4**2 + x5*x2**2)))
    x, y, z = sp.symbols('x y z')
    p2 = y**2 + x*z; p1 = y + x*p2; p3 = z + y*p2
    w1 = T**3 + p1*T**2 + p2*T + p3
    t = sp.symbols('t')  # t = 1/T
    xi = x*t**2 + t**3 + y*t**4 + 0*t**5 + z*t**6
    prod = sp.expand(sp.expand(w1.subs(T, 1/t)) * xi)
    neg = [sp.expand(prod).coeff(t, k) for k in (1, 2, 3)]
    pos = sp.expand(sum(prod.coeff(t, -k) * T**k for k in range(0, 4)))
    print("(ii) coefficients of T^-1, T^-2, T^-3 of w1 xi vanish mod 2:", all(z2(c) for c in neg))
    print("     polynomial part f1 = xT + 1 + p1 x mod 2:", z2(pos - (x*T + 1 + p1*x)))
    f1 = x*T + 1 + p1*x
    print("     f1 (x^2T^2 + xT + 1 + xy) = 1 + x^3 w1 mod 2:", z2(f1*(x**2*T**2 + x*T + 1 + x*y) - 1 - x**3*w1))
    a1, a2, a3, q1, q2 = sp.symbols('a1 a2 a3 q1 q2')
    w1 = T**2 + q1*T + q2
    f1 = a1*T + a2 + q1*a1
    D = a1*a3 - a2**2
    print("(iii) over Q: f1 (xi1 T - xi2) - D - xi1^2 w1 + xi1 (xi3 + p1 xi2 + p2 xi1) = 0:",
          sp.expand(f1*(a1*T - a2) - D - a1**2*w1 + a1*(a3 + q1*a2 + q2*a1)) == 0)
    # (iv) over Q, one choice: gamma = s1^2 + 3 s1, e = s2^2, m = s2
    gam = s1**2 + 3*s1; e = s2**2; m = s2
    gh = gam.subs(s1, s1**2); sig = gh - gam
    eps = e - gam*m; epsh = e - gh*m
    v = sp.Matrix([T + e, -m]); J = sp.Matrix([[0, -1], [1, 0]])
    Th = v * (J*v).T
    N0 = sp.Matrix([[0, 1], [0, 0]])
    g = sp.eye(2) + gam*N0; ghm = sp.eye(2) + gh*N0
    a = (g * ((T - s1)**2*sp.eye(2) + sig*Th) * ghm.inv()).applyfunc(sp.expand)
    aU = a.subs(T, U + s1).applyfunc(sp.expand)
    X = aU.applyfunc(lambda f: sp.Poly(f, U).coeff_monomial(U))
    Xpred = sig * sp.Matrix([[m, 2*s1 + eps + epsh], [0, -m]])
    print("(iv) over Q, residue X of 13.1.55k(b) equals sigma [[m, 2s1 + eps + eps^], [0, -m]]:",
          (X - Xpred).applyfunc(sp.expand) == sp.zeros(2, 2))

def bstar_f2(e, m):
    """Lemma 13.1.55d(c) over F2 (signs dropped): returns Y*, Y'* or None when not polynomial."""
    et = e.subs(s2, s2**2); mt = sp.expand(m.subs(s2, s2**2))
    p = sp.expand(e + et); q = sp.expand(mt + m); E = sp.expand(s2 + et); Pp = sp.expand(s2 + e)
    def div(a, b):
        Q, R = sp.div(sp.Poly(sp.expand(a), s2, modulus=2), sp.Poly(sp.expand(b), s2, modulus=2))
        return None if not R.is_zero else Q.as_expr()
    y = div(mt*Pp**2 + m*E**2, m*mt)
    if y is None:
        return None
    c1 = sp.expand(y*mt + p*E); c2 = sp.expand(q*E + p*mt)
    c1E = div(c1*E, mt); c2E = div(c2*E, mt)
    if c1E is None or c2E is None:
        return None
    return sp.Matrix([[p, y], [q, p]]), sp.Matrix([[c1, c1E], [c2, c2E]])

def part2():
    gam = s1**3; e = s2**3; m = s2**2 + s2
    print("Part 2: gamma = s1^3, e = s2^3, m = s2^2 + s2, over F2")
    Ys = bstar_f2(e, m)
    print("  b* of Lemma 13.1.55d(c) has polynomial entries:", Ys is not None)
    Ystar, Ypstar = Ys
    chi = T + s2
    bs = chi**2*sp.eye(2) + chi*Ystar + Ypstar
    gh = gam.subs(s1, s1**2); sig = sp.expand(gh + gam)
    v = sp.Matrix([T + e, m]); Th = sp.Matrix([[m*(T + e), (T + e)**2], [m**2, m*(T + e)]])
    N0 = sp.Matrix([[0, 1], [0, 0]])
    g = sp.eye(2) + gam*N0; ghm = sp.eye(2) + gh*N0
    as_ = (s1 + T)**2*sp.eye(2) + sig*Th
    print("  det a* = (T + s1)^4 mod 2:", z2(as_.det() - (T + s1)**4))
    print("  det b* = (T + s2)^4 mod 2:", z2(bs.det() - chi**4))
    psi2 = lambda M: M.subs(s2, s2**2)
    psi1 = lambda M: M.subs(s1, s1**2)
    print("  commutation a* b* = b* psi2(a*) mod 2:", z2m(as_*bs - bs*psi2(as_)))
    A1n = g*as_*ghm; A2n = g*bs*g
    lead = lambda M: M.applyfunc(lambda f: sp.Poly(sp.expand(f), T).coeff_monomial(T**2))
    print("  coefficient of T^2 of (T+s1)^2 A1 and (T+s2)^2 A2 is I mod 2:",
          z2m(lead(A1n) - sp.eye(2)), z2m(lead(A2n) - sp.eye(2)))
    print("  degrees in T of (T+s1)^2 A1, (T+s2)^2 A2 at most 2:",
          max(sp.Poly(sp.expand(f), T).degree() for f in A1n) <= 2, max(sp.Poly(sp.expand(f), T).degree() for f in A2n) <= 2)
    w = g*v
    print("  A1 psi1(w) = w and A2 psi2(w) = w mod 2:", z2m(A1n*psi1(w) - (T + s1)**2*w), z2m(A2n*psi2(w) - chi**2*w))
    print("  w =", [sp.expand(c) for c in w], " (T + e + gamma m, m)")
    comm = A1n*A2n*0
    print("  A1 A2 != A2 A1 (as matrices, mod 2):", not z2m(A1n*A2n - A2n*A1n))
    # restriction to s2 = 0, residues at T = s1
    A10 = A1n.subs(s2, 0).subs(T, U + s1).applyfunc(sp.expand)
    Xr = A10.applyfunc(lambda f: sp.Poly(f, U).coeff_monomial(U)); Xpr = A10.applyfunc(lambda f: sp.Poly(f, U).coeff_monomial(1))
    A20 = A2n.subs(s2, 0).subs(T, U).applyfunc(sp.expand)
    Yr = A20.applyfunc(lambda f: sp.Poly(f, U).coeff_monomial(U)); Ypr = A20.applyfunc(lambda f: sp.Poly(f, U).coeff_monomial(1))
    print("  on s2 = 0: X0 = 0:", z2m(Xr), " X'0 = s1^2 sigma N0:", z2m(Xpr - s1**2*sig*N0),
          " Y0 = N0:", z2m(Yr - N0), " Y'0 = 0:", z2m(Ypr))
    # exchanged legs: the second twist of the exchanged pair is A1 with s1 <-> s2; on s2 = 0 it is I
    A1x = A1n.subs({s1: s2, s2: s1}, simultaneous=True)
    print("  exchanged pair: its second twist restricts to I on s2 = 0:", z2m(A1x.subs(s2, 0) - T**2*sp.eye(2)))
    # Lemma 13.1.55s orders h(c, c) for c = 0, 1: order along s2 = c of w(s1, s2, c)
    for c in (0, 1):
        wc = [sp.expand(f.subs(T, c)) for f in w]
        h = 0
        while all(z2(sp.rem(sp.Poly(f, s2, modulus=2) if f != 0 else sp.Poly(0, s2, modulus=2),
                            sp.Poly((s2 + c)**(h + 1), s2, modulus=2)).as_expr()) for f in [ff.subs(s1, 0) for ff in wc]) and \
              all(z2(sp.expand(sp.rem(sp.Poly(f, s2, s1, modulus=2), sp.Poly((s2 + c)**(h + 1), s2, s1, modulus=2)).as_expr())) for f in wc):
            h += 1
            if h > 5:
                break
        print("  h(%d, %d) = %d (Lemma 13.1.55s: at most 2)" % (c, c, h))

def part3():
    Ys = bstar_f2(sp.Integer(0), s2)
    Y54 = sp.Matrix([[0, 1 + s2], [s2 + s2**2, 0]]); Yp54 = (s2 + s2**2)*sp.Matrix([[s2, 1], [s2, 1]])
    print("Part 3: Lemma 13.1.55d(c) at e = 0, m = s2 gives the b* of Proposition 13.1.54:",
          Ys is not None and z2m(Ys[0] - Y54) and z2m(Ys[1] - Yp54))

part1(); part2(); part3()
