#!/usr/bin/env python3
"""
The shtuka of Proposition 13.1.9a (see also Remark 10.8) over S x C with legs at the graphs of x_+ and x_-.

Version 8 defines it as Definition 13.1.8 and places it in a family in Proposition 13.1.9. This program checks those
statements again, independently of the paper's program, by exact arithmetic in F_64 = F_2[z]/(z^6 + z + 1) and in
polynomial rings over F_2 and over Z[i], and it checks the two facts that fix the extent of the comparison with the
chain of Proposition 10.5.

Checked, all exact:
 A. M_1(t) = [[1, 1/t], [1, 1 + 1/t]]: t M_1(t) = N(t) = [[t, 1], [t, t + 1]] has determinant t^2, so det M_1 = 1;
    M_1(infinity) = [[1, 0], [1, 1]], whose square is the identity in characteristic 2; and
    M_1(t) O^2 = t^(-1) ( O (1, 1 + t) + t^2 O^2 ).
 B. The family M(T; s1, s2) = M_1(T - s2) M_1(T - s1) over F_2[s1, s2]: (T - s1)(T - s2) M = N(T - s2) N(T - s1) is
    polynomial; det M = 1; M(infinity) = 1; the residue at T = s1 is [[0, (d + 1)/d], [0, 1/d]] and at T = s2 it is
    [[1, (d + 1)/d], [1, (d + 1)/d]], with d = s1 + s2; on the diagonal M = M_1(t)^2 = [[1 + a, a^2], [a, 1 + a + a^2]]
    with a = 1/t, a pole of order exactly two.
 C. The residue shtuka: zeta in F_64 a root of T^3 + T + 1; zeta^3 is a root of T^3 + T^2 + 1; phi = M_1(T - zeta^3)
    M_1(T - zeta) has determinant 1, a pole of order exactly one at T = zeta and at T = zeta^3, no other pole, and the
    value 1 at infinity. tau(M_1(T - c)) = M_1(T - c^2), and the alternating partial Frobenii carry the pair of legs
    (zeta, zeta^3) through six pairs and back.
 D. The sixfold composite tau^5(phi) ... tau(phi) phi equals the square of the threefold one; its determinant is 1;
    Phi_7(T)^2 times it is polynomial; and at each of the six roots of Phi_7 its pole has order exactly two.
 E. The number side to first order: Z[i]/2 = F_2[e]/(e^2) by a + b i -> (a + b) + b e is a ring map with kernel
    2 Z[i]; it sends pi = 1 + i to e and i to 1 + e. pi F_0 = i N_0 with N_0 = [[1, 1], [i, -i]], and
    F_0 O^2 = pi^(-1) ( O (1, i) + pi^2 O^2 ), whose line (1, i) reduces to (1, 1 + e): the line of A under e -> t.
 F. The comparison cannot be made modulo pi^3: 2 = -i pi^2 is not zero in Z[i]/pi^3, a ring of characteristic 4,
    while F_8[t]/(t^3) has characteristic 2.

The program exits with status 0 only if every check holds.
"""
import sys

FAILS = 0


def check(name, ok):
    global FAILS
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        FAILS += 1


# ---------------------------------------------------------------- F_64
MOD = 0b1000011  # z^6 + z + 1


def gmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 0b1000000:
            a ^= MOD
    return r


def gpow(a, e):
    r = 1
    while e:
        if e & 1:
            r = gmul(r, a)
        a = gmul(a, a)
        e >>= 1
    return r


def ginv(a):
    assert a != 0
    return gpow(a, 62)


# polynomials in T over F_64: lists of coefficients, lowest degree first
def ptrim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def padd(p, q):
    n = max(len(p), len(q))
    return ptrim([(p[k] if k < len(p) else 0) ^ (q[k] if k < len(q) else 0) for k in range(n)])


def pmul(p, q):
    if not p or not q:
        return []
    r = [0] * (len(p) + len(q) - 1)
    for a, x in enumerate(p):
        if x:
            for b, y in enumerate(q):
                if y:
                    r[a + b] ^= gmul(x, y)
    return ptrim(r)


def peval(p, x):
    r = 0
    for c in reversed(p):
        r = gmul(r, x) ^ c
    return r


def pdivmod(p, q):
    p = ptrim(p)
    q = ptrim(q)
    out = [0] * max(1, len(p) - len(q) + 1)
    inv = ginv(q[-1])
    while len(p) >= len(q):
        c = gmul(p[-1], inv)
        k = len(p) - len(q)
        out[k] = c
        p = padd(p, [0] * k + [gmul(c, y) for y in q])
    return ptrim(out), p


def pfrob(p, k=1):
    return [gpow(c, 2 ** k) for c in p]


# 2 x 2 matrices of polynomials, as (a, b, c, d)
def mmul(X, Y):
    return (padd(pmul(X[0], Y[0]), pmul(X[1], Y[2])), padd(pmul(X[0], Y[1]), pmul(X[1], Y[3])),
            padd(pmul(X[2], Y[0]), pmul(X[3], Y[2])), padd(pmul(X[2], Y[1]), pmul(X[3], Y[3])))


def mdet(X):
    return padd(pmul(X[0], X[3]), pmul(X[1], X[2]))


def N(c):
    """N(T - c) = (T - c) M_1(T - c) = [[T - c, 1], [T - c, T - c + 1]] over F_64."""
    return ([c, 1], [1], [c, 1], [c ^ 1, 1])


def meval(X, x):
    return tuple(peval(p, x) for p in X)


# ---------------------------------------------------------------- A and B: identities over F_2[s1, s2][T]
import sympy as sp

T, s1, s2, t = sp.symbols('T s1 s2 t')


def red2(expr):
    return sp.Poly(sp.expand(expr), T, s1, s2, t, modulus=2)


def Nsym(x):
    return sp.Matrix([[x, 1], [x, x + 1]])


print("A. the matrix M_1")
check("det N(t) = t^2 over the integers, so det M_1(t) = 1", sp.expand(Nsym(t).det() - t ** 2) == 0)
Minf = sp.Matrix([[1, 0], [1, 1]])
check("M_1(infinity) = [[1, 0], [1, 1]] and its square is 1 modulo 2",
      all(int(x) % 2 == y for x, y in zip(list(Minf * Minf), [1, 0, 0, 1])))
# lattice: columns of t M_1 are (t, t) and (1, 1 + t); (t, t) = t (1, 1 + t) - (0, t^2); and conversely
# (0, t^2) = t (1, 1 + t) - (t, t), t^2 (1, 0) = t (t, t) - (0, t^2)
c1 = sp.Matrix([t, t])
c2 = sp.Matrix([1, 1 + t])
check("N(t) O^2 = O (1, 1 + t) + t^2 O^2: both inclusions, with coefficients in Z[t] modulo 2",
      all(red2(e).is_zero for e in list(c1 - (t * c2 - sp.Matrix([0, t ** 2]))))
      and all(red2(e).is_zero for e in list(sp.Matrix([0, t ** 2]) - (t * c2 - c1)))
      and all(red2(e).is_zero for e in list(sp.Matrix([t ** 2, 0]) - (t * c1 - (t * c2 - c1)))))

print("B. the family over the leg space")
P = Nsym(T - s2) * Nsym(T - s1)
check("det of N(T - s2) N(T - s1) is ((T - s1)(T - s2))^2, so det M = 1",
      sp.expand(P.det() - ((T - s1) * (T - s2)) ** 2) == 0)
lead = [sp.Poly(sp.expand(e), T).coeff_monomial(T ** 2) for e in list(P)]
check("M(infinity) = 1 modulo 2 (the coefficients of T^2 are 1, 2, 2, 1 up to sign)",
      [int(x) % 2 for x in lead] == [1, 0, 0, 1])
d = s1 - s2
R1 = (Nsym(s1 - s2) * Nsym(0))
R2 = (Nsym(0) * Nsym(s2 - s1))
check("residue at T = s1 times d is [[0, d + 1], [0, 1]] modulo 2",
      all(red2(a - b).is_zero for a, b in zip(list(R1), [0, d + 1, 0, 1])))
check("residue at T = s2 times d is [[d, d + 1], [d, d + 1]] modulo 2",
      all(red2(a - b).is_zero for a, b in zip(list(R2), [d, d + 1, d, d + 1])))
D2 = Nsym(t) * Nsym(t)
check("on the diagonal N(t)^2 = [[t^2 + t, 1], [t, t^2 + t + 1]] modulo 2: M_1(t)^2 has a pole of order exactly 2",
      all(red2(a - b).is_zero for a, b in zip(list(D2), [t ** 2 + t, 1, t, t ** 2 + t + 1])))

# ---------------------------------------------------------------- C and D over F_64
print("C. the residue shtuka over F_64")
roots_plus = [x for x in range(64) if gpow(x, 3) ^ x ^ 1 == 0]
roots_minus = [x for x in range(64) if gpow(x, 3) ^ gpow(x, 2) ^ 1 == 0]
check("T^3 + T + 1 and T^3 + T^2 + 1 have three roots each in F_64", len(roots_plus) == 3 and len(roots_minus) == 3)
zeta = roots_plus[0]
z3 = gpow(zeta, 3)
check("zeta^3 is a root of T^3 + T^2 + 1, and zeta lies in F_8", z3 in roots_minus and gpow(zeta, 8) == zeta)
num = mmul(N(z3), N(zeta))             # phi = num / ((T - zeta)(T - zeta^3))
den = pmul([zeta, 1], [z3, 1])
check("det phi = 1", mdet(num) == pmul(den, den))
check("phi(infinity) = 1", [(p[2] if len(p) > 2 else 0) for p in num] == [1, 0, 0, 1])
check("pole of order exactly one at T = zeta and at T = zeta^3",
      any(v != 0 for v in meval(num, zeta)) and any(v != 0 for v in meval(num, z3)))


def tau_legs(legs, which):
    a, b = legs
    return (gmul(a, a), b) if which == 0 else (a, gmul(b, b))


legs = (zeta, z3)
seen = [legs]
for step in range(6):
    legs = tau_legs(legs, step % 2)
    seen.append(legs)
check("the alternating partial Frobenii visit six distinct pairs of legs and return to the first",
      len(set(seen[:6])) == 6 and seen[6] == seen[0])
check("tau(N(T - c)) = N(T - c^2) for every c in F_64",
      all(tuple(ptrim(pfrob(p)) for p in N(c)) == tuple(ptrim(p) for p in N(gmul(c, c))) for c in range(64)))

print("D. the composite over six steps")
comp3_num = None
den3 = [1]
for k in range(3):
    a, b = gpow(zeta, 2 ** k), gpow(z3, 2 ** k)
    step_num = mmul(N(b), N(a))
    comp3_num = step_num if comp3_num is None else mmul(step_num, comp3_num)   # tau^k(phi) on the left
    den3 = pmul(den3, pmul([a, 1], [b, 1]))
Phi7 = [1, 1, 1, 1, 1, 1, 1]
check("the denominator of the threefold composite is Phi_7(T)", ptrim(den3) == Phi7)
comp6_num = None
for k in range(6):
    a, b = gpow(zeta, 2 ** k), gpow(z3, 2 ** k)
    step_num = mmul(N(b), N(a))
    comp6_num = step_num if comp6_num is None else mmul(step_num, comp6_num)
check("the sixfold composite is the square of the threefold one", comp6_num == mmul(comp3_num, comp3_num))
check("its determinant is 1 (numerator determinant Phi_7^4)",
      mdet(comp6_num) == pmul(pmul(Phi7, Phi7), pmul(Phi7, Phi7)))
six = [x for x in range(64) if peval(Phi7, x) == 0]
check("Phi_7 has six roots in F_64", len(six) == 6)
check("pole of order exactly two at each of the six roots: the numerator over Phi_7^2 does not vanish there",
      all(any(v != 0 for v in meval(comp6_num, x)) for x in six))
check("the threefold composite has a pole of order exactly one at each of the six roots",
      all(any(v != 0 for v in meval(comp3_num, x)) for x in six))

# ---------------------------------------------------------------- E and F: the number side
print("E. the number side to first order")


def gi_mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def rho(x):
    """Z[i] -> F_2[e]/(e^2), a + b i -> (a + b) + b e, as a pair modulo 2."""
    return ((x[0] + x[1]) % 2, x[1] % 2)


def e_mul(x, y):
    return ((x[0] * y[0]) % 2, (x[0] * y[1] + x[1] * y[0]) % 2)


rng = range(-3, 4)
ok = all(rho(gi_mul((a, b), (c, dd))) == e_mul(rho((a, b)), rho((c, dd)))
         for a in rng for b in rng for c in rng for dd in rng)
check("a + b i -> (a + b) + b e is multiplicative on a box of Gaussian integers (it is additive by its form)", ok)
check("its kernel is 2 Z[i]: (a, b) maps to 0 exactly when a and b are even",
      all((rho((a, b)) == (0, 0)) == (a % 2 == 0 and b % 2 == 0) for a in rng for b in rng))
check("pi = 1 + i maps to e and i maps to 1 + e", rho((1, 1)) == (0, 1) and rho((0, 1)) == (1, 1))
# pi F_0 = i N_0 with F_0 = (1/2) [[1 + i, 1 + i], [-1 + i, 1 - i]] and N_0 = [[1, 1], [i, -i]]
twoF0 = [(1, 1), (1, 1), (-1, 1), (1, -1)]
N0 = [(1, 0), (1, 0), (0, 1), (0, -1)]
check("pi (2 F_0) = 2 i N_0, entry by entry",
      all(gi_mul((1, 1), x) == tuple(2 * v for v in gi_mul((0, 1), y)) for x, y in zip(twoF0, N0)))
# N_0 O^2 = O (1, i) + pi^2 O^2: columns (1, i) and (1, -i) = (1, i) - (0, 2 i); 2 = -i pi^2
check("the columns of N_0 are (1, i) and (1, i) - (0, 2 i), and 2 i = pi^2",
      gi_mul((1, 1), (1, 1)) == (0, 2) and N0[1] == (1, 0) and N0[3] == (0, -1))
check("the line (1, i) reduces to (1, 1 + e)", rho((1, 0)) == (1, 0) and rho((0, 1)) == (1, 1))
print("F. no comparison modulo pi^3")
# pi^3 = (1 + i)^3 = -2 + 2 i; 2 is not a multiple of pi^3 in Z[i] (norms: N(2) = 4 < N(pi^3) = 8)
p3 = gi_mul(gi_mul((1, 1), (1, 1)), (1, 1))
check("pi^3 = -2 + 2 i has norm 8, and 2 has norm 4, so 2 is not 0 in Z[i]/pi^3; 4 = -pi^4 is 0 there",
      p3 == (-2, 2) and p3[0] ** 2 + p3[1] ** 2 == 8 and gi_mul(gi_mul((1, 1), (1, 1)), gi_mul((1, 1), (1, 1))) == (-4, 0))

print()
print("ALL CHECKS PASSED" if FAILS == 0 else "FAILS: %d" % FAILS)
sys.exit(0 if FAILS == 0 else 1)
