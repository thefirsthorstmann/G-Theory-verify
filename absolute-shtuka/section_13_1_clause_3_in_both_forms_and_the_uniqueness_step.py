#!/usr/bin/env python3
"""
Clause 3 of Definition F in its two forms, the uniqueness step of Proposition 13.1.16(b) written
out, a second proof of 13.1.16(b) at the points of the diagonal fixed by both partial Frobenii, and a
family with independent legs that meets the one-module form (25 December 2026). Both forms of clause 3 are
demonstrated, for full coverage (Propositions 13.1.16 and 13.1.18).

Builds on: section_13_1_propositions_13_1_11_to_13_1_17_the_routes_of_the_closing_paragraph.py (Section 6: M, M', X1, X2 and their commutator over the toric Lambda-ring Z[s1, s2]);
Section 13.1 (Definition 13.1.1, clause 3; Propositions 13.1.9, 13.1.10 and 13.1.16); V. Lafforgue, JAMS 31
(2018), arXiv:1209.5352, Definitions 0.6 and 2.1 and the partial Frobenius morphism after (0.14), read at source.

Setting. A = Z[s1, s2] (or F_2[s1, s2]); psi1 sends s1 to s1^2 and fixes s2 and T, psi2 sends s2 to s2^2
and fixes s1 and T. The leg loci are the graphs T = s1 and T = s2 in the projective T-line over A;
u = 1/(T - s1), v = 1/(T - s2). Commuting partial twists on O^2 with the identity at infinity and product
phi are matrices A1 (invertible away from T = s1) and A2 (away from T = s2), both I at infinity, with
A1 psi1(A2) = A2 psi2(A1) = phi.

Pinned, all exact:
 - M' = M M(infinity)^-1 = X2 X1 with X2 = I + L v, X1 = I + K u, L = N A^-1 = [[-1, 1], [-1, 1]],
   K = A N A^-2 = [[-2, 1], [-4, 2]]; K^2 = L^2 = 0; X1^-1 = I - K u and X2^-1 = I - L v are polynomial in
   u and v; X1 involves no s2 and X2 no s1; (T - s1)(T - s2)[X1, X2] = [[3, -2], [4, -3]], the identity
   modulo 2. Over F_2, M = X2 X1 with X1 = I + A N u and X2 = I + N A v.
 - The uniqueness step: the intermediate lattice X2 O^2 is O^2 away from T = s2 and M' O^2 away from
   T = s1 (M' X1^-1 = X2); the leg loci meet in the locus cut out by T - s1 and s1 - s2, of codimension
   two; psi2 fixes u and is injective on monomials, so psi2(A1) = X1 has the unique solution A1 = X1 in a
   box of degree 4 in s1 and s2 and degree 3 in u; global functions on the projective line over A are A,
   checked in a box of degree 5.
 - Square-zero residues: det(I + R u) = 1 + tr(R) u + det(R) u^2; R^2 = tr(R) R - det(R) I; PQ + QP =
   tr(PQ) I for traceless 2 x 2 matrices; every square-zero 2 x 2 matrix over a field is c x (Jx)^T, and for
   two of them XY = c d w x (Jy)^T, tr(XY) = -c d w^2, [X, Y] x = -c d w^2 x, so commuting square-zero
   matrices over a domain have product zero; checked by enumeration over F_2 and F_4.
 - The points s1 = s2 = 0 and s1 = s2 = 1 are fixed by psi1 and psi2, which induce the identity there; on
   the diagonal M' = I + (K + L)/(T - s) + LK/(T - s)^2 with LK = N A^-2 of trace -1, so M' and M have
   relative position exactly 2 alpha at every point of the diagonal, over Z and modulo 2, in particular at
   (0, 0) and (1, 1).
 - The unipotent family: A1 = I + N0 u and A2 = I + N0 v, N0 = [[0, 1], [0, 0]], commute as partial twists,
   with product I + N0 (u + v), determinant 1, value I at infinity, relative position exactly alpha at each
   leg off the diagonal over Z and over F_2, alpha on the diagonal over Z and 0 over F_2.
 - The commutation of I + R1 u and I + R2 v is T (R1 + R2~ - R2 - R1~) + (constant term), with R1~ = psi2(R1)
   and R2~ = psi1(R2); the linear part (psi2 - 1) R1 = (psi1 - 1) R2 has, in the box of degrees at most n in
   each variable, a solution space of dimension floor(n/2)^2 + 2n + 2 over Q and over F_2 for n = 2 to 10,
   the count of R1 = (psi1 - 1) G + P1(s1), R2 = (psi2 - 1) G + P2(s2) with s1 s2 dividing G.

One draft was run before this program (22.6 s, exit 0, 58 checks, none failed). The program
differs from it only in this docstring (the first version said a box of degree 6; the box is of
degree 4) and in the wording of three messages.

READING, open (may or may not be physics in terms of our current understanding): none is made here; the
program pins the arithmetic of two forms of one clause and the boundary between them.
"""
import sys
from fractions import Fraction
import sympy as sp

T, s1, s2, s, t = sp.symbols('T s1 s2 s t')
u = 1/(T - s1)
v = 1/(T - s2)
I2 = sp.eye(2)

FAILS = []
COUNT = [0]


def check(ok, msg):
    COUNT[0] += 1
    print(('PASS  ' if ok else 'FAIL  ') + msg)
    if not ok:
        FAILS.append(msg)


def say(msg):
    print('   ' + str(msg))


def czero(e):
    return sp.cancel(sp.together(e)) == 0


def mzero(Mx):
    return all(czero(e) for e in Mx)


def psi1(e):
    return e.subs(s1, s1**2)


def psi2(e):
    return e.subs(s2, s2**2)


def mod2_poly(e, gens):
    """Reduce a polynomial with integer coefficients modulo 2; returns a Poly over GF(2)."""
    return sp.Poly(sp.expand(e), *gens, modulus=2)


def mult_root(num, c, gens, modulus=None):
    """Multiplicity of the root T = c of the polynomial num (monic division by T - c, exact)."""
    if modulus is None:
        P = sp.Poly(sp.expand(num), *gens)
        D = sp.Poly(T - c, *gens)
    else:
        P = sp.Poly(sp.expand(num), *gens, modulus=modulus)
        D = sp.Poly(T - c, *gens, modulus=modulus)
    if P.is_zero:
        return None
    k = 0
    while True:
        q, r = sp.div(P, D)
        if not r.is_zero:
            return k
        P = q
        k += 1


def val_at(e, c, modulus=None):
    """Valuation at T = c of a rational function e in T, s1, s2, s (over Q, or over F_2 if modulus=2).
    Returns None for the zero function."""
    gens = (T, s1, s2, s)
    e = sp.together(e) if modulus is not None else sp.cancel(sp.together(e))
    num, den = sp.fraction(e)
    if modulus is not None:
        if sp.Poly(sp.expand(num), *gens, modulus=modulus).is_zero:
            return None
    else:
        if sp.expand(num) == 0:
            return None
    a = mult_root(num, c, gens, modulus)
    b = mult_root(den, c, gens, modulus)
    if a is None:
        return None
    return a - b


def min_val(Mx, c, modulus=None):
    vals = [val_at(e, c, modulus) for e in Mx]
    vals = [x for x in vals if x is not None]
    return min(vals) if vals else None


def mat_mod2(Mx):
    """Entrywise reduction modulo 2 of a matrix of rational functions with odd-content denominators."""
    out = []
    for e in Mx:
        e = sp.cancel(sp.together(e))
        num, den = sp.fraction(e)
        n2 = sp.Poly(sp.expand(num), T, s1, s2, s, modulus=2).as_expr()
        d2 = sp.Poly(sp.expand(den), T, s1, s2, s, modulus=2).as_expr()
        out.append(n2/d2)
    return sp.Matrix(2, 2, out)


print('== 1. The matrices of Proposition 13.1.16 ==')
A = sp.Matrix([[1, 0], [1, 1]])
N = sp.Matrix([[0, 1], [0, 1]])
Ai = A.inv()
Ai2 = Ai**2


def M1(x):
    return A + N/x


Mfull = M1(T - s2)*M1(T - s1)
Minf = sp.Matrix(2, 2, [sp.limit(e, T, sp.oo) for e in Mfull])
Mp = (Mfull*Minf.inv()).applyfunc(sp.cancel)
X2 = (M1(T - s2)*Ai).applyfunc(sp.cancel)
X1 = (A*M1(T - s1)*Ai2).applyfunc(sp.cancel)
L = N*Ai
K = A*N*Ai2
say('M(infinity) = %s, L = N A^-1 = %s, K = A N A^-2 = %s' % (Minf.tolist(), L.tolist(), K.tolist()))
check(Minf == A**2 and Minf == sp.Matrix([[1, 0], [2, 1]]), 'M(infinity) = A^2 = [[1, 0], [2, 1]], the identity modulo 2')
check(mzero(Mp - X2*X1), "M' = M M(infinity)^-1 = X2 X1")
check(mzero(X2 - (I2 + L*v)) and mzero(X1 - (I2 + K*u)), 'X2 = I + L v and X1 = I + K u')
check(L == sp.Matrix([[-1, 1], [-1, 1]]) and K == sp.Matrix([[-2, 1], [-4, 2]]), 'L = [[-1, 1], [-1, 1]] and K = [[-2, 1], [-4, 2]]')
check(L**2 == sp.zeros(2) and K**2 == sp.zeros(2), 'K^2 = L^2 = 0: the residues are square-zero')
check(mzero(X1*(I2 - K*u) - I2) and mzero(X2*(I2 - L*v) - I2),
      'X1^-1 = I - K u and X2^-1 = I - L v: each factor is invertible away from its own leg, with inverse polynomial in u or v')
check(sp.cancel(X1.det()) == 1 and sp.cancel(X2.det()) == 1 and sp.cancel(Mp.det()) == 1, "det X1 = det X2 = det M' = 1")
check(all(sp.limit(e, T, sp.oo) == ee for e, ee in zip(X1, I2)) and all(sp.limit(e, T, sp.oo) == ee for e, ee in zip(X2, I2)),
      'X1 and X2 are the identity at infinity')
check(not X1.has(s2) and not X2.has(s1), 'X1 involves T and s1 only, X2 involves T and s2 only')
comm = ((T - s1)*(T - s2)*(X1*X2 - X2*X1)).applyfunc(sp.cancel)
say('(T - s1)(T - s2)[X1, X2] = %s' % comm.tolist())
check(comm == sp.Matrix([[3, -2], [4, -3]]), '(T - s1)(T - s2)[X1, X2] = [[3, -2], [4, -3]], a constant non-zero matrix')
check(comm.applyfunc(lambda e: e % 2) == I2, 'it is the identity matrix modulo 2, so X1 and X2 do not commute over F_2 either')
Mres = ((T - s1)*(T - s2)*(Mp - I2)).applyfunc(sp.expand)
check(mzero(Mres - (K*(T - s2) + L*(T - s1) + L*K)), "(T - s1)(T - s2)(M' - I) = K (T - s2) + L (T - s1) + L K")
check(mzero(M1(T - s).subs(s, s**2) - M1(T - s**2)), "Lafforgue's relation: the toric Frobenius s -> s^2 carries M_1(T - s) to M_1(T - s^2)")
X1m2 = mat_mod2(X1)
X2m2 = mat_mod2(X2)
check(mzero(X1m2 - mat_mod2(I2 + A*N*u)) and mzero(X2m2 - mat_mod2(I2 + N*A*v)), 'over F_2, X1 = I + A N u and X2 = I + N A v')
check(mzero(mat_mod2(Mp) - mat_mod2(Mfull)), "M' reduces to M modulo 2")

print()
print('== 2. The uniqueness step in the proof of Proposition 13.1.16(b) ==')
check(mzero(Mp*(I2 - K*u) - X2),
      "Step 1: M' X1^-1 = X2, so the intermediate lattice X2 O^2 equals M' O^2 away from T = s1, and O^2 away from T = s2 (X2 and X2^-1 polynomial in v)")
G = sp.groebner([T - s1, T - s2], T, s1, s2, order='lex')
G2 = sp.groebner([T - s1, T - s2], T, s1, s2, order='lex', modulus=2)
say('Groebner basis of (T - s1, T - s2): %s; modulo 2: %s' % (list(G.exprs), list(G2.exprs)))
g2set = {sp.Poly(g, T, s1, s2, modulus=2) for g in G2.exprs}
check(set(G.exprs) == {T - s2, s1 - s2} and g2set == {sp.Poly(T + s2, T, s1, s2, modulus=2), sp.Poly(s1 + s2, T, s1, s2, modulus=2)},
      'Step 1: the leg loci meet along T = s1 = s2, cut out by two equations with leading terms T and s1: codimension two (dimension 2 in the 4-dimensional P^1 over Z[s1, s2]; 1 in 3 over F_2)')
# Step 3: psi2(A1) = X1 forces A1 = X1, in a box.
deg = 4
kmax = 3
coeff_syms = []
A1gen = sp.zeros(2)
for i in range(2):
    for j in range(2):
        entry = 0
        for k in range(kmax + 1):
            for a in range(deg + 1):
                for b in range(deg + 1):
                    c = sp.Symbol('c_%d%d_%d_%d_%d' % (i, j, k, a, b))
                    coeff_syms.append(c)
                    entry += c*s1**a*s2**b*t**k
        A1gen[i, j] = entry
# t stands for u; psi2 fixes u because it fixes T and s1.
check(sp.cancel(psi2(u) - u) == 0, 'Step 3: psi2 fixes u = 1/(T - s1), since it fixes T and s1')
lhs = A1gen.applyfunc(lambda e: sp.expand(psi2(e)))
rhs = I2 + K*t
eqs = []
for i in range(2):
    for j in range(2):
        P = sp.Poly(sp.expand(lhs[i, j] - rhs[i, j]), s1, s2, t)
        eqs.extend(P.coeffs())
sol = sp.solve(eqs, coeff_syms, dict=True)
ok3 = len(sol) == 1
if ok3:
    A1sol = A1gen.applyfunc(lambda e: sp.expand(e.subs(sol[0])))
    ok3 = A1sol == I2 + K*t
check(ok3, 'Step 3: in the box of degree %d in s1 and s2 and degree %d in u, psi2(A1) = I + K u has the unique solution A1 = I + K u (psi2 is injective on monomials and fixes constants)' % (deg, kmax))
mon_images = {}
inj = True
for a in range(deg + 1):
    for b in range(deg + 1):
        for k in range(kmax + 1):
            img = (a, 2*b, k)
            if img in mon_images:
                inj = False
            mon_images[img] = (a, b, k)
check(inj, 'Step 3: psi2 sends distinct monomials s1^a s2^b u^k to distinct monomials s1^a s2^(2b) u^k')
# Step 2: global functions on P^1 over A are A, in a box: f in A[T] equal to g in A[1/T].
dT = 5
fs = [sp.Symbol('f%d' % k) for k in range(dT + 1)]
gs = [sp.Symbol('g%d' % k) for k in range(dT + 1)]
f = sum(fs[k]*T**k for k in range(dT + 1))
g = sum(gs[k]*T**(-k) for k in range(dT + 1))
eqs = sp.Poly(sp.expand((f - g)*T**dT), T).coeffs()
sol2 = sp.solve(eqs, fs + gs[1:], dict=True)
ok2 = len(sol2) == 1 and all(sol2[0][fs[k]] == 0 for k in range(1, dT + 1)) and sol2[0][fs[0]] == gs[0]
check(ok2, 'Step 2: a function regular on both charts of the projective line over A is constant: R[T] and R[1/T] meet in R (box of degree %d), so an automorphism of O^2 equal to I at infinity is I' % dT)
check(mzero(psi1(X2) - X2) and (not mzero(X1*X2 - Mp)) and (not mzero(mat_mod2(X1*X2) - mat_mod2(Mp))),
      "the conclusion: psi1(X2) = X2, so A2 = X2 and A1 = X1 would need X1 X2 = X2 X1 = M', which fails over Z and over F_2")

print()
print('== 3. Square-zero residues and commuting ==')
p, q, r, a0, b0, c0, d0 = sp.symbols('p q r a0 b0 c0 d0')
R = sp.Matrix([[p, q], [r, -p + a0]])
check(sp.expand((I2 + R*t).det() - (1 + R.trace()*t + R.det()*t**2)) == 0, 'det(I + R u) = 1 + tr(R) u + det(R) u^2')
check(mzero(R**2 - R.trace()*R + R.det()*I2), 'Cayley-Hamilton: R^2 = tr(R) R - det(R) I, so tr R = det R = 0 gives R^2 = 0')
P_ = sp.Matrix([[p, q], [r, -p]])
Q_ = sp.Matrix([[a0, b0], [c0, -a0]])
check(mzero(P_*Q_ + Q_*P_ - (P_*Q_).trace()*I2), 'PQ + QP = tr(PQ) I for traceless 2 x 2 matrices, in every characteristic')
J = sp.Matrix([[0, 1], [-1, 0]])
x1_, x2_, y1_, y2_, cc, dd = sp.symbols('x1 x2 y1 y2 cc dd')
xv = sp.Matrix([x1_, x2_])
yv = sp.Matrix([y1_, y2_])
X = cc*xv*(J*xv).T
Y = dd*yv*(J*yv).T
w = ((J*xv).T*yv)[0]
check(mzero(X**2) and mzero(Y**2), 'c x (Jx)^T is square-zero')
check(mzero(X*Y - cc*dd*w*xv*(J*yv).T), 'XY = c d w x (Jy)^T with w = (Jx)^T y')
check(sp.expand((X*Y).trace() + cc*dd*w**2) == 0, 'tr(XY) = -c d w^2')
check(mzero((X*Y - Y*X)*xv + cc*dd*w**2*xv), '[X, Y] x = -c d w^2 x: if X and Y commute then c d w = 0 over a domain, and XY = 0')
# every square-zero matrix over a field has the form c x (Jx)^T
pp, qq = sp.symbols('pp qq', nonzero=True)
Rq = sp.Matrix([[pp, qq], [-pp**2/qq, -pp]])
xq = sp.Matrix([1, -pp/qq])
check(mzero(Rq - (-qq)*xq*(J*xq).T), 'a square-zero [[p, q], [r, -p]] with q != 0 is -q x (Jx)^T with x = (1, -p/q)')
rr = sp.Symbol('rr')
x0 = sp.Matrix([0, 1])
check(mzero(sp.Matrix([[0, 0], [rr, 0]]) - rr*x0*(J*x0).T), 'and with q = 0 (so p = 0) it is r x (Jx)^T with x = (0, 1)')
# enumeration over F_2 and F_4
F4 = [0, 1, 2, 3]  # 2 = w, 3 = w + 1, w^2 = w + 1
def f4add(a, b):
    return a ^ b
def f4mul(a, b):
    if a == 0 or b == 0:
        return 0
    lg = {1: 0, 2: 1, 3: 2}
    ex = {0: 1, 1: 2, 2: 3}
    return ex[(lg[a] + lg[b]) % 3]
def mmul(Xm, Ym, add, mul):
    return tuple(tuple(add(mul(Xm[i][0], Ym[0][j]), mul(Xm[i][1], Ym[1][j])) for j in range(2)) for i in range(2))
for name, elems, add, mul in [('F_2', [0, 1], lambda a, b: a ^ b, lambda a, b: a & b), ('F_4', F4, f4add, f4mul)]:
    mats = [((a, b), (c, d)) for a in elems for b in elems for c in elems for d in elems]
    zero = ((0, 0), (0, 0))
    sqz = [Xm for Xm in mats if mmul(Xm, Xm, add, mul) == zero]
    bad = 0
    for Xm in sqz:
        for Ym in sqz:
            if mmul(Xm, Ym, add, mul) == mmul(Ym, Xm, add, mul) and mmul(Xm, Ym, add, mul) != zero:
                bad += 1
    say('%s: %d square-zero 2 x 2 matrices, %d commuting pairs with non-zero product' % (name, len(sqz), bad))
    check(bad == 0, 'over %s commuting square-zero 2 x 2 matrices have product zero (all pairs enumerated)' % name)
R1s = sp.Matrix(2, 2, sp.symbols('m0:4'))
R2s = sp.Matrix(2, 2, sp.symbols('n0:4'))
check(mzero((I2 + R1s*u)*(I2 + R2s*v) - (I2 + R2s*v)*(I2 + R1s*u) - u*v*(R1s*R2s - R2s*R1s)),
      '(I + R1 u)(I + R2 v) - (I + R2 v)(I + R1 u) = u v [R1, R2]: residues free of the other leg variable commute exactly when the factors do')

print()
print('== 4. The points of the diagonal fixed by both partial Frobenii ==')
for z in (0, 1):
    check(sp.expand(psi1(s1) - s1).subs(s1, z) == 0 and sp.expand(psi2(s2) - s2).subs(s2, z) == 0,
          's1^2 - s1 and s2^2 - s2 vanish at s1 = s2 = %d: psi1 and psi2 preserve the ideal of that point and induce the identity on its quotient Z' % z)
fpoly = sum(sp.Symbol('e_%d_%d' % (a, b))*s1**a*s2**b for a in range(5) for b in range(5))
check(all(sp.expand(psi1(fpoly) - fpoly).subs({s1: z, s2: z}) == 0 and sp.expand(psi2(fpoly) - fpoly).subs({s1: z, s2: z}) == 0 for z in (0, 1)),
      'for a general polynomial f of degree at most 4 in each variable, psi1(f) and psi2(f) agree with f at (0, 0) and at (1, 1)')
R1g = sp.Matrix(2, 2, sp.symbols('h0:4'))
R2g = sp.Matrix(2, 2, sp.symbols('k0:4'))
for z in (0, 1):
    A1z = I2 + R1g/(T - z)
    A2z = I2 + R2g/(T - z)
    check(mzero(A1z*A2z - A2z*A1z - (R1g*R2g - R2g*R1g)/(T - z)**2),
          'at s1 = s2 = %d the restricted twists, I + R1/(T - z) and I + R2/(T - z) with z = %d, commute exactly when R1 and R2 do' % (z, z))
LK = L*K
say('L K = %s, trace %s' % (LK.tolist(), LK.trace()))
check(LK == N*Ai2 and LK.trace() == -1, 'L K = N A^-2 = [[-2, 1], [-2, 1]], of trace -1: non-zero over Z and modulo 2')
Mdiag = Mp.subs(s2, s).subs(s1, s).applyfunc(sp.cancel)
check(mzero(Mdiag - (I2 + (K + L)/(T - s) + LK/(T - s)**2)), "on the diagonal s1 = s2 = s, M' = I + (K + L)/(T - s) + L K/(T - s)^2")
mv = min_val(Mdiag, s)
mv2 = min_val(mat_mod2(Mdiag), s, modulus=2)
check(mv == -2 and mv2 == -2,
      "M' on the diagonal has a pole of order exactly 2 at T = s over Q and over F_2, with determinant 1: relative position exactly 2 alpha at every point of the diagonal")
for z in (0, 1):
    Mz = Mdiag.subs(s, z).applyfunc(sp.cancel)
    check(min_val(Mz, z) == -2 and min_val(mat_mod2(Mz), z, modulus=2) == -2,
          "at s1 = s2 = %d, M' (and M modulo 2) has relative position exactly 2 alpha at T = %d" % (z, z))
Mm = Mfull.subs(s2, s).subs(s1, s).applyfunc(sp.cancel)
check(min_val(mat_mod2(Mm), s, modulus=2) == -2, 'M = M_1(T - s)^2 on the diagonal over F_2 has relative position exactly 2 alpha (Proposition 13.1.9)')

print()
print('== 5. A family with independent legs that meets the one-module form ==')
N0 = sp.Matrix([[0, 1], [0, 0]])
B1 = I2 + N0*u
B2 = I2 + N0*v
phi0 = (B1*B2).applyfunc(sp.cancel)
check(mzero(psi1(B2) - B2) and mzero(psi2(B1) - B1), 'psi1 fixes A2 = I + N0 v and psi2 fixes A1 = I + N0 u (each involves T and its own leg variable only)')
check(mzero(B1*psi1(B2) - B2*psi2(B1)), 'A1 psi1(A2) = A2 psi2(A1): the two partial twists commute')
check(mzero(phi0 - (I2 + N0*(u + v))), 'their product is I + N0 (u + v)')
check(sp.cancel(phi0.det()) == 1 and all(sp.limit(e, T, sp.oo) == ee for e, ee in zip(phi0, I2)), 'determinant 1 and value I at infinity')
check(all(sp.cancel((T - s1)*(T - s2)*e).is_polynomial(T, s1, s2) for e in phi0), '(T - s1)(T - s2) times the product is polynomial')
check(min_val(phi0, s1) == -1 and min_val(phi0, s2) == -1,
      'over Q, relative position exactly alpha at T = s1 and at T = s2 off the diagonal (simple pole, determinant 1)')
check(min_val(mat_mod2(phi0), s1, modulus=2) == -1 and min_val(mat_mod2(phi0), s2, modulus=2) == -1,
      'over F_2 as well: the entry u + v = (2T - s1 - s2)/((T - s1)(T - s2)) has a simple pole at T = s1 with residue a unit off the diagonal')
pd = phi0.subs(s2, s).subs(s1, s).applyfunc(sp.cancel)
check(min_val(pd, s) == -1 and min_val(mat_mod2(pd), s, modulus=2) == 0,
      'on the diagonal the product is I + 2 N0/(T - s): relative position alpha over Q, and the identity over F_2 (the two modifications cancel)')
check(min_val(mat_mod2(pd - I2), s, modulus=2) is None, 'over F_2 the product restricted to the diagonal is exactly I')

print()
print('== 6. The commutation as equations on the residues, and the general solution of its linear part ==')
Rt1 = sp.Matrix(2, 2, sp.symbols('a1_0:4'))
Rt2 = sp.Matrix(2, 2, sp.symbols('a2_0:4'))
R1x = sp.Matrix(2, 2, sp.symbols('b1_0:4'))
R2x = sp.Matrix(2, 2, sp.symbols('b2_0:4'))
lhs = ((T - s1)*(T - s2)*((I2 + R1x*u)*(I2 + Rt2*v) - (I2 + R2x*v)*(I2 + Rt1*u))).applyfunc(sp.expand)
rhs = (T*(R1x + Rt2 - R2x - Rt1) + (-s2*R1x - s1*Rt2 + R1x*Rt2 + s2*Rt1 + s1*R2x - R2x*Rt1)).applyfunc(sp.expand)
check(mzero(lhs - rhs),
      'with R1~ = psi2(R1) and R2~ = psi1(R2): (T - s1)(T - s2)(A1 psi1(A2) - A2 psi2(A1)) = T (R1 + R2~ - R2 - R1~) + (-s2 R1 - s1 R2~ + R1 R2~ + s2 R1~ + s1 R2 - R2 R1~)')


def sparse_rank(rows, modulus=None):
    """Rank of a sparse integer matrix (rows as dicts column -> value) over Q, or over F_2 if modulus=2."""
    pivots = {}
    for row in rows:
        if modulus:
            r = {c: x % modulus for c, x in row.items() if x % modulus}
        else:
            r = {c: Fraction(x) for c, x in row.items() if x}
        while r:
            col = min(r)
            if col in pivots:
                f = r[col]
                for c2, val in pivots[col].items():
                    nv = r.get(c2, 0) - f*val
                    if modulus:
                        nv %= modulus
                    if nv:
                        r[c2] = nv
                    elif c2 in r:
                        del r[c2]
            else:
                f = r[col]
                if modulus:
                    pivots[col] = dict(r)
                else:
                    pivots[col] = {c2: val/f for c2, val in r.items()}
                break
    return len(pivots)


def linear_part_nullity(n, modulus=None):
    cols = []
    for which in (1, 2):
        for a in range(n + 1):
            for b in range(n + 1):
                vec = {}
                if which == 1:   # (psi2 - 1)(s1^a s2^b)
                    vec[(a, 2*b)] = vec.get((a, 2*b), 0) + 1
                    vec[(a, b)] = vec.get((a, b), 0) - 1
                else:            # -(psi1 - 1)(s1^a s2^b)
                    vec[(2*a, b)] = vec.get((2*a, b), 0) - 1
                    vec[(a, b)] = vec.get((a, b), 0) + 1
                cols.append(vec)
    monos = sorted({m for vec in cols for m in vec})
    rows = [{ci: vec[m] for ci, vec in enumerate(cols) if vec.get(m, 0)} for m in monos]
    rk = sparse_rank(rows, modulus)
    return len(cols) - rk


allok = True
for n in range(2, 11):
    pred = (n//2)**2 + 2*n + 2
    nq = linear_part_nullity(n)
    n2 = linear_part_nullity(n, 2)
    say('n = %2d: solution space of the linear part has dimension %d over Q and %d over F_2; predicted %d' % (n, nq, n2, pred))
    allok = allok and nq == pred and n2 == pred
check(allok, 'the linear part (psi2 - 1) R1 = (psi1 - 1) R2 has exactly the solutions R1 = (psi1 - 1) G + P1(s1), R2 = (psi2 - 1) G + P2(s2), s1 s2 | G, in every box n = 2, ..., 10, over Q and over F_2')
gg = sp.Matrix(2, 2, sp.symbols('g0:4'))
Pq = sp.Matrix(2, 2, sp.symbols('q0:4'))
Qq = sp.Matrix(2, 2, sp.symbols('r0:4'))
Rlin = Pq + s2*(s1**2 - s1)*Qq
check(mzero((Rlin*Rlin).applyfunc(sp.expand) - (Pq*Pq + s2*(s1**2 - s1)*(Pq*Qq + Qq*Pq) + s2**2*(s1**2 - s1)**2*Qq*Qq).applyfunc(sp.expand)),
      'for G = g s1 s2: R1 = P1(s1) + s2 (s1^2 - s1) g is linear in s2, and R1^2 = P1^2 + s2 (s1^2 - s1)(P1 g + g P1) + s2^2 (s1^2 - s1)^2 g^2')
Gm = gg*s1*s2
Dm = (psi1(psi2(Gm)) - psi1(Gm) - psi2(Gm) + Gm).applyfunc(sp.expand)
check(mzero(Dm - gg*s1*s2*(s1 - 1)*(s2 - 1)), 'and D = (psi1 - 1)(psi2 - 1)(g s1 s2) = g s1 s2 (s1 - 1)(s2 - 1)')

print()
print('FAILURES: %d' % len(FAILS))
print('CHECKS: %d' % COUNT[0])
sys.exit(1 if FAILS else 0)
