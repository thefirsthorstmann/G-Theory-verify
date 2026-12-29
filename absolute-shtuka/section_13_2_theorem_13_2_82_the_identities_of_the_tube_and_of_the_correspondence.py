"""27 December 2026. Exact symbolic checks of the matrix identities used in
Lemma 13.2.81, Theorem 13.2.82, Corollary 13.2.83 and Proposition 13.2.84.

The Frobenius sigma is modelled as a ring homomorphism on a field of rational functions: every
symbol x has an independent image s(x), except where a relation is imposed, and the relation is
then the hypothesis of the identity. The program checks identities; it proves no theorem.

Checked, all exact:
(a) D^-1 b0 sigma(D) = b_xi when sigma(h) = h xi/pi.
(b) n^-(c)^-1 b0 sigma(n^-(c)) = n^-(pi^-4 sigma(c) - c) b0, so n^-(c) commutes with b0 sigma iff sigma(c) = pi^4 c.
(c) xi^2 b_xi and xi^2 b_xi^-1 are integral with determinant xi^4 (the bound of Theorem 13.2.2 on the diagonal).
(d) for xi' = u xi, sigma(v) = v u, h' = h v: N = diag(v^2, v^-2) gives N^-1 b_xi sigma(N) = b_xi' and D_xi N = D_xi'.
(e) D n^-(y) = n^-(h^-4 y) D.
(f) [[al, be],[ga, de]] = n^+(be/de) diag(al - be ga/de, de) n^-(ga/de).
(g) the three conjugations that bring b_xi k to b_xi (upper, diagonal, lower).
(h) b0 sigma(g) = g b0 entrywise: sigma(g11) = g11, sigma(g22) = g22, sigma(g12) = pi^-4 g12, sigma(g21) = pi^4 g21.
(i) [[a,0],[c,d]] diag(a,d)^-1 = n^-(c/a); diag(a,d) commutes with b_xi and D when sigma fixes a and d.
(j) with sigma(omega) = xi omega and t = omega/h: sigma(t) = pi t; beta = diag(omega^-2, omega^2) satisfies
    b_xi sigma(beta) = beta; D beta = diag(t^-2, t^2); alpha_c = n^-(c) diag(t^-2, t^2) satisfies
    alpha_c^-1 b0 sigma(alpha_c) = 1 when sigma(c) = pi^4 c; alpha_c n^-(x) = alpha_(c + x t^4).
(k) diag(pi^m, pi^n)^-1 n^-(x) diag(pi^m, pi^n) = n^-(x pi^(m-n)).
"""
import sympy as sp

pi, xi, sxi, h, u, v, y, c, x = sp.symbols('pi xi sxi h u v y c x')
def npl(z): return sp.Matrix([[1, z], [0, 1]])
def nmi(z): return sp.Matrix([[1, 0], [z, 1]])
def dg(p, q): return sp.Matrix([[p, 0], [0, q]])
def zero(M): return sp.simplify(M) == sp.zeros(*M.shape)
ok = {}
b0 = dg(pi**2, pi**-2); bxi = dg(xi**2, xi**-2)

# (a) sigma(h) = h xi / pi
Dm = dg(h**2, h**-2); sh = h*xi/pi; sD = dg(sh**2, sh**-2)
ok['a'] = zero(Dm.inv()*b0*sD - bxi)
# (b)
sc = sp.Symbol('sc')
lhs = nmi(c).inv()*b0*nmi(sc); rhs = nmi(sc/pi**4 - c)*b0
ok['b'] = zero(lhs - rhs)
# (c)
ok['c'] = zero(xi**2*bxi - dg(xi**4, 1)) and zero(xi**2*bxi.inv() - dg(1, xi**4)) and sp.simplify((xi**2*bxi).det() - xi**4) == 0
# (d) sigma(v) = v u, xi' = u xi, h' = h v
N = dg(v**2, v**-2); sN = dg((v*u)**2, (v*u)**-2); bxip = dg((u*xi)**2, (u*xi)**-2)
Dp = dg((h*v)**2, (h*v)**-2)
ok['d'] = zero(N.inv()*bxi*sN - bxip) and zero(Dm*N - Dp)
# (e)
ok['e'] = zero(Dm*nmi(y) - nmi(y/h**4)*Dm)
# (f)
al, be, ga, de = sp.symbols('al be ga de')
Mx = sp.Matrix([[al, be], [ga, de]])
ok['f'] = zero(npl(be/de)*dg(al - be*ga/de, de)*nmi(ga/de) - Mx)
# (g) k general; sigma on symbols by fresh symbols
k11, k12, k21, k22, sx, s1, s2, ss1, ss2, w, sw, z = sp.symbols('k11 k12 k21 k22 sx s1 s2 ss1 ss2 w sw z')
k = sp.Matrix([[k11, k12], [k21, k22]])
# upper: n^+(-xi^4 x) b_xi k sigma(n^+(xi^4 x)) = b_xi n^+(-x) k n^+(sxi^4 sx)
U = npl(-xi**4*x)*bxi*k*npl(sxi**4*sx) - bxi*npl(-x)*k*npl(sxi**4*sx)
s = sxi**4*sx
e12 = (npl(-x)*k*npl(s))[0, 1]
okU = zero(U) and sp.simplify(e12 - (k11*s + k12 - x*(k21*s + k22))) == 0
# diagonal: diag(s1,s2)^-1 b_xi k sigma(diag(s1,s2)) = b_xi [[k11 ss1/s1, k12 ss2/s1],[k21 ss1/s2, k22 ss2/s2]]
T = dg(s1, s2).inv()*bxi*k*dg(ss1, ss2) - bxi*sp.Matrix([[k11*ss1/s1, k12*ss2/s1], [k21*ss1/s2, k22*ss2/s2]])
# lower: n^-(-w) b_xi n^-(z) sigma(n^-(w)) = b_xi n^-(z + sw - xi^4 w)
L = nmi(-w)*bxi*nmi(z)*nmi(sw) - bxi*nmi(z + sw - xi**4*w)
ok['g'] = okU and zero(T) and zero(L)
# (h)
g11, g12, g21, g22, t11, t12, t21, t22 = sp.symbols('g11 g12 g21 g22 t11 t12 t21 t22')
G = sp.Matrix([[g11, g12], [g21, g22]]); sG = sp.Matrix([[t11, t12], [t21, t22]])
E = b0*sG - G*b0
sol = sp.solve(list(E), [t11, t12, t21, t22], dict=True)[0]
ok['h'] = (sp.simplify(sol[t11] - g11) == 0 and sp.simplify(sol[t22] - g22) == 0 and
           sp.simplify(sol[t12] - g12/pi**4) == 0 and sp.simplify(sol[t21] - pi**4*g21) == 0)
# (i)
a, d = sp.symbols('a d')
ok['i'] = (zero(sp.Matrix([[a, 0], [c, d]])*dg(a, d).inv() - nmi(c/a)) and
           zero(dg(a, d)*bxi*dg(a, d).inv() - bxi) and zero(dg(a, d)*Dm - Dm*dg(a, d)))
# (j) sigma(omega) = xi omega; t = omega/h
om = sp.Symbol('omega'); t = om/h; st = (xi*om)/sh
beta = dg(om**-2, om**2); sbeta = dg((xi*om)**-2, (xi*om)**2)
alpha = nmi(c)*dg(t**-2, t**2); salpha = nmi(pi**4*c)*dg(st**-2, st**2)
ok['j'] = (sp.simplify(st - pi*t) == 0 and zero(bxi*sbeta - beta) and zero(Dm*beta - dg(t**-2, t**2)) and
           zero(alpha.inv()*b0*salpha - sp.eye(2)) and
           zero(alpha*nmi(x) - nmi(c + x*t**4)*dg(t**-2, t**2)))
# (k)
m, n = sp.symbols('m n', integer=True)
ok['k'] = zero(dg(pi**m, pi**n).inv()*nmi(x)*dg(pi**m, pi**n) - nmi(x*pi**(m - n)))

for key in sorted(ok):
    print('(%s) %s' % (key, 'holds' if ok[key] else 'FAILS'))
print('all hold' if all(ok.values()) else 'SOME FAIL')
