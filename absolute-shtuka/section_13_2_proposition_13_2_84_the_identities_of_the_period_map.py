"""27 December 2026. Exact symbolic checks of the identities used in Proposition 13.2.84
(the period map on the tube of the walk) and Proposition 13.2.85.

Pinned, all exact (rational functions; sigma modelled by independent symbols for the images):
(a) b_xi n^-(u) b_xi^-1 = n^-(u xi^-4): so n^-(u) fixes b_xi^-1 Lambda_0 exactly when u is divisible by xi^4;
    and b_xi^-1 n^+(u) b_xi = n^+(u xi^-4): the same for n^+(u) and b_xi Lambda_0.
(b) w n^-(u) b_xi^-1 w^-1 = n^+(u) b_xi for w = [[0,1],[1,0]].
(c) the continuation: if lam = b0 sigma(lam) M^-1 then lam N = b0 sigma(lam N) (N^-1 M sigma(N))^-1.
(d) with sigma(h) = h xi/pi: D = diag(h^2, h^-2) satisfies D = b0 sigma(D) b_xi^-1 (the framing of Q(c) is its own
    continuation), and n^-(c) D = b0 sigma(n^-(c) D) b_xi^-1 when sigma(c) = pi^4 c.
(e) the lattice of Q(c): with h = unit/xi, diag(h^2, h^-2) = diag(xi^-2, xi^2) diag(unit^2, unit^-2).
(f) the dual identification: (n^-(c) b_xi^-1)^(-T) = n^+(-c) b_xi.
(g) for e in E: n^-(c + e t^4) diag(t^-2, t^2) = n^-(c) diag(t^-2, t^2) n^-(e): translation by e tau on the
    source is the action of n^-(e) at infinite level.
"""
import sympy as sp
pi, xi, h, u, c, sc, e, t, un = sp.symbols('pi xi h u c sc e t un')
def npl(z): return sp.Matrix([[1, z], [0, 1]])
def nmi(z): return sp.Matrix([[1, 0], [z, 1]])
def dg(p, q): return sp.Matrix([[p, 0], [0, q]])
def zero(M): return sp.simplify(M) == sp.zeros(*M.shape)
ok = {}
b0 = dg(pi**2, pi**-2); bxi = dg(xi**2, xi**-2); w = sp.Matrix([[0, 1], [1, 0]])
ok['a'] = zero(bxi*nmi(u)*bxi.inv() - nmi(u/xi**4)) and zero(bxi.inv()*npl(u)*bxi - npl(u/xi**4))
ok['b'] = zero(w*nmi(u)*bxi.inv()*w.inv() - npl(u)*bxi)
# (c) generic 2x2 matrices: lam, slam (= sigma(lam)), M, N, sN with lam = b0 slam M^-1 imposed by solving for M
l = sp.Matrix(2, 2, sp.symbols('l11 l12 l21 l22')); sl = sp.Matrix(2, 2, sp.symbols('s11 s12 s21 s22'))
N = sp.Matrix(2, 2, sp.symbols('n11 n12 n21 n22')); sN = sp.Matrix(2, 2, sp.symbols('m11 m12 m21 m22'))
M = l.inv()*b0*sl                      # the relation lam^-1 b0 sigma(lam) = M
lhs = l*N; rhs = b0*(sl*sN)*(N.inv()*M*sN).inv()
ok['c'] = zero(lhs - rhs)
# (d)
sh = h*xi/pi; D = dg(h**2, h**-2); sD = dg(sh**2, sh**-2)
ok['d'] = zero(D - b0*sD*bxi.inv()) and zero(nmi(c)*D - b0*nmi(pi**4*c)*sD*bxi.inv())
# (e)
hh = un/xi
ok['e'] = zero(dg(hh**2, hh**-2) - dg(xi**-2, xi**2)*dg(un**2, un**-2))
# (f)
ok['f'] = zero(((nmi(c)*bxi.inv()).inv()).T - npl(-c)*bxi)
# (g)
ok['g'] = zero(nmi(c + e*t**4)*dg(t**-2, t**2) - nmi(c)*dg(t**-2, t**2)*nmi(e))
for key in sorted(ok):
    print('(%s) %s' % (key, 'holds' if ok[key] else 'FAILS'))
print('all hold' if all(ok.values()) else 'SOME FAIL')
