"""27 December 2026. The matrix identities used for two legs over the base B.

Symbols: x1, x2 stand for the generators xi_1, xi_2 of the two legs; p for pi; h1, h2 for the products h_xi_1,
h_xi_2; s(.) denotes the Frobenius sigma, represented by independent symbols for the images of the entries
(sigma is a ring endomorphism, so every identity below is an identity of rational functions in a symbol and
its image).  b0 = diag(p^2, p^-2), b12 = diag(x1 x2, 1/(x1 x2)), D12 = diag(h1 h2, 1/(h1 h2)).

Pinned, all exact (sympy, rational functions):
(a) with sigma(h_j) = h_j x_j / p:  D12^-1 b0 sigma(D12) = b12.
(b) a second pair of generators x_j' = u_j x_j with sigma(v_j) = v_j u_j and N = diag(v1 v2, 1/(v1 v2)):
    N^-1 b12 sigma(N) = b12',  D12 N = D12'.
(c) D12 n^-(y) D12^-1 = n^-(y/(h1 h2)^2), so n^-(c) D12 n^-(y) = n^-(c + y/(h1 h2)^2) D12.
(d) the decomposition P = n^+(beta/delta) diag(det P/delta, delta) n^-(gamma/delta) of a 2 x 2 matrix with
    delta invertible; with det P = (x1 x2)^2 u this gives P/(x1 x2) = n^+(beta/delta) b12 k, k lower triangular.
(e) the upper right entry of n^+(-X) b12 k n^+(sX), X = (x1 x2)^2 x, vanishes exactly when
    x (k21 t + k22) = k11 t + k12 with t = sX; and F(t) - F(t') = det(k) (t - t') / ((k21 t + k22)(k21 t' + k22))
    for F(t) = (k11 t + k12)/(k21 t + k22).
(f) diag(t1, t2)^-1 b12 [[k11, 0], [k21, k22]] diag(st1, st2) = b12 [[k11 st1/t1, 0], [k21 st1/t2, k22 st2/t2]].
(g) n^-(-w) b12 n^-(z) n^-(sw) = b12 n^-(z + sw - (x1 x2)^2 w).
(h) b12 n^-(y) b12^-1 = n^-(y/(x1 x2)^2);  W n^-(c) b12^-1 W^-1 = n^+(c) b12 for W the permutation matrix;
    b12^-1 n^+(y) b12 = n^+(y/(x1 x2)^2).
(i) the two actions on the matrices m of the correspondence: (m g^-1) and (g m sigma(g)^-1, lam g^-1); if
    lam^-1 b0 sigma(lam) = m then (lam g^-1)^-1 b0 sigma(lam g^-1) = g m sigma(g)^-1.
"""
import sympy as sp

def nplus(u):  return sp.Matrix([[1, u], [0, 1]])
def nminus(u): return sp.Matrix([[1, 0], [u, 1]])
def Z(Mx):     return all(sp.simplify(e) == 0 for e in Mx)

x1, x2, p, h1, h2, u1, u2, v1, v2, y, c = sp.symbols('x1 x2 p h1 h2 u1 u2 v1 v2 y c')
b0  = sp.diag(p**2, p**-2)
b12 = sp.diag(x1*x2, 1/(x1*x2))
D12 = sp.diag(h1*h2, 1/(h1*h2))
ok = {}

sD12 = sp.diag((h1*x1/p)*(h2*x2/p), 1/((h1*x1/p)*(h2*x2/p)))
ok['a'] = Z(D12.inv()*b0*sD12 - b12)

N, sN = sp.diag(v1*v2, 1/(v1*v2)), sp.diag(v1*u1*v2*u2, 1/(v1*u1*v2*u2))
b12p  = sp.diag(u1*x1*u2*x2, 1/(u1*x1*u2*x2))
D12p  = sp.diag(h1*v1*h2*v2, 1/(h1*v1*h2*v2))
ok['b'] = Z(N.inv()*b12*sN - b12p) and Z(D12*N - D12p)

ok['c'] = Z(D12*nminus(y)*D12.inv() - nminus(y/(h1*h2)**2)) and \
          Z(nminus(c)*D12*nminus(y) - nminus(c + y/(h1*h2)**2)*D12)

al, be, ga, de, u = sp.symbols('alpha beta gamma delta u')
P = sp.Matrix([[al, be], [ga, de]])
ok['d'] = Z(nplus(be/de)*sp.diag(P.det()/de, de)*nminus(ga/de) - P)
k_low = sp.diag(u, de)*nminus(ga/de)
ok['d'] = ok['d'] and Z(nplus(be/de)*sp.diag((x1*x2)**2*u, de)*nminus(ga/de)/(x1*x2) - nplus(be/de)*b12*k_low) \
          and k_low[0, 1] == 0

k11, k12, k21, k22, x, t, tp = sp.symbols('k11 k12 k21 k22 x t tp')
k = sp.Matrix([[k11, k12], [k21, k22]])
X = (x1*x2)**2*x
E = (nplus(-X)*b12*k*nplus(t))[0, 1]
ok['e'] = sp.simplify(E - (x1*x2)*((k11*t + k12) - x*(k21*t + k22))) == 0
F = lambda q: (k11*q + k12)/(k21*q + k22)
ok['e'] = ok['e'] and sp.simplify(F(t) - F(tp) - k.det()*(t - tp)/((k21*t + k22)*(k21*tp + k22))) == 0

t1, t2, st1, st2 = sp.symbols('t1 t2 st1 st2')
kl = sp.Matrix([[k11, 0], [k21, k22]])
ok['f'] = Z(sp.diag(t1, t2).inv()*b12*kl*sp.diag(st1, st2)
            - b12*sp.Matrix([[k11*st1/t1, 0], [k21*st1/t2, k22*st2/t2]]))

w, sw, z = sp.symbols('w sw z')
ok['g'] = Z(nminus(-w)*b12*nminus(z)*nminus(sw) - b12*nminus(z + sw - (x1*x2)**2*w))

Wp = sp.Matrix([[0, 1], [1, 0]])
ok['h'] = Z(b12*nminus(y)*b12.inv() - nminus(y/(x1*x2)**2)) and \
          Z(Wp*nminus(c)*b12.inv()*Wp.inv() - nplus(c)*b12) and \
          Z(b12.inv()*nplus(y)*b12 - nplus(y/(x1*x2)**2))

l  = sp.Matrix(2, 2, sp.symbols('l11 l12 l21 l22'))
sl = sp.Matrix(2, 2, sp.symbols('sl11 sl12 sl21 sl22'))
g  = sp.Matrix(2, 2, sp.symbols('g11 g12 g21 g22'))
sg = sp.Matrix(2, 2, sp.symbols('sg11 sg12 sg21 sg22'))
m  = l.inv()*b0*sl
ok['i'] = Z((l*g.inv()).inv()*b0*(sl*sg.inv()) - g*m*sg.inv())

for key in sorted(ok):
    print('(%s) %s' % (key, 'holds' if ok[key] else 'FAILS'))
raise SystemExit(0 if all(ok.values()) else 1)
