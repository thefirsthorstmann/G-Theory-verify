"""28 December 2026. The multiples 3 Theta and x Theta, x = (2+i)/(2-i), of the twist Theta of the walk commute with the
twist, and the bound of their powers along V(pi) is computed. Exact, sympy over Q(i)[s, 1/s]:
- for F0 = (1 + i(sx+sy+sz))/2, m = 1, r = 3, G = F0 E_s(m), E_s(m) = diag(s^-m, s^m):
  x*G*psi_r and G*psi_r commute (cocycle) for x = 3 and x = (2+i)/(2-i);
- det(3G) = 9 (not a unit), det(xG) = x^2 for x = (2+i)/(2-i), and x * conj(x) = 1 (form kept);
- the bound along V(pi) of G^(j): least e with pi^e G^(j) and pi^e (G^(j))^-1 integral at pi, j = 1, 2, 3.

Statement of the paper: the paragraph on the twists 3 Theta and x Theta after Theorem 13.12.15b.
"""
import sympy as sp
s = sp.symbols('s'); I = sp.I; r = 3; m = 1
sx = sp.Matrix([[0,1],[1,0]]); sy = sp.Matrix([[0,-I],[I,0]]); sz = sp.Matrix([[1,0],[0,-1]])
F = (sp.eye(2) + I*(sx+sy+sz))/2
G = F*sp.diag(s**-m, s**m)
psi = lambda M, k=1: M.subs(s, s**(r**k))
def Gj(j):
    M = sp.eye(2)
    for l in range(j): M = M*psi(G, l)
    return sp.simplify(M)
pi = 1 + I
def vpi(z):  # pi-adic valuation of a Gaussian rational
    z = sp.nsimplify(sp.expand(z));
    if z == 0: return 10**9
    num, den = sp.fraction(sp.together(z))
    def v(w):
        w = sp.expand(w); k = 0
        while True:
            q = sp.expand(w/pi); a, b = sp.re(q), sp.im(q)
            if a.is_integer and b.is_integer: w = q; k += 1
            else: return k
    return v(num) - v(den)
def vmat(M):
    vals = []
    for e in M:
        p = sp.Poly(sp.expand(e*s**(10*r**3)), s)
        vals += [vpi(c) for c in p.coeffs()]
    return min(vals)
for x in (sp.Integer(3), (2+I)/(2-I)):
    lhs = sp.simplify(G*psi(x*G) - x*G*psi(G))
    print("x =", x, "commutes:", lhs == sp.zeros(2), " det(xG) =", sp.simplify((x*G).det()), " x*conj(x) =", sp.simplify(x*sp.conjugate(x)))
for j in (1, 2, 3):
    M = Gj(j); Mi = sp.simplify(M.inv())
    print("j =", j, "det G^(j) =", sp.simplify(M.det()), " bound along V(pi) =", max(-vmat(M), -vmat(Mi)))
