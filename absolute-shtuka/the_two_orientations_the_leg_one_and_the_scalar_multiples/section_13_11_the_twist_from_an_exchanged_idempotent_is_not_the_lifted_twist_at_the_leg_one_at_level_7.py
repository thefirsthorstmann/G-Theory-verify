#!/usr/bin/env python3
"""28 December 2026. At the leg 1 of the level 7 the twist built from an exchanged idempotent is not the lifted twist
(Proposition 13.11.17o(ii)): exact checks of the numbers in its proof.

Witt frame of the level 7 (R = F2[zeta7] = F8 x F8, tau = sigma_r, r = 3 or 5; c_R exchanges the two factors, and so
does tau).  Leg beta = 1: xi = pi - 1 = i, c(xi) = -i pi - 1 = -i, a unit; the leg is on the stable locus.
lambda_E = [E] xi + (1 - [E]) i c(xi) = [E] i + (1 - [E]).  In the basis b1, b2 the sixth power of X(lambda) Psi
(Psi^6 = 1 on O_7) is diag(N(lambda)^-1 N(g_x), N(lambda) N(g_y)), N the product of the six conjugates.
Checks: (1+i)^6 = -8i; N(i) = -1; N(lambda_E) = -i, computed in Q(i) x Q(i) with Psi exchanging the factors;
the eigenvalue pairs {-Ngx, -Ngy} and {i Ngx, -i Ngy} coincide only if Ngx/Ngy = i, i.e. -64 l^2 = i for the
eigenvalue l of b1 under V = Phi^6, a root of 8 l^2 + 5 l + 8 (trace -5/8, determinant 1, Proposition 9.3: 8 tr V = -5);
the resultant of 8 l^2 + 5 l + 8 and 64 l^2 + i is nonzero, so no such l exists.  Also -231 = 1 mod 8.

Statement of the paper: Proposition 13.11.17o(ii).
"""
import sympy as sp
I = sp.I
ok = []
ok.append(("(1+i)^6 = -8i", sp.expand((1 + I)**6) == -8*I))
# Q(i) x Q(i), coordinates ([E]-part, (1-[E])-part); Psi exchanges the parts and fixes i
lamE = (I, sp.Integer(1)); xi = (I, I)
def N(x):
    p, cur = (sp.Integer(1), sp.Integer(1)), x
    for _ in range(6):
        p = (sp.expand(p[0]*cur[0]), sp.expand(p[1]*cur[1])); cur = (cur[1], cur[0])
    return p
ok.append(("N(xi) = N(i) = -1", N(xi) == (-1, -1)))
ok.append(("N(lambda_E) = -i", N(lamE) == (-I, -I)))
lam1m = (sp.Integer(1), I)   # lambda_(1-E) = (1-[E]) xi + [E] i c(xi)
ok.append(("N(lambda_(1-E)) = -i", N(lam1m) == (-I, -I)))
l = sp.symbols('l')
res = sp.resultant(8*l**2 + 5*l + 8, 64*l**2 + I, l)
ok.append(("resultant(8l^2+5l+8, 64l^2+i) != 0 (value %s)" % sp.simplify(res), sp.simplify(res) != 0))
ok.append(("-231 = 1 mod 8", (-231) % 8 == 1))
for name, v in ok: print("HOLDS" if v else "FAILS", "|", name)
print("FAILS in all:", sum(1 for _, v in ok if not v))
