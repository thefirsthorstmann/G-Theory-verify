"""Checks for Propositions 13.2.78 and 13.2.79 (27 December 2026).

Exact symbolic arithmetic (sympy). Runtime: seconds.

The matrix identities used in the hand proofs, with commuting symbols; the
Frobenius sigma enters only through the two relations sigma(h) = h xi/pi and
sigma(c) = xi^4 c, which are substituted by hand below.

 (a) b_xi^-1 n+(beta) b_xi = n+(xi^-4 beta), with b_xi = diag(xi^2, xi^-2):
     n+(beta) fixes b_xi Lambda_0 exactly when beta lies in xi^4 B_dR^+.
 (b) b_0^-1 j b_0 for j = [[a, beta], [c, d]] and b_0 = diag(pi^2, pi^-2) is
     [[a, pi^-4 beta], [pi^4 c, d]]: sigma(j) = b_0^-1 j b_0 reads
     sigma(a) = a, sigma(d) = d, sigma(c) = pi^4 c, sigma(beta) = pi^-4 beta.
 (c) With D = diag(h^2, h^-2) and sigma(D) = diag((h xi/pi)^2, (h xi/pi)^-2):
     D^-1 b_0 sigma(D) = b_xi.
 (d) D [[a, 0], [x c, d]] D^-1 = [[a, 0], [h^-4 x c, d]], and tau = h^-4 c
     satisfies sigma(tau) = pi^4 tau when sigma(c) = xi^4 c, sigma(h) = h xi/pi.
 (e) [[a, 0], [c, d]] diag(a^-1, d^-1) = n-(c/a).
 (f) [[A, B], [C, Dd]] [[1, 0], [-C/Dd, 1/Dd]] = [[A - B C/Dd, B/Dd], [0, 1]]:
     a matrix with a unit in its second row is brought to second row (0, 1).
 (g) xi^-2 [[xi^4, B], [0, 1]] = n+(B) b_xi.
 (h) (1 + i)^4 = -4.
 (i) x_2^(n-2) (a x_2 - b t) is unchanged by (a, b) -> (a + al t, b + al x_2).
"""
import sympy as sp

OK = True


def report(name, cond):
    global OK
    OK = OK and bool(cond)
    print(("PASS " if cond else "FAIL ") + name)


xi, pi, beta, a, b, c, d, h, x, A, B, C, Dd, t, x2, al = sp.symbols("xi pi beta a b c d h x A B C Dd t x2 al")
M = sp.Matrix


def npl(u):
    return M([[1, u], [0, 1]])


def nmi(u):
    return M([[1, 0], [u, 1]])


def is0(m):
    return all(sp.simplify(e) == 0 for e in m)


b_xi = sp.diag(xi ** 2, xi ** -2)
b_0 = sp.diag(pi ** 2, pi ** -2)

report("(a) b_xi^-1 n+(beta) b_xi = n+(xi^-4 beta)", is0(b_xi.inv() * npl(beta) * b_xi - npl(beta / xi ** 4)))
j = M([[a, beta], [c, d]])
report("(b) b_0^-1 j b_0 = [[a, pi^-4 beta], [pi^4 c, d]]",
       is0(b_0.inv() * j * b_0 - M([[a, beta / pi ** 4], [pi ** 4 * c, d]])))
D = sp.diag(h ** 2, h ** -2)
sD = sp.diag((h * xi / pi) ** 2, (h * xi / pi) ** -2)
report("(c) D^-1 b_0 sigma(D) = b_xi", is0(D.inv() * b_0 * sD - b_xi))
report("(d) D [[a,0],[x c,d]] D^-1 = [[a,0],[h^-4 x c,d]]",
       is0(D * M([[a, 0], [x * c, d]]) * D.inv() - M([[a, 0], [x * c / h ** 4, d]])))
sigma_tau = (h * xi / pi) ** -4 * (xi ** 4 * c)  # sigma(h)^-4 sigma(c)
report("(d) sigma(h^-4 c) = pi^4 h^-4 c", sp.simplify(sigma_tau - pi ** 4 * c / h ** 4) == 0)
report("(e) [[a,0],[c,d]] diag(a^-1,d^-1) = n-(c/a)",
       is0(M([[a, 0], [c, d]]) * sp.diag(1 / a, 1 / d) - nmi(c / a)))
report("(f) reduction of the second row to (0, 1)",
       is0(M([[A, B], [C, Dd]]) * M([[1, 0], [-C / Dd, 1 / Dd]]) - M([[A - B * C / Dd, B / Dd], [0, 1]])))
report("(g) xi^-2 [[xi^4, B], [0, 1]] = n+(B) b_xi", is0(xi ** -2 * M([[xi ** 4, B], [0, 1]]) - npl(B) * b_xi))
report("(h) (1 + i)^4 = -4", sp.expand((1 + sp.I) ** 4) == -4)
good = True
for n in range(2, 7):
    e0 = x2 ** (n - 2) * (a * x2 - b * t)
    e1 = x2 ** (n - 2) * ((a + al * t) * x2 - (b + al * x2) * t)
    good = good and sp.expand(e0 - e1) == 0
report("(i) x_2^(n-2)(a x_2 - b t) is invariant under the kernel, n = 2..6", good)

print("ALL PASS" if OK else "SOME CHECK FAILED")
