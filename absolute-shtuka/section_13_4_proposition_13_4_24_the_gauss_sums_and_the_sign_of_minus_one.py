"""The Gauss sum of the Legendre symbol and the sign of -1 (24 December 2026; Proposition 13.4.24).

Pinned, all exact (polynomial arithmetic modulo the cyclotomic polynomial Phi_p, in sympy):
- for p = 3, 5, 7, 11, 13, 17, the Gauss sum g = sum_c (c/p) zeta_p^c satisfies g^2 = (-1/p) p;
- (-1/p) = -1 exactly when p = 3 (mod 4), so the quadratic subfield of Q(zeta_p) is imaginary exactly then;
- the Legendre symbol modulo p is an odd function exactly when p = 3 (mod 4).
This is the standard evaluation of g^2; the program checks it at the primes of the seventeen levels.
It supports Proposition 13.4.24 and the sentence on p mod 4 in the paragraph of subsection 13.4 on where the
proof divides ("The proof divides at three places, each fixed by a property proved above").
Correction (23:44 UTC): the first run stopped at its first print, before any result was written, because
sympy's jacobi_symbol returned a sympy integer that the format string did not accept; the symbols are now
converted with int(), and nothing else changed.
"""
from sympy import symbols, Poly, cyclotomic_poly, jacobi_symbol, QQ

x = symbols('x')
ok = True
for p in (3, 5, 7, 11, 13, 17):
    phi = Poly(cyclotomic_poly(p, x), x, domain=QQ)
    g = Poly(sum(int(jacobi_symbol(c, p)) * x**c for c in range(1, p)), x, domain=QQ)
    g2 = (g * g).rem(phi)
    eps = int(jacobi_symbol(p - 1, p))
    holds = g2 == Poly(eps * p, x, domain=QQ)
    odd = all(int(jacobi_symbol(p - c, p)) == -int(jacobi_symbol(c, p)) for c in range(1, p))
    agree = (eps == -1) == (p % 4 == 3) == odd
    ok &= holds and agree
    print(f"p = {p:2d}: (-1/p) = {eps:+d}, g^2 = (-1/p) p: {holds}; Legendre symbol odd: {odd}; p mod 4 = {p % 4}; agree: {agree}")
print("ALL HOLD:", ok)
