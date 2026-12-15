"""Checks Proposition 9.15 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

All exact modulo 2^12:
- C0: Z_2[zeta_7] = W(F_8) x W(F_8) = W(F_8 x F_8) by zeta -> (w, w^3), the Chinese remainder isomorphism, w lifting a root
  of x^3 + x + 1 and w^3 a root of x^3 + x^2 + 1; phi(w) = w^2 and phi^3 = 1.
- L1: at level 7, sigma_3 sends (a, b) to (b, phi(a)), so sigma_3 = s o (phi x 1), the exchange of the two points of the
  base composed with the Frobenius of one of them; sigma_5 = s o (1 x phi^2); the same two forms at level 14. Checked on a
  basis and on 300 random elements.
- L2: sigma_3^2 = phi x phi, the Witt vector Frobenius of W(F_8 x F_8); sigma_5^2 = phi^-1 x phi^-1; modulo 2 the fixed
  subring of sigma_3 is the diagonal F_2.
- L3: Phi_9 is irreducible modulo 2, so Z_2[zeta_9] = W(F_64) is one point; sigma_2 = phi and sigma_5 = phi^-1 at 9, and
  sigma_11 and sigma_5 act on zeta_9 = zeta_18^2 the same way at 18.

The convolution of Proposition 9.16 follows from these and from Corollary 9.6 and is not computed here. Exit status 0
when every check holds. Runtime about 3 seconds.
"""
import sys, random, itertools
K = 12; MOD = 2 ** K
OUT = []
def claim(name, ok):
    OUT.append(bool(ok)); print(("HOLDS  " if ok else "FAILS  ") + name)
def pmod(a, h):
    a = [c % MOD for c in a]; n = len(h) - 1
    while len(a) > n:
        c = a.pop(); d = len(a) - n
        if c:
            for i in range(n): a[d + i] = (a[d + i] - c * h[i]) % MOD
    return a + [0] * (n - len(a))
def rmul(a, b, h):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % MOD
    return pmod(r, h)
radd = lambda a, b: [(x + y) % MOD for x, y in zip(a, b)]
rsub = lambda a, b: [(x - y) % MOD for x, y in zip(a, b)]
const = lambda c, n: [c % MOD] + [0] * (n - 1)
def peval(p, x, h):
    n = len(h) - 1; r = const(0, n)
    for c in reversed(p): r = radd(rmul(r, x, h), const(c, n))
    return r
def rpow(x, e, h):
    n = len(h) - 1; r = const(1, n)
    for _ in range(e): r = rmul(r, x, h)
    return r
def rinv(u, h):
    n = len(h) - 1
    for bits in itertools.product((0, 1), repeat=n):
        v = list(bits)
        if [c % 2 for c in rmul(u, v, h)] == [1] + [0] * (n - 1): break
    else: raise ValueError("not a unit")
    for _ in range(6): v = rmul(v, rsub(const(2, n), rmul(u, v, h)), h)
    assert rmul(u, v, h) == const(1, n); return v
def newton_root(p, x, h):
    dp = [i * p[i] for i in range(1, len(p))]
    for _ in range(8): x = rsub(x, rmul(peval(p, x, h), rinv(peval(dp, x, h), h), h))
    assert peval(p, x, h) == const(0, len(h) - 1); return x
mod2 = lambda a: [c % 2 for c in a]

# W(F_8) modulo 2^12 as (Z/2^12)[y]/(y^3 + y + 1); w the root of Phi_7 lifting y; phi the Witt vector Frobenius (y -> root lifting y^2)
H = [1, 1, 0, 1]; Y = [0, 1, 0]; PHI7 = [1] * 7
w = newton_root(PHI7, Y, H)
r = newton_root(H, rmul(Y, Y, H), H)
phi = lambda a: peval(a, r, H)
phik = lambda a, k: a if k == 0 else phik(phi(a), k - 1)
w3 = rpow(w, 3, H)
g1, g2 = [1, 1, 0, 1], [1, 0, 1, 1]
claim("C0  the coordinates are the CRT isomorphism: w reduces to a root of x^3+x+1, w^3 to a root of x^3+x^2+1 and not of x^3+x+1; "
      "Phi_7 = (x^3+x+1)(x^3+x^2+1) mod 2; phi(w) = w^2; phi^3 = 1",
      mod2(peval(g1, w, H)) == [0, 0, 0] and mod2(peval(g2, w3, H)) == [0, 0, 0] and mod2(peval(g1, w3, H)) != [0, 0, 0]
      and [c % 2 for c in [1, 1, 1, 1, 1, 1, 1]] == [sum(g1[i] * g2[j] for i in range(4) for j in range(4) if i + j == k) % 2 for k in range(7)]
      and phi(w) == rmul(w, w, H) and phik(Y, 3) == Y)

random.seed(20261214)
VEC = [[int(i == j) for j in range(6)] for i in range(6)] + [[random.randint(-50, 50) for _ in range(6)] for _ in range(300)]
def img(c, root_plus, root_minus, e):
    a = const(0, 3); b = const(0, 3)
    for j, cj in enumerate(c):
        a = radd(a, rmul(const(cj, 3), rpow(root_plus, (e * j), H), H))
        b = radd(b, rmul(const(cj, 3), rpow(root_minus, (e * j), H), H))
    return a, b
ok1 = ok5 = ok14 = sq3 = sq5 = True
for c in VEC:
    a, b = img(c, w, w3, 1)
    a3, b3 = img(c, w, w3, 3); a5, b5 = img(c, w, w3, 5)
    ok1 &= (a3 == b and b3 == phi(a)); ok5 &= (a5 == phik(b, 2) and b5 == a)
    a9, b9 = img(c, w, w3, 9); a25, b25 = img(c, w, w3, 25)
    sq3 &= (a9 == phi(a) and b9 == phi(b)); sq5 &= (a25 == phik(a, 2) and b25 == phik(b, 2))
    z14p = [(-x) % MOD for x in rpow(w, 4, H)]; z14m = [(-x) % MOD for x in rpow(w3, 4, H)]
    A, B = img(c, z14p, z14m, 1)
    for e, form in ((3, lambda A, B: (B, phi(A))), (5, lambda A, B: (phik(B, 2), A))):
        ok14 &= img(c, z14p, z14m, e) == form(A, B)
claim("L1  level 7: sigma_3 = s o (phi x 1), image (a, b) -> (b, phi(a)), on the basis and 300 random elements, exact mod 2^12", ok1)
claim("L1  level 7: sigma_5 = s o (1 x phi^2), image (a, b) -> (phi^2(b), a)", ok5)
claim("L1  level 14 (zeta_14 = -zeta_7^4): sigma_3 and sigma_5 take the same two forms", ok14)
claim("L2  sigma_3^2 = phi x phi, the Witt vector Frobenius of W(F_8 x F_8); sigma_5^2 = phi^2 x phi^2 = phi^-1 x phi^-1", sq3 and sq5)
F8 = [list(t) for t in itertools.product((0, 1), repeat=3)]
fixed = [(a, b) for a in F8 for b in F8 if (b, mod2(phi(a))) == (a, b)]
claim("L2  mod 2 the fixed subring of sigma_3 on F_8 x F_8 is the diagonal F_2 (size 2)", len(fixed) == 2 and all(a == b and a[1:] == [0, 0] for a, b in fixed))

# levels 9 and 18: W(F_64) = (Z/2^12)[z]/(Phi_9), Phi_9 irreducible mod 2 (Frobenius has order 6 on z), one place, no exchange
P9 = [1, 0, 0, 1, 0, 0, 1]; Z = [0, 1, 0, 0, 0, 0]
def f2pow(e):
    x = Z
    for _ in range(e): x = mod2(rmul(x, x, P9))
    return x
claim("L3  Phi_9 is irreducible mod 2 (z^(2^j) != z for j = 1, 2, 3 and = z for j = 6), so Z_2[zeta_9] = W(F_64) has one place over 2",
      all(f2pow(j) != mod2(Z) for j in (1, 2, 3)) and f2pow(6) == mod2(Z))
z2 = rpow(Z, 2, P9)
claim("L3  at 9 the Witt vector Frobenius is z -> z^2 (a root of Phi_9 lifting z^2), so sigma_2 = phi; sigma_5 = phi^5 = phi^-1 (z^32 = z^5); "
      "at 18 sigma_11 and sigma_5 act on zeta_9 = zeta_18^2 as z -> z^2 and z -> z^5",
      peval(P9, z2, P9) == const(0, 6) and rpow(Z, 32, P9) == rpow(Z, 5, P9) and rpow(Z, 11 % 9, P9) == z2 and pow(2, 5, 9) == 5 and 11 % 9 == 2)
print(f"\n{sum(OUT)} of {len(OUT)} claims hold"); sys.exit(0 if all(OUT) else 1)
