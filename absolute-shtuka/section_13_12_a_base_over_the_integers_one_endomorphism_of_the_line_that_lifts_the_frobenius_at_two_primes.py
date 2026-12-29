"""27 December 2026. Proposition 13.12.13(iv) in a case, exact integer arithmetic.

p = 3, q = 5, c = 10, c' = 6 (c = 1, c' = 0 modulo 3; c = 0, c' = 1 modulo 5), P(u) = c u^p + c' u^q.
(1) psi(f) = f(P(s)) is congruent to f^p modulo p and to f^q modulo q, for some polynomials f.
(2) At p: W(F_9) = Z_3[i], phi(i) = -i.  For every a0 in F_9 the number of u modulo 3^4 with reduction a0 and
    P(u) = phi(u) modulo 3^4 is counted (expected 1); u(0) = 0; u(a0) - p is a unit exactly for a0 != 0;
    u(a0) - q is a unit exactly for a0 != q.
(3) At q: W(F_25) = Z_5[w], w^2 = 2, phi(w) = -w.  The same modulo 5^3.
(4) The contraction: for random u, u' congruent modulo p^k the values P(u), P(u') are congruent modulo p^(k+1).
"""
import itertools, random
p, q, c, cp = 3, 5, 10, 6
assert c % p == 1 and cp % p == 0 and c % q == 0 and cp % q == 1

def pmul(a, b, M):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % M
    return r
def ppow(a, n, M):
    r = [1]
    for _ in range(n): r = pmul(r, a, M)
    return r
def padd(a, b, M):
    n = max(len(a), len(b)); a = a + [0] * (n - len(a)); b = b + [0] * (n - len(b))
    return [(x + y) % M for x, y in zip(a, b)]
def strip(a):
    while a and a[-1] == 0: a = a[:-1]
    return a
def compose(f, g, M):          # f(g(s)) modulo M
    r = [0]
    for coef in reversed(f): r = padd(pmul(r, g, M), [coef % M], M)
    return strip(r)
ok1 = True
for f in ([1, 1], [2, 3, 1], [7, 0, 4, 1], [5, 1, 0, 0, 2]):
    for ell in (p, q):
        Ps = [0] * (max(p, q) + 1); Ps[p] = c; Ps[q] = cp
        ok1 &= compose(f, Ps, ell) == strip(ppow(f, ell, ell))
print("(1) psi(f) = f^p modulo p and f^q modulo q for the four polynomials:", ok1)

def run(ell, other, k, d):     # Z[x]/(x^2 - d) modulo ell^k, phi(x) = -x
    M = ell ** k
    mul = lambda a, b: ((a[0] * b[0] + d * a[1] * b[1]) % M, (a[0] * b[1] + a[1] * b[0]) % M)
    def pw(a, n):
        r = (1, 0)
        for _ in range(n): r = mul(r, a)
        return r
    Pf = lambda u: tuple((c * x + cp * y) % M for x, y in zip(pw(u, p), pw(u, q)))
    counts = {}; ok = True
    for a0 in itertools.product(range(ell), repeat=2):
        sols = [u for u in itertools.product(range(a0[0], M, ell), range(a0[1], M, ell))
                if Pf(u) == (u[0] % M, (-u[1]) % M)]
        counts[len(sols)] = counts.get(len(sols), 0) + 1
        if len(sols) == 1:
            u = sols[0]
            unit = lambda v: (v[0] % ell, v[1] % ell) != (0, 0)   # the residue ring is a field
            ok &= unit(((u[0] - ell) % M, u[1])) == (a0 != (0, 0))
            ok &= unit(((u[0] - other) % M, u[1])) == (a0 != (other % ell, 0))
            if a0 == (0, 0): ok &= u == (0, 0)
    return counts, ok
print("(2) at p = 3, modulo 3^4: number of residues a0 by number of solutions:", *run(p, q, 4, -1))
print("(3) at q = 5, modulo 5^3: number of residues a0 by number of solutions:", *run(q, p, 3, 2))
random.seed(20261227); ok4 = True
for ell in (p, q):
    for k in (1, 2, 3):
        for _ in range(200):
            u = random.randrange(ell ** 6); z = random.randrange(ell ** 6); u2 = u + ell ** k * z
            ok4 &= (c * u ** p + cp * u ** q - c * u2 ** p - cp * u2 ** q) % ell ** (k + 1) == 0
print("(4) P(u) = P(u') modulo ell^(k+1) when u = u' modulo ell^k, 1200 random pairs:", ok4)
