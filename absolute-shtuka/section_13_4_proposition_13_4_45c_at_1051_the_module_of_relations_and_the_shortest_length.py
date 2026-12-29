"""The module R of Proposition 13.4.44 at p = 1051, and l(1051) exactly.

p = 1051, f = 175, g = 3, M = 2^175 - 1.  w is a class that generates the classes with w^3 = 2 as classes.
R is the set of h in (Z/M)^3 with prod_j gamma_(w^j)^(h_j) = 1 in A_p; it is an ideal of
Lambda = (Z/M)[x]/(x^3 - 2) and the direct sum of its parts R_l at the primes l | M (Proposition 13.4.44(ii)).
M is squarefree here (checked), so R_l is an ideal of F_l[x]/(x^3 - 2), a product of fields F_l[x]/(phi), and
R_l is the sum of the components at the irreducible factors phi with h_phi * gamma = 1, h_phi = (x^3 - 2)/phi.
Each test is one product of powers in F_2[z]/(z^p - 1), exact.
Then every nonzero element of R is listed with its number of binary digits 1 (coordinates read in 0..M-1), and
l(p) = min(f, least such number) by Proposition 13.4.44(iv).
Primality: factors below 2^64 by sympy.isprime (deterministic there); larger ones by a Lucas certificate
(complete factorisation of q - 1, recursively) when it is found, else reported as Baillie-PSW only.
"""
import sys
from sympy import factorint, isprime, Poly, symbols, GF
p = 1051; n = 525; f = 175; g = 3; M = 2 ** f - 1
MASK = (1 << p) - 1; ONE = MASK ^ 1

def rot(a, t):
    t %= p
    return ((a << t) | (a >> (p - t))) & MASK if t else a
def mul(a, b):
    out = 0; i = 0
    while b:
        if b & 1: out ^= rot(a, i)
        b >>= 1; i += 1
    return out
def frob(a, k):                       # a(z) -> a(z^(2^k)) = a^(2^k)
    s = pow(2, k, p); out = 0; i = 0
    while a:
        if a & 1: out |= 1 << (i * s % p)
        a >>= 1; i += 1
    return out
def power(a, e):                      # a^e for e >= 0, a of augmentation 0; uses a^(2^k) = frob
    result = None; k = 0
    while e:
        if e & 1:
            t = frob(a, k)
            result = t if result is None else mul(result, t)
        e >>= 1; k += 1
    return result                      # None means the empty product
def gamma(t):
    t %= p
    return (1 << t) | (1 << (p - t))
def cls(t):
    t %= p
    return min(t, p - t)

def lucas_certificate(q, depth=0):
    if q < 2 ** 64: return isprime(q)
    fac = factorint(q - 1)
    if not all(lucas_certificate(r, depth + 1) for r in fac): return False
    for a in range(2, 200):
        if pow(a, q - 1, q) == 1 and all(pow(a, (q - 1) // r, q) != 1 for r in fac):
            return True
    return False

# the class w: generates the classes, w^3 = 2 as classes
w = next(t for t in range(2, p) if cls(pow(t, 3, p)) == 2 and len({cls(pow(t, i, p)) for i in range(n)}) == n)
print("w =", w, " w^3 mod p =", pow(w, 3, p))
fac = factorint(M)
print("M = 2^175 - 1 =", " * ".join("%d^%d" % (l, a) if a > 1 else str(l) for l, a in sorted(fac.items())))
assert all(a == 1 for a in fac.values())
for l in sorted(fac):
    print("  prime factor %d: %s" % (l, "deterministic test" if l < 2 ** 64 else
          ("Lucas certificate" if lucas_certificate(l) else "Baillie-PSW only")))
G = [gamma(pow(w, j, p)) for j in range(g)]
assert mul(G[0], G[1]) == mul(G[1], G[0])
x = symbols("x")
parts = {}                              # l -> list of generators (as integer vectors mod l) of R_l
for l in sorted(fac):
    Y = [power(Gj, M // l) for Gj in G]            # elements of order dividing l
    gens = []
    fl = Poly(x ** 3 - 2, x, modulus=l).factor_list()[1]
    assert all(m == 1 for _, m in fl)
    for phi, _ in fl:
        hphi = Poly(x ** 3 - 2, x, modulus=l).quo(phi)
        co = [int(c) % l for c in reversed(hphi.all_coeffs())] + [0] * 3
        co = co[:3]
        val = None
        for j in range(3):
            if co[j]:
                t = power(Y[j], co[j]); val = t if val is None else mul(val, t)
        if val == ONE:
            gens.append((phi, co))
    parts[l] = gens
    print("l = %d: x^3 - 2 has factors of degrees %s; components of R_l: %s" % (
        l, [ph.degree() for ph, _ in fl], [(str(ph.as_expr()), co) for ph, co in gens] or "none"))
nonzero = {l: gs for l, gs in parts.items() if gs}
print("primes l with R_l nonzero:", sorted(nonzero))
size = 1
for l, gs in nonzero.items():
    for ph, _ in gs: size *= l ** ph.degree()
print("|R| =", size)
if size > 200000: sys.exit("R too large to list")
# list R: sums over l of (M/l) * (F_l-combinations of x^i * generator), as vectors in (Z/M)^3
def xmul(v, l):                         # multiplication by x on (Z/l)^3: (h0,h1,h2) -> (2 h2, h0, h1)
    return ((2 * v[2]) % l, v[0], v[1])
elements = {(0, 0, 0)}
for l, gs in nonzero.items():
    basis = []
    for ph, co in gs:
        v = tuple(co)
        for _ in range(ph.degree()):
            basis.append(v); v = xmul(v, l)
    sub = {(0, 0, 0)}
    for b in basis:
        sub = {tuple((s[i] + c * b[i]) % l for i in range(3)) for s in sub for c in range(l)}
    lift = [tuple((M // l) * si % M for si in s) for s in sub]
    elements = {tuple((e[i] + t[i]) % M for i in range(3)) for e in elements for t in lift}
assert len(elements) == size
weights = sorted((sum(bin(c).count("1") for c in e), e) for e in elements if any(e))
least = weights[0][0] if weights else None
print("least number of binary digits 1 over the nonzero elements of R:", least)
print("l(1051) = min(f, that) =", min(f, least) if least is not None else f)
dist = {}
for wt, _ in weights: dist[wt] = dist.get(wt, 0) + 1
print("numbers of classes of the relations given by the nonzero elements of R: ", sorted(dist.items()))
fifth = {cls(pow(t, 5, p)) for t in range(1, p)}
for wt, e in weights:
    if wt != least: break
    S = sorted(cls(pow(2, i, p) * pow(w, j, p)) for j in range(3) for i in range(f) if (e[j] >> i) & 1)
    # check the relation directly
    prod = None
    for t in S: prod = gamma(t) if prod is None else mul(prod, gamma(t))
    k31 = tuple(c * 31 // M for c in e) if all(c * 31 % M == 0 for c in e) else None
    print("  shortest: %d classes, product is 1: %s, is the subgroup of fifth powers: %s, a coset of it: %s, (M/31)*k with k = %s"
          % (len(S), prod == ONE, set(S) == fifth,
             any({cls(s * pow(S[0], -1, p)) for s in S} == fifth for _ in [0]), k31))
