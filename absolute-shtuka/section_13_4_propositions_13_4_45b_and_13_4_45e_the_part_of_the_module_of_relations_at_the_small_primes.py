"""At every odd prime p in a range, the part of the module R of Proposition 13.4.44 at the
primes l whose order e modulo which 2 has is at most 24, and the shortest relations that this part gives.

For such l (a prime factor of 2^e - 1, e | f, e <= 24, l not dividing g) the elements of order l of R_l are the
h in F_l^g with prod_j gamma_(w^j)^((M/l) h_j) = 1.  They form an ideal of F_l[x]/(x^g - 2), the sum of the
components at the irreducible factors phi of x^g - 2 with ((x^g - 2)/phi) in it; each test is one product.
Every element found is a relation, and the least number of its binary digits 1 is an upper bound for l(p).
A line CERTIFICATE is printed when that bound is below f/e_max(p); the set of classes is then multiplied out
directly as a check.  Relations that involve a prime l of larger order are not seen by this program.
Usage: python3 -B this.py LOW HIGH
"""
import sys, itertools
from sympy import Poly, symbols
x = symbols("x")
EMAX = 24

def run(p):
    n = (p - 1) // 2; f = 1
    while pow(2, f, p) not in (1, p - 1): f += 1
    g = n // f; M = 2 ** f - 1; MASK = (1 << p) - 1; ONE = MASK ^ 1
    cls = lambda t: min(t % p, p - t % p)
    def rot(a, t):
        t %= p
        return ((a << t) | (a >> (p - t))) & MASK if t else a
    def mul(a, b):
        out = 0; i = 0
        while b:
            if b & 1: out ^= rot(a, i)
            b >>= 1; i += 1
        return out
    def subst(a, s):                       # a(z) -> a(z^s)
        out = 0; i = 0
        while a:
            if a & 1: out |= 1 << (i * s % p)
            a >>= 1; i += 1
        return out
    def power(a, e):
        result = None; k = 0
        while e:
            if e & 1:
                t = subst(a, pow(2, k, p)); result = t if result is None else mul(result, t)
            e >>= 1; k += 1
        return result
    gam = lambda t: (1 << (t % p)) | (1 << ((-t) % p))
    def prod_classes(S):
        a = 1
        for t in S: a = rot(a, t) ^ rot(a, p - t)
        return a
    # e_max
    e_max = max(e for e in range(1, f + 1) if f % e == 0 and
                prod_classes([pow(2, e * k, p) for k in range(f // e)]) == ONE)
    # w
    w = None
    for t in range(2, p):
        if cls(pow(t, g, p)) == 2 and len({cls(pow(t, i, p)) for i in range(n)}) == n:
            w = t; break
    if g == 1 and w is None: w = 2
    comps = []; skipped = []
    for e in range(2, min(f, EMAX) + 1):
        if f % e: continue
        m = 2 ** e - 1; q = 3; ls = []
        while q * q <= m:
            if m % q == 0:
                ls.append(q)
                while m % q == 0: m //= q
            q += 2
        if m > 1: ls.append(m)
        for l in ls:
            if any(pow(2, d, l) == 1 for d in range(1, e)): continue        # order of 2 modulo l is exactly e
            if g % l == 0: skipped.append(l); continue
            Y0 = power(gam(1), M // l)
            Y = [subst(Y0, pow(w, j, p)) for j in range(g)]
            for phi, mult in Poly(x ** g - 2, x, modulus=l).factor_list()[1]:
                h = Poly(x ** g - 2, x, modulus=l).quo(phi)
                co = ([int(c) % l for c in reversed(h.all_coeffs())] + [0] * g)[:g]
                val = None
                for j in range(g):
                    if co[j]:
                        t = power(Y[j], co[j]); val = t if val is None else mul(val, t)
                if val == ONE:
                    v = tuple(co); basis = []
                    for _ in range(phi.degree()):
                        basis.append(v); v = ((2 * v[-1]) % l,) + v[:-1]
                    comps.append((l, e, phi.degree(), basis))
    if not comps: return p, f, g, e_max, None, skipped
    best = None
    def weight_and_vec(parts):              # parts: list of (l, vector mod l)
        h = [0] * g
        for l, v in parts:
            for j in range(g): h[j] = (h[j] + (M // l) * v[j]) % M
        return sum(bin(c).count("1") for c in h), h
    spaces = []
    for l, e, d, basis in comps:
        if l ** d > 300000:
            vecs = [tuple(c * b % l for b in bv) for bv in basis for c in range(1, l)] if l * d <= 300000 else list(basis)
        else:
            vecs = set([tuple([0] * g)])
            for bv in basis:
                vecs = {tuple((s[i] + c * bv[i]) % l for i in range(g)) for s in vecs for c in range(l)}
            vecs = [v for v in vecs if any(v)]
        spaces.append((l, vecs))
    cands = [[(l, v)] for l, vecs in spaces for v in vecs]
    if len(spaces) > 1:
        total = 1
        for l, vecs in spaces: total *= len(vecs) + 1
        if total <= 300000:
            cands = [[(l, v) for (l, vecs), v in zip(spaces, choice) if v is not None]
                     for choice in itertools.product(*[[None] + vecs for l, vecs in spaces])]
            cands = [c for c in cands if c]
    for parts in cands:
        wt, h = weight_and_vec(parts)
        if wt and (best is None or wt < best[0]): best = (wt, h)
    wt, h = best
    S = [cls(pow(2, i, p) * pow(w, j, p)) for j in range(g) for i in range(f) if (h[j] >> i) & 1]
    assert len(set(S)) == wt and prod_classes(S) == ONE, "the set found is not a relation"
    return p, f, g, e_max, (wt, [(l, e, d) for l, e, d, _ in comps]), skipped

def primes(lo, hi):
    return [q for q in range(max(lo, 3), hi + 1) if all(q % d for d in range(2, int(q ** 0.5) + 1))]
if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2]); ncert = nprimes = 0
    for p in primes(lo, hi):
        p, f, g, e_max, found, skipped = run(p); nprimes += 1
        if found:
            wt, comps = found; cert = wt < f // e_max; ncert += cert
            print("p=%d f=%d g=%d e_max=%d f/e_max=%d: components (l, order of 2 mod l, dimension) %s; least digits %d%s%s"
                  % (p, f, g, e_max, f // e_max, comps, wt, "  CERTIFICATE" if cert else "",
                     "  [l | g skipped: %s]" % skipped if skipped else ""), flush=True)
        elif skipped:
            print("p=%d f=%d g=%d: nothing found; l | g skipped: %s" % (p, f, g, skipped), flush=True)
    print("range %d..%d: %d primes, certificates %d" % (lo, hi, nprimes, ncert))
