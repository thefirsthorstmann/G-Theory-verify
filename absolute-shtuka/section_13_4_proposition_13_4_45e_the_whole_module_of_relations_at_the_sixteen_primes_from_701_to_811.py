"""The whole module R of Proposition 13.4.44 at the sixteen primes from 701 to 811, with
97, 229, 617, 821 and 1051 as controls (their modules are known: the paragraph after Proposition 13.4.45
for 97, 229 and 617; section_13_4_proposition_13_4_45b_at_821_the_relations_of_205_classes_and_the_module_of_relations and section_13_4_proposition_13_4_45c_at_1051_the_module_of_relations_and_the_shortest_length for 821 and 1051).

At a prime p: f, g, M = 2^f - 1, e_max(p) by the products over the orbits of t -> 2^e t for every divisor e of f;
the complete factorisation of M from the cyclotomic parts Phi_d(2), d | f (sympy.factorint; the product is
checked; the factors above 2^64 are prime by sympy's Baillie-PSW test only, and are listed).  For each prime
power l^a exactly dividing M, the part R_l = { (M/l^a) h : h in (Z/l^a)^g, prod_j gamma_(w^j)^((M/l^a) h_j) = 1 }:
  - if a = 1 and l does not divide g: R_l is the sum of the components of F_l[x]/(x^g - 2) at the irreducible
    factors phi with ((x^g - 2)/phi) in R_l (one product each);
  - otherwise (l^2 | M or l | g): every h in (Z/l^a)^g is tested, if there are at most 300000 of them.
Then every sum of elements of the parts is formed (if at most 300000) and its binary digits counted; the least
number is compared with f/e_max(p); the set of classes of a least element is multiplied out as a check.
A prime at which a step exceeds its bound, or the factorisation its time, is reported as not decided.
Usage: python3 -B this.py           all primes, each in its own process with a limit of 300 s, six at a time
       python3 -B this.py --one p   one prime
"""
import sys, subprocess, itertools, time
LIMIT = 300000; SECONDS = 300
CONTROLS = [97, 229, 617, 821, 1051]
SIXTEEN = [q for q in range(701, 812) if all(q % d for d in range(2, int(q ** 0.5) + 1))]

def one(p):
    from sympy import factorint, isprime, Poly, symbols, cyclotomic_poly
    x = symbols("x"); t0 = time.time()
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
    def subst(a, s):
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
    divs = [e for e in range(1, f + 1) if f % e == 0]
    e_max = max(e for e in divs if prod_classes([pow(2, e * k, p) for k in range(f // e)]) == ONE)
    w = 2 if g == 1 else next(t for t in range(2, p) if cls(pow(t, g, p)) == 2 and len({cls(pow(t, i, p)) for i in range(n)}) == n)
    fac = {}
    for d in divs:
        v = int(cyclotomic_poly(d, x).subs(x, 2))
        if v > 1:
            for l, a in factorint(v).items(): fac[l] = fac.get(l, 0) + a
    prod = 1
    for l, a in fac.items(): prod *= l ** a
    assert prod == M and all(isprime(l) for l in fac)
    big = sorted(l for l in fac if l >= 2 ** 64)
    G = [gam(pow(w, j, p)) for j in range(g)]
    parts = {}; notes = []; decided = True
    for l, a in sorted(fac.items()):
        q = l ** a; unit = M // q
        Y = [power(G[j], unit) for j in range(g)]
        sols = []
        if a == 1 and g % l != 0:
            P = Poly(x ** g - 2, x, modulus=l)
            for phi, mult in P.factor_list()[1]:
                assert mult == 1
                h = P.quo(phi)
                co = ([int(c) % l for c in reversed(h.all_coeffs())] + [0] * g)[:g]
                val = None
                for j in range(g):
                    if co[j]:
                        t = power(Y[j], co[j]); val = t if val is None else mul(val, t)
                if val == ONE:
                    d = phi.degree()
                    if l ** d > LIMIT:
                        decided = False; notes.append("component of dimension %d at l=%d not enumerated" % (d, l)); continue
                    v = tuple(co); basis = []
                    for _ in range(d):
                        basis.append(v); v = ((2 * v[-1]) % l,) + v[:-1]
                    vecs = {tuple([0] * g)}
                    for bv in basis:
                        vecs = {tuple((s[i] + c * bv[i]) % l for i in range(g)) for s in vecs for c in range(l)}
                    assert len(vecs) == l ** d
                    sols = [tuple((s[i] + u[i]) % l for i in range(g)) for s in (sols or [tuple([0] * g)]) for u in vecs]
            sols = sorted(set(s for s in sols if any(s)))
        else:
            if q ** g > LIMIT:
                decided = False; notes.append("l=%d^%d (l^2 | M or l | g): %d^%d vectors, not tested" % (l, a, q, g)); continue
            T = []
            for j in range(g):
                row = [None, Y[j]]
                for c in range(2, q): row.append(mul(row[-1], Y[j]))
                T.append(row)
            def rec(j, acc, h):
                if j == g:
                    if acc == ONE and any(h): sols.append(tuple(h))
                    return
                for c in range(q):
                    nxt = acc if c == 0 else (T[j][c] if acc is None else mul(acc, T[j][c]))
                    rec(j + 1, nxt, h + [c])
            rec(0, None, [])
            notes.append("l=%d^%d by a test of every vector" % (l, a))
        if sols: parts[(l, a)] = [tuple((unit * c) % M for c in s) for s in sols]
    size = 1
    for k in parts: size *= len(parts[k]) + 1
    head = "p=%d f=%d g=%d e_max=%d f/e_max=%d; M has %d prime factors, %d above 2^64 (Baillie-PSW only)%s" % (
        p, f, g, e_max, f // e_max, len(fac), len(big), "; M not squarefree at %s" % sorted(l for l in fac if fac[l] > 1) if any(a > 1 for a in fac.values()) else "")
    if not decided or size > LIMIT:
        print("%s; NOT DECIDED: %s; parts found %s; %.0f s" % (head, "; ".join(notes) or "module too large to enumerate", {k: len(v) + 1 for k, v in parts.items()}, time.time() - t0)); return
    best = None
    for choice in itertools.product(*[[None] + parts[k] for k in parts]):
        h = [0] * g
        for v in choice:
            if v is not None: h = [(h[j] + v[j]) % M for j in range(g)]
        wt = sum(bin(c).count("1") for c in h)
        if wt and (best is None or wt < best[0]): best = (wt, h)
    if best:
        wt, h = best
        S = [cls(pow(2, i, p) * pow(w, j, p)) for j in range(g) for i in range(f) if (h[j] >> i) & 1]
        assert len(set(S)) == wt and prod_classes(S) == ONE
    ell = min(f, best[0]) if best else f
    print("%s; R has %d elements, parts (l, a): elements %s; least digits %s; l(p) = %d; %s%s; %.0f s" % (
        head, size, {k: len(v) + 1 for k, v in parts.items()}, best[0] if best else "none", ell,
        "ATTAINED by a single relative norm" if ell == f // e_max else "NOT ATTAINED by a single relative norm",
        "; " + "; ".join(notes) if notes else "", time.time() - t0))

if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--one":
        one(int(sys.argv[2])); sys.exit(0)
    from concurrent.futures import ThreadPoolExecutor
    def job(p):
        try:
            r = subprocess.run([sys.executable, "-B", sys.argv[0], "--one", str(p)], capture_output=True, text=True, timeout=SECONDS)
            return p, (r.stdout.strip() or "p=%d: no output; exit %d; %s" % (p, r.returncode, r.stderr.strip()[-300:]))
        except subprocess.TimeoutExpired:
            return p, "p=%d: NOT DECIDED: not completed in %d s (the factorisation of 2^f - 1)" % (p, SECONDS)
    assert len(SIXTEEN) == 16
    results = {}
    with ThreadPoolExecutor(max_workers=6) as ex:
        for p, line in ex.map(job, CONTROLS + SIXTEEN):
            results[p] = line; print(line, flush=True)
    und = [p for p in SIXTEEN if "NOT DECIDED" in results[p] or "no output" in results[p]]
    bad = [p for p in SIXTEEN if "NOT ATTAINED" in results[p]]
    print("the sixteen primes:", SIXTEEN)
    print("not attained among the sixteen:", bad, "; not decided:", und)
