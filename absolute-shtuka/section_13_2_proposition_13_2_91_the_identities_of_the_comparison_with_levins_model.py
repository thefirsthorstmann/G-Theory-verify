"""Checks for Proposition 13.2.91 (Levin's models and the two-legged model M), 27 December 2026.

Pinned, all exact:
- (a) Q(u) = u^2 - 2u + 2 is (u - pi)(u - pibar) for pi = 1 + i, pibar = 1 - i, and pi * pibar = 2.
- (b) (pi - T)(pibar - T) = Q(T): the norm of the primitive element pi - [w] is Q([w]).
- (c) (c + pi v)(c + pibar vbar) = c^2 + 2 (c (v0 - v1) + v vbar) for v = v0 + v1 i:
      the norm of a primitive element of degree one is primitive of degree one over Z_2.
      The first version of this program and of the proof stated the cross term as
      2 c (v0 + v1), the trace of pi vbar; the cross term is the trace of pi v, which is
      2 c (v0 - v1). Corrected after the first run.
- (d) pibar - pi = -2i: the two conjugate legs are distinct where 2 is invertible.
- (e) For O/m^4 with O = F_2[[u]] and with O = Z_2[i], the submodules of index 16 of (O/m^4)^2
      number 31, and by the least k with m^k (O/m^4)^2 inside the submodule they number
      24 (k = 4), 6 (k = 3), 1 (k = 2): the strata (2,-2), (1,-1), (0,0) at q = 2 in both rings.
- (f) The Hermite forms [[w^a, beta], [0, w^-a]], -2 <= a <= 2, beta in w^-2 O / w^a O, number
      (q+1) q^3, (q+1) q and 1 by relative position, for q = 2, 4, 8 (digit enumeration).
"""
import itertools
import sympy as sp

ok = True
def report(tag, cond, text):
    global ok
    ok = ok and bool(cond)
    print(f"({tag}) {'holds' if cond else 'FAILS'}: {text}")

u, T, c, v0, v1 = sp.symbols('u T c v0 v1')
pi, pib = 1 + sp.I, 1 - sp.I
Q = lambda x: x**2 - 2*x + 2
report('a', sp.expand((u - pi)*(u - pib) - Q(u)) == 0 and sp.expand(pi*pib) == 2 and sp.expand(Q(pi)) == 0,
       "Q(u) = (u - pi)(u - pibar), pi pibar = 2, Q(pi) = 0")
report('b', sp.expand((pi - T)*(pib - T) - Q(T)) == 0, "(pi - T)(pibar - T) = Q(T)")
v, vb = v0 + v1*sp.I, v0 - v1*sp.I
lhs = sp.expand((c + pi*v)*(c + pib*vb))
rhs = sp.expand(c**2 + 2*(c*(v0 - v1) + v*vb))
report('c', sp.expand(lhs - rhs) == 0 and sp.expand(pi*v + pib*vb - 2*(v0 - v1)) == 0, "norm of c + pi v is c^2 + 2 (c (v0 - v1) + v vbar), and pi v + pibar vbar = 2 (v0 - v1)")
report('d', sp.expand(pib - pi + 2*sp.I) == 0, "pibar - pi = -2i")

# (e) the two rings O/m^4, elements coded 0..15
class F2u:                       # F_2[u]/u^4, bit j = coefficient of u^j
    name = "F_2[u]/u^4"
    unif = 0b0010
    @staticmethod
    def add(x, y): return x ^ y
    @staticmethod
    def mul(x, y):
        r = 0
        for j in range(4):
            if (y >> j) & 1:
                r ^= (x << j)
        return r & 0b1111
class Zi4:                       # Z[i]/(4) = Z[i]/(pi^4), x = a + 4 b for a + b i
    name = "Z[i]/(pi^4)"
    unif = 1 + 4*1
    @staticmethod
    def add(x, y): return ((x % 4 + y % 4) % 4) + 4*((x//4 + y//4) % 4)
    @staticmethod
    def mul(x, y):
        a, b, cc, d = x % 4, x//4, y % 4, y//4
        return ((a*cc - b*d) % 4) + 4*((a*d + b*cc) % 4)

def strata(R):
    els = range(16)
    M = [(x, y) for x in els for y in els]
    addv = lambda m, n: (R.add(m[0], n[0]), R.add(m[1], n[1]))
    cyc = set()
    for m in M:
        cyc.add(frozenset((R.mul(r, m[0]), R.mul(r, m[1])) for r in els))
    subs = set()
    cyc = list(cyc)
    for A in cyc:
        for B in cyc:
            subs.add(frozenset(addv(m, n) for m in A for n in B))
    idx16 = [S for S in subs if len(S) == 16]
    pw = [1]
    for _ in range(4):
        pw.append(R.mul(pw[-1], R.unif))
    counts = {}
    for S in idx16:
        k = min(k for k in range(5) if all((R.mul(pw[k], m[0]), R.mul(pw[k], m[1])) in S for m in M))
        counts[k] = counts.get(k, 0) + 1
    return len(subs), len(idx16), counts

for R in (F2u, Zi4):
    assert R.mul(R.mul(R.unif, R.unif), R.mul(R.unif, R.unif)) == 0     # the uniformizer has fourth power 0
    total, n16, counts = strata(R)
    report('e', n16 == 31 and counts == {4: 24, 3: 6, 2: 1},
           f"{R.name}: {total} submodules of (O/m^4)^2 in all, {n16} of index 16, by least k: {dict(sorted(counts.items()))}")

# (f) Hermite forms by relative position; beta is a digit vector for the valuations -2 .. a-1
for q in (2, 4, 8):
    counts = {0: 0, 1: 0, 2: 0}
    for a in range(-2, 3):
        for digits in itertools.product(range(q), repeat=a + 2):
            val = next((j - 2 for j, dgt in enumerate(digits) if dgt != 0), None)   # valuation of beta, None if 0
            least = min([a, -a] + ([val] if val is not None else []))
            counts[-least] += 1
    report('f', counts == {2: (q + 1)*q**3, 1: (q + 1)*q, 0: 1},
           f"q = {q}: positions (2,-2), (1,-1), (0,0) have {counts[2]}, {counts[1]}, {counts[0]} forms; total {sum(counts.values())}")

print("ALL HOLD" if ok else "SOME FAIL")
raise SystemExit(0 if ok else 1)
