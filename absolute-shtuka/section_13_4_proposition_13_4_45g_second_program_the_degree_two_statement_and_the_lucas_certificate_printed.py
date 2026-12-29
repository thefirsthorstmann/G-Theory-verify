"""Two checks that repeat earlier ones by another route.

(A) The primality of q = 535347624791488552837151, the largest prime factor of 2^175 - 1, as a printed Lucas
    certificate: the complete factorisation of q - 1, a base a with a^(q-1) = 1 and a^((q-1)/r) != 1 (mod q)
    for every prime r | q - 1, and the same recursively for every prime factor above 10^6 (those below 10^6
    are checked by trial division here, without sympy).
(B) Proposition 13.4.45g (i) and (ii) by the primal route: for each placement t the space of the polynomials of
    degree <= D in the six bits that vanish on S(t) is computed as a null space (coefficient vectors over
    F_2), and every point outside S(t) is tested against a basis of it.  section_13_4_proposition_13_4_45g_the_least_degree_of_the_equations_in_the_six_bits used the dual route (spans of
    evaluation vectors).  The closing pairs are recomputed here with a transfer-matrix form of the class sums:
    A(r) is the trace of the product of the six matrices [[x^t, x^t], [d x^(-t), -d x^(-t)]], entries
    polynomials in x modulo x^p - 1, which is a different arithmetic from the sum over the 64 sets.
"""
import itertools
from sympy import factorint

def trial_prime(m):
    if m < 2: return False
    i = 2
    while i * i <= m:
        if m % i == 0: return False
        i += 1
    return True
def certificate(q, depth=0):
    pad = "   " * depth
    if q < 10 ** 6:
        ok = trial_prime(q); print("%s%d: prime by trial division: %s" % (pad, q, ok)); return ok
    fac = factorint(q - 1)
    prod = 1
    for r, a in fac.items(): prod *= r ** a
    assert prod == q - 1
    print("%s%d - 1 = %s" % (pad, q, " * ".join("%d^%d" % (r, a) if a > 1 else str(r) for r, a in sorted(fac.items()))))
    if not all(certificate(r, depth + 1) for r in sorted(fac)): return False
    for a in range(2, 500):
        if pow(a, q - 1, q) == 1 and all(pow(a, (q - 1) // r, q) != 1 for r in fac):
            print("%sbase %d: a^(q-1) = 1 and a^((q-1)/r) != 1 for every prime r | q - 1: %d is prime" % (pad, a, q))
            return True
    return False
print("(A)", certificate(535347624791488552837151))

# (B)
def padd(u, v, p): return [(a + b) for a, b in zip(u, v)]
def pshift(u, s, p, sign=1):
    out = [0] * p
    for i, a in enumerate(u):
        if a: out[(i + s) % p] += sign * a
    return out
def class_sums_transfer(p, t, b):
    one = [1] + [0] * (p - 1); zero = [0] * p
    M = [[one, zero], [zero, one]]
    for k in range(6):
        d = -1 if (b >> k) & 1 else 1
        # multiply M on the right by [[x^t, x^t], [d x^-t, -d x^-t]]
        N = [[None, None], [None, None]]
        for i in range(2):
            a0 = pshift(M[i][0], t[k], p); a1 = pshift(M[i][1], -t[k], p, d)
            N[i][0] = padd(a0, a1, p)
            N[i][1] = padd(a0, [-y for y in a1], p)
        M = N
    return padd(M[0][0], M[1][1], p)
POP = [bin(x).count("1") for x in range(64)]
def closes(p, t, b):
    A = class_sums_transfer(p, t, b)
    G = (POP[b & 0b010101] & 1, POP[b & 0b101010] & 1)
    if G in ((0, 0), (1, 1)) and all((A[r] - A[1]) % 16 == 0 for r in range(1, p)): return True
    if (G == (1, 1) and p % 4 == 1) or (G in ((1, 0), (0, 1)) and p % 4 == 3):
        leg = lambda r: 1 if pow(r, (p - 1) // 2, p) == 1 else -1
        return all((A[r] - A[0] - leg(r) * (A[1] - A[0])) % 16 == 0 for r in range(1, p))
    return False
def gamma_one(p, t):
    mask = (1 << p) - 1; a = 1
    for x in t: a = (((a << x) | (a >> (p - x))) ^ ((a << (p - x)) | (a >> x))) & mask
    return a == mask ^ 1
def vanishing_basis(X, D):
    mono = [m for m in range(64) if POP[m] <= D]
    rows = [sum(1 << i for i, m in enumerate(mono) if m & x == m) for x in X]   # one equation per point
    # null space of the rows over F_2 by elimination on columns
    n = len(mono); piv = {}
    for r in rows:
        for c in sorted(piv, reverse=True):
            if (r >> c) & 1: r ^= piv[c]
        if r: piv[r.bit_length() - 1] = r
    free = [c for c in range(n) if c not in piv]; basis = []
    for fcol in free:
        v = 1 << fcol
        for c in sorted(piv):                 # back-substitute from the lowest pivot upward
            row = piv[c]
            if POP64(row & v & ~(1 << c)) & 1: v |= 1 << c
        basis.append(v)
    return mono, basis
def POP64(x): return bin(x).count("1")
def cut_out_primal(X, D):
    mono, basis = vanishing_basis(X, D); Xs = set(X)
    val = lambda poly, y: POP64(sum(1 << i for i, m in enumerate(mono) if m & y == m) & poly) & 1
    assert all(val(poly, x) == 0 for poly in basis for x in X)
    return all(any(val(poly, y) for poly in basis) for y in range(64) if y not in Xs)
res = {}
for p in (5, 7, 11, 13, 17):
    n = (p - 1) // 2; c2 = c1 = tot = npl = 0
    for t in itertools.product(range(1, n + 1), repeat=6):
        if not gamma_one(p, t): continue
        X = [b for b in range(64) if closes(p, t, b)]
        if not X: continue
        npl += 1; tot += len(X); c2 += cut_out_primal(X, 2); c1 += cut_out_primal(X, 1)
    res[p] = (npl, tot, c2, c1)
    print("(B) p=%d: placements with closing sign data %d, closing pairs %d, cut out in degree <= 2 at %d, affine at %d" % (p, npl, tot, c2, c1), flush=True)
exp = {5: (22, 298, 22, 0), 7: (90, 288, 90, 42), 11: (60, 60, 60, 60), 13: (216, 228, 216, 216), 17: (48, 96, 48, 48)}
print("RESULT (B):", "PASS" if res == exp else "FAIL")
