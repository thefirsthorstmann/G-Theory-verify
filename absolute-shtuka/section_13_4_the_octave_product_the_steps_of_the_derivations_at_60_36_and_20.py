"""28 December 2026 (UTC). The steps of the proofs of Propositions 13.4.43g and 13.4.43h, checked exactly on
all 64 sign data (run after the registered test; it checks the written proofs, it is not part of the test).
 (A) n = 15, the class 1 on R and 4 on R', for R = {1,3,5}, {1,2,3}, {1,2,4}: the residue of the monomial
     X^(3-2i) Y^(3-2j) is -2(i + 4j); A~(u) = c(u) - c(u3) - c(u5) + 1 + prod(delta) are the coordinates of F in the
     basis of the primitive fifteenth roots; closing (decided by the automorphisms, exactly) holds exactly when
     A~ = mu chi for a real character chi; the counts left by each equation of the proof; the solutions.
 (B) n = 9, the classes (1,1,1,1,1,2): closing holds exactly when c(1,0) = prod(delta) and c(4,0) + c(2,1) =
     prod(delta); the formulas with g, G, N; the values A(3).
 (C) n = 5, the classes (1,1,1,1,1,1): closing holds exactly when prod(delta) = +1 and e2 = 1 + e1, or e3 = 0 and
     e2 = -(1 + e1); the formula for e2; the solutions with e3 and F."""
from itertools import product
from collections import Counter
from math import gcd
import numpy as np
EDGES = [(k, (k + 1) % 6) for k in range(6)]
SUB = [tuple(k for k in range(6) if (m >> k) & 1) for m in range(64)]
DATA = list(product((1, -1), repeat=6))
def sgn(J, d):
    s = 1
    for k in J: s *= d[k]
    for a, b in EDGES:
        if a in J and b in J: s = -s
    return s
def show(d): return "".join("+" if x == 1 else "-" for x in d)
def tail(d): return {(1, 1): "I", (-1, 1): "Ga", (1, -1): "Gb", (-1, -1): "Gc"}[(d[0] * d[2] * d[4], d[1] * d[3] * d[5])]
def phi_coords(n):                           # row r = coordinates of x^r modulo Phi_n, for n = 5, 9, 15
    phi = {5: [1, 1, 1, 1, 1], 9: [1, 0, 0, 1, 0, 0, 1], 15: [1, -1, 0, 1, -1, 1, 0, -1, 1]}[n]
    deg = len(phi) - 1; rows = []; cur = [1] + [0] * (deg - 1)
    for r in range(n):
        rows.append(cur[:]); top = cur[-1]; cur = [0] + cur[:-1]
        for j in range(deg): cur[j] -= top * phi[j]
    return np.array(rows, dtype=np.int64)
def A_of(t, d, n):
    A = [0] * n
    for J in SUB: A[sum(-t[k] if k in J else t[k] for k in range(6)) % n] += sgn(J, d)
    return A
def closes(A, n, RED):
    x = np.array(A) @ RED
    for u in range(1, n):
        if gcd(u, n) == 1:
            xu = np.array([A[(pow(u, -1, n) * r) % n] for r in range(n)]) @ RED
            if not ((xu == x).all() or (xu == -x).all()): return False
    return True
RED15, RED9, RED5 = phi_coords(15), phi_coords(9), phi_coords(5)
ok = True
print("(A) n = 15")
chi3 = lambda u: 1 if u % 3 == 1 else -1
chi5 = lambda u: 1 if u % 5 in (1, 4) else -1
CH = {"1": lambda u: 1, "chi5": chi5, "chi3": chi3, "chi3chi5": lambda u: chi3(u) * chi5(u)}
UN = [1, 2, 4, 7, 8, 11, 13, 14]
for name, R in (("odd places", (0, 2, 4)), ("three consecutive", (0, 1, 2)), ("edge and one apart", (0, 1, 3))):
    Rp = tuple(k for k in range(6) if k not in R); t = [1 if k in R else 4 for k in range(6)]
    left_plus = 0; sols = []; left_minus = []
    for d in DATA:
        pi = int(np.prod(d)); c = {}
        for J in SUB:
            key = (sum(1 for k in J if k in R), sum(1 for k in J if k in Rp)); c[key] = c.get(key, 0) + sgn(J, d)
        ck = [0] * 16
        for (i, j), v in c.items(): ck[i + 4 * j] = v
        A = A_of(t, d, 15)
        ok &= all(A[(-2 * k) % 15] == ck[k] for k in range(1, 15)) and A[0] == ck[0] + ck[15] == 1 + pi
        ok &= all(ck[15 - k] == pi * ck[k] for k in range(16)) and c[(3, 1)] == pi * c[(0, 2)]
        At = {u: ck[u] - ck[[x for x in (5, 10) if x % 3 == u % 3][0]] - ck[[x for x in (3, 6, 9, 12) if x % 5 == u % 5][0]] + 1 + pi for u in UN}
        # A~ gives the coordinates of F in the primitive roots: compare sum_u A~(u) eta^u with F, eta = zeta^(-2)
        lhs = sum(At[u] * RED15[(-2 * u) % 15] for u in UN); rhs = np.array(A) @ RED15; ok &= bool((lhs == rhs).all())
        fits = [(nm, At[1]) for nm, ch in CH.items() if ch(14) == pi and all(At[u] == At[1] * ch(u) for u in UN)]
        ok &= (len(fits) > 0) == closes(A, 15, RED15)
        r1, r2, r3, s1, s2, m, q = c[(1, 0)], c[(2, 0)], c[(3, 0)], c[(0, 1)], c[(0, 2)], c[(1, 1)], c[(2, 1)]
        if pi == 1 and r1 == s1 and r2 == s2:
            left_plus += 1
            e1 = (r1 - q == r2 - r3); e2 = (r1 - q + r2 - r3 == 2 * m - 4)
            ok &= (e1 or e2) == (len(fits) > 0)
            if e1 or e2: sols.append((show(d), "first" if e1 else "second", fits[0][1], m, tail(d)))
        elif pi == 1: ok &= not fits
        if pi == -1 and 2 * q == r1 - s1: left_minus.append((show(d), (At[1], At[2], At[7]), bool(fits)))
        elif pi == -1: ok &= not fits
    print("  R = %s: prod = +1 and the two equations leave %d sign data; solutions (signs, equation, mu, m, tail): %s" % (name, left_plus, sols))
    print("     prod = -1 and 2q = rho1 - sigma1 leave: (signs, (A~(1), A~(2), A~(7)), closes):", left_minus)
print("(B) n = 9, classes (1,1,1,1,1,2)")
t = [1, 1, 1, 1, 1, 2]; solsB = []
for d in DATA:
    pi = int(np.prod(d)); c = {}
    for J in SUB:
        key = (sum(1 for k in J if k < 5), 1 if 5 in J else 0); c[key] = c.get(key, 0) + sgn(J, d)
    A = A_of(t, d, 9)
    ok &= A == [0, c[(3, 0)] + c[(1, 1)], c[(5, 1)], c[(2, 0)] + c[(0, 1)], c[(4, 1)], c[(1, 0)], c[(5, 0)] + c[(3, 1)], 1, c[(4, 0)] + c[(2, 1)]]
    cond = c[(1, 0)] == pi and c[(4, 0)] + c[(2, 1)] == pi
    ok &= cond == closes(A, 9, RED9)
    g = (-d[0], d[1], d[2], d[3], -d[4]); G = sum(g); N = sum(g[x] * g[x + 1] for x in range(4)); pg = int(np.prod(g))
    ok &= c[(4, 0)] == pg * G
    if d[5] == 1: ok &= c[(2, 1)] == (G * G - 5) // 2 - 2 * N
    if cond: solsB.append((show(d), "A(3) = %d" % A[3], "F^2 = %d" % (A[3] ** 2 if pi == 1 else -3 * A[3] ** 2), tail(d)))
print("  closing sign data:", solsB)
print("(C) n = 5, classes (1,1,1,1,1,1)")
t = [1] * 6; solsC = Counter()
for d in DATA:
    pi = int(np.prod(d)); e = [0] * 7
    for J in SUB: e[len(J)] += sgn(J, d)
    A = A_of(t, d, 5); s = sum(d); N = sum(d[k] * d[(k + 1) % 6] for k in range(6))
    ok &= A == [e[3], e[0] + e[5], e[2], e[4], e[1] + e[6]] and e[2] == (s * s - 6) // 2 - 2 * N
    cond = pi == 1 and (e[2] == 1 + e[1] or (e[3] == 0 and e[2] == -(1 + e[1])))
    ok &= cond == closes(A, 5, RED5)
    if cond:
        minus = [k for k in range(6) if d[k] == -1]; dist = min((minus[1] - minus[0]) % 6, (minus[0] - minus[1]) % 6) if len(minus) == 2 else None
        solsC[("signs -1: %d" % len(minus), "distance %s" % dist, "e3 = %d" % e[3], "F = %d" % (e[3] - 1 - e[1]), tail(d))] += 1
print("  closing sign data:", dict(solsC))
print("every identity and every equivalence of the three parts holds on all sign data:", ok)
