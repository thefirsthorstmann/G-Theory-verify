#!/usr/bin/env python3
"""27 December 2026.  Two finite checks for one leg bounded by alpha (level 9).
Exact integer arithmetic in Z[z, i], z = 1 for q = 2 and z^2 + z + 1 = 0 for q = 4; its completion at the one prime
(pi), pi = 1 + i, is O = W(F_q)[i], and sigma (z -> z^2, i -> i) is the Witt vector Frobenius.

Pinned, all exact:
 A. For F = diag(pi^2, 1) sigma (this is pi b0 sigma with b0 = diag(pi, 1/pi)): among all lattices L with
    pi^n O^2 <= L <= O^2, in Hermite form L = O (pi^a, c) + O (0, pi^b) with c a sum of Teichmueller digits times
    pi^j, j < b, those with F(L) <= L are exactly the (n + 1)^2 split ones (c = 0).
    q = 2 with n = 8, and q = 4 with n = 6.
 B. At the special point, over F_q: the lattices L with pi L0 <= L <= pi^-1 L0 and the determinant of L0 are the
    R-submodules of order q^2 of R^2, R = O/pi^2 = F_q[t]/t^2.  There are 1 + q + q^2 of them; GL2(R) has two
    orbits, the point t R^2 (the lattice L0) and the q (q + 1) free lines (the open cell); the stabilizer of the
    line R e1 (the lattice Lambda_std) is the group of upper triangular matrices, of order (q^2 - q)^2 q^2.
    q = 2 and q = 4.
"""
import sys
from itertools import product
# ---------- part A: exact arithmetic in Z[z, i]; an element is a tuple of Gaussian integers (re, im), one per power of z
def zero(f): return tuple((0, 0) for _ in range(f))
def gadd(u, v, s=1): return (u[0] + s * v[0], u[1] + s * v[1])
def gmul(u, v): return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])
def add(x, y, s=1): return tuple(gadd(u, v, s) for u, v in zip(x, y))
def mul(x, y):
    if len(x) == 1: return (gmul(x[0], y[0]),)
    (A, B), (C, Dd) = x, y                                # (A + B z)(C + D z), z^2 = -1 - z
    bd = gmul(B, Dd)
    return (gadd(gmul(A, C), bd, -1), gadd(gadd(gmul(A, Dd), gmul(B, C)), bd, -1))
def sig(x):                                               # z -> z^2 = -1 - z, i fixed
    if len(x) == 1: return x
    A, B = x
    return (gadd(A, B, -1), (-B[0], -B[1]))
def divpi(x):                                             # x/(1 + i) = x (1 - i)/2, or None
    out = []
    for (u, v) in x:
        s, d = u + v, v - u
        if s % 2 or d % 2: return None
        out.append((s // 2, d // 2))
    return tuple(out)
def val(x, cap=60):
    if all(g == (0, 0) for g in x): return cap
    k = 0
    while True:
        y = divpi(x)
        if y is None: return k
        x = y; k += 1
def one(f): return ((1, 0),) + tuple((0, 0) for _ in range(f - 1))
def pipow(k, f):
    r = one(f); PI = ((1, 1),) + tuple((0, 0) for _ in range(f - 1))
    for _ in range(k): r = mul(r, PI)
    return r
def teich(f): return [zero(1), one(1)] if f == 1 else [zero(2), one(2), ((0, 0), (1, 0)), ((-1, 0), (-1, 0))]
def partA(f, n):
    T = teich(f); total = stable = split = 0
    PP = [pipow(j, f) for j in range(n + 3)]
    for a in range(n + 1):
        for b in range(n + 1):
            for digits in product(range(len(T)), repeat=b):
                c = zero(f)
                for j, dg in enumerate(digits): c = add(c, mul(T[dg], PP[j]))
                if val(c) < a + b - n: continue           # pi^n e1 must lie in L
                total += 1
                # F(pi^a, c) = (pi^(a+2), sigma(c)) = pi^2 (pi^a, c) + (0, sigma(c) - pi^2 c); F(0, pi^b) = (0, pi^b)
                if val(add(sig(c), mul(PP[2], c), -1)) >= b:
                    stable += 1; split += all(dg == 0 for dg in digits)
    return total, stable, split
# ---------- part B: R = F_q[t]/t^2, an element is (u, v) = u + v t with u, v in F_q (F_4 = {0, 1, w, w + 1} as 0..3)
F4M = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
def fm(q, u, v): return (u * v) % 2 if q == 2 else F4M[u][v]
def fa(u, v): return u ^ v
def rmul(q, x, y): return (fm(q, x[0], y[0]), fa(fm(q, x[0], y[1]), fm(q, x[1], y[0])))
def radd(x, y): return (fa(x[0], y[0]), fa(x[1], y[1]))
def partB(q):
    R = [(u, v) for u in range(q) for v in range(q)]
    V = [(x, y) for x in R for y in R]
    def span(gens):
        S = {((0, 0), (0, 0))}
        for gv in gens:
            S = {(radd(sv[0], rmul(q, r, gv[0])), radd(sv[1], rmul(q, r, gv[1]))) for sv in S for r in R}
        return frozenset(S)
    subs = set()
    for v1 in V:
        s1 = span([v1])
        if len(s1) == q * q: subs.add(s1)
        if len(s1) > q * q: continue
        for v2 in V:
            s2 = span([v1, v2])
            if len(s2) == q * q: subs.add(s2)
    Lstd = span([((1, 0), (0, 0))]); L0 = span([((0, 1), (0, 0)), ((0, 0), (0, 1))])
    units = [r for r in R if r[0] != 0]
    GL = [(a, b, c, d) for a in R for b in R for c in R for d in R
          if radd(rmul(q, a, d), rmul(q, b, c))[0] != 0]  # det = ad - bc = ad + bc in characteristic 2
    def act(g, N):
        a, b, c, d = g
        return frozenset((radd(rmul(q, a, v[0]), rmul(q, b, v[1])), radd(rmul(q, c, v[0]), rmul(q, d, v[1]))) for v in N)
    orbit = set(); stab = []
    for g in GL:
        im = act(g, Lstd); orbit.add(im)
        if im == Lstd: stab.append(g)
    fixed0 = all(act(g, L0) == L0 for g in GL)
    upper = all(g[2] == (0, 0) for g in stab) and len(stab) == len(units) ** 2 * len(R)
    free = {N for N in subs if N != L0}
    return len(subs), len(GL), len(orbit), orbit == free, len(stab), upper, fixed0, L0 in subs
fails = 0
def check(cond, label):
    global fails
    print(("PASS  " if cond else "FAIL  ") + label); fails += not cond
for f, n in ((1, 8), (2, 6)):
    q = 2 ** f
    total, st, sp_ = partA(f, n)
    check(st == sp_ == (n + 1) ** 2, f"A. q = {q}, n = {n}: {total} lattices between pi^n O^2 and O^2; {st} stable under diag(pi^2, 1) sigma, of which {sp_} split; (n + 1)^2 = {(n + 1) ** 2}")
for q in (2, 4):
    ns, ngl, no, eq, nst, upper, fixed0, has0 = partB(q)
    check(ns == 1 + q + q * q and has0, f"B. q = {q}: {ns} lattices in the special fibre; 1 + q + q^2 = {1 + q + q * q}")
    check(ngl == (q * q - 1) * (q * q - q) * q ** 4, f"B. q = {q}: GL2(F_q[t]/t^2) has {ngl} elements")
    check(no == q * (q + 1) and eq and fixed0, f"B. q = {q}: the orbit of Lambda_std is the set of the {no} free lines, q (q + 1) = {q * (q + 1)}; the lattice L0 is fixed")
    check(upper and nst == (q * q - q) ** 2 * q * q and no * nst == ngl, f"B. q = {q}: the stabilizer of Lambda_std is the upper triangular group, of order {nst}; orbit times stabilizer = {no * nst}")
print(f"checks failed: {fails}")
sys.exit(1 if fails else 0)
