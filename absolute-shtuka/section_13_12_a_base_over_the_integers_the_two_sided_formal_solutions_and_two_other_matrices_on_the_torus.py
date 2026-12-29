"""27 December 2026. Two-sided formal series, and two other matrices, named B-3 and B-4 below.

Part A.  For G = F.diag(s^-m, s^m) and phi(s) = eps.s^n, phi(i) = kappa(i), a two-sided formal series
H = sum over all integers e of h_e.s^e with G(s).H(s^r) = H(s).phi(G)(s) is determined by its coefficients with
|e| <= D, D = ceil((|n|+1)m/(r-1)), and these satisfy a closed square linear system: the entries (i, 1) of the
identity at the exponents E with |E + nm| <= D and the entries (i, 2) at the exponents E with |E - nm| <= D.
Every solution of the closed system extends in exactly one way.  Part A computes the nullity of the closed
system (the dimension of the space of two-sided solutions) and compares it with the dimension of the space of
Laurent polynomial solutions with exponents in [-d, d], d >= D + 1, computed as in section_13_12_a_base_over_the_integers_the_solutions_of_bounded_degree_of_the_cocycle_identity_on_the_torus.

Part B.  The same Laurent computation for the two other matrices: G' = F0.[[1, Phi_14(s)],[0,1]].diag(s^-m, s^m) (B-3) and
G = F0.diag(s^-(m+42), s^(m+42)) (B-4), with phi = psi_n.  A Laurent polynomial solution has exponents in
[-C, C], C = (g + g')/(r-1), where [-g, g] and [-g', g'] hold the exponents of G and of phi(G); d >= C is used.
Ranks are computed modulo P = 1000000009 as in section_13_12_a_base_over_the_integers_the_solutions_of_bounded_degree_of_the_cocycle_identity_on_the_torus (nullity 0 modulo P proves nullity 0 over Q(i)).
"""
import itertools
from fractions import Fraction as Fr
import numpy as np

P = 1000000009
I = next(x for x in (pow(g, (P - 1) // 4, P) for g in range(2, 60)) if x * x % P == P - 1)
ZERO, ONE = (Fr(0), Fr(0)), (Fr(1), Fr(0))
EPS = {'1': (Fr(1), Fr(0)), '-1': (Fr(-1), Fr(0)), 'i': (Fr(0), Fr(1)), '-i': (Fr(0), Fr(-1))}
def gmul(x, y): return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])
def gconj(x): return (x[0], -x[1])
def gpow(x, n):
    if n < 0: x, n = gconj(x), -n
    y = ONE
    for _ in range(n): y = gmul(y, x)
    return y
def gmod(x):
    a, b = x
    return (a.numerator * pow(a.denominator, P - 2, P) + b.numerator * pow(b.denominator, P - 2, P) * I) % P
def turn(a0, b, c, d):
    h = Fr(1, 2)
    return [[(h * a0, h * d), (h * c, h * b)], [(-h * c, h * b), (h * a0, -h * d)]]
def clean(M): return {k: v for k, v in M.items() if v != ZERO}
def Gmat(F, m): return clean({(i, l, (-m if l == 0 else m)): F[i][l] for i in (0, 1) for l in (0, 1)})
def mmul(A, B):
    C = {}
    for (i, l, e), x in A.items():
        for (l2, j, f), y in B.items():
            if l == l2:
                z = gmul(x, y); o = C.get((i, j, e + f), ZERO); C[(i, j, e + f)] = (o[0] + z[0], o[1] + z[1])
    return clean(C)
def phi(M, kname, eps, n):
    k = (lambda x: x) if kname == 'id' else gconj
    return clean({(i, j, n * e): gmul(k(x), gpow(EPS[eps], e)) for (i, j, e), x in M.items()})
def psi(M, r): return {(i, j, r * e): x for (i, j, e), x in M.items()}

def rank_mod(M):
    M = M % P; rows, cols = M.shape; rk = 0
    for c in range(cols):
        nz = np.nonzero(M[rk:, c])[0]
        if len(nz) == 0: continue
        pv = rk + int(nz[0])
        if pv != rk: M[[rk, pv]] = M[[pv, rk]]
        M[rk] = (M[rk] * pow(int(M[rk, c]), P - 2, P)) % P
        f = M[rk + 1:, c].copy(); nzr = np.nonzero(f)[0]
        if len(nzr): M[rk + 1 + nzr] = (M[rk + 1 + nzr] - np.outer(f[nzr], M[rk]) % P) % P
        rk += 1
        if rk == rows: break
    return rk

def nullity(G, Gsrc, r, d, keep=None):
    """dimension of {H with exponents in [-d, d] : G(s).H(s^r) = H(s).Gsrc(s)}; keep filters the equations."""
    w = 2 * d + 1
    idx = lambda l, j, e: (2 * l + j) * w + (e + d)
    rows = {}
    def add(key, col, val):
        if keep is None or keep(key):
            rows.setdefault(key, {}); rows[key][col] = (rows[key].get(col, 0) + val) % P
    for e in range(-d, d + 1):
        for (i, l, g), x in G.items():
            for j in (0, 1): add((i, j, r * e + g), idx(l, j, e), gmod(x))
        for (l, j, g), x in Gsrc.items():
            for i in (0, 1): add((i, j, e + g), idx(i, l, e), -gmod(x))
    A = np.zeros((max(1, len(rows)), 4 * w), dtype=np.int64)
    for a_, row in enumerate(rows.values()):
        for col, val in row.items(): A[a_, col] = val
    return 4 * w - rank_mod(A), len(rows)

TURNS = [turn(1, b, c, d) for b, c, d in itertools.product((1, -1), repeat=3)]
F0 = turn(-1, -1, -1, -1)
NS = [-9, -5, -3, -2, -1, 0, 1, 2, 3, 5, 7, 9, 11, 13, 25]
print("Part A: two-sided formal solutions (closed core system) against Laurent polynomial solutions")
cases = diff = notsquare = 0; tally = {}
for r in (3, 5):
    for m in (1, 2, 3):
        for kname in ('id', 'conj'):
            for eps in [e for e in EPS if gpow(EPS[e], r - 1) == ONE]:
                for n in NS:
                    D = -(-(abs(n) + 1) * m // (r - 1)); mp = n * m
                    keep = lambda key: abs(key[2] + mp) <= D if key[1] == 0 else abs(key[2] - mp) <= D
                    for F in TURNS + [F0]:
                        G = Gmat(F, m); Gs = phi(G, kname, eps, n)
                        two, nrows = nullity(G, Gs, r, D, keep)
                        lau, _ = nullity(G, Gs, r, D + 1)
                        cases += 1; notsquare += (nrows != 4 * (2 * D + 1))
                        tally[(two, lau)] = tally.get((two, lau), 0) + 1
                        if two != lau:
                            diff += 1; print("  DIFFERENT r,m,kappa,eps,n:", r, m, kname, eps, n, "two-sided", two, "Laurent", lau)
print("cases", cases, " closed systems that are not square", notsquare, " cases with different dimensions", diff)
print("tally of (two-sided dimension, Laurent dimension):", sorted(tally.items()))

print("Part B: the rivals, phi = psi_n, Laurent polynomial solutions with exponents in [-d, d], d >= C")
PHI14 = {(0, 1, e): (Fr((-1) ** e), Fr(0)) for e in range(7)}
PHI14.update({(0, 0, 0): ONE, (1, 1, 0): ONE})
F0m = clean({(i, l, 0): F0[i][l] for i in (0, 1) for l in (0, 1)})
for r in (3, 5):
    for m in (1, 2, 4, 5):
        E = clean({(0, 0, -m): ONE, (1, 1, m): ONE})
        G3 = mmul(mmul(F0m, PHI14), E); out = []
        for n in ((1, 2, 3, 5, 7, 9) if r == 3 else (1, 2, 3, 5, 7, 11, 25)):
            Gs = psi(G3, n); g = max(abs(e) for (_, _, e) in G3); gs = max(abs(e) for (_, _, e) in Gs)
            d = -(-(g + gs) // (r - 1)); out.append("%d:%d(d=%d)" % (n, nullity(G3, Gs, r, d)[0], d))
        print("B-3  r=%d m=%d  n:dimension  " % (r, m) + " ".join(out))
for r in (3, 5):
    for m in (43, 44):
        G4 = Gmat(F0, m); out = []
        for n in ((1, 2, 3) if r == 3 else (1, 2, 3, 5)):
            d = -(-(n + 1) * m // (r - 1)); out.append("%d:%d(d=%d)" % (n, nullity(G4, psi(G4, n), r, d)[0], d))
        print("B-4  r=%d m=%d  n:dimension  " % (r, m) + " ".join(out))
