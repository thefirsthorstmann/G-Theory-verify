"""27 December 2026. Two-sided formal series for exponents and units of the walk itself.

For G = F.diag(s^-m, s^m), F one of nine third turns (the eight with a0 = +1, and F0), the exponents
r = 5, 47, 59, 101, 131 (the classes 5, 47, 59, 101 modulo 126 of Theorem 13.5.1, and 131 = 5 + 126), the units
m = 1, 2, 4, 5, 8, 10, 11, 13 (prime to 21) and phi = psi_q, the program computes
  (a) the dimension of the space of two-sided formal series H with G(s).H(s^r) = H(s).G(s^q), as the nullity of
      the closed square system on the coefficients with |e| <= D, D = ceil((q+1)m/(r-1)) (Proposition 13.12.11(iv));
  (b) the dimension of the space of Laurent polynomial solutions with exponents in [-(D+1), D+1].
q runs over 2, 3, 7, 11, 13 (not powers of r: expected 0 and 0) and over the controls q = 1 and q = r (expected 1
and 1: the identity and G).  Ranks modulo P = 1000000009 as in section_13_12_a_base_over_the_integers_the_solutions_of_bounded_degree_of_the_cocycle_identity_on_the_torus and section_13_12_a_base_over_the_integers_the_two_sided_formal_solutions_and_two_other_matrices_on_the_torus; the helper functions are copied from the latter.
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

TURNS = [turn(1, b, c, d) for b, c, d in itertools.product((1, -1), repeat=3)] + [turn(-1, -1, -1, -1)]
cases = bad = notsquare = 0; tally = {}
for r in (5, 47, 59, 101, 131):
    for m in (1, 2, 4, 5, 8, 10, 11, 13):
        line = []
        for q in (1, 2, 3, 7, 11, 13, r):
            D = -(-(q + 1) * m // (r - 1)); mp = q * m
            keep = lambda key: abs(key[2] + mp) <= D if key[1] == 0 else abs(key[2] - mp) <= D
            dims = set()
            for F in TURNS:
                G = Gmat(F, m); Gs = psi(G, q)
                two, nrows = nullity(G, Gs, r, D, keep)
                lau, _ = nullity(G, Gs, r, D + 1)
                cases += 1; notsquare += (nrows != 4 * (2 * D + 1))
                want = 1 if q in (1, r) else 0
                bad += (two != want or lau != want)
                dims.add((two, lau)); tally[(q in (1, r), two, lau)] = tally.get((q in (1, r), two, lau), 0) + 1
            line.append("q=%d:%s(D=%d)" % (q, "/".join("%d,%d" % x for x in sorted(dims)), D))
        print("r=%d m=%d  (two-sided, Laurent) over the 9 turns  " % (r, m) + "  ".join(line))
print("cases", cases, " closed systems that are not square", notsquare, " cases off the expected dimensions", bad)
print("tally of (control, two-sided dimension, Laurent dimension):", sorted(tally.items()))
