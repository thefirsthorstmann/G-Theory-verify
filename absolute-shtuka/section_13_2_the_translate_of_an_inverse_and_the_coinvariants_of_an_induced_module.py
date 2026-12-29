"""Checks for Propositions 13.2.48b(iii) and 13.2.48c (Step 4), 28 December 2026 (UTC).

Pinned, all exact (rational arithmetic, no floating point):

(a) The translate of an inverse. With t = 1/(z - c) and e a constant,
        1/(z - e - c) = t/(1 - e t) = sum_{j=0}^{J-1} e^j t^(j+1) + e^J t^(J+1)/(1 - e t),
    checked as an identity of rational numbers at a grid of rational values of z, c, e, for J = 0..12.
    This is the expansion used in 13.2.48b(iii): the translation by e = 2^n sends t_k into the closed
    span of the powers t_k^(m'), m' >= 1, and t_k^m into the span of the powers with m' >= m.
(b) The powers: (t/(1 - e t))^m has, as a series in t, lowest term t^m, with coefficients
    binomial(j + m - 1, m - 1) e^j at t^(m+j): checked by multiplying truncated series, m = 1..8, j < 12.
(c) The coinvariants of an induced module. Let V = Q^d with an invertible matrix tau, N >= 1, and
    M = V^N with gamma sending the component j to the component j - 1 for j >= 1, and the component 0
    to the component N - 1 through tau (so gamma^N acts as tau on each component). Then
        Phi : M -> V/(tau - 1)V,   (h_j) |-> sum_j h_j   (each h_j carried to the component 0 by gamma^j)
    vanishes on (gamma - 1)M, and dim M/(gamma - 1)M = dim V/(tau - 1)V. Checked for random integer
    matrices tau of sizes d = 1..5, with and without the eigenvalue 1, and N = 1, 2, 4, 8.

Runtime: under a minute. The statements are elementary; the program fixes the indices and the signs.
"""
from fractions import Fraction as Fr
from math import comb
import random

ok = True
def report(name, cond):
    global ok
    ok = ok and bool(cond)
    print(("PASS " if cond else "FAIL ") + name)

# (a)
good = True
vals = [Fr(3, 7), Fr(-5, 3), Fr(11, 2), Fr(1, 9)]
for z in vals:
    for c in [Fr(2, 5), Fr(-7, 4)]:
        for e in [Fr(2), Fr(4), Fr(1, 3), Fr(-8)]:
            if z - c == 0 or z - e - c == 0:
                continue
            t = 1 / (z - c)
            lhs = 1 / (z - e - c)
            good = good and (lhs == t / (1 - e * t))
            for J in range(13):
                rhs = sum(e**j * t**(j + 1) for j in range(J)) + e**J * t**(J + 1) / (1 - e * t)
                good = good and (lhs == rhs)
report("(a) 1/(z - e - c) = sum_{j<J} e^j t^(j+1) + e^J t^(J+1)/(1 - e t), J = 0..12, on a rational grid", good)

# (b) series in t with coefficients polynomials in e, kept as dict {(power of t, power of e): coefficient}
def mul(a, b, T):
    out = {}
    for (i, k), x in a.items():
        for (j, l), y in b.items():
            if i + j <= T:
                out[(i + j, k + l)] = out.get((i + j, k + l), 0) + x * y
    return out
T = 20
base = {(j + 1, j): 1 for j in range(T)}          # t/(1 - e t) = sum e^j t^(j+1)
good = True
p = {(0, 0): 1}
for m in range(1, 9):
    p = mul(p, base, T)
    for j in range(12):
        good = good and (p.get((m + j, j), 0) == comb(j + m - 1, m - 1))
    good = good and all(i >= m and k == i - m for (i, k), x in p.items() if x != 0)
report("(b) (t/(1 - e t))^m = sum_j binomial(j+m-1, m-1) e^j t^(m+j), m = 1..8, j < 12; lowest term t^m", good)

# (c) exact rank over Q
def rank(rows):
    rows = [[Fr(x) for x in r] for r in rows]
    r = 0
    ncol = len(rows[0]) if rows else 0
    for col in range(ncol):
        piv = next((i for i in range(r, len(rows)) if rows[i][col] != 0), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i][col] != 0:
                f = rows[i][col] / rows[r][col]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r

def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]

def gamma_matrix(tau, N):
    d = len(tau)
    G = [[0] * (N * d) for _ in range(N * d)]      # column = source coordinate, row = target coordinate
    for j in range(N):
        tgt = (j - 1) % N
        for a in range(d):
            for b in range(d):
                G[tgt * d + a][j * d + b] = (tau[a][b] if j == 0 else (1 if a == b else 0))
    return G

random.seed(4328)
good_dim, good_phi, good_pow, cases = True, True, True, 0
for d in range(1, 6):
    for trial in range(6):
        while True:
            tau = [[random.randint(-3, 3) for _ in range(d)] for _ in range(d)]
            if rank(tau) == d:
                break
        if trial % 2 == 0:                          # force the eigenvalue 1: make e_1 a fixed vector
            for a in range(d):
                tau[a][0] = 1 if a == 0 else 0
            if rank(tau) < d:
                continue
        for N in (1, 2, 4, 8):
            cases += 1
            G = gamma_matrix(tau, N)
            n = N * d
            GmI = [[G[i][j] - (1 if i == j else 0) for j in range(n)] for i in range(n)]
            tmI = [[tau[i][j] - (1 if i == j else 0) for j in range(d)] for i in range(d)]
            good_dim = good_dim and (n - rank(GmI) == d - rank(tmI))
            # gamma^N acts as tau on every component
            Pw = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
            for _ in range(N):
                Pw = matmul(G, Pw)
            blk = all(Pw[j * d + a][k * d + b] == (tau[a][b] if j == k else 0)
                      for j in range(N) for k in range(N) for a in range(d) for b in range(d))
            good_pow = good_pow and blk
            # Phi = (I I ... I) : M -> V; Phi (gamma - 1) must have image inside (tau - 1)V
            Phi = [[1 if (c % d) == a else 0 for c in range(n)] for a in range(d)]
            comp = matmul(Phi, GmI)                 # d x n
            cols_tm = [list(col) for col in zip(*tmI)]
            cols_comp = [list(col) for col in zip(*comp)]
            good_phi = good_phi and (rank(cols_tm + cols_comp) == rank(cols_tm) if cols_tm else True)
report("(c1) gamma^N acts as tau on every component (%d cases)" % cases, good_pow)
report("(c2) dim M/(gamma - 1)M = dim V/(tau - 1)V (%d cases, with and without the eigenvalue 1)" % cases, good_dim)
report("(c3) Phi (gamma - 1) M lies in (tau - 1) V (%d cases)" % cases, good_phi)

print("ALL PASS" if ok else "SOME FAIL")
