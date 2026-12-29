"""28 December 2026. An independent check of Theorem 13.12.8 and Corollary 13.12.10.

Question. For G = F.E_s(m), F a third turn (all 16 sign choices), does a matrix H of Laurent polynomials over Q(i)
satisfy G(s).H(s^r) = H(s).G(s^q)?  The linear map H -> G(s)H(s^r) - H(s)G(s^q) is built here by direct
multiplication of Laurent polynomials (not from formula (R) of the first program).  H ranges over the exponent window
[-D, D] with D = floor(C) + 2, C = (q + 1)m/(r - 1), which contains the bound of Proposition 13.12.11(iii) (checked by hand
independently).  The nullity is computed modulo two primes congruent to 1 modulo 4 (i -> a square root of -1); a
nullity modulo a prime is an upper bound for the dimension over Q(i), because every entry is 2-integral.
For q = r^j the predicted solution G^(j) is verified in exact Gaussian-rational arithmetic (lower bound 1).
Negative control: F = diag(1 + i, (1 - i)/2) (b = 0), for which Theorem 13.12.8 does not apply and solutions exist
(H = diag(s^e, s^-e)... computed, not assumed).

PREDICTIONS (registered before the first run):
 - third turns, q not a power of r: nullity 0 modulo both primes in every case;
 - third turns, q = r^j (j = 0, 1, 2 where in range): nullity 1 modulo both primes, and G^(j) satisfies the identity exactly;
 - control b = 0: nullity >= 1 for at least one q that is not a power of r.
"""
import itertools, sys
from fractions import Fraction as Fr
import numpy as np

PRIMES = [1000000009, 998244353]

class Gi:  # Gaussian rational x + i y
    __slots__ = ("x", "y")
    def __init__(s, x, y=0): s.x = Fr(x); s.y = Fr(y)
    def __add__(s, o): return Gi(s.x + o.x, s.y + o.y)
    def __sub__(s, o): return Gi(s.x - o.x, s.y - o.y)
    def __mul__(s, o): return Gi(s.x * o.x - s.y * o.y, s.x * o.y + s.y * o.x)
    def iszero(s): return s.x == 0 and s.y == 0
    def modp(s, p, I):
        def f(z): return (z.numerator % p) * pow(z.denominator % p, -1, p) % p
        return (f(s.x) + I * f(s.y)) % p

def sqrtm1(p):
    for g in range(2, 200):
        t = pow(g, (p - 1) // 4, p)
        if t * t % p == p - 1: return t
    raise ValueError

def lp_mul(A, B):  # Laurent polys as dict exp -> Gi
    out = {}
    for e1, c1 in A.items():
        for e2, c2 in B.items():
            e = e1 + e2; v = c1 * c2
            out[e] = out[e] + v if e in out else v
    return {e: c for e, c in out.items() if not c.iszero()}

def mat_mul(A, B):
    return [[lp_add(lp_mul(A[i][0], B[0][j]), lp_mul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]

def lp_add(A, B):
    out = dict(A)
    for e, c in B.items(): out[e] = out[e] + c if e in out else c
    return {e: c for e, c in out.items() if not c.iszero()}

def subs_pow(A, n):  # s -> s^n
    return [[{e * n: c for e, c in A[i][j].items()} for j in range(2)] for i in range(2)]

def G_of(F, m):
    return [[{-m: F[0][0]}, {m: F[0][1]}], [{-m: F[1][0]}, {m: F[1][1]}]]

def third_turns():
    h = Fr(1, 2)
    for e0, e1, e2, e3 in itertools.product([1, -1], repeat=4):
        yield (e0, e1, e2, e3), [[Gi(e0 * h, e3 * h), Gi(e2 * h, e1 * h)], [Gi(-e2 * h, e1 * h), Gi(e0 * h, -e3 * h)]]

def nullity_mod(F, m, r, q, D, p, I):
    # unknowns: H[a][b] coefficient at exponent x, x in [-D, D]; index (a, b, x)
    idx = {}
    for a in range(2):
        for b in range(2):
            for x in range(-D, D + 1): idx[(a, b, x)] = len(idx)
    Fm = [[F[i][j].modp(p, I) for j in range(2)] for i in range(2)]
    rows = {}
    def add(key, col, val):
        if val % p == 0: return
        rows.setdefault(key, {}); rows[key][col] = (rows[key].get(col, 0) + val) % p
    # G(s) H(s^r): entry (i,k) = sum_j F[i][j] s^{-+m} H[j][k](s^r); E_s(m): column j of F times s^{-m} (j=0) or s^{m} (j=1)
    for (j, k, x), col in idx.items():
        for i in range(2):
            add((i, k, r * x + (-m if j == 0 else m)), col, Fm[i][j])
    # - H(s) G(s^q): entry (i,k) = sum_j H[i][j] F[j][k] s^{q(-+m)} with k=0 -> -m, k=1 -> +m
    for (i, j, x), col in idx.items():
        for k in range(2):
            add((i, k, x + q * (-m if k == 0 else m)), col, -Fm[j][k])
    M = np.zeros((len(rows), len(idx)), dtype=np.int64)
    for rI, (key, d) in enumerate(rows.items()):
        for col, v in d.items(): M[rI, col] = v % p
    # rank mod p by elimination
    rank = 0; nr, nc = M.shape
    for c in range(nc):
        piv = None
        for rr in range(rank, nr):
            if M[rr, c] != 0: piv = rr; break
        if piv is None: continue
        M[[rank, piv]] = M[[piv, rank]]
        inv = pow(int(M[rank, c]), -1, p)
        M[rank] = (M[rank] * inv) % p
        col = M[:, c].copy(); col[rank] = 0
        nz = np.nonzero(col)[0]
        if len(nz):
            M[nz] = (M[nz] - (col[nz, None] * M[rank]) % p) % p
        rank += 1
        if rank == nr: break
    return nc - rank

def exact_check(F, m, r, j):
    G = G_of(F, m)
    Gj = [[{0: Gi(1)}, {}], [{}, {0: Gi(1)}]]
    cur = G
    for l in range(j):
        Gj = mat_mul(Gj, subs_pow(G, r ** l))
    q = r ** j
    lhs = mat_mul(G, subs_pow(Gj, r)); rhs = mat_mul(Gj, subs_pow(G, q))
    return all(lp_add(lhs[a][b], {e: Gi(0) - c for e, c in rhs[a][b].items()}) == {} for a in range(2) for b in range(2))

def is_power(q, r):
    while q % r == 0 and q > 1: q //= r
    return q == 1

Is = {p: sqrtm1(p) for p in PRIMES}
mism = 0; count = 0; dim1 = 0
for r in [3, 5, 7, 9]:
    for m in [1, 2]:
        for q in [1, 2, 3, 4, 5, 7, 9, 11, 25, 27]:
            C = (q + 1) * m / (r - 1); D = int(C) + 2
            for signs, F in third_turns():
                ns = [nullity_mod(F, m, r, q, D, p, Is[p]) for p in PRIMES]
                pred = 1 if is_power(q, r) else 0
                ok = ns == [pred, pred]
                if pred == 1:
                    j = 0; t = q
                    while t > 1: t //= r; j += 1
                    ok = ok and exact_check(F, m, r, j); dim1 += 1
                count += 1
                if not ok:
                    mism += 1; print("MISMATCH", r, m, q, signs, ns, pred)
print("third turns: cases", count, "predicted dimension 1:", dim1, "mismatches:", mism)
# negative control, b = 0
Fc = [[Gi(1, 1), Gi(0)], [Gi(0), Gi(Fr(1, 2), Fr(-1, 2))]]
for r, m, q in [(3, 1, 5), (3, 1, 2), (5, 1, 9), (3, 2, 7)]:
    C = (q + 1) * m / (r - 1); D = int(C) + 2
    print("control b=0: r=%d m=%d q=%d nullity" % (r, m, q), [nullity_mod(Fc, m, r, q, D, p, Is[p]) for p in PRIMES])
