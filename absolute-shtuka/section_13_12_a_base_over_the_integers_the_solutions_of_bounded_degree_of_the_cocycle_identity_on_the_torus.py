"""27 December 2026. The cocycle identity on the torus, solved in bounded degree.

For a third turn F, a momentum m, an exponent r and an endomorphism phi of Z[i][s, 1/s] that commutes with
psi_r (phi(i) = kappa(i), phi(s) = eps.s^n, eps a fourth root of unity with eps^(r-1) = 1), the program finds the
dimension of the space of 2x2 matrices H of Laurent polynomials over Q(i), of exponents in [-d, d], with

        G(s) . H(s^r)  =  H(s) . phi(G)(s) ,          G = F . diag(s^-m, s^m) ,

which says that H.phi commutes with G.psi_r.  The rank is computed modulo the prime P = 1000000009 (1 mod 4, so
Q(i) reduces to F_P); a nullity 0 modulo P proves nullity 0 over Q(i), and a nullity 1 modulo P together with one
exact nonzero solution proves nullity 1.  The predicted solutions (Theorem 13.12.8) are verified in exact
Gaussian rationals.  Prediction for n >= 1: nullity 1 when n is a power r^j and kappa(a).eps^-m = a (a = F_11),
with H = G(s)G(s^r)...G(s^(r^(j-1))).diag(1, kappa(b).eps^m / b); otherwise 0.  For n <= -1 the prediction is
carried over by the quaternionic structure v -> J.c(v).  For n = 0 no prediction is made.
"""
import itertools
from fractions import Fraction as Fr
import numpy as np

P = 1000000009
I = next(x for x in (pow(g, (P - 1) // 4, P) for g in range(2, 60)) if x * x % P == P - 1)
ZERO, ONE = (Fr(0), Fr(0)), (Fr(1), Fr(0))
EPS = {'1': (Fr(1), Fr(0)), '-1': (Fr(-1), Fr(0)), 'i': (Fr(0), Fr(1)), '-i': (Fr(0), Fr(-1))}
CONJ_NAME = {'1': '1', '-1': '-1', 'i': '-i', '-i': 'i'}
def gmul(x, y): return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])
def gconj(x): return (x[0], -x[1])
def ginv(x):
    n = x[0] * x[0] + x[1] * x[1]; return (x[0] / n, -x[1] / n)
def gpow(x, n):                       # x a root of unity
    if n < 0: x, n = gconj(x), -n
    y = ONE
    for _ in range(n): y = gmul(y, x)
    return y
def gmod(x):
    a, b = x
    return (a.numerator * pow(a.denominator, P - 2, P) + b.numerator * pow(b.denominator, P - 2, P) * I) % P
def kap(name, x): return x if name == 'id' else gconj(x)
def turn(a0, b, c, d):                # (a0 + i(b.sx + c.sy + d.sz))/2
    h = Fr(1, 2)
    return [[(h * a0, h * d), (h * c, h * b)], [(-h * c, h * b), (h * a0, -h * d)]]

# exact matrices of Laurent polynomials: dict (row, col, exponent) -> Gaussian rational
def clean(M): return {k: v for k, v in M.items() if v != ZERO}
def Gmat(F, m): return clean({(i, l, (-m if l == 0 else m)): F[i][l] for i in (0, 1) for l in (0, 1)})
def mmul(A, B):
    C = {}
    for (i, l, e), x in A.items():
        for (l2, j, f), y in B.items():
            if l == l2:
                z = gmul(x, y); o = C.get((i, j, e + f), ZERO); C[(i, j, e + f)] = (o[0] + z[0], o[1] + z[1])
    return clean(C)
def phi(M, kname, eps, n):            # coefficients by kappa, s -> eps.s^n
    return clean({(i, j, n * e): gmul(kap(kname, x), gpow(EPS[eps], e)) for (i, j, e), x in M.items()})
def psi(M, r): return {(i, j, r * e): x for (i, j, e), x in M.items()}
def cinv(M): return {(i, j, -e): gconj(x) for (i, j, e), x in M.items()}
JM = {(0, 1, 0): (Fr(1), Fr(0)), (1, 0, 0): (Fr(-1), Fr(0))}

def predicted(F, m, r, kname, eps, n):
    if n == 0: return None
    if n < 0:
        H2 = predicted(F, m, r, 'conj' if kname == 'id' else 'id', CONJ_NAME[eps], -n)
        return None if H2 is None else mmul(JM, cinv(H2))
    j, t = 0, 1
    while t < n: t, j = t * r, j + 1
    a, b = F[0][0], F[0][1]
    if t != n or gmul(kap(kname, a), gpow(EPS[eps], -m)) != a: return None
    H = {(0, 0, 0): ONE, (1, 1, 0): ONE}
    for l in range(j): H = mmul(H, psi(Gmat(F, m), r ** l))
    h2 = gmul(gmul(kap(kname, b), gpow(EPS[eps], m)), ginv(b))
    return mmul(H, {(0, 0, 0): ONE, (1, 1, 0): h2})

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

def nullity(F, m, r, kname, eps, n, d):
    w = 2 * d + 1
    idx = lambda l, j, e: (2 * l + j) * w + (e + d)
    rows = {}
    def add(key, col, val):
        rows.setdefault(key, {}); rows[key][col] = (rows[key].get(col, 0) + val) % P
    em, emi = gpow(EPS[eps], m), gpow(EPS[eps], -m)
    for e in range(-d, d + 1):
        for i, j, l in itertools.product((0, 1), repeat=3):
            add((i, j, r * e + (-m if l == 0 else m)), idx(l, j, e), gmod(F[i][l]))          # G(s).H(s^r)
            co = gmul(kap(kname, F[l][j]), emi if j == 0 else em)
            add((i, j, e + (-n * m if j == 0 else n * m)), idx(i, l, e), -gmod(co))           # -H(s).phi(G)
    A = np.zeros((len(rows), 4 * w), dtype=np.int64)
    for a_, row in enumerate(rows.values()):
        for col, val in row.items(): A[a_, col] = val
    return 4 * w - rank_mod(A)

TURNS = [turn(1, b, c, d) for b, c, d in itertools.product((1, -1), repeat=3)]
F0 = turn(-1, -1, -1, -1)             # the third turn of the earlier programs, (-i/pi)[[1,1],[i,-i]]
NS = [-9, -5, -3, -2, -1, 0, 1, 2, 3, 5, 7, 9, 11, 13, 25]
bad = 0; cases = 0; exact_ok = 0; n0 = {}
print("prime", P, "  I =", I, "  turns: the eight third turns with a0 = +1, and F0")
for r in (3, 5):
    for m in (1, 2, 3):
        for kname in ('id', 'conj'):
            for eps in [e for e in EPS if gpow(EPS[e], r - 1) == ONE]:
                line = []
                for n in NS:
                    d = max(6, -(-m * (abs(n) - 1) // (r - 1)) + 4)
                    got = []
                    for F in TURNS + [F0]:
                        H = predicted(F, m, r, kname, eps, n)
                        nu = nullity(F, m, r, kname, eps, n, d); cases += 1; got.append(nu)
                        if n == 0: n0[nu] = n0.get(nu, 0) + 1; continue
                        if H is not None:
                            G = Gmat(F, m)
                            ok = mmul(G, psi(H, r)) == mmul(H, phi(G, kname, eps, n)) and len(H) > 0
                            ok = ok and max(abs(e) for (_, _, e) in H) <= d
                            exact_ok += ok
                            if not ok: bad += 1; print("  EXACT CHECK FAILS", r, m, kname, eps, n)
                        if nu != (1 if H is not None else 0):
                            bad += 1; print("  MISMATCH r,m,kappa,eps,n =", r, m, kname, eps, n, "nullity", nu)
                    line.append("%d:%s" % (n, "".join(map(str, got))))
                print("r=%d m=%d kappa=%-4s eps=%-2s  n:nullities over the 9 turns  " % (r, m, kname, eps) + " ".join(line))
print("cases", cases, " exact solutions verified", exact_ok, " mismatches with the prediction", bad)
print("n = 0 (constant endomorphism), nullities found and their counts:", n0)
