"""Every six-tuple of unit momenta modulo N, word W = F0 E(m1)...F0 E(m6) from the
matrices (version 8, the notation of Appendix A.1); float screen
|kappa - round| < 1e-6 (a closing word has kappa an exact whole number); exact decision of every screened word
in Z[x]/(x^L - 1), L = lcm(4, 2N), int64 coefficients, T = -i tr(prod A E(m)), A = [[1,1],[i,-i]],
kappa = T^2 reduced modulo Phi_L. Usage: python3 -B <this file> N"""
import sys, time
from math import gcd
from collections import Counter
from functools import lru_cache
import numpy as np
import sympy

N = int(sys.argv[1])
U = [m for m in range(1, N) if gcd(m, N) == 1]
eta = np.exp(1j * np.pi / N)
F0 = 0.5 * (1 + 1j) * np.array([[1, 1], [1j, -1j]])
Lm = {m: F0 @ np.diag([eta ** (-m), eta ** m]) for m in U}
trip = [(a, b, c) for a in U for b in U for c in U]
P = np.array([(Lm[a] @ Lm[b] @ Lm[c]).reshape(4) for a, b, c in trip])
Q = np.array([(Lm[a] @ Lm[b] @ Lm[c]) for a, b, c in trip])
Qt = np.stack([Q[:, 0, 0], Q[:, 1, 0], Q[:, 0, 1], Q[:, 1, 1]])
K = len(trip)
t0 = time.time()
passed = []; maxim = 0.0
CH = max(1, 16_000_000 // K)
for s in range(0, K, CH):
    T = 8 * (P[s:s + CH] @ Qt)
    maxim = max(maxim, float(np.abs(T.imag).max()))
    kap = T.real ** 2
    ii, jj = np.nonzero(np.abs(kap - np.rint(kap)) < 1e-6)
    passed.extend(zip((s + ii).tolist(), jj.tolist()))
print(f'N = {N}: units {len(U)}, six-tuples {K * K}, passed the screen {len(passed)}, max |Im T| {maxim:.2e}, float time {time.time() - t0:.1f}s', flush=True)

L = (4 * 2 * N) // gcd(4, 2 * N)
x = sympy.symbols('x')
ph = np.array([int(c) for c in reversed(sympy.Poly(sympy.cyclotomic_poly(L, x), x).all_coeffs())], dtype=np.int64)
deg = len(ph) - 1
def mono(k):
    v = np.zeros(L, dtype=np.int64); v[k % L] = 1; return v
def mul(a, b):
    c = np.convolve(a, b)
    r = c[:L].copy(); r[:len(c) - L] += c[L:]
    return r
def reduce(a):
    a = a.copy()
    for k in range(L - 1, deg - 1, -1):
        c = a[k]
        if c:
            a[k - deg:k + 1] -= c * ph
    return a[:deg]
I_ = mono(L // 4); ONE = mono(0)
A = [[ONE, ONE], [I_, -I_]]
st = L // (2 * N)
def letter(m):
    e1, e2 = mono(-m * st), mono(m * st)
    return ((mul(A[0][0], e1), mul(A[0][1], e2)), (mul(A[1][0], e1), mul(A[1][1], e2)))
def mm(X, Y):
    return ((mul(X[0][0], Y[0][0]) + mul(X[0][1], Y[1][0]), mul(X[0][0], Y[0][1]) + mul(X[0][1], Y[1][1])),
            (mul(X[1][0], Y[0][0]) + mul(X[1][1], Y[1][0]), mul(X[1][0], Y[0][1]) + mul(X[1][1], Y[1][1])))
LE = {m: letter(m) for m in U}
@lru_cache(maxsize=None)
def tp(i):
    a, b, c = trip[i]
    return mm(mm(LE[a], LE[b]), LE[c])
closing = Counter(); notc = 0
for i, j in passed:
    X, Y = tp(i), tp(j)
    tr = mul(X[0][0], Y[0][0]) + mul(X[0][1], Y[1][0]) + mul(X[1][0], Y[0][1]) + mul(X[1][1], Y[1][1])
    T = mul(-I_, tr)
    k2 = reduce(mul(T, T))
    if not k2[1:].any():
        closing[int(k2[0])] += 1
    else:
        notc += 1
print(f'   exact: closing {sum(closing.values())}, kappa {dict(sorted(closing.items()))}; screened, not closing {notc}; total {time.time() - t0:.1f}s')
