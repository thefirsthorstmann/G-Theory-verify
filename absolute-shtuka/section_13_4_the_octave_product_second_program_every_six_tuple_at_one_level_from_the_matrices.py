"""Independent of the code of the first program and of the pair
reduction. For EVERY six-tuple of unit momenta modulo N (no symmetry reduction), the word
W = F0 E(m1) ... F0 E(m6), F0 = (1+i)/2 [[1,1],[i,-i]], E(m) = diag(eta^-m, eta^m), eta = exp(i pi/N),
T = 8 tr W, kappa = T^2 (version 8, the notation of Appendix A.1).
Screen: |kappa - round(kappa)| < 1e-6 in double precision (a closing word has kappa an exact whole
number, so it cannot fail the screen). Every screened word is decided exactly in Z[x]/(x^L - 1),
L = lcm(4, 2N), reduced modulo Phi_L. Usage: python3 -B <this file> N"""
import sys, time
from math import gcd
from collections import Counter
import numpy as np
import sympy

N = int(sys.argv[1])
U = [m for m in range(1, N) if gcd(m, N) == 1]
eta = np.exp(1j * np.pi / N)
F0 = 0.5 * (1 + 1j) * np.array([[1, 1], [1j, -1j]])
Lm = {m: F0 @ np.diag([eta ** (-m), eta ** m]) for m in U}
trip = [(a, b, c) for a in U for b in U for c in U]
P = np.array([(Lm[a] @ Lm[b] @ Lm[c]).reshape(4) for a, b, c in trip])          # P00 P01 P10 P11
Q = np.array([(Lm[a] @ Lm[b] @ Lm[c]) for a, b, c in trip])
Qt = np.stack([Q[:, 0, 0], Q[:, 1, 0], Q[:, 0, 1], Q[:, 1, 1]])                     # 4 x K
K = len(trip)
t0 = time.time()
passed = []
maxim = 0.0
CH = max(1, 16_000_000 // K)
for s in range(0, K, CH):
    tr = P[s:s + CH] @ Qt
    T = 8 * tr
    maxim = max(maxim, float(np.abs(T.imag).max()))
    kap = T.real ** 2
    dev = np.abs(kap - np.rint(kap))
    ii, jj = np.nonzero(dev < 1e-6)
    for i, j in zip(ii, jj):
        passed.append((s + i, j, float(kap[i, j])))
print(f'N = {N}: units {len(U)}, six-tuples {K * K}, passed the screen {len(passed)}, max |Im T| {maxim:.2e}, float time {time.time() - t0:.1f}s')

# exact decision
L = 4 * N // gcd(4, 2 * N) * 2 if False else (4 * 2 * N) // gcd(4, 2 * N)
x = sympy.symbols('x')
ph = [int(c) for c in reversed(sympy.Poly(sympy.cyclotomic_poly(L, x), x).all_coeffs())]
deg = len(ph) - 1

def mono(k):
    v = np.zeros(L, dtype=object); v[k % L] = 1; return v

def mul(a, b):
    r = np.zeros(L, dtype=object)
    for k in np.nonzero(a)[0]:
        r += a[k] * np.roll(b, k)
    return r

def reduce(a):
    a = list(a)
    for k in range(L - 1, deg - 1, -1):
        c = a[k]
        if c:
            a[k] = 0
            for i in range(deg + 1):
                a[k - deg + i] -= c * ph[i]
    return a[:deg]

I_ = mono(L // 4); ONE = mono(0); ZERO = np.zeros(L, dtype=object)
A = [[ONE, ONE], [I_, -I_]]
def letter(m):
    e1, e2 = mono(-m * (L // (2 * N))), mono(m * (L // (2 * N)))
    return [[mul(A[0][0], e1), mul(A[0][1], e2)], [mul(A[1][0], e1), mul(A[1][1], e2)]]
def mm(X, Y):
    return [[mul(X[0][0], Y[0][0]) + mul(X[0][1], Y[1][0]), mul(X[0][0], Y[0][1]) + mul(X[0][1], Y[1][1])],
            [mul(X[1][0], Y[0][0]) + mul(X[1][1], Y[1][0]), mul(X[1][0], Y[0][1]) + mul(X[1][1], Y[1][1])]]
LE = {m: letter(m) for m in U}
closing = Counter(); notclosing = 0; mism = 0
for i, j, kf in passed:
    ms = trip[i] + trip[j]
    W = LE[ms[0]]
    for m in ms[1:]:
        W = mm(W, LE[m])
    tr = W[0][0] + W[1][1]
    T = mul(-I_, tr)                 # 8 ((1+i)/2)^6 = -i
    k2 = reduce(mul(T, T))
    if all(c == 0 for c in k2[1:]):
        closing[int(k2[0])] += 1
        mism += abs(int(k2[0]) - round(kf)) != 0
    else:
        notclosing += 1
print(f'   exact: closing {sum(closing.values())}, kappa: {dict(sorted(closing.items()))}; screened but not closing {notclosing}; float/exact kappa mismatches {mism}')
print(f'   total time {time.time() - t0:.1f}s')
