#!/usr/bin/env python3
"""27 December 2026. The truncations of the infinite product, for one leg and the identity on the base.

Model: the ring Z[i][[x]] modulo x^(d+1), x standing for [a]/pi, with phi(x) = pi x^2, phi(i) = i, and the
involution c(i) = -i, c(x) = i x (the case c_0 = identity of Proposition 13.11.10).  Then t = 1 - x, c(t) = 1 - i x,
q^-1 = c(t)/t, and the factors of the product are f_n = phi^n(q^-1).  Exact Gaussian integers throughout.
Checks, modulo x^(d+1) with d = 200:
 1  c(xi) = xi - 2i and xi^2 + c(xi)^2 = 2 A (A - 2) for xi = pi - A, A = pi x; c(t) = i (t - pi);
 2  f_n - 1 has all coefficients divisible by pi^(2^n - 1), n = 1..7, and f_n = 1 modulo x^(d+1) once 2^n > d;
 3  the truncations P_M = f_0 ... f_(M-1) satisfy phi(P_M) f_0 = P_M f_M and c(P_M) P_M = 1, M = 1..8;
 4  w_0 = P_8 (the full product modulo x^(d+1)) satisfies phi(w_0) q^-1 = w_0 and c(w_0) w_0 = 1;
 5  u_+ = f_1 ... f_7 is 1 modulo pi, c(u_+) u_+ = 1, and w_0 t = c(t) u_+.
Usage: python3 -B <this file>        Exit status 1 if any check fails.
"""
import sys

D = 200
PI = (1, 1)


def gmul(p, q):
    return (p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0])


def gpow(p, n):
    out = (1, 0)
    for _ in range(n):
        out = gmul(out, p)
    return out


def vpi(z):                       # the pi-adic valuation of a nonzero Gaussian integer
    v = 0
    while (z[0] + z[1]) % 2 == 0:
        z = ((z[0] + z[1]) // 2, (z[1] - z[0]) // 2)      # z / pi = z (1 - i) / 2
        v += 1
    return v


def smul(A, B):
    out = [(0, 0)] * (D + 1)
    for j, a in enumerate(A):
        if a != (0, 0):
            for k in range(D + 1 - j):
                b = B[k]
                if b != (0, 0):
                    g = gmul(a, b)
                    out[j + k] = (out[j + k][0] + g[0], out[j + k][1] + g[1])
    return out


def sinv(A):                      # inverse of a series with constant term 1
    assert A[0] == (1, 0)
    out = [(0, 0)] * (D + 1)
    out[0] = (1, 0)
    for n in range(1, D + 1):
        s = (0, 0)
        for j in range(1, n + 1):
            g = gmul(A[j], out[n - j])
            s = (s[0] + g[0], s[1] + g[1])
        out[n] = (-s[0], -s[1])
    return out


def phi(A):
    out = [(0, 0)] * (D + 1)
    for j, a in enumerate(A):
        if 2 * j <= D:
            out[2 * j] = gmul(a, gpow(PI, j))
    return out


def conj(A):
    return [gmul((a[0], -a[1]), gpow((0, 1), j % 4)) for j, a in enumerate(A)]


def const(z):
    return [z] + [(0, 0)] * D


def sadd(A, B, s=1):
    return [(a[0] + s * b[0], a[1] + s * b[1]) for a, b in zip(A, B)]


ONE = const((1, 0))
X = [(0, 0), (1, 0)] + [(0, 0)] * (D - 1)
results = []


def check(name, ok):
    results.append((name, ok))
    print("HOLDS" if ok else "FAILS", "|", name)


t = sadd(ONE, X, -1)
ct = conj(t)
A_ = smul(const(PI), X)
xi = sadd(const(PI), A_, -1)
cxi = conj(xi)
check("1  c(xi) = xi - 2i", cxi == sadd(xi, const((0, 2)), -1))
check("1  xi^2 + c(xi)^2 = 2 A (A - 2)", sadd(smul(xi, xi), smul(cxi, cxi)) == smul(const((2, 0)), smul(A_, sadd(A_, const((2, 0)), -1))))
check("1  c(t) = i (t - pi)", ct == smul(const((0, 1)), sadd(t, const(PI), -1)))
qinv = smul(ct, sinv(t))
f = [qinv]
for n in range(1, 9):
    f.append(phi(f[-1]))
check("2  f_n - 1 is divisible by pi^(2^n - 1) for n = 1..7",
      all(all(z == (0, 0) or vpi(z) >= 2 ** n - 1 for z in sadd(f[n], ONE, -1)) for n in range(1, 8)))
check("2  f_8 = 1 modulo x^(d+1), since 2^8 > d", f[8] == ONE)
P = [ONE]
for M in range(1, 9):
    P.append(smul(P[-1], f[M - 1]))
check("3  phi(P_M) f_0 = P_M f_M for M = 1..8", all(smul(phi(P[M]), f[0]) == smul(P[M], f[M]) for M in range(1, 9)))
check("3  c(P_M) P_M = 1 for M = 1..8", all(smul(conj(P[M]), P[M]) == ONE for M in range(1, 9)))
w0 = P[8]
check("4  phi(w_0) q^-1 = w_0, that is phi(w_0) = Q w_0", smul(phi(w0), qinv) == w0)
check("4  c(w_0) w_0 = 1", smul(conj(w0), w0) == ONE)
up = ONE
for n in range(1, 8):
    up = smul(up, f[n])
check("5  u_+ = 1 modulo pi", all(z == (0, 0) or vpi(z) >= 1 for z in sadd(up, ONE, -1)))
check("5  c(u_+) u_+ = 1", smul(conj(up), up) == ONE)
check("5  w_0 t = c(t) u_+", smul(w0, t) == smul(ct, up))
bad = sum(1 for _, ok in results if not ok)
print("degree of truncation:", D, "| checks:", len(results), "| FAILS in all:", bad)
sys.exit(1 if bad else 0)
