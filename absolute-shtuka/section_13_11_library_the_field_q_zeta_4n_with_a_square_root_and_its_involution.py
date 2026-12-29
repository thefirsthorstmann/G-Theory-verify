#!/usr/bin/env python3
"""Exact arithmetic (27 December 2026). No floating point anywhere.

K  = Q(zeta_4N) = Q[x]/Phi_4N(x) for N = 7 or 9 (degree 12).  x = zeta_4N, i = x^N, z = zeta_2N = x^2,
     zeta_N = x^4.  An element is a tuple of 12 Fractions.
K' = K[w]/(w^2 - D) for an integer D.  An element is the class Elt with the two K-coordinates (u, v), u + v*w.
The automorphism aut(e) sends x to x^e and fixes w; conj() is aut(-1), the involution c'' that fixes w.
Written for these programs; no other library is imported."""
from fractions import Fraction as Fr


def cyclotomic(n, memo={}):
    if n not in memo:
        p = [-1] + [0] * (n - 1) + [1]
        for d in range(1, n):
            if n % d == 0:
                q, a, b = [0] * (len(p) - len(cyclotomic(d)) + 1), p[:], cyclotomic(d)
                for k in range(len(q) - 1, -1, -1):
                    q[k] = a[k + len(b) - 1] // b[-1]
                    for j, bj in enumerate(b):
                        a[k + j] -= q[k] * bj
                assert not any(a)
                p = q
        memo[n] = p
    return memo[n]


class Ctx:
    """The field K' for a level N and a discriminant D."""

    def __init__(self, N, D):
        self.N, self.L, self.D = N, 4 * N, D
        self.phi = cyclotomic(self.L)
        self.d = len(self.phi) - 1
        self.pw = []
        v = [Fr(1)] + [Fr(0)] * (self.d - 1)
        for _ in range(self.L):
            self.pw.append(tuple(v))
            v = [Fr(0)] + v
            top = v.pop()
            v = [v[j] - top * self.phi[j] for j in range(self.d)]
        assert tuple(v) == self.pw[0]
        self.zero_k = tuple([Fr(0)] * self.d)
        self.red = [[(t, pt) for t, pt in enumerate(self.pw[k]) if pt] for k in range(2 * self.d - 1)]

    def kmul(self, a, b):
        d = self.d
        conv = [0] * (2 * d - 1)
        for j, aj in enumerate(a):
            if aj:
                for k, bk in enumerate(b):
                    if bk:
                        conv[j + k] += aj * bk
        out = [Fr(0)] * d
        for k, ck in enumerate(conv):
            if ck:
                for t, pt in self.red[k]:
                    out[t] += ck * pt
        return tuple(out)

    def kaut(self, a, e):
        out = [Fr(0)] * self.d
        for j, aj in enumerate(a):
            if aj:
                for t, pt in enumerate(self.pw[(j * e) % self.L]):
                    if pt:
                        out[t] += aj * pt
        return tuple(out)

    def kinv(self, a):
        d = self.d
        rows = []
        for t in range(d):                       # column j of the matrix is a * x^j
            rows.append([self.kmul(a, self.pw[j])[t] for j in range(d)] + [Fr(1 if t == 0 else 0)])
        for col in range(d):
            piv = next(r for r in range(col, d) if rows[r][col] != 0)
            rows[col], rows[piv] = rows[piv], rows[col]
            pv = rows[col][col]
            rows[col] = [e / pv for e in rows[col]]
            for r in range(d):
                if r != col and rows[r][col] != 0:
                    f = rows[r][col]
                    rows[r] = [e - f * g for e, g in zip(rows[r], rows[col])]
        return tuple(rows[t][d] for t in range(d))

    def x(self, k, c=1):
        return Elt(self, tuple(Fr(c) * e for e in self.pw[k % self.L]), self.zero_k)

    def num(self, c):
        return self.x(0, c)

    def w(self):
        return Elt(self, self.zero_k, self.pw[0])


class Elt:
    def __init__(self, ctx, u, v):
        self.c, self.u, self.v = ctx, u, v

    def __add__(self, o):
        return Elt(self.c, tuple(a + b for a, b in zip(self.u, o.u)), tuple(a + b for a, b in zip(self.v, o.v)))

    def __neg__(self):
        return Elt(self.c, tuple(-a for a in self.u), tuple(-a for a in self.v))

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        m, D = self.c.kmul, self.c.D
        uu, vv = m(self.u, o.u), m(self.v, o.v)
        uv, vu = m(self.u, o.v), m(self.v, o.u)
        return Elt(self.c, tuple(a + D * b for a, b in zip(uu, vv)), tuple(a + b for a, b in zip(uv, vu)))

    def __eq__(self, o):
        return self.u == o.u and self.v == o.v

    def is_zero(self):
        return not any(self.u) and not any(self.v)

    def inv(self):
        m, D = self.c.kmul, self.c.D
        n = tuple(a - D * b for a, b in zip(m(self.u, self.u), m(self.v, self.v)))   # u^2 - D v^2 in K
        ni = self.c.kinv(n)
        return Elt(self.c, m(self.u, ni), tuple(-a for a in m(self.v, ni)))

    def aut(self, e):
        return Elt(self.c, self.c.kaut(self.u, e), self.c.kaut(self.v, e))

    def conj(self):
        return self.aut(-1)


def mmul(A, B):
    return [[A[r][0] * B[0][s] + A[r][1] * B[1][s] for s in range(2)] for r in range(2)]


def mmap(A, f):
    return [[f(e) for e in row] for row in A]


def mstar(A):                                   # conjugate transpose for the involution that fixes w
    return [[A[s][r].conj() for s in range(2)] for r in range(2)]


def meq(A, B):
    return all(A[r][s] == B[r][s] for r in range(2) for s in range(2))


def mdet(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def minv(A):
    di = mdet(A).inv()
    return [[A[1][1] * di, -(A[0][1] * di)], [-(A[1][0] * di), A[0][0] * di]]
