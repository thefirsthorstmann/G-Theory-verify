#!/usr/bin/env python3
"""Exact arithmetic for the finite check. No floating point anywhere.

K  = Q(zeta_4N) = Q[x]/Phi_4N(x), N = 7 or 9.  An element is (c, d): c a tuple of 12 integers and d a positive
     integer, standing for (sum of c[k] x^k)/d, kept in lowest terms (so d = 1 exactly when the element lies in
     Z[zeta_4N], whose integral basis is 1, x, ..., x^11).  Here x = zeta_4N, i = x^N, zeta_2N = x^2, zeta_N = x^4.
K2 = K[w]/(w^2 - D) for an integer D.  An element is a pair (u, v) of elements of K, standing for u + v*w.
Matrices are 2 by 2 tuples of tuples over either ring."""
from fractions import Fraction
from math import gcd


def polydiv_exact(a, b):
    a = a[:]
    q = [0] * (len(a) - len(b) + 1)
    for k in range(len(q) - 1, -1, -1):
        q[k] = a[k + len(b) - 1] // b[-1]
        for j, bj in enumerate(b):
            a[k + j] -= q[k] * bj
    assert not any(a), "division of polynomials is not exact"
    return q


def cyclotomic(n, memo={}):
    """Phi_n as a list of integers, lowest degree first: (x^n - 1) divided by Phi_d for the proper divisors d."""
    if n not in memo:
        p = [-1] + [0] * (n - 1) + [1]
        for d in range(1, n):
            if n % d == 0:
                p = polydiv_exact(p, cyclotomic(d))
        memo[n] = p
    return memo[n]


class K:
    def __init__(self, N):
        self.N, self.L = N, 4 * N
        self.phi = cyclotomic(self.L)
        self.d = len(self.phi) - 1
        self.pw = []                                   # x^k reduced modulo Phi, k = 0 .. L-1
        v = [1] + [0] * (self.d - 1)
        for _ in range(self.L):
            self.pw.append(tuple(v))
            v = [0] + v
            top = v.pop()
            v = [v[j] - top * self.phi[j] for j in range(self.d)]
        assert tuple(v) == self.pw[0], "x^(4N) is not 1"
        self.zero = (tuple([0] * self.d), 1)
        self.one = self.x(0)

    def x(self, k, num=1, den=1):                      # (num/den) * x^k, k any integer
        return self.norm((tuple(num * c for c in self.pw[k % self.L]), den))

    def norm(self, a):
        assert a[1] > 0, "a denominator must be positive"
        g = a[1]
        for p in a[0]:
            g = gcd(g, p)
        return (tuple(p // g for p in a[0]), a[1] // g) if g > 1 else a

    def add(self, a, b):
        return self.norm((tuple(p * b[1] + q * a[1] for p, q in zip(a[0], b[0])), a[1] * b[1]))

    def neg(self, a):
        return (tuple(-p for p in a[0]), a[1])

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def mul(self, a, b):
        d = self.d
        c = [0] * (2 * d - 1)
        for j, p in enumerate(a[0]):
            if p:
                for k, q in enumerate(b[0]):
                    c[j + k] += p * q
        for k in range(2 * d - 2, d - 1, -1):
            t = c[k]
            if t:
                for j in range(d):
                    c[k - d + j] -= t * self.phi[j]
        return self.norm((tuple(c[:d]), a[1] * b[1]))

    def eq(self, a, b):
        return all(p * b[1] == q * a[1] for p, q in zip(a[0], b[0]))

    def aut(self, a, e):                               # the automorphism x -> x^e, e prime to 4N
        c = [0] * self.d
        for k, p in enumerate(a[0]):
            if p:
                for j, q in enumerate(self.pw[(k * e) % self.L]):
                    c[j] += p * q
        return self.norm((tuple(c), a[1]))

    def conj(self, a):                                 # complex conjugation x -> 1/x
        return self.aut(a, self.L - 1)

    def rational(self, a):                             # the Fraction when a is rational, otherwise None
        return Fraction(a[0][0], a[1]) if not any(a[0][1:]) else None


class K2:
    def __init__(self, k, D):
        self.k, self.D = k, D
        self.zero, self.one = (k.zero, k.zero), (k.one, k.zero)

    def add(self, a, b):
        return (self.k.add(a[0], b[0]), self.k.add(a[1], b[1]))

    def neg(self, a):
        return (self.k.neg(a[0]), self.k.neg(a[1]))

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def mul(self, a, b):
        k = self.k
        vv = k.mul(a[1], b[1])
        vvD = k.norm((tuple(self.D * p for p in vv[0]), vv[1]))
        return (k.add(k.mul(a[0], b[0]), vvD), k.add(k.mul(a[0], b[1]), k.mul(a[1], b[0])))

    def eq(self, a, b):
        return self.k.eq(a[0], b[0]) and self.k.eq(a[1], b[1])

    def conj_cm(self, a):                              # x -> 1/x and w -> -w
        return (self.k.conj(a[0]), self.k.neg(self.k.conj(a[1])))

    def conj_fix(self, a):                             # x -> 1/x and w -> w
        return (self.k.conj(a[0]), self.k.conj(a[1]))


def mmul(R, A, B):
    return tuple(tuple(R.add(R.mul(A[i][0], B[0][j]), R.mul(A[i][1], B[1][j])) for j in (0, 1)) for i in (0, 1))


def madd(R, A, B):
    return tuple(tuple(R.add(A[i][j], B[i][j]) for j in (0, 1)) for i in (0, 1))


def meq(R, A, B):
    return all(R.eq(A[i][j], B[i][j]) for i in (0, 1) for j in (0, 1))


def mmap(f, A):
    return tuple(tuple(f(u) for u in row) for row in A)


def mscal(R, s, A):
    return mmap(lambda u: R.mul(s, u), A)


def mdet(R, A):
    return R.sub(R.mul(A[0][0], A[1][1]), R.mul(A[0][1], A[1][0]))


def madj(R, A):                                        # the adjugate: the inverse when the determinant is 1
    return ((A[1][1], R.neg(A[0][1])), (R.neg(A[1][0]), A[0][0]))


def mstar(conj, A):                                    # the conjugate transpose for a given involution
    return ((conj(A[0][0]), conj(A[1][0])), (conj(A[0][1]), conj(A[1][1])))


def mident(R):
    return ((R.one, R.zero), (R.zero, R.one))
