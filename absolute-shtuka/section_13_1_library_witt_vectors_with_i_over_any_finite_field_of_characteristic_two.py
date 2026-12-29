#!/usr/bin/env python3
"""
Exact arithmetic in W(F_q)[i]/2^K and in F_q[t]/t^n for q = 2^d, generic in d (27 December 2026).

A second implementation, independent of section_13_1_library_witt_vectors_with_i_over_the_field_of_eight_elements: the field is F_2[x]/(h) for a chosen
irreducible h of degree d, and W(F_q) = Z_2[x]/(h~) for the lift h~ of h with coefficients 0 and 1.

Stated in words:
- Ring(d) builds the arithmetic. An element of O = W(F_q)[i] modulo 2^K is a pair of coefficient tuples.
- digits(x, n): the first n Teichmueller digits of x in the uniformizer pi = 1 + i, as elements of F_q.
- from_digits: the inverse. Field elements are integers whose bits are the coefficients of 1, x, x^2, ...
- Polynomials in t over F_q truncated at t^n are tuples of n field elements; tmul, tinv are exact.
"""
IRRED = {1: 0b11, 2: 0b111, 3: 0b1011, 4: 0b10011, 6: 0b1000011}   # x+1, x^2+x+1, x^3+x+1, x^4+x+1, x^6+x+1

class Ring:
    def __init__(s, d, K=8):
        s.d, s.K, s.MOD, s.q = d, K, 1 << K, 1 << d
        s.h = IRRED[d]
        s.hc = [(s.h >> k) & 1 for k in range(d)]                 # x^d = -(sum hc_k x^k)
        s.zero = (tuple([0] * d), tuple([0] * d))
        s.one = (tuple([1] + [0] * (d - 1)), tuple([0] * d))
        s.i = (tuple([0] * d), tuple([1] + [0] * (d - 1)))
        s.pi = s.add(s.one, s.i)
        s.two = s.add(s.one, s.one)
        s.T = [s._teich(r) for r in range(s.q)]
    # ---- W(F_q)/2^K
    def _pm(s, a, b):
        d = s.d; r = [0] * (2 * d - 1)
        for u in range(d):
            if a[u]:
                for v in range(d): r[u + v] += a[u] * b[v]
        for k in range(2 * d - 2, d - 1, -1):
            c = r[k]
            if c:
                for j in range(d):
                    if s.hc[j]: r[k - d + j] -= c
                r[k] = 0
        return tuple(v % s.MOD for v in r[:d])
    def add(s, x, y): return (tuple((u + v) % s.MOD for u, v in zip(x[0], y[0])), tuple((u + v) % s.MOD for u, v in zip(x[1], y[1])))
    def sub(s, x, y): return (tuple((u - v) % s.MOD for u, v in zip(x[0], y[0])), tuple((u - v) % s.MOD for u, v in zip(x[1], y[1])))
    def mul(s, x, y):
        ac = s._pm(x[0], y[0]); bd = s._pm(x[1], y[1]); ad = s._pm(x[0], y[1]); bc = s._pm(x[1], y[0])
        return (tuple((u - v) % s.MOD for u, v in zip(ac, bd)), tuple((u + v) % s.MOD for u, v in zip(ad, bc)))
    def power(s, x, n):
        r = s.one
        while n:
            if n & 1: r = s.mul(r, x)
            x = s.mul(x, x); n >>= 1
        return r
    def res(s, x): return sum((((u + v) & 1) << k) for k, (u, v) in enumerate(zip(x[0], x[1])))
    def _teich(s, r):
        y = (tuple((r >> k) & 1 for k in range(s.d)), tuple([0] * s.d))
        for _ in range(s.K + 1): y = s.power(y, s.q)
        return y
    def div_pi(s, x):
        su = [(u + v) % s.MOD for u, v in zip(x[0], x[1])]; di = [(v - u) % s.MOD for u, v in zip(x[0], x[1])]
        assert all(v % 2 == 0 for v in su + di)
        return (tuple(v // 2 for v in su), tuple(v // 2 for v in di))
    def digits(s, x, n):
        out = []
        for _ in range(n):
            r = s.res(x); out.append(r); x = s.div_pi(s.sub(x, s.T[r]))
        return tuple(out)
    def from_digits(s, ds):
        x = s.zero; p = s.one
        for dg in ds:
            x = s.add(x, s.mul(s.T[dg], p)); p = s.mul(p, s.pi)
        return x
    def inv(s, x):
        y = s.power(x, s.q - 2) if s.q > 2 else s.one
        for _ in range(2 * s.K + 4): y = s.mul(y, s.sub(s.two, s.mul(x, y)))
        assert s.mul(x, y) == s.one
        return y
    # ---- F_q
    def fmul(s, u, v):
        r = 0
        for k in range(s.d):
            if (v >> k) & 1: r ^= u << k
        for k in range(2 * s.d - 2, s.d - 1, -1):
            if (r >> k) & 1: r ^= s.h << (k - s.d)
        return r
    def finv(s, u):
        r = 1
        for _ in range(s.q - 2): r = s.fmul(r, u)
        return r
    def fsqrt(s, u):
        for _ in range(s.d - 1): u = s.fmul(u, u)
        return u
    # ---- F_q[t]/t^n, tuples low to high
    def tadd(s, a, b): return tuple(u ^ v for u, v in zip(a, b))
    def tmul(s, a, b):
        n = len(a); r = [0] * n
        for u in range(n):
            if a[u]:
                for v in range(n - u): r[u + v] ^= s.fmul(a[u], b[v])
        return tuple(r)
    def tinv(s, a):
        n = len(a); c = s.finv(a[0])
        u = s.tmul(a, tuple([c] + [0] * (n - 1)))                 # u = a / a_0 = 1 + nilpotent
        nil = tuple([0] + list(u[1:])); acc = tuple([1] + [0] * (n - 1)); pw = acc
        for _ in range(n - 1):
            pw = s.tmul(pw, nil); acc = s.tadd(acc, pw)           # 1/(1 + N) = sum N^k in characteristic 2
        y = s.tmul(acc, tuple([c] + [0] * (n - 1)))
        assert s.tmul(a, y) == tuple([1] + [0] * (n - 1))
        return y

if __name__ == "__main__":
    for d in (1, 2, 3, 4, 6):
        R = Ring(d)
        assert R.mul(R.pi, R.pi) == R.mul(R.two, R.i)
        import random; random.seed(d)
        for _ in range(50):
            a, b = random.randrange(R.q), random.randrange(R.q)
            assert R.mul(R.T[a], R.T[b]) == R.T[R.fmul(a, b)]
            ds = tuple(random.randrange(R.q) for _ in range(5))
            assert R.digits(R.from_digits(ds), 5) == ds
            if a: assert R.fmul(a, R.finv(a)) == 1 and R.fmul(R.fsqrt(a), R.fsqrt(a)) == a
        print("d = %d: q = %d, pi^2 = 2i, Teichmueller map multiplicative, digits round-trip, field inverses and square roots: passed" % (d, R.q))
