"""27 December 2026. Exact arithmetic for the gluing of the family at 2 with the odd places.

Built on nothing but Python integers; nothing is imported from the paper's programs or from another folder.

The field is K' = Q(z)[w]/(w^2 + D), with z = zeta_L (L = 28 or 36) and D = 231 or 255.  An element is a pair
(v, d): v a tuple of 24 integers, the coordinates of a + b*w in the basis z^j, z^j*w (0 <= j < 12), and d a positive
integer, in lowest terms; so two elements are equal exactly when the pairs are equal.  A matrix is a 4-tuple
(m00, m01, m10, m11).

The 2-adic tests are exact.  O_2 = Z[z] (x) Z_2 has the Z_2-basis z^j, and w is sent to a square root r of -D in
Z_2, known to K binary digits.  A coordinate (a + b*r)/d with (a, b) != (0, 0) has
v_2(a + b*r) <= log_2(a^2 + D*b^2), because (a + b*r)(a - b*r) = a^2 + D*b^2; the program asserts
a^2 + D*b^2 < 2^K, so the valuation read from the residue modulo 2^K is the true one.
"""
from math import gcd


def cyclo(n, _c={}):
    """Phi_n, constant term first, by exact division of x^n - 1 by every Phi_d with d | n, d < n."""
    if n not in _c:
        a = [-1] + [0] * (n - 1) + [1]
        for d in range(1, n):
            if n % d == 0:
                b, q, a = cyclo(d), [], a[:]
                for k in range(len(a) - len(b), -1, -1):
                    t = a[k + len(b) - 1]
                    q.append(t)
                    for j, y in enumerate(b):
                        a[k + j] -= t * y
                assert not any(a), "inexact division"
                a = q[::-1]
        _c[n] = a
    return _c[n]


class Field:
    def __init__(s, L, D, K=4096):
        s.L, s.D, s.K, s.phi, s.root = L, D, K, cyclo(L), None
        assert len(s.phi) == 13 and s.phi[12] == 1
        s.zero, s.one = s.q(0), s.q(1)
        s.i = s.z(L // 4)
        s.pi, s.pibar = s.add(s.one, s.i), s.sub(s.one, s.i)
        s.w = ((0,) * 12 + (1,) + (0,) * 11, 1)
        s.I = (s.one, s.zero, s.zero, s.one)
        if L == 28:      # theta = z7 + z7^2 + z7^4 lies in P+ only, its conjugate in P- only; theta*thetabar = 2
            th = s.add(s.add(s.z(4), s.z(8)), s.z(16))
            tb = s.add(s.add(s.z(12), s.z(20)), s.z(24))
            assert s.mul(th, tb) == s.q(2) and s.add(th, tb) == s.q(-1)
            s.places = [("P+", s.power(tb, 24), s.power(tb, 25)), ("P-", s.power(th, 24), s.power(th, 25))]
        else:
            s.places = [("P", s.one, s.one)]

    def nrm(s, v, d):
        g = d
        for x in v:
            g = gcd(g, x)
            if g == 1:
                return (tuple(v), d)
        return (tuple(x // g for x in v), d // g)

    def q(s, n, d=1):
        return s.nrm((n,) + (0,) * 23, d)

    def red(s, c):
        c = list(c)
        for k in range(len(c) - 1, 11, -1):
            t = c[k]
            if t:
                for j in range(13):
                    c[k - 12 + j] -= t * s.phi[j]
        return c[:12]

    def z(s, j):
        c = [0] * s.L
        c[j % s.L] = 1
        return (tuple(s.red(c)) + (0,) * 12, 1)

    def add(s, x, y):
        (v, d), (u, e) = x, y
        return s.nrm([a * e + b * d for a, b in zip(v, u)], d * e)

    def neg(s, x):
        return (tuple(-a for a in x[0]), x[1])

    def sub(s, x, y):
        return s.add(x, s.neg(y))

    def kmul(s, a, b):
        c = [0] * 23
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        c[i + j] += x * y
        return s.red(c)

    def mul(s, x, y):
        (v, d), (u, e) = x, y
        a, b, c, f = v[:12], v[12:], u[:12], u[12:]
        ac, bf, af, bc = s.kmul(a, c), s.kmul(b, f), s.kmul(a, f), s.kmul(b, c)
        return s.nrm([p - s.D * r for p, r in zip(ac, bf)] + [p + r for p, r in zip(af, bc)], d * e)

    def power(s, x, n):
        y = s.one
        for _ in range(n):
            y = s.mul(y, x)
        return y

    def aut(s, x, e):
        """z -> z^e on the coefficients; w is fixed."""
        out = []
        for h in (x[0][:12], x[0][12:]):
            c = [0] * s.L
            for j, t in enumerate(h):
                c[(e * j) % s.L] += t
            out += s.red(c)
        return (tuple(out), x[1])

    # ---- 2 x 2 matrices
    def mmul(s, A, B):
        m, a = s.mul, s.add
        return (a(m(A[0], B[0]), m(A[1], B[2])), a(m(A[0], B[1]), m(A[1], B[3])),
                a(m(A[2], B[0]), m(A[3], B[2])), a(m(A[2], B[1]), m(A[3], B[3])))

    def prod(s, Ms):
        P = s.I
        for M in Ms:
            P = s.mmul(P, M)
        return P

    def madd(s, A, B):
        return tuple(s.add(x, y) for x, y in zip(A, B))

    def msc(s, c, A):
        return tuple(s.mul(c, x) for x in A)

    def maut(s, A, e):
        return tuple(s.aut(x, e) for x in A)

    def adj(s, A):
        return (A[3], s.neg(A[1]), s.neg(A[2]), A[0])

    def det(s, A):
        return s.sub(s.mul(A[0], A[3]), s.mul(A[1], A[2]))

    def tr(s, A):
        return s.add(A[0], A[3])

    # ---- the 2-adic tests
    def setroot(s, r0):
        """the square root r of -D in Z_2 with r = r0 modulo 128, to more than K binary digits"""
        r = [c for c in (r0 % 256, (r0 + 128) % 256) if (c * c + s.D) % 256 == 0][0]
        for n in range(8, s.K + 2):                    # r*r = -D modulo 2^n holds on entry
            if (r * r + s.D) % (1 << (n + 1)):
                r += 1 << (n - 1)
            assert (r * r + s.D) % (1 << (n + 1)) == 0
        s.root = r % (1 << s.K)
        assert (s.root - r0) % 128 == 0

    def cval(s, x):
        """the largest c with x in 2^c O_2; None for x = 0"""
        M, best = 1 << s.K, None
        for a, b in zip(x[0][:12], x[0][12:]):
            if a or b:
                assert a * a + s.D * b * b < M
                t = (a + b * s.root) % M
                assert t
                val = (t & -t).bit_length() - 1
                best = val if best is None else min(best, val)
        return None if best is None else best - ((x[1] & -x[1]).bit_length() - 1)

    def vpi(s, x):
        """the largest n with x in pi^n O_2 (the least of the pi-adic valuations at the places over 2)"""
        c = s.cval(x)
        return None if c is None else max(2 * c, 2 * s.cval(s.mul(x, s.pibar)) - 1)

    def vplace(s, x, place):
        """the pi-adic valuation at one place over 2: the other place is removed by a high power of theta"""
        a, b = s.vpi(s.mul(x, place[1])), s.vpi(s.mul(x, place[2]))
        assert a == b
        return a

    def mvals(s, A):
        """for a non-zero matrix: the least pi-adic valuation of its entries at each place over 2"""
        return [min(v for v in (s.vplace(x, p) for x in A) if v is not None) for p in s.places]

    def integral(s, A):
        return all(c is None or c >= 0 for c in (s.cval(x) for x in A))
