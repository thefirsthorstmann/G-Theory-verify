"""Exact arithmetic for these programs (27 December 2026). Standard library only.

Two rings, both exact:
  Cyc  the cyclotomic field Q(zeta_M), written sparsely in the group ring Q[x]/(x^M - 1) and reduced
       modulo the cyclotomic polynomial Phi_M only when an element is tested or compared;
  Lau  the Laurent ring Q(i)[s, 1/s] on the basis i^j s^e (j = 0, 1), with the endomorphisms
       psi_r (i -> i, -s -> (-s)^r), the involution (i -> -i, s -> 1/s) and the evaluation s -> zeta_2N.
Matrices are 2 x 2 nested lists over either ring.
"""
from fractions import Fraction as Fr
from math import gcd


def polydiv_exact(a, b):
    """a / b for integer polynomials (lowest degree first), b monic, remainder asserted zero."""
    a = a[:]
    q = [0] * (len(a) - len(b) + 1)
    for k in range(len(q) - 1, -1, -1):
        c = a[k + len(b) - 1]
        q[k] = c
        for j, bj in enumerate(b):
            a[k + j] -= c * bj
    assert not any(a)
    return q


def cyclotomic(n, _cache={}):
    """Phi_n as a list of integers, lowest degree first, from x^n - 1 by exact division."""
    if n not in _cache:
        num = [-1] + [0] * (n - 1) + [1]
        for d in range(1, n):
            if n % d == 0:
                num = polydiv_exact(num, cyclotomic(d))
        _cache[n] = num
    return _cache[n]


class Cyc:
    __slots__ = ("M", "d")

    def __init__(self, M, d=None):
        self.M = M
        self.d = {k: v for k, v in (d or {}).items() if v != 0}

    @staticmethod
    def root(M, k, c=1):
        return Cyc(M, {k % M: Fr(c)})

    def _co(self, o):
        return o if isinstance(o, Cyc) else Cyc(self.M, {0: Fr(o)})

    def __add__(self, o):
        o = self._co(o)
        d = dict(self.d)
        for k, v in o.d.items():
            d[k] = d.get(k, 0) + v
        return Cyc(self.M, d)

    __radd__ = __add__

    def __neg__(self):
        return Cyc(self.M, {k: -v for k, v in self.d.items()})

    def __sub__(self, o):
        return self + (-self._co(o))

    def __mul__(self, o):
        o = self._co(o)
        d = {}
        for k, v in self.d.items():
            for l, w in o.d.items():
                e = (k + l) % self.M
                d[e] = d.get(e, 0) + v * w
        return Cyc(self.M, d)

    __rmul__ = __mul__

    def gal(self, t):
        """The automorphism zeta_M -> zeta_M^t (t prime to M)."""
        assert gcd(t, self.M) == 1
        d = {}
        for k, v in self.d.items():
            e = (k * t) % self.M
            d[e] = d.get(e, 0) + v
        return Cyc(self.M, d)

    def canon(self):
        """Coordinates on 1, x, ..., x^(phi(M)-1) after reduction modulo Phi_M."""
        phi = cyclotomic(self.M)
        n = len(phi) - 1
        a = [Fr(0)] * self.M
        for k, v in self.d.items():
            a[k] += v
        for k in range(self.M - 1, n - 1, -1):
            c = a[k]
            if c:
                for j in range(n + 1):
                    a[k - n + j] -= c * phi[j]
        return tuple(a[:n])

    def iszero(self):
        return not any(self.canon())

    def same(self, o):
        return (self - o).iszero()

    def rational(self):
        """The rational number this element equals, or None."""
        c = self.canon()
        return c[0] if not any(c[1:]) else None


class Lau:
    __slots__ = ("d",)

    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if v != 0}

    @staticmethod
    def const(a, b=0):
        return Lau({(0, 0): Fr(a), (0, 1): Fr(b)})

    @staticmethod
    def s(e):
        return Lau({(e, 0): Fr(1)})

    def __add__(self, o):
        d = dict(self.d)
        for k, v in o.d.items():
            d[k] = d.get(k, 0) + v
        return Lau(d)

    def __neg__(self):
        return Lau({k: -v for k, v in self.d.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        d = {}
        for (e, j), v in self.d.items():
            for (f, k), w in o.d.items():
                key = (e + f, (j + k) % 2)
                d[key] = d.get(key, 0) + (-v * w if j + k == 2 else v * w)
        return Lau(d)

    def psi(self, r):
        """psi_r: i -> i and -s -> (-s)^r, that is s -> (-1)^(r+1) s^r."""
        d = {}
        for (e, j), v in self.d.items():
            key = (e * r, j)
            d[key] = d.get(key, 0) + (-v if (e * (r + 1)) % 2 else v)
        return Lau(d)

    def star(self):
        """The involution i -> -i, s -> 1/s."""
        return Lau({(-e, j): (-v if j else v) for (e, j), v in self.d.items()})

    def ev(self, M, N2):
        """s -> zeta_N2 and i -> zeta_4 inside Q(zeta_M); N2 and 4 divide M."""
        assert M % N2 == 0 and M % 4 == 0
        d = {}
        for (e, j), v in self.d.items():
            k = (e * (M // N2) + j * (M // 4)) % M
            d[k] = d.get(k, 0) + v
        return Cyc(M, d)

    def iszero(self):
        return not self.d

    def same(self, o):
        return (self - o).iszero()


def mmul(A, B):
    return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]


def mmap(f, A):
    return [[f(x) for x in row] for row in A]


def msame(A, B):
    return all(A[i][j].same(B[i][j]) for i in range(2) for j in range(2))


def mtr(A):
    return A[0][0] + A[1][1]


def mdet(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def third_turns():
    """The sixteen lifts to SU(2) of the eight third turns: (e0 + e1 i sx + e2 i sy + e3 i sz) / 2."""
    out = []
    h = Fr(1, 2)
    for e0 in (1, -1):
        for e1 in (1, -1):
            for e2 in (1, -1):
                for e3 in (1, -1):
                    out.append(((e0, e1, e2, e3),
                                [[Lau.const(h * e0, h * e3), Lau.const(h * e2, h * e1)],
                                 [Lau.const(-h * e2, h * e1), Lau.const(h * e0, -h * e3)]]))
    return out


def D(a):
    """diag(s^-a, s^a)."""
    return [[Lau.s(-a), Lau()], [Lau(), Lau.s(a)]]


def sigma_exponent(N, b):
    """t with zeta_M -> zeta_M^t equal to sigma_b: t = b mod N, t = 1 mod 4, M = lcm(2N, 4)."""
    M = 4 * N if N % 2 else 2 * N
    ts = [t for t in range(M) if t % N == b % N and t % 4 == 1 and gcd(t, M) == 1]
    assert len(ts) == 1
    return M, ts[0]
