"""
section_13_10_library_the_ring_z_zeta_4n_exactly_and_modulo_a_power_of_two: exact arithmetic in O = Z[zeta_4N] (N odd), and in O/2^M, written for these programs.

It shares no code with any other program of this folder. Conventions, all stated:

  y      = zeta_4N, a root of Phi_4N.  An element of O is the list of its D = 2*phi(N) integer
           coordinates in the power basis 1, y, ..., y^(D-1), which is a Z-basis of O.
  i      = y^N,  zeta_N = y^4,  z = zeta_2N = y^2,  pi = 1 + i.
  sigma_c (c prime to N): the automorphism that fixes i and carries zeta_N to zeta_N^c.  It is
           y -> y^e with e = 1 mod 4 and e = c mod N.  For c = 2 this gives z -> -z^2.
  O/pi   = F_2[x]/Phi_N(x), by y -> x^v with 4v = 1 mod N (so that i -> 1 and zeta_N -> x).
           Residues are kept modulo x^N - 1 as bit masks; "a unit at every place over 2" is
           gcd(residue, Phi_N mod 2) = 1, and "not zero at any place over 2", for a list of
           elements, is gcd(all residues, Phi_N mod 2) = 1.
"""
from math import gcd

def poly_mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                c[i + j] += ai * bj
    return c

def poly_divexact(a, b):
    a = a[:]
    q = [0] * (len(a) - len(b) + 1)
    for k in range(len(a) - len(b), -1, -1):
        q[k] = a[k + len(b) - 1] // b[-1]
        for j, bj in enumerate(b):
            a[k + j] -= q[k] * bj
    assert not any(a), "division is not exact"
    return q

_cyc = {}
def cyclotomic(n):
    if n in _cyc:
        return _cyc[n]
    num = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            num = poly_divexact(num, cyclotomic(d))
    _cyc[n] = num
    return num

def phi(n):
    return sum(1 for a in range(1, n + 1) if gcd(a, n) == 1)

def order(a, n):
    k, x = 1, a % n
    while x != 1:
        x = x * a % n
        k += 1
    return k

class Ring:
    def __init__(self, N):
        assert N % 2 == 1 and N >= 3
        self.N, self.L, self.L2 = N, 4 * N, 2 * N
        self.Phi = cyclotomic(4 * N)
        self.D = len(self.Phi) - 1
        assert self.D == 2 * phi(N)
        self.sparse = [(s, c) for s, c in enumerate(self.Phi[:-1]) if c]
        self.v = pow(4, -1, N)
        self.PhiN2 = sum(1 << s for s, c in enumerate(cyclotomic(N)) if c % 2)
        self.one = self.const(1)
        self.i = self.ypow(N)
        self.pi = self.add(self.one, self.i)

    # ---- elements -------------------------------------------------------------------------
    def reduce(self, c, mod=None):
        c = c[:] + [0] * (self.L2 - len(c))
        D = self.D
        for j in range(self.L2 - 1, D - 1, -1):
            q = c[j]
            if q:
                for s, co in self.sparse:
                    c[j - D + s] -= q * co
        c = c[:D]
        if mod:
            c = [x % mod for x in c]
        return c

    def const(self, a):
        return [a] + [0] * (self.D - 1)

    def ypow(self, j):
        j %= self.L
        c = [0] * self.L2
        if j >= self.L2:
            c[j - self.L2] = -1
        else:
            c[j] = 1
        return self.reduce(c)

    def gauss(self, p, q):
        return self.add(self.const(p), self.scal(q, self.i))

    def add(self, a, b, mod=None):
        c = [x + y for x, y in zip(a, b)]
        return [x % mod for x in c] if mod else c

    def sub(self, a, b, mod=None):
        c = [x - y for x, y in zip(a, b)]
        return [x % mod for x in c] if mod else c

    def scal(self, k, a, mod=None):
        c = [k * x for x in a]
        return [x % mod for x in c] if mod else c

    def mul(self, a, b, mod=None):
        L2 = self.L2
        c = [0] * L2
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        k = i + j
                        if k >= L2:
                            c[k - L2] -= ai * bj
                        else:
                            c[k] += ai * bj
        return self.reduce(c, mod)

    def exponent(self, c):
        """e with e = 1 mod 4 and e = c mod N: sigma_c is y -> y^e."""
        for e in range(1, self.L, 4):
            if (e - c) % self.N == 0:
                return e
        raise ValueError

    def sigma(self, a, e, mod=None):
        c = [0] * self.L2
        for j, aj in enumerate(a):
            if aj:
                k = e * j % self.L
                if k >= self.L2:
                    c[k - self.L2] -= aj
                else:
                    c[k] += aj
        return self.reduce(c, mod)

    def is_zero(self, a, mod=None):
        return not any((x % mod) if mod else x for x in a)

    # ---- the residue ring O/pi = F_2[x]/Phi_N -----------------------------------------------
    def residue(self, a):
        """bit mask of the image in F_2[x]/(x^N - 1); only its class modulo Phi_N is meant."""
        r = 0
        for j, aj in enumerate(a):
            if aj & 1:
                r ^= 1 << (self.v * j % self.N)
        return r

    @staticmethod
    def f2_mod(a, b):
        db = b.bit_length()
        while a.bit_length() >= db:
            a ^= b << (a.bit_length() - db)
        return a

    @classmethod
    def f2_gcd(cls, a, b):
        while b:
            a, b = b, cls.f2_mod(a, b)
        return a

    @staticmethod
    def f2_mul(a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            a <<= 1
            b >>= 1
        return r

    def unit_at_every_place(self, a):
        return self.f2_gcd(self.PhiN2, self.f2_mod(self.residue(a), self.PhiN2)) == 1

    def nonzero_at_every_place(self, elements):
        g = self.PhiN2
        for a in elements:
            g = self.f2_gcd(g, self.f2_mod(self.residue(a), self.PhiN2))
        return g == 1

    def f2_inverse(self, abar):
        """inverse of abar modulo Phi_N over F_2, by the extended Euclidean algorithm."""
        r0, r1, s0, s1 = self.PhiN2, self.f2_mod(abar, self.PhiN2), 0, 1
        while r1:
            q, a = 0, r0
            d1 = r1.bit_length()
            while a.bit_length() >= d1:
                sh = a.bit_length() - d1
                q ^= 1 << sh
                a ^= r1 << sh
            r0, r1, s0, s1 = r1, a, s1, s0 ^ self.f2_mul(q, s1)
        assert r0 == 1, "not a unit modulo pi"
        return self.f2_mod(s0, self.PhiN2)

    def inverse(self, a, mod):
        """inverse in O/mod (mod a power of 2) of an element that is a unit modulo pi."""
        bbar = self.f2_inverse(self.residue(a))
        b = self.const(0)
        j = 0
        while bbar >> j:
            if (bbar >> j) & 1:
                b = self.add(b, self.ypow(4 * j))
            j += 1
        two = self.const(2)
        steps = 2 * mod.bit_length().bit_length() + 4
        for _ in range(steps):
            b = self.mul(b, self.sub(two, self.mul(a, b, mod), mod), mod)
        assert self.is_zero(self.sub(self.mul(a, b, mod), self.one), mod), "inverse failed"
        return b

    def all_divisible(self, a, k):
        """every coordinate divisible by 2^k (divisibility by 2^k in O, the basis being a Z-basis)."""
        return all(x % (1 << k) == 0 for x in a)

# ---- 2 x 2 matrices, as tuples (a, b, c, d) for [[a, b], [c, d]] ------------------------------
def m_mul(R, A, B, mod=None):
    a, b, c, d = A
    e, f, g, h = B
    return (R.add(R.mul(a, e, mod), R.mul(b, g, mod), mod), R.add(R.mul(a, f, mod), R.mul(b, h, mod), mod),
            R.add(R.mul(c, e, mod), R.mul(d, g, mod), mod), R.add(R.mul(c, f, mod), R.mul(d, h, mod), mod))

def m_sig(R, A, e, mod=None):
    return tuple(R.sigma(x, e, mod) for x in A)

def m_add(R, A, B, mod=None):
    return tuple(R.add(x, y, mod) for x, y in zip(A, B))

def m_sub(R, A, B, mod=None):
    return tuple(R.sub(x, y, mod) for x, y in zip(A, B))

def m_scal(R, s, A, mod=None):
    return tuple(R.mul(s, x, mod) for x in A)

def m_adj(R, A, mod=None):
    a, b, c, d = A
    z = R.const(0)
    return (d, R.sub(z, b, mod), R.sub(z, c, mod), a)

def m_tr(R, A, mod=None):
    return R.add(A[0], A[3], mod)

def m_det(R, A, mod=None):
    return R.sub(R.mul(A[0], A[3], mod), R.mul(A[1], A[2], mod), mod)

def m_zero(R, A, mod=None):
    return all(R.is_zero(x, mod) for x in A)

def m_red(R, A, mod):
    return tuple([x % mod for x in a] for a in A)
