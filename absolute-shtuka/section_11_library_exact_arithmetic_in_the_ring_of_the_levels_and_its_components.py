"""
Exact arithmetic shared by the programs (Sections 9 to 11, version 9 of the paper).

What it provides, in words.

- The ring k[I, T]/(I^2 + 1, m(T)), where k is the rational field (exact, fractions.Fraction) or a prime field
  F_p (integers modulo p), and m(T) is T^N - 1 or a cyclotomic polynomial Phi_d(T). With m = T^N - 1 and k = Q this is
  Soule's ring with the coefficients Z[i], tensored with Q: the ring called S (x) Q in Section 11 of the paper. With
  m = Phi_d it is the component of level d, the field Q(zeta_d, i).
- The ring maps used in Proposition 11.6: the letter sigma_b (T -> T^b, i fixed), the Frobenius lift psi_l
  (T -> T^l, i -> -i), the projection of S (x) Q onto the component of level d, and the embedding iota of the
  component of level d' = d/gcd(d, l) into the component of level d that psi_l induces.
- 2 x 2 matrices over these rings, the sixteen signed third turns, the torsion extension Y = F diag(u^-a, u^a),
  the matrix of a power of a semilinear map, and Gaussian elimination over Q or F_p.

An element is a tuple of 2n entries of k, n = deg m: entry 2k is the real part and entry 2k+1 the imaginary part of
the coefficient of T^k. Nothing here is floating point.
"""
from fractions import Fraction as Fr
from math import gcd


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def poly_mul_int(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def poly_divexact_int(a, b):
    a = a[:]
    q = [0] * (len(a) - len(b) + 1)
    for k in range(len(a) - len(b), -1, -1):
        c = a[k + len(b) - 1] // b[-1]
        q[k] = c
        for j, y in enumerate(b):
            a[k + j] -= c * y
    assert all(x == 0 for x in a), "division was not exact"
    return q


_CYC = {}


def cyclotomic(n):
    """Coefficients of Phi_n, lowest degree first."""
    if n in _CYC:
        return _CYC[n]
    num = [-1] + [0] * (n - 1) + [1]
    for d in divisors(n):
        if d < n:
            num = poly_divexact_int(num, cyclotomic(d))
    _CYC[n] = num
    return num


def phi(n):
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


class Alg:
    """k[I, T]/(I^2 + 1, m(T)); k = Q if p is None, else F_p. `period` is an integer with T^period = 1."""

    def __init__(self, mod, period, p=None, name=""):
        assert mod[-1] == 1
        self.mod = mod
        self.n = len(mod) - 1
        self.period = period
        self.p = p
        self.name = name
        n = self.n
        self.zero = tuple([self._k(0)] * (2 * n))
        one = [self._k(0)] * (2 * n)
        one[0] = self._k(1)
        self.one = tuple(one)
        # table of T^r reduced modulo m, r = 0 .. period-1, as real coefficient lists of length n
        tab = []
        cur = [0] * n
        cur[0] = 1
        for r in range(period):
            tab.append(cur[:])
            nxt = [0] + cur
            top = nxt[n]
            nxt = nxt[:n]
            if top:
                for j in range(n):
                    nxt[j] -= top * mod[j]
            cur = nxt
        assert cur == tab[0], "T^period is not 1 modulo m"
        self.Tpow = tab

    def _k(self, x):
        if self.p is None:
            return Fr(x)
        return int(x) % self.p

    def const(self, re, im=0):
        v = list(self.zero)
        v[0] = self._k(re)
        v[1] = self._k(im)
        return tuple(v)

    def kinv(self, x):
        if self.p is None:
            return Fr(1) / x
        return pow(x, self.p - 2, self.p)

    def scal(self, c, x):
        """c is an element of k: a Fraction or an integer over Q, an integer over F_p."""
        if self.p is None:
            c = Fr(c)
            return tuple(c * a for a in x)
        c = int(c) % self.p
        return tuple((c * a) % self.p for a in x)

    def add(self, x, y):
        if self.p is None:
            return tuple(a + b for a, b in zip(x, y))
        p = self.p
        return tuple((a + b) % p for a, b in zip(x, y))

    def sub(self, x, y):
        if self.p is None:
            return tuple(a - b for a, b in zip(x, y))
        p = self.p
        return tuple((a - b) % p for a, b in zip(x, y))

    def neg(self, x):
        if self.p is None:
            return tuple(-a for a in x)
        p = self.p
        return tuple((-a) % p for a in x)

    def is_zero(self, x):
        return all(a == 0 for a in x)

    def mul(self, x, y):
        n = self.n
        m = 2 * n - 1
        re = [0] * m
        im = [0] * m
        for i in range(n):
            a, b = x[2 * i], x[2 * i + 1]
            if a == 0 and b == 0:
                continue
            for j in range(n):
                c, d = y[2 * j], y[2 * j + 1]
                if c == 0 and d == 0:
                    continue
                re[i + j] += a * c - b * d
                im[i + j] += a * d + b * c
        mod = self.mod
        for k in range(m - 1, n - 1, -1):
            cr, ci = re[k], im[k]
            if cr == 0 and ci == 0:
                continue
            for j in range(n):
                mj = mod[j]
                if mj:
                    re[k - n + j] -= cr * mj
                    im[k - n + j] -= ci * mj
        out = []
        if self.p is None:
            for k in range(n):
                out.append(Fr(re[k]))
                out.append(Fr(im[k]))
        else:
            p = self.p
            for k in range(n):
                out.append(re[k] % p)
                out.append(im[k] % p)
        return tuple(out)

    def power(self, x, e):
        assert e >= 0
        r = self.one
        b = x
        while e:
            if e & 1:
                r = self.mul(r, b)
            b = self.mul(b, b)
            e >>= 1
        return r

    def monomial(self, c_pow_of_i, k):
        """i^c * T^k."""
        v = [self._k(0)] * (2 * self.n)
        row = self.Tpow[k % self.period]
        c = c_pow_of_i % 4
        for j, t in enumerate(row):
            if t == 0:
                continue
            if c == 0:
                v[2 * j] = self._k(t)
            elif c == 1:
                v[2 * j + 1] = self._k(t)
            elif c == 2:
                v[2 * j] = self._k(-t)
            else:
                v[2 * j + 1] = self._k(-t)
        return tuple(v)

    def from_poly(self, coeffs):
        """coeffs: list of (re, im) for T^0, T^1, ...; reduced modulo m using T^period = 1."""
        acc = list(self.zero)
        for k, (a, b) in enumerate(coeffs):
            if a == 0 and b == 0:
                continue
            row = self.Tpow[k % self.period]
            for j, t in enumerate(row):
                if t:
                    acc[2 * j] = acc[2 * j] + self._k(a) * t
                    acc[2 * j + 1] = acc[2 * j + 1] + self._k(b) * t
        if self.p is not None:
            acc = [a % self.p for a in acc]
        return tuple(acc)


def hom(x, src, dst, e, conj):
    """The map f(T, i) -> f(T^e, +-i) from src to dst (conj: i -> -i). The caller answers for its being a ring map."""
    acc = [0] * (2 * dst.n)
    per = dst.period
    for k in range(src.n):
        a, b = x[2 * k], x[2 * k + 1]
        if a == 0 and b == 0:
            continue
        if conj:
            b = -b
        row = dst.Tpow[(e * k) % per]
        for j, t in enumerate(row):
            if t:
                acc[2 * j] += a * t
                acc[2 * j + 1] += b * t
    if dst.p is not None:
        acc = [a % dst.p for a in acc]
    else:
        acc = [Fr(a) for a in acc]
    return tuple(acc)


# ---------------- 2 x 2 matrices: tuples (a, b, c, d) for [[a, b], [c, d]] ----------------

def mmul(R, X, Y):
    a, b, c, d = X
    e, f, g, h = Y
    return (R.add(R.mul(a, e), R.mul(b, g)), R.add(R.mul(a, f), R.mul(b, h)),
            R.add(R.mul(c, e), R.mul(d, g)), R.add(R.mul(c, f), R.mul(d, h)))


def madd(R, X, Y):
    return tuple(R.add(x, y) for x, y in zip(X, Y))


def msub(R, X, Y):
    return tuple(R.sub(x, y) for x, y in zip(X, Y))


def mscal(R, s, X):
    """multiply the matrix X by the ring element s."""
    return tuple(R.mul(s, x) for x in X)


def mmap(f, X):
    return tuple(f(x) for x in X)


def mident(R):
    return (R.one, R.zero, R.zero, R.one)


def mzero(R):
    return (R.zero, R.zero, R.zero, R.zero)


def mtrace(R, X):
    return R.add(X[0], X[3])


def mdet(R, X):
    return R.sub(R.mul(X[0], X[3]), R.mul(X[1], X[2]))


def mis_zero(R, X):
    return all(R.is_zero(x) for x in X)


def mflat(X):
    out = []
    for x in X:
        out.extend(x)
    return out


def munflat(R, v):
    L = 2 * R.n
    return tuple(tuple(v[k * L:(k + 1) * L]) for k in range(4))


# ---------------- the sixteen signed third turns ----------------

def third_turns():
    """(1/2)(a + i(b sx + c sy + d sz)), a, b, c, d = +-1, as entries (re, im) times 1/2:
    [[a + i d, c + i b], [-c + i b, a - i d]] / 2."""
    out = []
    for a in (1, -1):
        for b in (1, -1):
            for c in (1, -1):
                for d in (1, -1):
                    out.append(((a, b, c, d), ((a, d), (c, b), (-c, b), (a, -d))))
    return out


def third_turn_matrix(R, entries):
    half = R.kinv(R._k(2))
    return tuple(R.const(half * R._k(re), half * R._k(im)) for (re, im) in entries)


# ---------------- levels ----------------

LEVELS = {7: dict(l=7, letters=(3, 5), units=[(2, 4)]),
          9: dict(l=3, letters=(2, 5), units=[(2, 5)]),
          14: dict(l=7, letters=(3, 5), units=[(1, 11), (3, 4)]),
          18: dict(l=3, letters=(5, 11), units=[(1, 14), (3, 5)])}
# units: pairs (c, k) with u = i^c T^k, whose component of level N is zeta_2N (checked in part 1): the paper's
# -T^4 at level 7, -T^5 at level 9, iT^11 and -iT^4 at level 14, iT^14 and -iT^5 at level 18.


def unit_classes(N):
    return [a for a in range(1, N) if gcd(a, N) == 1]


def sigma_on(R, b):
    return lambda x: hom(x, R, R, b, False)


def torsion_Y(R, F, c, k, a):
    """F diag(u^-a, u^a), u = i^c T^k, in the ring R (S (x) Q or a component)."""
    um = R.monomial(-c * a, -k * a)
    up = R.monomial(c * a, k * a)
    D = (um, R.zero, R.zero, up)
    return mmul(R, F, D)


def power_matrix(R, Y, sig, n):
    """Matrix of (v -> Y sig(v))^n for n >= 0: Y sig(Y) ... sig^(n-1)(Y)."""
    P = mident(R)
    Yk = Y
    for _ in range(n):
        P = mmul(R, P, Yk)
        Yk = mmap(sig, Yk)
    return P


def minv(R, X):
    """Inverse of a 2 x 2 matrix whose determinant is a nonzero element of k (re, im parts constant)."""
    det = mdet(R, X)
    # det must be a constant a + b i
    assert all(v == 0 for v in det[2:]), "determinant is not a constant"
    a, b = det[0], det[1]
    nrm = a * a + b * b
    assert nrm != 0
    if R.p is None:
        inv = R.const(a / nrm, -b / nrm)
    else:
        ni = R.kinv(nrm % R.p)
        inv = R.const(a * ni, (-b) * ni)
    adj = (X[3], R.neg(X[1]), R.neg(X[2]), X[0])
    return mscal(R, inv, adj)


# ---------------- linear algebra over k ----------------

def rank_and_nullspace(rows, ncols, p=None, want_null=False):
    """Row reduce a list of rows (each a list of length ncols). Returns (rank, nullspace basis or None)."""
    M = [list(r) for r in rows]
    piv_cols = []
    r = 0
    nr = len(M)
    for c in range(ncols):
        pr = None
        for i in range(r, nr):
            if M[i][c] != 0:
                pr = i
                break
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        pv = M[r][c]
        if p is None:
            inv = Fr(1) / pv
            M[r] = [x * inv for x in M[r]]
        else:
            inv = pow(pv, p - 2, p)
            M[r] = [(x * inv) % p for x in M[r]]
        rowr = M[r]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                if p is None:
                    M[i] = [x - f * y for x, y in zip(M[i], rowr)]
                else:
                    M[i] = [(x - f * y) % p for x, y in zip(M[i], rowr)]
        piv_cols.append(c)
        r += 1
        if r == nr:
            break
    null = None
    if want_null:
        null = []
        free = [c for c in range(ncols) if c not in piv_cols]
        for fc in free:
            v = [0] * ncols if p is not None else [Fr(0)] * ncols
            v[fc] = 1 if p is not None else Fr(1)
            for i, pc in enumerate(piv_cols):
                x = M[i][fc]
                v[pc] = (-x) % p if p is not None else -x
            null.append(v)
    return r, null


def operator_matrix(R, op):
    """Matrix over k of a k-linear map op on 2 x 2 matrices over R. Returns the list of rows (outputs x inputs)."""
    L = 2 * R.n
    dim = 4 * L
    cols = []
    for t in range(dim):
        v = [R._k(0)] * dim
        v[t] = R._k(1)
        E = munflat(R, v)
        cols.append(mflat(op(E)))
    nout = len(cols[0])
    rows = [[cols[t][i] for t in range(dim)] for i in range(nout)]
    return rows, dim
