#!/usr/bin/env python3
"""
Exact arithmetic in O/2^K, O = W(F_8)[i], (27 December 2026).

Shared by the programs of this folder. Written independently of the version 8 archive: the archive reduces
elements of Q(zeta_28) through Hensel-lifted factors of the seventh cyclotomic polynomial; this module works
in Z[x]/(x^3 + x + 1, 2^K), which is W(F_8)/2^K because x^3 + x + 1 is irreducible modulo 2, and sends
zeta_7 to a Teichmueller representative.

Stated in words:
- An element of O/2^K is a pair (a, b) = a + b i with a, b polynomials of degree < 3 over Z/2^K.
- pi = 1 + i, pi^2 = 2 i, pi^4 = -4, so O/pi^(2K) = O/2^K.
- Every element of O is uniquely a series sum [x_j] pi^j with x_j in F_8 and [.] the Teichmueller map;
  digits() returns the first n of the x_j, each as an integer 0..7 (bits = coefficients of 1, x, x^2).
- The Frobenius of O over Z_2[i] raises each Teichmueller digit to its square and fixes pi.
"""
K = 12                      # work modulo 2^K = pi^(2K); 24 digits available
MOD = 1 << K
H = (1, 1, 0)               # x^3 = -x - 1  (x^3 + x + 1 = 0), low to high: -1 - x

def padd(a, b): return tuple((u + v) % MOD for u, v in zip(a, b))
def psub(a, b): return tuple((u - v) % MOD for u, v in zip(a, b))
def pmul(a, b):
    r = [0] * 5
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                r[i + j] += u * v
    for k in (4, 3):        # x^k = x^(k-3) * (-1 - x)
        c = r[k]
        if c:
            r[k - 3] -= c; r[k - 2] -= c; r[k] = 0
    return tuple(v % MOD for v in r[:3])
PZERO, PONE = (0, 0, 0), (1, 0, 0)

class O:
    """a + b i in W(F_8)[i] modulo 2^K."""
    __slots__ = ("a", "b")
    def __init__(s, a, b=PZERO): s.a = tuple(v % MOD for v in a); s.b = tuple(v % MOD for v in b)
    def __add__(s, o): return O(padd(s.a, o.a), padd(s.b, o.b))
    def __sub__(s, o): return O(psub(s.a, o.a), psub(s.b, o.b))
    def __neg__(s): return O(psub(PZERO, s.a), psub(PZERO, s.b))
    def __mul__(s, o):
        return O(psub(pmul(s.a, o.a), pmul(s.b, o.b)), padd(pmul(s.a, o.b), pmul(s.b, o.a)))
    def __eq__(s, o): return s.a == o.a and s.b == o.b
    def __hash__(s): return hash((s.a, s.b))
    def __pow__(s, n):
        r = ONE; q = s
        while n:
            if n & 1: r = r * q
            q = q * q; n >>= 1
        return r
    def res(s):             # residue in F_8 = F_2[x]/(x^3 + x + 1): i = 1 mod pi
        return sum((((u + v) & 1) << k) for k, (u, v) in enumerate(zip(s.a, s.b)))
    def is_unit(s): return s.res() != 0
    def inv(s):             # Newton iteration from the residue inverse x^6
        assert s.is_unit()
        y = s ** 6
        for _ in range(2 * K + 6): y = y * (TWO - s * y)
        assert s * y == ONE
        return y
    def div_pi(s):          # exact division by pi = 1 + i:  (a + b i)(1 - i)/2 = ((a + b) + (b - a) i)/2
        su = padd(s.a, s.b); di = psub(s.b, s.a)
        assert all(v % 2 == 0 for v in su + di), "not divisible by pi"
        return O(tuple(v // 2 for v in su), tuple(v // 2 for v in di))
    # note: division by 2 loses one bit of 2-adic precision; callers stay within the precision they need
ZERO, ONE, TWO = O(PZERO), O(PONE), O((2, 0, 0))
I = O(PZERO, PONE)
PI = O(PONE, PONE)

def from_f8(r): return O(tuple((r >> k) & 1 for k in range(3)))
def teich(r):
    """Teichmueller representative of r in F_8 (integer 0..7), modulo 2^K."""
    y = from_f8(r)
    for _ in range(K + 2): y = y ** 8
    return y
TEICH = [teich(r) for r in range(8)]

def digits(x, n):
    """The first n Teichmueller digits of x (precision: n <= 2K - 2n is assumed by the callers)."""
    out = []
    for _ in range(n):
        r = x.res(); out.append(r)
        x = (x - TEICH[r]).div_pi()
    return out
def from_digits(ds):
    x = ZERO; p = ONE
    for d in ds:
        x = x + TEICH[d] * p; p = p * PI
    return x

# F_8 arithmetic on integers 0..7 (bits low to high), modulus x^3 + x + 1
def f8mul(u, v):
    r = 0
    for k in range(3):
        if (v >> k) & 1: r ^= u << k
    for k in (4, 3):
        if (r >> k) & 1: r ^= (0b1011 << (k - 3))
    return r
def f8inv(u):
    assert u != 0
    r = 1
    for _ in range(6): r = f8mul(r, u)
    return r
def f8pow(u, n):
    r = 1
    for _ in range(n): r = f8mul(r, u)
    return r
F8NAME = {0: "0", 1: "1", 2: "w", 3: "w+1", 4: "w^2", 5: "w^2+1", 6: "w^2+w", 7: "w^2+w+1"}

if __name__ == "__main__":
    # self-checks
    assert PI * PI == TWO * I and (PI ** 4) == O((MOD - 4, 0, 0))
    tau = TEICH[2]
    assert tau ** 7 == ONE and tau != ONE
    phi7 = ZERO
    for k in range(7): phi7 = phi7 + tau ** k
    assert phi7 == ZERO
    for r in range(8):
        for s in range(8):
            assert (TEICH[r] * TEICH[s]) == TEICH[f8mul(r, s)]
    for r in range(1, 8): assert f8mul(r, f8inv(r)) == 1
    assert digits(from_digits([3, 5, 0, 7, 1, 2]), 6) == [3, 5, 0, 7, 1, 2]
    print("the Witt vectors with i over the field of eight elements: self-checks passed (pi^2 = 2i, pi^4 = -4, Teichmueller map multiplicative,")
    print("  tau = [w] a primitive seventh root of unity with Phi_7(tau) = 0, digits round-trip) modulo 2^%d" % K)
