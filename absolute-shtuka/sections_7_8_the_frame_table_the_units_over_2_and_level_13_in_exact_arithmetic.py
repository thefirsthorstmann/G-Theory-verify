"""Checks Theorem 7.7(a), Remark 7.8 and Proposition 8.3 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

The step V of the division (N, b) with frame F and starting unit a is the product of the six letters F E_z(n), where n
runs over a b^j mod N for j = 0, 1, 2 and then over their negatives, and E_z(n) = diag(z^n, z^-n) with z = exp(i pi/N).
A frame is a rotation of the cube, the unit quaternion q = (q0, q1, q2, q3) taken with its first nonzero entry positive
and represented in SU(2) as q0 + i(q1 sx + q2 sy + q3 sz); the turning unit is (1, 1, 1, 1)/2.

Method, exact throughout. Every frame is s^-1 times a quaternion with integer entries, with s^2 = 1, 2 or 4, so V is
s^-6 times a product of matrices whose entries are Gaussian integers times powers of z, and 8 tr V = 8 T / s^6, where T
is the trace of that product. T is computed in the ring Z[x]/(x^H + 1), H = L/2 and L = lcm(2N, 4), in which
z = x^(L/2N) and i = x^(L/4). The map x -> exp(2 pi i/L) factors through this ring, so an identity there holds in
Z[zeta_L]. To read a value, an element is reduced modulo the cyclotomic polynomial Phi_L, and it is rational exactly
when the remainder is a constant. An element of Z[x]/(Phi_n) is a unit at every place over 2 exactly when its reduction
modulo 2 is prime to Phi_n modulo 2 in F_2[x]. No step uses floating point.

Checked:
- F24: the 24 frames are 4 with s^2 = 1, 12 with s^2 = 2 and 8 with s^2 = 4, in five classes: 4 commuting with E_z (the
  identity and the turns about z), 8 third turns, 4 quarter turns about perpendicular axes, 4 half turns about axes at
  45 degrees to z, and 4 half turns about perpendicular axes.
- R78 (Remark 7.8 and Theorem 7.7(b)): at the levels 7, 9, 14 and 18, with both generators b (the two units of order six
  with b^3 = -1) and a = 1, 8 tr V is a whole number for each of the 24 frames, and the values are -5, 1, 5, -1 for the
  third turns; 7, 15, 9, 13 for the quarter turns about perpendicular axes; -9, -13, -7, -15 for the half turns at 45
  degrees; -16, 8, 16, -8 for the half turns about perpendicular axes; and 16, -16 and 0 for the commuting frames. The
  values of the first three classes are odd.
- P1 (Theorem 7.7(a)): Phi_n(-1), as an exact integer, is odd for every n from 1 to 400 that is not a power of 2 and even
  for every power of 2; its odd values are 1 and odd primes.
- P2: the levels N from 3 to 400 with a unit b of order six with b^3 = -1 (mod N) are 222, with 594 pairs (N, b), none a
  power of 2.
- P3 (Theorem 7.1 at these pairs): at each of the 594 pairs, with a = 1 and every one of the eight third turns as frame,
  8 tr V = 4 e1 - e3 exactly, where e1 and e3 are the first and third elementary symmetric functions of the three periods
  t_j = zeta_N^n_j + zeta_N^-n_j of the first half.
- P4 (Theorem 7.7(a)): at each of the 594 pairs, e3 is a unit of F_2[x]/(Phi_N), and 8 tr V = 4 e1 - e3 is a unit of
  F_2[x]/(Phi_L); both are units at every place over 2.
- P83 (Proposition 8.3): at (N, b) = (13, 10), 10^3 = -1 (mod 13) and the units fall into the two cycles
  {1, 10, 9, 12, 3, 4} and {2, 7, 5, 11, 6, 8}; with the turning unit, the two values of 8 tr V (a = 1 and a = 2) are
  irrational, with sum -7 and product -69, so they are (-7 + 5 sqrt 13)/2 and (-7 - 5 sqrt 13)/2.

Exit status 0 when every check holds. Runtime about 15 seconds.
"""
import itertools
import sys
import time
from collections import Counter, defaultdict
from math import gcd

import numpy as np
import sympy as sp

T0 = time.time()
X = sp.symbols('x')
OUT = []


def claim(tag, text, ok, info=""):
    OUT.append(bool(ok))
    print(f"[{'HOLDS' if ok else 'FAILS'}] {tag}: {text}" + (f"\n      {info}" if info else ""), flush=True)


def order(b, N):
    k, x = 1, b % N
    while x != 1:
        x = x * b % N
        k += 1
    return k


def pw2(n):
    return n & (n - 1) == 0


def lcm(a, b):
    return a * b // gcd(a, b)


class Ring:
    """Z[x]/(x^H + 1), H = L/2; an element is the array of its coefficients of x^0, ..., x^(H-1)"""

    def __init__(self, L):
        assert L % 4 == 0
        self.L, self.H = L, L // 2

    def zero(self):
        return np.zeros(self.H, dtype=np.int64)

    def mono(self, k):
        f, k = self.zero(), k % self.L
        if k >= self.H:
            f[k - self.H] = -1
        else:
            f[k] = 1
        return f

    def shift(self, f, k):                          # f x^k
        k, s = k % self.L, 1
        if k >= self.H:
            k, s = k - self.H, -1
        g = np.roll(f, k)
        g[:k] = -g[:k]
        return s * g

    def gauss(self, f, alpha, beta, k):             # (alpha + beta i) x^k f
        return alpha * self.shift(f, k) + beta * self.shift(f, k + self.L // 4)

    def mul(self, f, g):
        c = np.convolve(f, g)
        out = c[:self.H].copy()
        out[:self.H - 1] -= c[self.H:]
        return out


PHI = {}


def phi(n):
    if n not in PHI:
        PHI[n] = sp.Poly(sp.cyclotomic_poly(n, X), X)
    return PHI[n]


def reduce(f, L):
    return sp.Poly([int(c) for c in reversed(f)], X).rem(phi(L))


def rational(r):
    if r.is_zero:
        return sp.Integer(0)
    return r.LC() if r.degree() == 0 else None


def f2(coeffs):                                     # the reduction modulo 2, as a bit mask
    m = 0
    for j, c in enumerate(coeffs):
        if int(c) % 2:
            m |= 1 << j
    return m


def f2_gcd(a, b):
    while b:
        db = b.bit_length()
        while a and a.bit_length() >= db:
            a ^= b << (a.bit_length() - db)
        a, b = b, a
    return a


def frames():
    out = []
    for Q in itertools.product((-1, 0, 1), repeat=4):
        n2 = sum(x * x for x in Q)
        if n2 in (1, 2, 4) and next(x for x in Q if x) > 0:
            out.append((Q, n2))
    return out


def kind(Q, n2):
    q0, q1, q2, q3 = Q
    if q1 == q2 == 0:
        return 'commuting'
    if n2 == 4:
        return 'third'
    if q0 == 0:
        return 'half_perp' if q3 == 0 else 'half_45'
    return 'quarter_perp'


def trace_T(Q, N, b, a, R):
    """the trace of the product of the six letters su2(Q) E_z(n), in R"""
    q0, q1, q2, q3 = Q
    A, B, C, D = (q0, q3), (q2, q1), (-q2, q1), (q0, -q3)
    r = [a * pow(b, k, N) % N for k in range(3)]
    step = R.L // (2 * N)
    M = [[R.mono(0), R.zero()], [R.zero(), R.mono(0)]]
    for n in r + [-x for x in r]:
        k = n * step
        M = [[R.gauss(M[i][0], *A, k) + R.gauss(M[i][1], *C, k),
              R.gauss(M[i][0], *B, -k) + R.gauss(M[i][1], *D, -k)] for i in range(2)]
    return M[0][0] + M[1][1]


# ------------------------------------------------------------------ F24: the frames and their classes
FR = frames()
kinds = Counter(kind(Q, n2) for Q, n2 in FR)
claim("F24", "24 frames, 4 with s^2 = 1, 12 with s^2 = 2, 8 with s^2 = 4; classes commuting 4, third 8, quarter_perp 4, "
      "half_45 4, half_perp 4",
      len(FR) == 24 and Counter(n2 for Q, n2 in FR) == Counter({1: 4, 2: 12, 4: 8})
      and kinds == Counter(commuting=4, third=8, quarter_perp=4, half_45=4, half_perp=4), str(dict(sorted(kinds.items()))))

# ------------------------------------------------------------------ R78: the table of Remark 7.8
ROOTS = {N: [b for b in range(2, N) if gcd(b, N) == 1 and order(b, N) == 6 and pow(b, 3, N) == N - 1]
         for N in (7, 9, 14, 18)}
tab, nonwhole = defaultdict(set), []
for Q, n2 in FR:
    for N, bs in ROOTS.items():
        L = lcm(2 * N, 4)
        for b in bs:
            v = rational(reduce(trace_T(Q, N, b, 1, Ring(L)), L))
            w = None if v is None else sp.Rational(8 * v, n2 ** 3)
            if w is None or not w.is_integer:
                nonwhole.append((Q, N, b, w))
            else:
                tab[(kind(Q, n2), N)].add(int(w))
for c in ('third', 'quarter_perp', 'half_45', 'half_perp', 'commuting'):
    print(f"   8 tr V, {c:13s}", {N: sorted(tab[(c, N)]) for N in ROOTS})
exp = {'third': (-5, 1, 5, -1), 'quarter_perp': (7, 15, 9, 13), 'half_45': (-9, -13, -7, -15),
       'half_perp': (-16, 8, 16, -8)}
ok = (not nonwhole and all(len(bs) == 2 for bs in ROOTS.values())
      and all(tab[(c, N)] == {v} for c, vs in exp.items() for N, v in zip(ROOTS, vs))
      and all(tab[('commuting', N)] == {16, -16, 0} for N in ROOTS)
      and all(x % 2 for c in ('third', 'quarter_perp', 'half_45') for N in ROOTS for x in tab[(c, N)]))
claim("R78", "at 7, 9, 14, 18 (both generators, a = 1) 8 tr V is whole for all 24 frames: third turns -5, 1, 5, -1; "
      "quarter turns about perpendicular axes 7, 15, 9, 13; half turns at 45 degrees -9, -13, -7, -15; half turns about "
      "perpendicular axes -16, 8, 16, -8; commuting frames 16, -16 and 0; the first three classes odd", ok,
      f"generators {ROOTS}")

# ------------------------------------------------------------------ P1, P2: Phi_n(-1) and the pairs to 400
vals = {n: int(phi(n).eval(-1)) for n in range(1, 401)}
odd_vals = sorted({v for n, v in vals.items() if not pw2(n)})
claim("P1", "Phi_n(-1) is odd for every n from 1 to 400 not a power of 2 and even for every power of 2; the odd values "
      "are 1 and odd primes",
      all((vals[n] % 2 == 1) == (not pw2(n)) for n in vals) and all(v == 1 or sp.isprime(v) for v in odd_vals),
      f"odd values {odd_vals[:10]} ... {odd_vals[-3:]}; at the powers of 2: {[vals[n] for n in vals if pw2(n)]}")
pairs = [(N, b) for N in range(3, 401) for b in range(2, N) if pow(b, 3, N) == N - 1 and order(b, N) == 6]
levels = sorted({N for N, b in pairs})
claim("P2", "the levels from 3 to 400 with a unit of order six whose cube is -1 are 222, with 594 pairs (N, b), none a "
      "power of 2", len(levels) == 222 and len(pairs) == 594 and not any(pw2(N) for N in levels),
      f"{len(levels)} levels, {len(pairs)} pairs")

# ------------------------------------------------------------------ P3, P4: Theorem 7.1 and the places over 2
thirds = [Q for Q, n2 in FR if kind(Q, n2) == 'third']
rel, bad_e3, bad_w = Counter(), [], []
for N, b in pairs:
    L = lcm(2 * N, 4)
    R = Ring(L)
    r = [pow(b, k, N) for k in range(3)]
    t = [R.mono(m * (L // N)) + R.mono(-m * (L // N)) for m in r]
    W = 4 * (t[0] + t[1] + t[2]) - R.mul(R.mul(t[0], t[1]), t[2])
    for Q in thirds:
        rel['8 tr V = 4 e1 - e3' if np.array_equal(trace_T(Q, N, b, 1, R), 8 * W) else 'other'] += 1
    e3 = 0
    for s1, s2, s3 in itertools.product((1, -1), repeat=3):
        e3 ^= 1 << ((s1 * r[0] + s2 * r[1] + s3 * r[2]) % N)
    if f2_gcd(f2(reversed(phi(N).all_coeffs())), e3) != 1:
        bad_e3.append((N, b))
    if f2_gcd(f2(reversed(phi(L).all_coeffs())), f2(W)) != 1:
        bad_w.append((N, b))
claim("P3", "at each of the 594 pairs, a = 1, every third turn gives 8 tr V = 4 e1 - e3 exactly",
      rel == Counter({'8 tr V = 4 e1 - e3': 8 * 594}), str(dict(rel)))
claim("P4", "at each of the 594 pairs, e3 is a unit of F_2[x]/(Phi_N) and 8 tr V a unit of F_2[x]/(Phi_L), so both are "
      "units at every place over 2", not bad_e3 and not bad_w, f"failures: {bad_e3[:5]} {bad_w[:5]}")

# ------------------------------------------------------------------ P83: the two cycles at (13, 10)
cycles = [[a * pow(10, k, 13) % 13 for k in range(6)] for a in (1, 2)]
L, R = 52, Ring(52)
T1, T2 = (trace_T((1, 1, 1, 1), 13, 10, a, R) for a in (1, 2))
s, p = rational(reduce(T1 + T2, L)), rational(reduce(R.mul(T1, T2), L))
irr = rational(reduce(T1, L)) is None and rational(reduce(T2, L)) is None
claim("P83", "at (13, 10), 10^3 = -1, the cycles {1, 10, 9, 12, 3, 4} and {2, 7, 5, 11, 6, 8}; with the turning unit the "
      "two values of 8 tr V are irrational with sum -7 and product -69, that is (-7 +- 5 sqrt 13)/2",
      pow(10, 3, 13) == 12 and cycles == [[1, 10, 9, 12, 3, 4], [2, 7, 5, 11, 6, 8]] and irr
      and s is not None and p is not None and sp.Rational(s, 8) == -7 and sp.Rational(p, 64) == -69,
      f"sum {None if s is None else sp.Rational(s, 8)}, product {None if p is None else sp.Rational(p, 64)}")

print(f"\n{sum(OUT)} of {len(OUT)} hold; runtime {time.time() - T0:.1f} s")
sys.exit(0 if all(OUT) else 1)
