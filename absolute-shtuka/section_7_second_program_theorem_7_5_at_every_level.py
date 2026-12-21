"""Checks Theorem 7.5 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 2, doi:10.5281/zenodo.25237675.

The statement. For N >= 3, zeta = exp(2 pi i/N), and units a, b, c modulo N in three distinct pairs {x, -x}, put
t_r = zeta^r + zeta^-r and T = 4(t_a + t_b + t_c) - t_a t_b t_c, which is 8 tr V by Theorem 7.1 of the paper. T is
rational exactly when N is 7, 9, 14 or 18, on the triples (1, 2, 3), (1, 2, 4), (1, 3, 5), (1, 5, 7), where T is -5, 1,
5, -1. T is a sum of fourteen roots of unity with weight: weight 4 at the exponents +-a, +-b, +-c, and weight -1 at the
eight slots e1 a + e2 b + e3 c.

The proof. Steps 1 to 5 of the proof of Theorem 7.5 show that a rational T needs N in the list L of Step 6: prime
factors among 2, 3, 5, 7 and N/rad(N) among 1, 2, 3, 4, 6. The second exhaustion, stated after the proof, uses the
argument of Step 5 only from the prime 17 on, where it is a count of occupied classes; it shows that a rational T needs
N in the list L': prime factors among 2, 3, 5, 7, 11, 13 and N/rad(N) among 1, 2, 3, 4, 6. This program makes the
finite computations of Step 6 and of the second exhaustion, tests the case analyses of Steps 2 to 5 on every pattern of
residues up to a bound, and decides every triple at every level from 3 to 2000 without the steps.

The criterion by which a sum of roots of unity is decided by its images modulo a prime. Section 14 of the paper relies
on it. Let l be a prime with l = 1 (mod N), and let g be a whole number of order exactly N modulo l.
- (a) For each unit u modulo N, g^u is a root of the cyclotomic polynomial Phi_N modulo l, and these phi(N) roots are
  distinct modulo l.
- (b) Let P be a polynomial with whole-number coefficients whose absolute values sum to less than l, and let
  beta = P(zeta). Then beta = 0 exactly when P(g^u) = 0 (mod l) for every unit u.
- (c) Let l > 64. Then T is rational exactly when one whole number q with |q| <= 32 is congruent modulo l to the image
  of T under zeta -> g^u for every unit u, and then T = q.
- (d) Let l > 64 and let w be a unit. Then sigma_w(T) = T, where sigma_w is the automorphism zeta -> zeta^w, exactly
  when the images of T under zeta -> g^v and under zeta -> g^(wv) agree modulo l for every unit v.
Proof. (a) g^u has order exactly N modulo l. Since X^N - 1 is the product of Phi_d over the divisors d of N, some
Phi_d(g^u) vanishes modulo l. Since Phi_d divides X^d - 1, a divisor d < N would give (g^u)^d = 1 (mod l), against the
order. So Phi_N(g^u) = 0 (mod l), and the g^u are distinct modulo l because g has order N.
(b) Phi_N is monic and, by the irreducibility of the cyclotomic polynomials, it is the minimal polynomial of zeta over
Q. Division gives P = Q Phi_N + R with whole-number polynomials Q and R and deg R < phi(N). Then beta = R(zeta), and
P(g^u) = R(g^u) (mod l) by (a). If beta = 0 then R = 0, because 1, zeta, ..., zeta^(phi(N) - 1) are linearly
independent over Q, and every image vanishes. Conversely, let every image vanish. Then R modulo l has degree below
phi(N) and phi(N) distinct roots in the field of l elements, so it is zero modulo l, and R = l R1 with R1 a
whole-number polynomial. The number gamma = R1(zeta) = beta/l is an algebraic integer, and each of its conjugates is
R1(zeta^u) = P(zeta^u)/l for a unit u, of modulus below 1 by the bound on the coefficients. The norm of gamma, the
product of its conjugates, is then a whole number of modulus below 1. So it is 0, and gamma = 0 and beta = 0.
(c) T is an algebraic integer, so if it is rational it is a whole number q; T is real and |T| <= 32, since the absolute
values of the fourteen weights sum to 6 x 4 + 8 = 32. Then (b) applies to T - q, whose coefficients sum in absolute
value to at most 64 < l, so every image is q modulo l. Conversely, if every image is q modulo l, then T - q = 0 by (b).
(d) This is (b) for sigma_w(T) - T, whose coefficients sum in absolute value to at most 64.

Two exact methods decide whether T is rational.
- M1. Whole-number coordinates modulo the cyclotomic polynomial Phi_N, which this program builds from the factors
  x^d - 1. Since 1, zeta, ..., zeta^(phi(N) - 1) is a basis of Z[zeta], T is rational exactly when the coordinates of
  x, ..., x^(phi(N) - 1) vanish.
- M2. Let l be a prime with l = 1 (mod N), 2^30 < l < 2^31, proved prime here by trial division, and g of order exactly
  N modulo l. For each unit u, zeta -> g^u is a ring homomorphism from Z[zeta] to the field of l elements. By (c) of
  the criterion, T is rational exactly when one whole number q with |q| <= 32 is its image for every u. One image
  outside that window, or two images that differ, prove T irrational. Membership of T in a subfield is decided by (d),
  as invariance under the subfield's group: Q(zeta_rad(N)) is the fixed field of the units = 1 (mod rad(N)), and
  Q(zeta_(N/p)) that of the units = 1 (mod N/p). Every product is below 2^62, so the 64-bit arithmetic is exact.
No decision rests on floating point.

Checked, all exact:
- K1: L has 42 levels from 3 on, the largest 1260, 35 of them with three pairs of units or more; L' has 174 levels, the
  largest 180180, 132 of them outside L.
- K2: at every level of L, over every unordered triple of three distinct pairs, with no reduction by multiplication
  by a unit (805,080 triples), T is rational exactly at 7, 9, 14, 18 on the four triples, with -5, 1, 5, -1, and M1 and
  M2 agree on every triple. This is the exhaustion of Step 6.
- K3: at the 132 levels of L' outside L, over every triple up to multiplication by a unit, no T is rational (M2). With
  K2 this is the second exhaustion.
- K4: the case analyses of Steps 4 and 5 as mechanical tests on the pattern of classes: (a) for every modulus from 3
  to 120, a pattern of units (1, b, c) passes the vanishing test of Step 4 only at 3, 4 and 6; (b) for every prime from
  11 to 127 no pattern passes the equal-value test of Step 5, and at 5 and 7 some pattern does.
- K4(a) by step and K4(b) by case: on the patterns of K4, each statement of Steps 2, 3 and 5 as the proof writes it:
  the number of momenta alone is 0, 1 or 3 and never 2; the two classes of a momentum alone do not both hold four slots
  (Step 2); with no momentum alone every term lies in the classes of +-a and +-3a, and the class of 3a holds the slot
  s1 alone when d is not 3, 4 or 6 (Step 3); and, at the primes from 11 to 127, each case of Step 5, including the
  count 24 + (p - 13) mu > 8 of the case in which all three momenta are alone.
- K5: at every level from 3 to 2000, and at 2520, over every triple up to multiplication by a unit, T is rational
  exactly at 7, 9, 14, 18 (M2), independently of the steps.
- K6: to level 1000, (a) at no level with N/rad(N) outside 1, 2, 3, 4, 6 does a triple have T in Q(zeta_rad(N)); (b) at
  no level and prime p >= 11 dividing it once does a triple have T in Q(zeta_(N/p)); (c) for information, the same test
  at p = 7 and p = 5. The scan covers the triples (1, b, c) with first momentum 1, and these decide every triple
  because every automorphism carries each subfield of Q(zeta) to itself.
- control for K6(a): where N/rad(N) is 2, 3, 4 or 6 the same test finds T in Q(zeta_rad(N)) at the 52 levels N = 9m to
  1000 with m squarefree and prime to 3, on the word (1, 1 + N/3, 1 + 2N/3), whose T = -t_3 lies in Q(zeta^3).
- control at the largest level, 180180: the scan by the automorphism zeta -> zeta^(1 + N/3) returns the word
  (1, 1 + N/3, 1 + 2N/3).
- the scan's index map: with the identity automorphism the scan returns every pair (b, c) once, at levels scanned in
  one, two and three blocks; and the scan of triples counts the entries of its blocks and stops if the total is not the
  number of triples.
- K7: the values of the classes of Step 1 at the four solutions: 3 off the class of 0 and -2 on it at level 7; -3 and 2 at
  level 14; at levels 9 and 18 the classes of 1 and 2 modulo 3 sum to zero and the class of 0 sums to 1 and to -1.

Run: python3 section_7_second_program_theorem_7_5_at_every_level.py (python3 with numpy; no arguments). Exit status 0 when every
check holds. Runtime about 45 seconds.

Optional: with the arguments --sweep-to 6000 the program also decides every triple, up to multiplication by a unit, at
every level from 2001 to 6000, about two minutes more. A run of this option found 3,703,673,819 further triples, none
with T rational; with the 142,025,750 of K5 the total is 3,845,699,569, the number of triples of three distinct pairs
that section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py decides with the argument 6000.
"""
import sys
import time
from math import comb, gcd

import numpy as np

T0 = time.time()
OUT = []


def claim(tag, text, ok, info=""):
    OUT.append((tag, bool(ok)))
    print(f"[{'HOLDS' if ok else 'FAILS'}] {tag}: {text}" + (f"\n        {info}" if info else ""), flush=True)


def note(text):
    print(f"        {text}", flush=True)


# ------------------------------------------------------------------------------------------------ whole-number helpers
def factor(n):
    """the prime factorisation of n as a dictionary prime -> exponent, by trial division"""
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def phi(n):
    r = n
    for p in factor(n):
        r = r // p * (p - 1)
    return r


def rad(n):
    r = 1
    for p in factor(n):
        r *= p
    return r


def mobius(n):
    f = factor(n)
    return 0 if any(e > 1 for e in f.values()) else (-1) ** len(f)


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def units_array(n):
    r = np.arange(1, n, dtype=np.int64)
    return r[np.gcd(r, n) == 1]


def pair_reps(n):
    """one representative of each pair {x, -x} of units: the units below n/2"""
    r = np.arange(1, (n + 1) // 2, dtype=np.int64)
    return r[np.gcd(r, n) == 1]


def terms(a, b, c):
    """the fourteen terms of T as (weight, exponent): six of weight 4 and the eight slots of weight -1"""
    out = [(4, e) for e in (a, -a, b, -b, c, -c)]
    out += [(-1, e1 * a + e2 * b + e3 * c) for e1 in (1, -1) for e2 in (1, -1) for e3 in (1, -1)]
    return out


_SIEVE = np.ones(46350, dtype=bool)
_SIEVE[:2] = False
for _i in range(2, 216):
    if _SIEVE[_i]:
        _SIEVE[_i * _i::_i] = False
SMALL_PRIMES = np.nonzero(_SIEVE)[0].astype(np.int64)          # every prime below 46350; 46341^2 > 2^31


def is_prime(l):
    """trial division by every prime up to the square root, for 1 < l < 2^31"""
    assert 1 < l < (1 << 31) and 46341 ** 2 > (1 << 31)
    return not bool(np.any(l % SMALL_PRIMES[SMALL_PRIMES * SMALL_PRIMES <= l] == 0))


def prime_and_root(N):
    """a prime l = 1 (mod N) with 2^30 < l < 2^31, and g of order exactly N modulo l"""
    k = (1 << 30) // N + 1
    while not is_prime(k * N + 1):
        k += 1
    l = k * N + 1
    assert (1 << 30) < l < (1 << 31) and l % N == 1 and l > 64
    qs = list(factor(N))
    h = 2
    while True:
        g = pow(h, (l - 1) // N, l)
        if pow(g, N, l) == 1 and all(pow(g, N // q, l) != 1 for q in qs):
            return l, g
        h += 1


def powers(g, N, l):
    """g^0, ..., g^(N-1) modulo l"""
    pw = np.ones(N, dtype=np.int64)
    k, gk = 1, g % l
    while k < N:
        m = min(k, N - k)
        pw[k:k + m] = pw[:m] * gk % l
        gk = gk * gk % l
        k *= 2
    return pw


# ------------------------------------------------------------------------------------------------ method M2
class Level:
    """the images of the periods t_r under zeta -> g, and the exact decisions of the criterion"""

    def __init__(self, N):
        self.N = N
        self.l, self.g = prime_and_root(N)
        pw = powers(self.g, N, self.l)
        assert int(pw[1]) == self.g % self.l and int(pw[N - 1]) * self.g % self.l == 1
        self.tau = (pw + pw[(-np.arange(N)) % N]) % self.l             # tau[r] = g^r + g^-r
        self.units = units_array(N)
        self.reps = pair_reps(N)
        assert int(self.units[0]) == 1 and int(self.reps[0]) == 1

    def conj_values(self, a, b, c):
        """the image of T(a, b, c) under zeta -> g^u for every unit u, in the order of self.units"""
        N, l, tau, U = self.N, self.l, self.tau, self.units
        ta, tb, tc = tau[(U * a) % N], tau[(U * b) % N], tau[(U * c) % N]
        return (4 * (ta + tb + tc) - (ta * tb % l) * tc) % l

    def decide(self, a, b, c):
        """the whole number T(a, b, c) if T is rational, and None if it is irrational (criterion (c))"""
        v = self.conj_values(a, b, c)
        r0, l = int(v[0]), self.l
        if r0 <= 32:
            q = r0
        elif r0 >= l - 32:
            q = r0 - l
        else:
            return None
        return q if bool(np.all(v == r0)) else None

    def fixed_by(self, a, b, c, group):
        """whether sigma_u(T) = T for every u of the group: T(g^v) = T(g^(uv)) for every unit v (criterion (d))"""
        v = self.conj_values(a, b, c)
        return all(bool(np.array_equal(v, self.conj_values(u * a, u * b, u * c))) for u in group)


def block(l, t1, rows, cols):
    """T modulo l for the triples (first, row, column): 4(t1 + tb) + (4 - t1 tb) tc; every product is below 2^62"""
    k = (4 * (t1 + rows)) % l
    m = (4 - (t1 * rows) % l) % l
    return (k[:, None] + m[:, None] * cols[None, :]) % l


def scan(lev, mult=None):
    """Every triple (1, b, c) with 1 < b < c among the pair representatives. With mult None, the pairs (b, c) whose
    image under zeta -> g lies in the window of the whole numbers from -32 to 32; with a unit mult, the pairs whose
    images under g and under g^mult are equal. Returns the surviving (b, c) and the number of triples scanned."""
    N, l = lev.N, lev.l
    R = lev.reps[1:]
    n = len(R)
    out = []
    if n < 2:
        return out, 0
    t1, tv = lev.tau[1], lev.tau[R]
    if mult is not None:
        s1, sv = lev.tau[mult % N], lev.tau[(mult * R) % N]
    h = max(1, 1_500_000 // n)
    covered = 0
    for i0 in range(0, n - 1, h):
        i1 = min(n - 1, i0 + h)
        val = block(l, t1, tv[i0:i1], tv[i0 + 1:])
        hh, ww = val.shape
        covered += hh * ww - hh * (hh - 1) // 2                     # the entries of this block with column above row
        if mult is None:
            mask = (val <= 32) | (val >= l - 32)
        else:
            mask = val == block(l, s1, sv[i0:i1], sv[i0 + 1:])
        for ri, cj in np.argwhere(mask):
            i, j = i0 + int(ri), i0 + 1 + int(cj)
            if j > i:
                out.append((int(R[i]), int(R[j])))
    assert covered == n * (n - 1) // 2, "the scan did not cover every triple once"
    return out, covered


def rational_up_to_units(N):
    """every triple (1, b, c) of three distinct pairs at level N with T rational, by M2; also the counts"""
    lev = Level(N)
    surv, cnt = scan(lev)
    found, false_pass = [], 0
    for b, c in surv:
        q = lev.decide(1, b, c)
        if q is None:
            false_pass += 1
        else:
            found.append(((1, b, c), q))
    return found, cnt, false_pass


# ------------------------------------------------------------------------------------------------ method M1
def cyclotomic(N):
    """Phi_N = prod over d | N of (x^d - 1)^mu(N/d), as whole numbers from the constant term up"""
    num = [1]
    for d in divisors(N):
        if mobius(N // d) == 1:
            new = [0] * (len(num) + d)
            for i, v in enumerate(num):
                new[i + d] += v
                new[i] -= v
            num = new
    for d in divisors(N):
        if mobius(N // d) == -1:                                   # exact division by x^d - 1: P[i] = Q[i-d] - Q[i]
            q = [0] * len(num)
            for i in range(len(num)):
                q[i] = (q[i - d] if i >= d else 0) - num[i]
            assert all(v == 0 for v in q[len(num) - d:]), "the division by x^d - 1 is not exact"
            num = q[:len(num) - d]
    return num


def reduction_table(N, ph):
    """R[e] = x^e modulo Phi_N in whole-number coordinates on 1, x, ..., x^(d-1), for 0 <= e < N"""
    d = len(ph) - 1
    low = np.array(ph[:d], dtype=np.int64)
    assert ph[d] == 1 and int(np.abs(low).max()) < (1 << 20)
    R = np.zeros((N, d), dtype=np.int64)
    R[0, 0] = 1
    row = R[0]
    for e in range(1, N + 1):
        nxt = np.zeros(d, dtype=np.int64)
        nxt[1:] = row[:-1]
        top = int(row[d - 1])
        if top:
            nxt -= top * low
        assert int(np.abs(nxt).max()) < (1 << 40)                  # so no step overflows 64 bits
        if e < N:
            R[e] = nxt
        row = nxt
    assert row[0] == 1 and not row[1:].any(), "x^N is not 1 modulo Phi_N"
    return R


def exhaust_level(N):
    """Every triple a < b < c of pair representatives at level N, decided by M1 and by M2. Returns the rational
    triples by M1 with their values, the same by M2, the number of triples, whether the two verdicts agree on every
    triple, and the number of triples inside M2's window that M2 then proved irrational."""
    ph = cyclotomic(N)
    d = len(ph) - 1
    assert d == phi(N) and ph[-1] == 1 and ph[0] == 1
    lev = Level(N)
    assert sum(c * pow(lev.g, i, lev.l) for i, c in enumerate(ph)) % lev.l == 0      # g is a root of Phi_N modulo l
    R = reduction_table(N, ph)
    Tper = R + R[(-np.arange(N)) % N]                              # the period t_r in coordinates
    tau, l = lev.tau, lev.l
    reps = [int(u) for u in lev.reps]
    n = len(reps)
    hit1, hit2, tested, agree, false_pass = [], [], 0, True, 0
    for i in range(n - 2):
        a = reps[i]
        for j in range(i + 1, n - 1):
            b = reps[j]
            c = np.array(reps[j + 1:], dtype=np.int64)
            tested += len(c)
            v = (4 * (Tper[a] + Tper[b])[None, :] + 4 * Tper[c] - Tper[(a + b + c) % N] - Tper[(a + b - c) % N]
                 - Tper[(a - b + c) % N] - Tper[(b + c - a) % N])
            v1 = ~v[:, 1:].any(axis=1)
            val = (4 * (tau[a] + tau[b] + tau[c]) - (int(tau[a]) * int(tau[b]) % l) * tau[c]) % l
            v2 = np.zeros(len(c), dtype=bool)
            for k in np.nonzero((val <= 32) | (val >= l - 32))[0]:
                q = lev.decide(a, b, int(c[k]))
                if q is None:
                    false_pass += 1
                else:
                    v2[k] = True
                    hit2.append((a, b, int(c[k]), q))
            for k in np.nonzero(v1)[0]:
                hit1.append((a, b, int(c[k]), int(v[k, 0])))
            agree &= bool(np.array_equal(v1, v2))
    return hit1, hit2, tested, agree, false_pass


EXPECTED = {7: [((1, 2, 3), -5)], 9: [((1, 2, 4), 1)], 14: [((1, 3, 5), 5)], 18: [((1, 5, 7), -1)]}

print(f"python {sys.version.split()[0]}, numpy {np.__version__}\n", flush=True)

# ================================================================================================ K1, the lists
t0 = time.time()


def in_list(N, primes):
    return set(factor(N)) <= set(primes) and N // rad(N) in (1, 2, 3, 4, 6)


def build_list(primes):
    """Every N >= 3 with prime factors among the given primes and N/rad(N) among 1, 2, 3, 4, 6. In a member, p^(e-1)
    divides N/rad(N) <= 6 for each prime power p^e, so e <= 3 at 2, e <= 2 at 3 and e <= 1 from 5 on; the enumeration
    runs over a wider box of exponents and keeps the members."""
    others = [p for p in primes if p > 3]
    out = set()
    for alpha in range(5):
        for beta in range(4):
            for mask in range(3 ** len(others)):
                N, mm = 2 ** alpha * 3 ** beta, mask
                for p in others:
                    N *= p ** (mm % 3)
                    mm //= 3
                if N >= 3 and in_list(N, primes):
                    out.add(N)
    return sorted(out)


L = build_list((2, 3, 5, 7))
LP = build_list((2, 3, 5, 7, 11, 13))
# the same lists by a direct search, as far as 5000 and 20000; a member is N/rad(N) times a squarefree number, so it is
# at most 6 x 210 = 1260, respectively 6 x 30030 = 180180
assert [N for N in range(3, 5001) if in_list(N, (2, 3, 5, 7))] == L
assert [N for N in range(3, 20001) if in_list(N, (2, 3, 5, 7, 11, 13))] == [N for N in LP if N <= 20000]
bound_L, bound_LP = 6 * 2 * 3 * 5 * 7, 6 * 2 * 3 * 5 * 7 * 11 * 13
L3 = [N for N in L if phi(N) >= 6]
outside = [N for N in LP if N not in set(L)]
print("K1  L =", L)
claim("K1", "L has 42 levels from 3 on, the largest 1260, 35 of them with three pairs of units or more; L' has 174 "
      "levels, the largest 180180, 132 of them outside L",
      len(L) == 42 and max(L) == 1260 == bound_L and len(L3) == 35 and len(LP) == 174 and max(LP) == 180180 == bound_LP
      and len(outside) == 132 and set(L) <= set(LP) and all(phi(N) >= 6 for N in outside),
      f"|L| = {len(L)}, max {max(L)}, with three pairs or more {len(L3)}; |L'| = {len(LP)}, max {max(LP)}, outside L "
      f"{len(outside)}; levels of L with fewer than three pairs {[N for N in L if phi(N) < 6]}; {time.time() - t0:.1f} s")

# ================================================================================================ K2, the exhaustion
t0 = time.time()
res2 = {N: exhaust_level(N) for N in L3}
tested2 = sum(r[2] for r in res2.values())
hits1 = {N: [((a, b, c), q) for a, b, c, q in r[0]] for N, r in res2.items() if r[0]}
hits2 = {N: [((a, b, c), q) for a, b, c, q in r[1]] for N, r in res2.items() if r[1]}
agree2 = all(r[3] for r in res2.values())
fp2 = sum(r[4] for r in res2.values())
assert all(r[2] == comb(len(pair_reps(N)), 3) for N, r in res2.items())
claim("K2", "at every level of L, over every unordered triple of three distinct pairs, with no reduction by "
      "multiplication by a unit, T is rational "
      "exactly at 7, 9, 14, 18 on (1, 2, 3), (1, 2, 4), (1, 3, 5), (1, 5, 7), with T = -5, 1, 5, -1, by M1 and by M2, "
      "which agree on every triple",
      hits1 == EXPECTED and hits2 == EXPECTED and agree2,
      f"{tested2:,} triples at the {len(L3)} levels with three pairs or more (the paper counts 805,080); at 1260, "
      f"{len(pair_reps(1260))} pairs and {res2[1260][2]:,} triples; M1 finds {hits1}; M2 finds {hits2}; "
      f"{fp2} triples fell in M2's window and were then proved irrational; {time.time() - t0:.1f} s")
claim("K2 count", "the number of triples over L is the paper's 805,080", tested2 == 805080, f"{tested2:,}")
for _N in (7, 1260, 180180):
    _l, _g = prime_and_root(_N)
    note(f"M2 at level {_N}: l = {_l} = {(_l - 1) // _N} x {_N} + 1, g = {_g}")

# ================================================================================================ K7, the four solutions
t0 = time.time()


def bezout(x, y):
    """whole numbers (s, t) with s x + t y = gcd(x, y)"""
    s0, t0_, s1, t1 = 1, 0, 0, 1
    while y:
        qq = x // y
        x, y = y, x - qq * y
        s0, s1 = s1, s0 - qq * s1
        t0_, t1 = t1, t0_ - qq * t1
    return s0, t0_


def class_values_once(N, p, triple):
    """Step 1 at a level N = p M with M = 1 or 2, p dividing N once: the class values A_r = sum of weight times theta_x
    over x = r (mod p)"""
    M = N // p
    u0, v0 = bezout(M, p)
    assert u0 * M + v0 * p == 1 and M in (1, 2)
    A = [0] * p
    for wgt, x in terms(*triple):
        e = (p * v0 * x) % N                                       # theta_x = zeta^(p v0 x), here 1 or -1
        assert e in (0, N // 2) and (e == 0 or N % 2 == 0)
        A[x % p] += wgt * (1 if e == 0 else -1)
    return A


def class_sums_twice(N, m, triple):
    """Step 1 where 3 divides N twice: the sums of the terms of T in each class modulo m, in coordinates modulo
    Phi_N"""
    R = reduction_table(N, cyclotomic(N))
    S = np.zeros((m, R.shape[1]), dtype=np.int64)
    for wgt, x in terms(*triple):
        S[x % m] += wgt * R[x % N]
    return S


A7, A14 = class_values_once(7, 7, (1, 2, 3)), class_values_once(14, 7, (1, 3, 5))
S9, S18 = class_sums_twice(9, 3, (1, 7, 4)), class_sums_twice(18, 3, (1, 13, 7))
ok7 = (A7 == [-2, 3, 3, 3, 3, 3, 3] and A7[0] - A7[1] == -5 and A14 == [2, -3, -3, -3, -3, -3, -3]
       and A14[0] - A14[1] == 5)
ok9 = (not S9[1].any() and not S9[2].any() and int(S9[0, 0]) == 1 and not S9[0, 1:].any()
       and not S18[1].any() and not S18[2].any() and int(S18[0, 0]) == -1 and not S18[0, 1:].any()
       and len({1 % 3, 7 % 3, 4 % 3}) == 1 and len({1 % 3, 13 % 3, 7 % 3}) == 1)
claim("K7", "the class values at the four solutions: 3 off the class of 0 and -2 on it at level 7, so T = -2 - 3 = -5; "
      "-3 and 2 at level 14, so T = 5; at levels 9 and 18, with a = b = c modulo 3, the classes of 1 and 2 modulo 3 "
      "sum to zero and the class of 0 sums to 1 and to -1", ok7 and ok9,
      f"level 7: {A7}; level 14: {A14}; level 9 class of 0: {int(S9[0, 0])}; level 18 class of 0: {int(S18[0, 0])}; "
      f"{time.time() - t0:.1f} s")

# ================================================================================================ K4, the certificates
t0 = time.time()


def pattern(m, b, c):
    """for the pattern (1, b, c) modulo m: the numbers w of weight-4 exponents and n of slots in each occupied class"""
    w, n = {}, {}
    for wgt, x in terms(1, b, c):
        r = x % m
        if wgt == 4:
            w[r] = w.get(r, 0) + 1
        else:
            n[r] = n.get(r, 0) + 1
    return w, n


def alone_list(m, b, c):
    """the momenta among 1, b, c that are alone modulo m: neither of the other two is +- it"""
    tr = (1, b % m, c % m)
    return [tr[i] for i in range(3)
            if all((tr[j] - tr[i]) % m and (tr[j] + tr[i]) % m for j in range(3) if j != i)]


def alone_count(m, b, c):
    return len(alone_list(m, b, c))


def vanishing_test(m, b, c):
    """K4(a): no class other than 0 holds one slot alone, or one weight-4 term with fewer than four slots"""
    w, n = pattern(m, b, c)
    for r in set(w) | set(n):
        if r == 0:
            continue
        wr, nr = w.get(r, 0), n.get(r, 0)
        if (wr == 0 and nr == 1) or (wr == 1 and nr < 4):
            return False
    return True


def equal_value_test(p, b, c):
    """K4(b): the intervals of the moduli that the class values can take, over the classes other than 0, meet"""
    w, n = pattern(p, b, c)
    occupied = [r for r in set(w) | set(n) if r != 0]
    lo, hi = 0, 10 ** 9
    if len(occupied) < p - 1:                                      # an empty class has value 0
        hi = 0
    for r in occupied:
        wr, nr = w.get(r, 0), n.get(r, 0)
        if wr == 0:
            a_, b_ = (1, 1) if nr == 1 else (0, nr)
        elif wr == 1:
            a_, b_ = max(0, 4 - nr), 4 + nr
        else:
            a_, b_ = 0, 4 * wr + nr
        lo, hi = max(lo, a_), min(hi, b_)
    return lo <= hi


pass_a, n_a, by_alone = {}, 0, {0: 0, 1: 0, 2: 0, 3: 0}
lemma3_ok, lemma4_ok = True, True
for m in range(3, 121):
    U = [u for u in range(1, m) if gcd(u, m) == 1]
    cnt = 0
    for b in U:
        for c in U:
            n_a += 1
            lone = alone_list(m, b, c)
            by_alone[len(lone)] += 1                               # a count of 2 fails the claim by step below
            cnt += vanishing_test(m, b, c)
            w, n = pattern(m, b, c)
            for x in lone:                                         # Step 2 on the pattern: not four slots in both classes
                y = (-x) % m
                lemma3_ok &= x != y and w.get(x, 0) == 1 and w.get(y, 0) == 1 and min(n.get(x, 0), n.get(y, 0)) < 4
            if not lone:                                           # Step 3: every term in +-1, +-3; the class of 3
                lemma4_ok &= set(w) | set(n) <= {1, m - 1, 3 % m, (-3) % m}
                if m not in (3, 4, 6):
                    lemma4_ok &= 3 % m != 0 and w.get(3 % m, 0) == 0 and n.get(3 % m, 0) == 1
    if cnt:
        pass_a[m] = (cnt, len(U) ** 2)
claim("K4(a)", "for every modulus m from 3 to 120 and every pattern of units (1, b, c), the vanishing test of Step 4 is "
      "passed only at m = 3, 4 and 6, where every pattern passes",
      pass_a == {3: (4, 4), 4: (4, 4), 6: (4, 4)},
      f"{n_a:,} patterns; with 0, 1 and 3 momenta alone: {by_alone[0]:,}, {by_alone[1]:,}, {by_alone[3]:,}; passing "
      f"(modulus: passing, patterns) {pass_a}; {time.time() - t0:.1f} s")
claim("K4(a) by step", "on the same patterns: the number of momenta "
      "alone is 0, 1 or 3; for every momentum alone, its class and the class of its negative each hold one weight-4 "
      "term and do not both hold four slots (Step 2); when none is alone every term lies in the classes of +-1 and +-3, "
      "and for m other than 3, 4, 6 the class of 3 is not the class of 0 and holds one slot and nothing else (Step 3)",
      lemma3_ok and lemma4_ok and by_alone[2] == 0,
      f"Step 2: {lemma3_ok}; Step 3: {lemma4_ok}; patterns with exactly two momenta alone: {by_alone[2]}")

t0 = time.time()
pass_b, n_b, by_alone_b = {}, 0, {0: 0, 1: 0, 2: 0, 3: 0}
case_none, case_one, case_three = True, True, True
for p in [q for q in range(5, 128) if is_prime(q)]:
    cnt = 0
    for b in range(1, p):
        for c in range(1, p):
            ok = equal_value_test(p, b, c)
            cnt += ok
            if p >= 11:
                n_b += 1
                lone = alone_list(p, b, c)
                by_alone_b[len(lone)] += 1
                w, n = pattern(p, b, c)
                occ = {r for r in set(w) | set(n) if r != 0}
                if not lone:                                       # at most four classes; the class of 3 holds one slot
                    case_none &= occ <= {1, p - 1, 3, p - 3} and w.get(3, 0) == 0 and n.get(3, 0) == 1
                elif len(lone) == 1:                               # at most eight classes; Step 2 on the lone momentum
                    x = lone[0]
                    case_one &= len(occ) <= 8 and min(n.get(x, 0), n.get(p - x, 0)) < 4
                elif len(lone) == 3:                               # six classes: the count of slots
                    W = {1, p - 1, b, p - b, c, p - c}
                    others = [n.get(r, 0) for r in range(1, p) if r not in W]
                    case_three &= (len(W) == 6 and all(w.get(r, 0) == 1 for r in W) and len(others) == p - 7
                                   and max(4 - n.get(r, 0) for r in W) > min(others)
                                   and 24 + (p - 13) * min(others) > 8)
    pass_b[p] = cnt
claim("K4(b)", "for every prime p from 11 to 127 and every pattern (1, b, c), the equal-value test of Step 5 fails; at "
      "p = 5 and p = 7 some pattern passes, so the test does not lower the bound 11",
      all(v == 0 for p, v in pass_b.items() if p >= 11) and pass_b[5] > 0 and pass_b[7] > 0
      and max(pass_b) == 127 and sum(1 for p in pass_b if p >= 11) == 27,
      f"{n_b:,} patterns at the 27 primes from 11 to 127; with 0, 1 and 3 momenta alone (two, four and six classes "
      f"with weight-4 terms): {by_alone_b[0]:,}, {by_alone_b[1]:,}, {by_alone_b[3]:,}; passing at 5: {pass_b[5]} of 16, "
      f"at 7: {pass_b[7]} of 36; {time.time() - t0:.1f} s")
claim("K4(b) by case", "on the same patterns, each case of Step 5 as "
      "written: with no momentum alone the terms occupy at most the four classes of +-1 and +-3 and the class of 3 "
      "holds one slot and nothing else; with one alone they occupy at most eight classes and the lone momentum's two "
      "classes do not both hold four slots; with three alone, some class with a weight-4 term needs a common modulus "
      "above the number of slots in some class without one (the largest 4 - n_r exceeds the least n_r), and the count "
      "24 + (p - 13) mu exceeds the eight slots, mu being the least n_r over the classes without one",
      case_none and case_one and case_three and by_alone_b[2] == 0,
      f"none alone: {case_none}; one alone: {case_one}; three alone: {case_three}; patterns with exactly two alone: "
      f"{by_alone_b[2]}")

# ================================================================================================ K6, the subfields to 1000
t0 = time.time()
a_levels, a_triples, a_hits, a_surv = 0, 0, [], 0
b_levels, b_tests, b_hits, b_surv = set(), 0, [], 0
c_tests, c_hits, c_levels = {5: 0, 7: 0}, {5: [], 7: []}, {5: 0, 7: 0}
for N in range(7, 1001):
    if phi(N) < 6:
        continue
    f = factor(N)
    N1, rN = N // rad(N), rad(N)
    once = [p for p, e in f.items() if e == 1 and p >= 5]
    if N1 in (1, 2, 3, 4, 6) and not once:
        continue
    lev = Level(N)
    if N1 not in (1, 2, 3, 4, 6):                                  # (a): T in Q(zeta_rad N)?
        group = [1 + k * rN for k in range(N1)]
        assert all(gcd(u, N) == 1 for u in group)
        surv, cnt = scan(lev, mult=1 + rN)
        a_levels += 1
        a_triples += cnt
        a_surv += len(surv)
        a_hits += [(N, (1, b, c)) for b, c in surv if lev.fixed_by(1, b, c, group)]
    for p in once:                                                 # (b), (c): T in Q(zeta_(N/p))?
        M = N // p
        up = 1 + M * pow(M, -1, p)                                 # = 1 (mod M) and = 2 (mod p)
        group = [1 + M * s for s in range(p) if (1 + M * s) % p]
        assert up % M == 1 % M and up % p == 2 and len(group) == p - 1 and all(gcd(u, N) == 1 for u in group)
        surv, cnt = scan(lev, mult=up)
        inside = [(N, p, (1, b, c)) for b, c in surv if lev.fixed_by(1, b, c, group)]
        if p >= 11:
            b_levels.add(N)
            b_tests += cnt
            b_surv += len(surv)
            b_hits += inside
        else:
            c_levels[p] += 1
            c_tests[p] += cnt
            c_hits[p] += inside
claim("K6(a)", "at every level to 1000 with three pairs or more and N/rad(N) outside 1, 2, 3, 4, 6, no triple "
      "(1, b, c) of three distinct pairs has T in Q(zeta_rad(N)); every automorphism carries each subfield to itself, "
      "so the triples with first momentum 1 decide every triple", not a_hits,
      f"{a_levels} levels, {a_triples:,} triples with first momentum 1; {a_surv} triples passed the screen by one "
      f"automorphism; in the field: {a_hits}")
claim("K6(b)", "at every level to 1000 and every prime p >= 11 dividing it exactly once, no triple (1, b, c) of "
      "three distinct pairs has T in Q(zeta_(N/p)), which decides every triple in the same way", not b_hits,
      f"{len(b_levels)} levels, {b_tests:,} tests of a level, a prime and a triple; {b_surv} passed the screen by one "
      f"automorphism; in the field: {b_hits}")
c7 = sorted({h[0] for h in c_hits[7]})
c5 = sorted({h[0] for h in c_hits[5]})
claim("K6(c)", "for information, to level 1000: with 7 dividing N once, T lies in Q(zeta_(N/7)) at levels 7 and 14 "
      "only; with 5 dividing N once, at no level", c7 == [7, 14] and c5 == [],
      f"p = 7: {c_levels[7]} levels, {c_tests[7]:,} tests, in the field {c_hits[7]}; p = 5: {c_levels[5]} levels, "
      f"{c_tests[5]:,} tests, in the field {c_hits[5]}; {time.time() - t0:.1f} s for K6")

# a positive control for the test of K6(a): where N/rad(N) is 2, 3, 4 or 6 the same test must find the words
# (1, 1 + N/3, 1 + 2N/3) at the levels N = 9m, whose T = -t_3 lies in Q(zeta^3)
t0 = time.time()
ctrl, ctrl_levels, ctrl_triples = {}, 0, 0
for N in range(7, 1001):
    N1, rN = N // rad(N), rad(N)
    if phi(N) < 6 or N1 not in (2, 3, 4, 6):
        continue
    lev = Level(N)
    surv, cnt = scan(lev, mult=1 + rN)
    ctrl_levels += 1
    ctrl_triples += cnt
    inside = [(1, b, c) for b, c in surv if lev.fixed_by(1, b, c, [1 + k * rN for k in range(N1)])]
    if inside:
        ctrl[N] = inside
want = {}
for mm in range(1, 112):
    if mm % 3 and all(e == 1 for e in factor(mm).values()):
        N = 9 * mm
        want[N] = [tuple(sorted((1, min((1 + N // 3) % N, N - (1 + N // 3) % N),
                                 min((1 + 2 * N // 3) % N, N - (1 + 2 * N // 3) % N))))]
claim("control for K6(a)", "where N/rad(N) is 2, 3, 4 or 6, to level "
      "1000, the same test finds T in Q(zeta_rad(N)) at exactly the 52 levels N = 9m with m squarefree and prime to 3, "
      "one triple (1, b, c) each, the word on 1, 1 + N/3, 1 + 2N/3",
      ctrl == want and len(want) == 52,
      f"{ctrl_levels} levels, {ctrl_triples:,} triples; found at {len(ctrl)} levels; first five: "
      f"{dict(list(sorted(ctrl.items()))[:5])}; {time.time() - t0:.1f} s")

# the index map of the scan: with the identity
# automorphism every triple passes the equality screen, so the scan must return every pair (b, c) with b < c once
t0 = time.time()
cover_ok, cover_info, cover_blocks = True, [], []
for N in (63, 2521, 4001):
    lev = Level(N)
    Rl = [int(x) for x in lev.reps[1:]]
    surv, cnt = scan(lev, mult=1)
    nblocks = len(range(0, len(Rl) - 1, max(1, 1_500_000 // len(Rl))))
    in_R = set(Rl)
    cover_ok &= (cnt == comb(len(Rl), 2) == len(surv) == len(set(surv))
                 and all(b < c and b in in_R and c in in_R for b, c in surv))
    cover_blocks.append(nblocks)
    cover_info.append(f"level {N}: {nblocks} block(s), {len(surv):,} pairs returned of {comb(len(Rl), 2):,}")
claim("the scan's index map", "with the identity automorphism, "
      "under which every triple passes the equality screen, the scan returns every pair (b, c) with b < c exactly "
      "once, at levels scanned in one, two and three blocks", cover_ok and cover_blocks == [1, 2, 3],
      "; ".join(cover_info) + f"; {time.time() - t0:.1f} s")

# ================================================================================================ K5, the sweep
t0 = time.time()
found5, tested5, fp5, levels5 = {}, 0, 0, 0
for N in range(3, 2001):
    if phi(N) < 6:
        continue
    fnd, cnt, fp = rational_up_to_units(N)
    levels5 += 1
    tested5 += cnt
    fp5 += fp
    if fnd:
        found5[N] = fnd
claim("K5", "at every level from 3 to 2000, over every triple of three distinct pairs up to multiplication by a unit, "
      "T is rational exactly at 7, 9, 14, 18, on the four triples with -5, 1, 5, -1", found5 == EXPECTED,
      f"{levels5} levels with three pairs or more, {tested5:,} triples (the README of the programs counts 142,025,750); "
      f"{fp5} fell in the window and were then proved irrational; found {found5}; {time.time() - t0:.1f} s")
t0 = time.time()
f2520, n2520, fp2520 = rational_up_to_units(2520)
claim("K5 at 2520", "at level 2520, where N/rad(N) = 12, no triple of three distinct pairs has T rational",
      not f2520 and 2520 // rad(2520) == 12,
      f"{n2520:,} triples with first momentum 1 (the paper counts 41,041); {fp2520} fell in the window and "
      f"were then proved irrational; {time.time() - t0:.1f} s")

# ================================================================================================ K3, the second route
t0 = time.time()
found3, tested3, fp3 = {}, 0, 0
for idx, N in enumerate(outside):
    fnd, cnt, fp = rational_up_to_units(N)
    tested3 += cnt
    fp3 += fp
    if fnd:
        found3[N] = fnd
    if (idx + 1) % 33 == 0:
        note(f"K3: {idx + 1} of {len(outside)} levels done, {tested3:,} triples, {time.time() - t0:.0f} s")
claim("K3", "at the 132 levels of L' outside L (prime factors among 2, 3, 5, 7, 11, 13 with 11 or 13 present, and "
      "N/rad(N) among 1, 2, 3, 4, 6), over every triple of three distinct pairs up to multiplication by a unit, no T "
      "is rational", not found3,
      f"{len(outside)} levels, the largest {max(outside)} with {len(pair_reps(max(outside))):,} pairs; {tested3:,} "
      f"triples; {fp3} fell in the window and were then proved irrational; found {found3}; {time.time() - t0:.1f} s")

# a positive control for the scan at the largest level: the word on
# 1, 1 + N/3, 1 + 2N/3 has T = -t_3, which lies in Q(zeta^3), so the scan by the automorphism zeta -> zeta^(1 + N/3) must
# return it among the 149 million triples at 180180
t0 = time.time()
NB = max(outside)
levB = Level(NB)
grpB = [1, 1 + NB // 3, 1 + 2 * NB // 3]
assert NB % 9 == 0 and all(gcd(u, NB) == 1 and u % (NB // 3) == 1 for u in grpB) and phi(NB) == 3 * phi(NB // 3)
survB, cntB = scan(levB, mult=1 + NB // 3)
wordB = tuple(sorted((min(grpB[1], NB - grpB[1]), min(grpB[2], NB - grpB[2]))))
insideB = [(b, c) for b, c in survB if levB.fixed_by(1, b, c, grpB)]
claim("control at 180180", "at the largest level the scan of every triple "
      "by the automorphism zeta -> zeta^(1 + N/3) returns the word on 1, 1 + N/3, 1 + 2N/3, whose T = -t_3 lies in "
      "Q(zeta^3)", wordB in insideB and cntB == comb(len(levB.reps) - 1, 2),
      f"{cntB:,} triples scanned; {len(survB)} passed the screen; with T in Q(zeta^3): {[(1,) + w for w in insideB]}; "
      f"{time.time() - t0:.1f} s")

# ================================================================================================ the optional sweep
if len(sys.argv) == 3 and sys.argv[1] == "--sweep-to":
    t0 = time.time()
    top = int(sys.argv[2])
    assert 2000 < top <= 20000
    foundX, testedX, fpX, levelsX = {}, 0, 0, 0
    for N in range(2001, top + 1):
        fnd, cnt, fp = rational_up_to_units(N)
        levelsX += 1
        testedX += cnt
        fpX += fp
        assert cnt == comb(phi(N) // 2 - 1, 2)
        if fnd:
            foundX[N] = fnd
        if N % 1000 == 0:
            note(f"sweep: to level {N}, {testedX:,} triples, {time.time() - t0:.0f} s")
    claim(f"sweep to {top} (optional)", f"at every level from 2001 to {top}, over every triple of "
          "three distinct pairs up to multiplication by a unit, no T is rational", not foundX,
          f"{levelsX} levels, {testedX:,} triples; with the {tested5:,} of K5, {testedX + tested5:,} from 3 to {top} "
          f"(a run of the exact sweep of Section 7 to 6000 counted 3,845,699,569); {fpX} fell in the window and were then proved "
          f"irrational; found {foundX}; {time.time() - t0:.1f} s")
elif len(sys.argv) > 1:
    sys.exit("usage: python3 section_7_second_program_theorem_7_5_at_every_level.py [--sweep-to BOUND]")

# ================================================================================================ the verdict
failed = [tag for tag, ok in OUT if not ok]
print(f"\n{sum(ok for _, ok in OUT)} of {len(OUT)} checks hold; failing: {failed}; runtime {time.time() - T0:.1f} s")
sys.exit(0 if not failed else 1)
