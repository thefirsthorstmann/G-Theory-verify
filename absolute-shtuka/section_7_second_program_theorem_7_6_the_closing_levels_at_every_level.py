#!/usr/bin/env python3
"""Checks Theorem 7.6 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 2, doi:10.5281/zenodo.25237675.

The object. For units a, b, c modulo N, t_r = zeta^r + zeta^(-r) and T = 4 (t_a + t_b + t_c) - t_a t_b t_c, which is
8 tr V by Theorem 7.1 of the paper, and kappa = T^2. A word with complement halves closes when T^2 is a whole number.
Steps 1 to 6 of the proof of Theorem 7.6 leave three finite lists of levels, which Step 7 exhausts: the divisors of
2520 for words on three distinct pairs (Step 5), of 840 for words on two pairs and of 120 for words on one pair
(Step 6). This program decides every word, up to multiplication by a unit, at the levels of the three lists, tests the
counts and the identities on which the steps rest, and decides every word at every level from 3 to 2000 without the
steps. It imports nothing from the other programs of Section 7; with the program for Theorem 7.5 it has
two one-line arithmetic helpers in common, the Moebius function and the list of divisors.

Checked, all in exact arithmetic:
- K1: the three lists have 39, 27 and 14 levels.
- K2: over the 39 levels, on three distinct pairs, T^2 is rational exactly at 7, 9, 14, 18, 28 and 36, with
  T^2 = 25, 1, 25, 1, 175, 3 and T = -5, 1, 5, -1 at the first four; two exact methods agree on every word.
- K3: over the 27 levels, on two pairs, T^2 is rational exactly at 8 (72) and 12 (147); the two methods agree.
- K4: over the 14 levels, on one pair, T^2 is rational exactly at 3, 4, 6 (T = -11, 0, 11), 8 (200) and 12 (243).
- the closing words: up to a unit there is one closing word at each closing level, (1, 2, 3) at 7, (1, 2, 4) at 9,
  (1, 3, 5) at 14, (1, 5, 7) at 18, (1, 3, 9) at 28 and (1, 11, 13) at 36 on three distinct pairs, and (1, 1, 3) at 8
  and (1, 1, 5) at 12 on two pairs. K2 and K3 test the levels and the values; this check tests the words.
- K5: the counts of Steps 5 and 6 as a mechanical test on every residue pattern at every prime to 97, with a control
  at 7. The test is a predicate that encodes the bounds on the value of a class (a sum of weights times numbers of
  modulus 1) and the relations of the two cases of Step 4: in the first case one value on every class off 0, in the
  second one value on the classes of the nonzero squares and one on those of the non-squares, not both 0, with the
  class of 0 at their mean.
- K6: the identities of Step 2 (the automorphism zeta -> zeta^(1 + N/2) changes the sign of T where 4 divides N, and
  1 + N/2 is the square of a unit where 16 divides N) and of Step 4 (the class values at level 28 with p = 7).
- K7: the sweep without the steps: at every level from 3 to 2000, on words (1, b, c), (1, 1, b) and (1, 1, 1), T^2 is
  rational exactly at the eleven levels of Theorem 7.6, with its values.

The predicate of K5 has an option, further=True, which imposes at p = 3 (mod 4), where the two values of the second
case of Step 4 are complex conjugates, two further necessary conditions: equal moduli of the two values, and the
integrality test across the two kinds of class. Both hold in the second case, so with them the test would exclude more
patterns and the claim tested would be weaker. K5 tests the predicate without them; the option is shown at the control.

The two methods.
- M2: for a prime l = 1 (mod N) above 2^30 and g of order N modulo l, T^2 is the whole number D exactly when D <= 1024
  and T(g^u)^2 = D (mod l) for every unit u. T^2 - D is a sum of roots of unity with whole weights whose absolute
  values sum to at most 32^2 + 1024 = 2048 < l, so this is part (b) of the criterion stated and proved in the docstring
  of section_7_second_program_theorem_7_5_at_every_level.py, on which Section 14 of the paper relies.
- M1': in the basis 1, ..., zeta^(phi(N)-1) of Z[zeta], T^2 is rational exactly when for every generator u of the units
  the coordinates of sigma_u(T) are those of T or of -T. If T^2 is rational, Step 1 gives sigma_u(T) = +-T; conversely,
  the automorphisms sigma with sigma(T) = +-T form a subgroup, which holds the generators and is then the whole group,
  so every automorphism fixes T^2. M1' screens with one linear form on the coordinates, modulo 2^31 - 1: a difference
  of the form proves a difference of the coordinates, and every word that passes is decided by the coordinates
  themselves.

Words are taken up to multiplication by a unit, which carries T to a conjugate and T^2 to a conjugate of T^2.

Run: python3 section_7_second_program_theorem_7_6_the_closing_levels_at_every_level.py (python3 with numpy; no arguments). Exit status
0 when every check holds.
"""
import sys
import time
from math import comb, gcd

import numpy as np

START = time.time()
results = []


def claim(name, text, ok, detail=""):
    results.append((name, bool(ok)))
    print(f"[{'HOLDS' if ok else 'FAILS'}] {name}: {text}")
    if detail:
        print("        " + detail)
    sys.stdout.flush()


# ------------------------------------------------------------------------------------------------ whole numbers
def factor(n):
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


def mobius(n):
    f = factor(n)
    return 0 if any(e > 1 for e in f.values()) else (-1) ** len(f)


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def small_primes(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


SP = small_primes(46400)                      # 46400^2 exceeds 2^31


def is_prime(n):
    assert n < 46400 ** 2
    return bool(np.all(n % SP[SP * SP <= n] != 0))


def prime_and_root(N):
    """The least prime l = k N + 1 above 2^30 and a whole number g of order exactly N modulo l."""
    k = 2 ** 30 // N + 1
    while not is_prime(k * N + 1):
        k += 1
    l = k * N + 1
    qs = list(factor(N))
    h = 2
    while True:
        g = pow(h, (l - 1) // N, l)
        if all(pow(g, N // q, l) != 1 for q in qs):
            return l, g
        h += 1


# ------------------------------------------------------------------------------------------------ method M2
class Level:
    def __init__(self, N):
        self.N = N
        self.l, self.g = prime_and_root(N)
        pw = [1] * N
        for x in range(1, N):
            pw[x] = pw[x - 1] * self.g % self.l
        pw = np.array(pw, dtype=np.uint64)
        self.tau = (pw + pw[(-np.arange(N)) % N]) % np.uint64(self.l)      # images of t_x
        self.units = np.array([u for u in range(1, N) if gcd(u, N) == 1], dtype=np.int64)
        self.reps = [int(u) for u in self.units if 2 * u < N]              # one unit of each pair; reps[0] = 1

    def images(self, a, b, c):
        """T(g^u) modulo l for every unit u; the first entry is u = 1."""
        l, N, t, u = np.uint64(self.l), self.N, self.tau, self.units
        ta, tb, tc = t[(u * a) % N], t[(u * b) % N], t[(u * c) % N]
        prod = (ta * tb % l) * tc % l
        return (np.uint64(4) * (ta + tb + tc) % l + l - prod) % l

    def decide(self, a, b, c):
        """M2: the whole number T^2, or None when T^2 is irrational."""
        im = self.images(a, b, c)
        sq = im * im % np.uint64(self.l)
        d = int(sq[0])
        return d if d <= 1024 and bool(np.all(sq == sq[0])) else None


def closers_three(lev):
    """Words (1, b, c) on three distinct pairs with T^2 rational, by M2; and the number of words."""
    R = lev.reps[1:]
    n = len(R)
    if n < 2:
        return [], 0
    l = np.uint64(lev.l)
    t1, tb = lev.tau[1], lev.tau[np.array(R)]
    A = t1 * tb % l
    out = []
    step = max(1, 2_000_000 // n)
    for i0 in range(0, n, step):
        i1 = min(n, i0 + step)
        prod = A[i0:i1, None] * tb[None, :] % l
        s = np.uint64(4) * ((t1 + tb[i0:i1])[:, None] + tb[None, :]) % l
        T = (s + l - prod) % l
        W = T * T % l
        ii, jj = np.nonzero(W <= np.uint64(1024))        # the screen: a whole T^2 is at most 32^2
        for i, j in zip(ii.tolist(), jj.tolist()):
            if j > i + i0:
                d = lev.decide(1, R[i + i0], R[j])
                if d is not None:
                    out.append((R[i + i0], R[j], d))
    return out, comb(n, 2)


def closers_two(lev):
    """Words (1, 1, b) on two pairs with T^2 rational, by M2; and the number of words."""
    R = lev.reps[1:]
    if not R:
        return [], 0
    l = np.uint64(lev.l)
    t1, tb = lev.tau[1], lev.tau[np.array(R)]
    T = (np.uint64(4) * (np.uint64(2) * t1 + tb) % l + l - (t1 * t1 % l) * tb % l) % l
    out = []
    for i in np.nonzero(T * T % l <= np.uint64(1024))[0].tolist():
        d = lev.decide(1, 1, R[i])
        if d is not None:
            out.append((R[i], d))
    return out, len(R)


# ------------------------------------------------------------------------------------------------ method M1'
def cyclotomic(N):
    """Coefficients of the cyclotomic polynomial, lowest degree first, from the product of (x^d - 1)^mu(N/d)."""
    num, den = np.array([1], dtype=np.int64), np.array([1], dtype=np.int64)

    def times(pol, d):
        out = np.zeros(len(pol) + d, dtype=np.int64)
        out[d:] += pol
        out[:len(pol)] -= pol
        return out

    for d in divisors(N):
        mu = mobius(N // d)
        if mu == 1:
            num = times(num, d)
        elif mu == -1:
            den = times(den, d)
    num, dn = num.copy(), len(den) - 1
    assert den[dn] == 1
    q = np.zeros(len(num) - dn, dtype=np.int64)
    for i in range(len(num) - 1, dn - 1, -1):
        c = num[i]
        q[i - dn] = c
        if c:
            num[i - dn:i + 1] -= c * den
    assert not num.any() and len(q) - 1 == phi(N) and q[-1] == 1
    return q


def reduction_table(N):
    """Row x holds the coordinates of zeta^x in the basis 1, ..., zeta^(phi(N)-1)."""
    c = cyclotomic(N)
    ph = len(c) - 1
    low = c[:ph]
    Rt = np.zeros((N + 1, ph), dtype=np.int64)
    Rt[0, 0] = 1
    for k in range(1, N + 1):
        top = Rt[k - 1, ph - 1]
        Rt[k, 1:] = Rt[k - 1, :-1]
        if top:
            Rt[k] -= top * low
    assert np.array_equal(Rt[N], Rt[0])                 # zeta^N = 1
    return Rt[:N]


def terms(a, b, c, N):
    """The fourteen terms of T: weight 4 at +-a, +-b, +-c and weight -1 at the eight slots."""
    out = [(4, s * x % N) for x in (a, b, c) for s in (1, -1)]
    out += [(-1, s * (a + e1 * b + e2 * c) % N) for e1 in (1, -1) for e2 in (1, -1) for s in (1, -1)]
    return out


def coords(Rt, a, b, c, N, u=1):
    v = np.zeros(Rt.shape[1], dtype=np.int64)
    for w, x in terms(a, b, c, N):
        v += w * Rt[u * x % N]
    return v


def square_coords(Rt, a, b, c, N):
    e = terms(a, b, c, N)
    v = np.zeros(Rt.shape[1], dtype=np.int64)
    for w1, x1 in e:
        for w2, x2 in e:
            v += (w1 * w2) * Rt[(x1 + x2) % N]
    return v


def generators(N):
    U = [u for u in range(1, N) if gcd(u, N) == 1]
    H, gens = {1}, []
    for u in U:
        if u not in H:
            gens.append(u)
            while True:
                H2 = H | {h * u % N for h in H}
                if len(H2) == len(H):
                    break
                H = H2
    assert len(H) == len(U)
    return gens


P31 = 2 ** 31 - 1
RNG = np.random.default_rng(20261218)


def linear_form(Rt):
    h = RNG.integers(1, P31, size=Rt.shape[1], dtype=np.int64)
    return ((Rt % P31) * h[None, :] % P31).sum(axis=1) % P31


def form_grid(lam, N, bv, cv, u):
    """The linear form of sigma_u(T) for the words (1, b, c), b in bv and c in cv."""
    A = u % N
    B, C = (u * bv % N)[:, None], (u * cv % N)[None, :]
    tot = 4 * (lam[A] + lam[-A % N] + lam[B] + lam[-B % N] + lam[C] + lam[-C % N])
    for s in (A + B + C, A + B - C, A - B + C, -A + B + C):
        tot = tot - lam[s % N] - lam[-s % N]
    return tot % P31


def m1_closers(N, Rt, lam, gens, bv, cv, triangle):
    """Words (1, b, c) with sigma_u(T) = T or -T for every generator u, decided in exact coordinates."""
    bv, cv = np.array(bv, dtype=np.int64), np.array(cv, dtype=np.int64)
    L1 = form_grid(lam, N, bv, cv, 1)
    ok = np.ones(L1.shape, dtype=bool)
    for u in gens:
        Lu = form_grid(lam, N, bv, cv, u)
        ok &= (Lu == L1) | ((Lu + L1) % P31 == 0)
    out, passed = [], 0
    for i, j in zip(*[x.tolist() for x in np.nonzero(ok)]):
        if triangle and not j > i:
            continue
        passed += 1
        b, c = int(bv[i]), int(cv[j])
        v = coords(Rt, 1, b, c, N)
        if all(np.array_equal(w, v) or np.array_equal(w, -v) for w in (coords(Rt, 1, b, c, N, u) for u in gens)):
            out.append((b, c))
    return out, passed


# ================================================================================================ K1, the lists
L3 = [N for N in divisors(2520) if N >= 3 and phi(N) >= 6]
L2 = [N for N in divisors(840) if N >= 3 and phi(N) >= 4]
L1 = [N for N in divisors(120) if N >= 3]
claim("K1", "the divisors of 2520 from 3 on with at least three pairs of units are 39, the divisors of 840 with at "
      "least two pairs are 27, and the divisors of 120 from 3 on are 14",
      (len(L3), len(L2), len(L1)) == (39, 27, 14) and (max(L3), max(L2), max(L1)) == (2520, 840, 120),
      f"counts {len(L3)}, {len(L2)}, {len(L1)}; largest {max(L3)}, {max(L2)}, {max(L1)}")

# ================================================================================================ K2, K3, K4
t0 = time.time()
levels, tables = {}, {}
for N in sorted(set(L3) | set(L2) | set(L1)):
    levels[N] = Level(N)
    Rt = reduction_table(N)
    tables[N] = (Rt, linear_form(Rt), generators(N))

EXP3 = {7: 25, 9: 1, 14: 25, 18: 1, 28: 175, 36: 3}
EXP2 = {8: 72, 12: 147}
EXP1 = {3: 121, 4: 0, 6: 121, 8: 200, 12: 243}
closing = {3: {}, 2: {}, 1: {}}                 # kind -> level -> list of (word, T^2)


def exact_square(N, word):
    """T^2 in exact coordinates: the constant, or None."""
    v = square_coords(tables[N][0], *word, N)
    return int(v[0]) if not v[1:].any() else None


def rational_T(N, word):
    v = coords(tables[N][0], *word, N)
    return int(v[0]) if not v[1:].any() else None


words3 = passed3 = 0
agree3 = True
for N in L3:
    lev = levels[N]
    Rt, lam, gens = tables[N]
    m2, n = closers_three(lev)
    R = lev.reps[1:]
    m1, passed = m1_closers(N, Rt, lam, gens, R, R, True)
    words3 += n
    passed3 += passed
    agree3 &= sorted((b, c) for b, c, d in m2) == sorted(m1)
    agree3 &= all(exact_square(N, (1, b, c)) == d for b, c, d in m2)
    if m2:
        closing[3][N] = [((1, b, c), d) for b, c, d in m2]
found3 = {N: sorted({d for w, d in ws}) for N, ws in closing[3].items()}
rat3 = {N: sorted({rational_T(N, w) for w, d in closing[3][N]}) for N in (7, 9, 14, 18) if N in closing[3]}
claim("K2", "over the 39 levels, on three distinct pairs, T^2 is rational exactly at 7, 9, 14, 18, 28 and 36, with "
      "T^2 = 25, 1, 25, 1, 175, 3 and T = -5, 1, 5, -1 at the first four; the two exact methods agree on every word "
      "and the exact square is the value found",
      found3 == {N: [d] for N, d in EXP3.items()} and rat3 == {7: [-5], 9: [1], 14: [5], 18: [-1]} and agree3
      and all(rational_T(N, w) is None for N in (28, 36) for w, d in closing[3].get(N, [])),
      f"{words3:,} words (1, b, c); closing: " + "; ".join(
          f"{N}: " + ", ".join(f"{w} T^2 = {d}" for w, d in ws) for N, ws in sorted(closing[3].items()))
      + f"; T at the first four: {rat3}; methods agree: {agree3}; {passed3} words passed the linear form and were "
        f"decided in coordinates; {time.time() - t0:.1f} s")

t0 = time.time()
words2, agree2 = 0, True
for N in L2:
    lev = levels[N]
    Rt, lam, gens = tables[N]
    m2, n = closers_two(lev)
    m1, _ = m1_closers(N, Rt, lam, gens, [1], lev.reps[1:], False)
    words2 += n
    agree2 &= sorted(b for b, d in m2) == sorted(c for b, c in m1)
    agree2 &= all(exact_square(N, (1, 1, b)) == d for b, d in m2)
    if m2:
        closing[2][N] = [((1, 1, b), d) for b, d in m2]
found2 = {N: sorted({d for w, d in ws}) for N, ws in closing[2].items()}
claim("K3", "over the 27 levels, on two pairs, T^2 is rational exactly at 8 (72) and 12 (147); the two methods agree "
      "on every word", found2 == {N: [d] for N, d in EXP2.items()} and agree2,
      f"{words2:,} words (1, 1, b); closing: " + "; ".join(
          f"{N}: " + ", ".join(f"{w} T^2 = {d}" for w, d in ws) for N, ws in sorted(closing[2].items()))
      + f"; methods agree: {agree2}; {time.time() - t0:.1f} s")

agree1 = True
for N in L1:
    lev = levels[N]
    Rt, lam, gens = tables[N]
    d = lev.decide(1, 1, 1)
    m1, _ = m1_closers(N, Rt, lam, gens, [1], [1], False)
    agree1 &= (d is not None) == bool(m1) and (d is None or exact_square(N, (1, 1, 1)) == d)
    if d is not None:
        closing[1][N] = [((1, 1, 1), d)]
found1 = {N: ws[0][1] for N, ws in closing[1].items()}
rat1 = {N: rational_T(N, (1, 1, 1)) for N in closing[1]}
claim("K4", "over the 14 levels, on one pair, T^2 is rational exactly at 3, 4, 6 (T = -11, 0, 11), 8 (200) and 12 "
      "(243); the two methods agree", found1 == EXP1 and agree1
      and rat1 == {3: -11, 4: 0, 6: 11, 8: None, 12: None},
      f"T^2: {found1}; T where rational: {rat1}; methods agree: {agree1}")

# the closing words themselves: K2 and K3 test the levels and the values, and this check tests the words
WORDS3 = {7: [(1, 2, 3)], 9: [(1, 2, 4)], 14: [(1, 3, 5)], 18: [(1, 5, 7)], 28: [(1, 3, 9)], 36: [(1, 11, 13)]}
WORDS2 = {8: [(1, 1, 3)], 12: [(1, 1, 5)]}
got3 = {N: sorted(w for w, d in ws) for N, ws in closing[3].items()}
got2 = {N: sorted(w for w, d in ws) for N, ws in closing[2].items()}
claim("the closing words", "up to a unit there is one closing word "
      "at each level: on three distinct pairs (1, 2, 3) at 7, (1, 2, 4) at 9, (1, 3, 5) at 14, (1, 5, 7) at 18, "
      "(1, 3, 9) at 28 and (1, 11, 13) at 36; on two pairs (1, 1, 3) at 8 and (1, 1, 5) at 12",
      got3 == WORDS3 and got2 == WORDS2, f"three pairs: {got3}; two pairs: {got2}")


# ================================================================================================ K5, the counts
def interval(ws):
    """Bounds on the modulus of a sum of the weights ws, each times a number of modulus 1."""
    if not ws:
        return (0, 0)
    tot, big = sum(abs(w) for w in ws), max(abs(w) for w in ws)
    return (max(0, 2 * big - tot), tot)


def meet(ivs):
    return (max(i[0] for i in ivs), min(i[1] for i in ivs))


def divisibility_clash(classes):
    """A class of one term of weight w and a class whose weights share a divisor that does not divide w."""
    singles = [ws[0] for ws in classes if len(ws) == 1]
    gs = []
    for ws in classes:
        g = 0
        for w in ws:
            g = gcd(g, abs(w))
        if g:
            gs.append(g)
    return any(w % g for w in singles for g in gs)


def classes_of(p, tl):
    cls = {}
    for w, x in tl:
        cls.setdefault(x % p, []).append(w)
    return cls


def first_branch(p, cls):
    """Can the classes off 0 share one value?"""
    fam = [cls.get(r, []) for r in range(1, p)]
    lo, hi = meet([interval(ws) for ws in fam])
    return lo <= hi and not divisibility_clash(fam)


def second_branch(p, cls, further=False):
    """Can the squares share a value, the non-squares another, not both 0, with the class of 0 at their mean?

    This is the predicate of K5, the second case of Step 4. With further=True two more necessary conditions of Step 4
    are imposed at p = 3 (mod 4), where the two values are conjugate: equal moduli, and the integrality test across
    the two kinds. With them the test excludes more patterns and the claim tested would be weaker; K5 tests the
    predicate without them."""
    sq = {x * x % p for x in range(1, p)}
    Q = [cls.get(r, []) for r in range(1, p) if r in sq]
    Nn = [cls.get(r, []) for r in range(1, p) if r not in sq]
    (ql, qh), (nl, nh) = meet([interval(w) for w in Q]), meet([interval(w) for w in Nn])
    if ql > qh or nl > nh:
        return False
    l0, h0 = interval(cls.get(0, []))
    conj = further and p % 4 == 3                  # the two values are conjugate: equal moduli, both nonzero
    feasible = False
    for x2 in range(2 * ql, 2 * qh + 1):           # moduli on the grid of half whole numbers, which holds every
        for y2 in range(2 * nl, 2 * nh + 1):       # vertex of the region the bounds define
            if (x2 == 0 and y2 == 0) or (conj and x2 != y2):
                continue
            if abs(x2 - y2) <= 4 * h0 and x2 + y2 >= 4 * l0:
                feasible = True
                break
        if feasible:
            break
    if not feasible:
        return False
    if divisibility_clash(Q + Nn) if conj else (divisibility_clash(Q) or divisibility_clash(Nn)):
        return False
    par_q = {ws[0] % 2 for ws in Q if len(ws) == 1} | ({0} if (ql, qh) == (0, 0) else set())
    par_n = {ws[0] % 2 for ws in Nn if len(ws) == 1} | ({0} if (nl, nh) == (0, 0) else set())
    return not any(x != y for x in par_q for y in par_n)   # the mean of an odd and an even multiple of a root of unity


def terms_three(a, b, c):
    return [(4, s * x) for x in (a, b, c) for s in (1, -1)] + \
           [(-1, s * (a + e1 * b + e2 * c)) for e1 in (1, -1) for e2 in (1, -1) for s in (1, -1)]


def terms_two(a, b):
    return [(8, a), (8, -a), (2, b), (2, -b), (-1, 2 * a + b), (-1, -2 * a - b), (-1, 2 * a - b), (-1, b - 2 * a)]


def terms_one(a):
    return [(9, a), (9, -a), (-1, 3 * a), (-1, -3 * a)]


t0 = time.time()
PR = [int(p) for p in SP if 7 <= p <= 97]
surv3, n3 = [], 0
for p in PR:
    if p < 11:
        continue
    for b in range(1, p):
        for c in range(b, p):
            n3 += 1
            if second_branch(p, classes_of(p, terms_three(1, b, c))):
                surv3.append((p, b, c))
surv2, n2 = [], 0
for p in PR:
    if p < 11:
        continue
    for b in range(1, p):
        n2 += 1
        cls = classes_of(p, terms_two(1, b))
        if first_branch(p, cls) or second_branch(p, cls):
            surv2.append((p, b))
surv1 = [p for p in PR if first_branch(p, classes_of(p, terms_one(1))) or second_branch(p, classes_of(p, terms_one(1)))]
ctrl7 = [(b, c) for b in range(1, 7) for c in range(b, 7) if second_branch(7, classes_of(7, terms_three(1, b, c)))]
ctrl7f = [(b, c) for b in range(1, 7) for c in range(b, 7)
          if second_branch(7, classes_of(7, terms_three(1, b, c)), further=True)]
claim("K5 (three pairs)", "at every prime from 11 to 97 no residue pattern (1, b, c) meets the conditions of the "
      "second case of Step 4 for the sum on three pairs", not surv3,
      f"{n3:,} patterns at {len([p for p in PR if p >= 11])} primes; meeting the conditions: {surv3[:12]}")
claim("K5 (two pairs)", "at every prime from 11 to 97 no residue pattern (1, b) meets the conditions of either "
      "case of Step 4 for the sum on two pairs", not surv2, f"{n2:,} patterns; meeting the conditions: {surv2[:12]}")
claim("K5 (one pair)", "at every prime from 7 to 97 the sum on one pair meets the conditions of neither case of Step 4",
      not surv1, f"{len(PR)} primes; meeting the conditions: {surv1}")
claim("K5 (control at 7)", "at the prime 7 some residue pattern meets the conditions of the second case of Step 4 for "
      "the sum on three pairs", bool(ctrl7) and set(ctrl7f) <= set(ctrl7),
      f"patterns (1, b, c) modulo 7 meeting them: {ctrl7}; with the two further conditions of the option further=True: "
      f"{ctrl7f}; {time.time() - t0:.1f} s")

# ================================================================================================ K6, the identities
ok_a, n_a, ok_sq, n_sq = True, 0, True, 0
for N in range(4, 2001, 4):
    U = [m for m in range(1, N) if gcd(m, N) == 1]
    u = 1 + N // 2
    ok_a &= gcd(u, N) == 1 and all(u * m % N == (m + N // 2) % N for m in U)
    n_a += len(U)
    if N % 16 == 0:
        n_sq += 1
        ok_sq &= any(v * v % N == u for v in U)
claim("K6 (a)", "for every N to 2000 divisible by 4 and every unit m, (1 + N/2) m = m + N/2 (mod N), so the "
      "automorphism of 1 + N/2 changes the sign of every t_m and of T; for every N to 2000 divisible by 16, 1 + N/2 "
      "is the square of a unit", ok_a and ok_sq,
      f"{n_a:,} units at 500 levels; {n_sq} levels divisible by 16, a square root found at each: {ok_sq}")

ok_b, seen = True, []
for kind in (3, 2, 1):
    for N in (8, 12, 28, 36):
        for word, d in closing[kind].get(N, []):
            Rt = tables[N][0]
            ok_b &= np.array_equal(coords(Rt, *word, N, 1 + N // 2), -coords(Rt, *word, N))
            seen.append((N, word))
claim("K6 (b)", "at every closing word of 8, 12, 28 and 36 the automorphism of 1 + N/2 changes the sign of T, in "
      "exact coordinates", ok_b and len(seen) >= 6, f"{len(seen)} closing words: {seen}")

# the class values of Step 4 at 28 with p = 7: zeta = eta^(2 x) * i^(-x) with eta = zeta^4 and i = zeta^7 (2*4 - 1*7 = 1)
ok_c, shown = bool(closing[3].get(28)), []
for word, d in closing[3].get(28, []):
    A = {r: [0, 0] for r in range(7)}
    for w, x in terms(*word, 28):
        k = -x % 4                                  # theta_x = i^(-x); 1, i, -1, -i as pairs (re, im)
        re, im = ((1, 0), (0, 1), (-1, 0), (0, -1))[k]
        A[x % 7][0] += w * re
        A[x % 7][1] += w * im
    al, be = A[1], A[3]
    ok_c &= A[1] == A[2] == A[4] and A[3] == A[5] == A[6] and al != be \
        and [2 * A[0][0], 2 * A[0][1]] == [al[0] + be[0], al[1] + be[1]]
    shown.append((word, tuple(al), tuple(be), tuple(A[0])))
claim("K6 (c)", "at the closing words of 28, with p = 7, the class values are equal on the squares 1, 2, 4, equal on "
      "the non-squares 3, 5, 6, different between the two, and the class of 0 holds their mean", ok_c,
      "word, value on squares, on non-squares, at 0, as pairs (real, imaginary) in Z[i]: " + str(shown))

# ================================================================================================ K7, the sweep
t0 = time.time()
sw = {3: {}, 2: {}, 1: {}}
n_words = 0
for N in range(3, 2001):
    lev = levels.get(N) or Level(N)
    c3, k3 = closers_three(lev)
    c2, k2 = closers_two(lev)
    d1 = lev.decide(1, 1, 1)
    n_words += k3 + k2 + 1
    if c3:
        sw[3][N] = sorted({d for b, c, d in c3})
    if c2:
        sw[2][N] = sorted({d for b, d in c2})
    if d1 is not None:
        sw[1][N] = [d1]
all_levels = sorted(set(sw[3]) | set(sw[2]) | set(sw[1]))
claim("K7", "at every level from 3 to 2000, over the words (1, b, c), (1, 1, b) and (1, 1, 1), T^2 is rational "
      "exactly at the eleven levels 3, 4, 6, 7, 8, 9, 12, 14, 18, 28, 36, with T^2 = 121, 0, 121 at 3, 4, 6; 25, 1, "
      "25, 1 at 7, 9, 14, 18; 72 and 200 at 8; 147 and 243 at 12; 175 at 28; 3 at 36",
      sw[3] == {N: [d] for N, d in EXP3.items()} and sw[2] == {N: [d] for N, d in EXP2.items()}
      and sw[1] == {N: [d] for N, d in EXP1.items()} and all_levels == [3, 4, 6, 7, 8, 9, 12, 14, 18, 28, 36],
      f"{n_words:,} words; three pairs: {sw[3]}; two pairs: {sw[2]}; one pair: {sw[1]}; {time.time() - t0:.1f} s")

# ================================================================================================ the verdict
failed = [name for name, ok in results if not ok]
print(f"\n{len(results) - len(failed)} of {len(results)} checks hold; failing: {failed}; "
      f"runtime {time.time() - START:.1f} s")
sys.exit(0 if not failed else 1)
