"""The parity condition at the levels 4p is a condition in characteristic two, and the order of 2 decides it
(25 December 2026; for which odd primes p the level 4p closes, decided by hand in Theorem 13.4.33).

Builds on Lemma N.2 (the parity lemma: a closing pair has K(r) odd for r != 0 and K(0) even, where K(r)
counts the 64 signed sums s.t = s_1 t_1 + ... + s_6 t_6 congruent to r modulo p) and on Theorem 13.4.27.

Notation.  n = (p - 1)/2; the classes are 1, ..., n; gamma_t = z^t + z^-t in A_p = F_2[z]/Phi_p(z); m = the order of 2 in
(Z/p)^x/{+-1}; the classes fall into g = n/m orbits under t -> 2t (up to sign), with representatives r_1 < ... < r_g
(the least class of each orbit: a choice; any representatives give the same statements).  A_p is a product of fields
(Phi_p is separable modulo 2), and gamma_t lies in its real part, a product of g fields with 2^m elements.  Condition
(U_p): the map Z^g -> (real part)^x, E -> prod_j gamma_(r_j)^(E_j), has kernel (2^m - 1) Z^g.

Pinned, all exact (integer arithmetic; polynomials over F_2 as Python integers):
- Theorem A (Lemma 13.4.30, the parity condition in characteristic two): for every odd prime p <= 61, a multiset of six classes satisfies
  the parity condition exactly when prod_k gamma_(t_k) = 1 in A_p.  Checked by multiplication in every field component
  on all multisets at p <= 31 and on all multisets passing the parity condition and 3,000 seeded others at each prime
  from 37 to 61;
- the multisets passing the parity condition number 1 (p = 3), and positive counts at 5, 7, 11, 13, 17 (printed);
  0 at 19, 23, 29, 37, 41, 43, 47, 53, 59 and 61; and 15 at 31, the five images under t -> 2t of {1, 1, 1, 4, 8, 15} in
  each of the three orbits;
- Lemma B (Lemma 13.4.31(i), binary weight): for 7 <= m <= 30 no sum of six powers of 2 is divisible by 2^m - 1 (all residues reachable by
  sums of six powers of 2 modulo 2^m - 1, by dynamic programming); six suffices, since 2^a = 2^(a-1) + 2^(a-1);
- among the odd primes below 10,000, m <= 6 exactly at 3, 5, 7, 11, 13, 17 and 31 (and m <= 6 forces p | 2^(2m) - 1 <= 4095);
- (U_p) holds at p = 19, 23, 29, 37, 41, 43, 47, 53, 59, 61 and at p = 31 (for g = 1: gamma_1 has order 2^m - 1; for
  g > 1: the g x g matrix of discrete logarithms in the g real components is invertible modulo 2^m - 1); the order of
  gamma_1 and the factorization of 2^m - 1 are printed at every prime from 19 to 61.
(Corrected 25 December 2026, in the archive: at p = 37, gamma_1 has order (2^18 - 1)/3, so the check of (U_p) there
prints False and the program ends with ALL HOLD: False; the output is kept as printed.  The second program,
section_13_4_theorem_13_4_33_second_program_the_weight_criterion.py, states and checks the weaker condition that the
proof of Theorem 13.4.33 uses, the weight criterion (W_p).)
READING, none: the statements are arithmetic.
"""
import itertools, random, time
from math import gcd
import numpy as np
import sympy

t0 = time.time()
x = sympy.Symbol('x')
ok = True
PRIMES = [p for p in range(3, 62) if sympy.isprime(p)]
SIG = np.array(list(itertools.product([1, -1], repeat=6)), dtype=np.int64)


def clmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def pmod(a, f):
    df = f.bit_length() - 1
    while a and a.bit_length() - 1 >= df:
        a ^= f << (a.bit_length() - 1 - df)
    return a


def fmul(a, b, f):
    return pmod(clmul(a, b), f)


def fpow(a, e, f):
    r, a = 1, pmod(a, f)
    while e:
        if e & 1:
            r = fmul(r, a, f)
        a = fmul(a, a, f)
        e >>= 1
    return r


def factors_mod2(p):
    fl = sympy.factor_list(sympy.cyclotomic_poly(p, x), x, modulus=2)[1]
    out = []
    for fac, e in fl:
        assert e == 1
        cs = sympy.Poly(fac, x).all_coeffs()[::-1]
        out.append(sum((int(c) % 2) << i for i, c in enumerate(cs)))
    return out


def order_mod_pm(p):
    m, v = 1, 2 % p
    while v not in (1, p - 1):
        v = v * 2 % p
        m += 1
    return m


def cls(t, p):
    t %= p
    return min(t, p - t)


def parity_counts(p, multisets):
    T = np.array(multisets, dtype=np.int64)
    V = (T @ SIG.T) % p
    B = len(T)
    idx = (np.arange(B)[:, None] * p + V).ravel()
    K = np.bincount(idx, minlength=B * p).reshape(B, p)
    return (K[:, 0] % 2 == 0) & np.all(K[:, 1:] % 2 == 1, axis=1)


# Lemma B
reach_ok = True
for m in range(7, 31):
    M = (1 << m) - 1
    reach = {0}
    for _ in range(6):
        reach = {(r + (1 << e)) % M for r in reach for e in range(m)}
    reach_ok &= 0 not in reach
ok &= reach_ok
print('Lemma B: for 7 <= m <= 30, 0 is not a sum of six powers of 2 modulo 2^m - 1:', reach_ok)

# the primes with m <= 6
small = [p for p in range(3, 10000) if sympy.isprime(p) and order_mod_pm(p) <= 6]
ok &= small == [3, 5, 7, 11, 13, 17, 31]
print('odd primes below 10,000 with m <= 6:', small)

rng = random.Random(20261225)
for p in PRIMES:
    n = (p - 1) // 2
    m = order_mod_pm(p)
    facs = factors_mod2(p)
    d = facs[0].bit_length() - 1
    orbits, seen = [], set()
    for t in range(1, n + 1):
        if t not in seen:
            o = [cls(t * pow(2, i, p), p) for i in range(m)]
            orbits.append(o)
            seen.update(o)
    g = len(orbits)
    assert g * m == n and all(len(set(o)) == m for o in orbits)
    gam = {}
    for fi, f in enumerate(facs):
        for t in range(1, n + 1):
            gam[(fi, t)] = fpow(2, t, f) ^ fpow(2, p - t, f)                     # z^t + z^-t, z = the class of 2 = 'x'
    # (i) combinatorially on all multisets
    ms = list(itertools.combinations_with_replacement(range(1, n + 1), 6))
    passing = []
    for i in range(0, len(ms), 100000):
        chunk = ms[i:i + 100000]
        par = parity_counts(p, chunk)
        passing += [chunk[j] for j in np.nonzero(par)[0]]

    # (ii) by multiplication in every component
    def alg(tup):
        for fi, f in enumerate(facs):
            r = 1
            for t in tup:
                r = fmul(r, gam[(fi, t)], f)
            if r != 1:
                return False
        return True
    if p <= 31:
        test = ms
    else:
        test = passing + rng.sample(ms, 3000)
    pset = set(passing)
    agree = all(alg(tup) == (tup in pset) for tup in test)
    ok &= agree
    line = f'p = {p:2d}: m = {m:2d}, orbits g = {g}, field components {len(facs)} of degree {d}; multisets {len(ms)}, passing the parity condition {len(passing)}; Theorem A on {len(test)} multisets: {agree}'
    print(line)
    if p in (19, 23, 29, 37, 41, 43, 47, 53, 59, 61):
        ok &= len(passing) == 0
    if p in (3, 5, 7, 11, 13, 17):
        ok &= len(passing) > 0
    if p == 31:
        pred = set()
        for o in orbits:
            r0 = o[0]
            for a in range(5):
                tup = [cls(pow(2, a, p) * r0, p)] * 3 + [cls(pow(2, b, p) * r0, p) for b in range(5) if b not in (a, (a + 1) % 5)]
                pred.add(tuple(sorted(tup)))
        good = pset == pred and len(pred) == 15
        ok &= good
        print('   p = 31: the 15 passing multisets are the five images of {1,1,1,4,8,15} under t -> 2t in each orbit:', good,
              '; orbit representatives', [o[0] for o in orbits])
    # (U_p)
    if m >= 7 or p == 31:
        Mm = (1 << m) - 1
        # one real component per orbit of z -> z^-1 on the factors: keep a factor f unless its reciprocal came first
        recip = lambda f: int(bin(f)[2:][::-1], 2)
        real, used = [], set()
        for fi, f in enumerate(facs):
            if fi in used:
                continue
            real.append(fi)
            used.add(fi)
            rf = recip(f)
            for fj, f2 in enumerate(facs):
                if f2 == rf:
                    used.add(fj)
        assert len(real) == g
        if g == 1:
            gm = gam[(real[0], orbits[0][0])]
            fac2 = sympy.factorint(Mm)
            prim = fpow(gm, Mm, facs[real[0]]) == 1 and all(fpow(gm, Mm // q, facs[real[0]]) != 1 for q in fac2)
            ok &= prim
            print(f'   (U_p), g = 1: gamma_1 has order 2^{m} - 1 = {Mm} = {dict(fac2)}: {prim}')
        else:
            Lmat = []
            for fi in real:
                f = facs[fi]
                cof = ((1 << d) - 1) // Mm
                h = None
                for cand in range(2, 1 << min(d, 12)):
                    hc = fpow(cand, cof, f)
                    if hc and fpow(hc, Mm, f) == 1 and all(fpow(hc, Mm // q, f) != 1 for q in sympy.factorint(Mm)):
                        h = hc
                        break
                logs, cur = {}, 1
                for e in range(Mm):
                    logs[cur] = e
                    cur = fmul(cur, h, f)
                Lmat.append([logs[gam[(fi, o[0])]] for o in orbits])
            det = int(sympy.Matrix(Lmat).det())
            inv = gcd(det % Mm, Mm) == 1
            ok &= inv
            print(f'   (U_p), g = {g}: log matrix {Lmat} modulo 2^{m} - 1 = {Mm}, determinant {det}, invertible: {inv}')
print('seconds: %.0f' % (time.time() - t0))
print('ALL HOLD:', ok)
