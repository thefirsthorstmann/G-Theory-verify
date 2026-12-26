"""Lemmas 13.4.30 and 13.4.31, Proposition 13.4.32 and the table of Theorem 13.4.33, checked in the form the paper
states them (25 December 2026; a corrected version of
section_13_4_lemma_13_4_30_and_proposition_13_4_32_the_parity_condition_and_the_order_of_two.py, which expected
gamma_1 = z + 1/z to have order 2^f - 1 at every prime from 19 to 61 with one orbit; at 37 its order is (2^18 - 1)/3,
as the table states).

Notation of the paper: f is the order of 2 in (Z/p)^x/{+-1}, g = (p - 1)/(2f) the number of orbits of doubling on the
classes, gamma_t = z^t + z^-t in A_p = F_2[z]/Phi_p(z), psi_p the reduction modulo 2 of the minimal polynomial of
2 cos(2 pi/p), and Omega the matrix of the discrete logarithms of gamma_(r_1), ..., gamma_(r_g) in the g fields of A_p+.

Pinned, all exact (integers, and polynomials over F_2 as bit strings), each in the form of the statement it checks:
- Lemma 13.4.30: at every odd prime p <= 31 on all multisets of six classes, and at every prime from 37 to 61 on all
  passing multisets and 3,000 seeded others, the parity of the counts d(r) (odd for r != 0, even at 0) holds exactly
  when gamma_(t_1) ... gamma_(t_6) = 1 in every field component of A_p;
- Lemma 13.4.31(i): for 7 <= f <= 30 no sum of one to six powers of two is divisible by 2^f - 1;
- Proposition 13.4.32: among the odd primes below 10,000, f <= 6 exactly at 3, 5, 7, 11, 13, 17 and 31, with
  f = 1, 2, 3, 5, 6, 4 and 5; the paragraph after it: at 11 the construction gives {1, 1, 1, 3, 4, 5}, the classes of
  1, 1, 1, 4, 8 and 16, and at 31 {1, 1, 1, 4, 8, 15}; the multisets that satisfy the conditions number 1, 3, 4, 5, 1
  and 12 at 3, 5, 7, 11, 13 and 17, and 15 at 31, computed from the 64 signed sums and from the product in A_p; at 31
  they are the 15 multisets u {1, 1, 1, 4, 8, 15} (Lemma 13.4.34); at the other primes up to 61 there are none, as the
  proof of Theorem 13.4.33 implies;
- the table of Theorem 13.4.33: f, g and the factorization of 2^f - 1 at each of its eleven primes; at the primes with
  one orbit, psi_p is irreducible, equals the polynomial printed in the paper, and the order of y in
  F_2[y]/(psi_p(y)) is 2^f - 1 except at 37, where it is (2^18 - 1)/3, with y^((2^18 - 1)/3) = 1; 2^f - 1 has at most
  six prime factors; at 31, 41 and 43 the determinant of Omega, for the generators and the least representatives
  chosen here, is 1,130, 168,269 and 18, prime to 2^f - 1, the logarithms taken in fields of 32, 1,024 and 128 elements.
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
    f, v = 1, 2 % p
    while v not in (1, p - 1):
        v = v * 2 % p
        f += 1
    return f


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


def psi_mod2(p):
    """psi_p(y) = 1 + V_1(y) + ... + V_n(y), n = (p - 1)/2, with V_0 = 2, V_1 = y, V_(k+1) = y V_k - V_(k-1), since
    Phi_p(x) = x^n psi_p(x + 1/x); integer coefficients, lowest first, then reduced modulo 2 to a bit string."""
    n = (p - 1) // 2
    V = [[2], [0, 1]]
    for k in range(1, n):
        a = [0] + V[k]
        b = V[k - 1] + [0] * (len(a) - len(V[k - 1]))
        V.append([u - w for u, w in zip(a, b)])
    tot = [0] * (n + 1)
    tot[0] = 1
    for k in range(1, n + 1):
        for i, cf in enumerate(V[k]):
            tot[i] += cf
    assert tot[n] == 1
    return sum((c % 2) << i for i, c in enumerate(tot)), tot


PRINTED = {
    19: [9, 8, 6, 5, 4, 1, 0], 23: [11, 10, 8, 4, 3, 2, 0], 29: [14, 13, 12, 9, 8, 1, 0],
    37: [18, 17, 16, 13, 12, 10, 9, 8, 2, 1, 0], 47: [23, 22, 20, 16, 8, 7, 6, 4, 0],
    53: [26, 25, 24, 21, 20, 18, 17, 16, 5, 4, 2, 1, 0], 59: [29, 28, 26, 25, 24, 18, 17, 16, 2, 1, 0],
    61: [30, 29, 28, 25, 24, 17, 16, 1, 0]}
TABLE = {19: (9, 1, 511, {7: 1, 73: 1}), 23: (11, 1, 2047, {23: 1, 89: 1}), 29: (14, 1, 16383, {3: 1, 43: 1, 127: 1}),
         31: (5, 3, 1130, {31: 1}), 37: (18, 1, 87381, {3: 3, 7: 1, 19: 1, 73: 1}), 41: (10, 2, 168269, {3: 1, 11: 1, 31: 1}),
         43: (7, 3, 18, {127: 1}), 47: (23, 1, 8388607, {47: 1, 178481: 1}), 53: (26, 1, 67108863, {3: 1, 2731: 1, 8191: 1}),
         59: (29, 1, 536870911, {233: 1, 1103: 1, 2089: 1}),
         61: (30, 1, 1073741823, {3: 2, 7: 1, 11: 1, 31: 1, 151: 1, 331: 1})}
COUNTS = {3: 1, 5: 3, 7: 4, 11: 5, 13: 1, 17: 12, 31: 15}

# Lemma 13.4.31(i)
reach_ok = True
for f in range(7, 31):
    M = (1 << f) - 1
    reach = {0}
    for k in range(6):
        reach = {(r + (1 << e)) % M for r in reach for e in range(f)}
        reach_ok &= 0 not in reach
ok &= reach_ok
print('Lemma 13.4.31(i): for 7 <= f <= 30, no sum of one to six powers of 2 is divisible by 2^f - 1:', reach_ok)

# Proposition 13.4.32
small = [p for p in range(3, 10000) if sympy.isprime(p) and order_mod_pm(p) <= 6]
fs = [order_mod_pm(p) for p in small]
good = small == [3, 5, 7, 11, 13, 17, 31] and fs == [1, 2, 3, 5, 6, 4, 5]
ok &= good
print(f'odd primes below 10,000 with f <= 6: {small}, with f = {fs}: {good}')

rng = random.Random(20261225)
for p in PRIMES:
    n = (p - 1) // 2
    f = order_mod_pm(p)
    facs = factors_mod2(p)
    d = facs[0].bit_length() - 1
    orbits, seen = [], set()
    for t in range(1, n + 1):
        if t not in seen:
            o = [cls(t * pow(2, i, p), p) for i in range(f)]
            orbits.append(o)
            seen.update(o)
    g = len(orbits)
    assert g * f == n and all(len(set(o)) == f for o in orbits)
    gam = {}
    for fi, fac in enumerate(facs):
        for t in range(1, n + 1):
            gam[(fi, t)] = fpow(2, t, fac) ^ fpow(2, p - t, fac)                     # z^t + z^-t, z = the class of x
    ms = list(itertools.combinations_with_replacement(range(1, n + 1), 6))
    passing = []
    for i in range(0, len(ms), 100000):
        chunk = ms[i:i + 100000]
        par = parity_counts(p, chunk)
        passing += [chunk[j] for j in np.nonzero(par)[0]]

    def alg(tup):
        for fi, fac in enumerate(facs):
            r = 1
            for t in tup:
                r = fmul(r, gam[(fi, t)], fac)
            if r != 1:
                return False
        return True
    test = ms if p <= 31 else passing + rng.sample(ms, 3000)
    pset = set(passing)
    agree = all(alg(tup) == (tup in pset) for tup in test)
    good = agree and len(passing) == COUNTS.get(p, 0)
    ok &= good
    print(f'p = {p:2d}: f = {f:2d}, g = {g}, field components {len(facs)} of degree {d}; multisets {len(ms)}, passing {len(passing)} '
          f'(stated {COUNTS.get(p, 0)}); Lemma 13.4.30 on {len(test)} multisets: {agree}')
    if p == 11:
        good = (1, 1, 1, 3, 4, 5) in pset and tuple(sorted(cls(v, 11) for v in (1, 1, 1, 4, 8, 16))) == (1, 1, 1, 3, 4, 5)
        ok &= good
        print('   p = 11: {1, 1, 1, 3, 4, 5}, the classes of 1, 1, 1, 4, 8, 16, passes:', good)
    if p == 31:
        good = (1, 1, 1, 4, 8, 15) in pset and tuple(sorted(cls(v, 31) for v in (1, 1, 1, 4, 8, 16))) == (1, 1, 1, 4, 8, 15)
        pred = {tuple(sorted(cls(u * v, 31) for v in (1, 1, 1, 4, 8, 15))) for u in range(1, 31)}
        good &= pset == pred and len(pred) == 15
        ok &= good
        print('   p = 31: {1, 1, 1, 4, 8, 15}, the classes of 1, 1, 1, 4, 8, 16, passes, and the 15 passing multisets are u.{1, 1, 1, 4, 8, 15}:', good)
    if p in TABLE:
        tf, tg, val, fac2 = TABLE[p]
        Mf = (1 << f) - 1
        good = (f, g) == (tf, tg) and dict(sympy.factorint(Mf)) == fac2 and len(fac2) <= 6
        if g == 1:
            psi, coeffs = psi_mod2(p)
            printed = sum(1 << e for e in PRINTED[p])
            irr = sympy.Poly(sum(((psi >> i) & 1) * x ** i for i in range(psi.bit_length())), x, modulus=2).is_irreducible
            order = Mf
            for ell in sympy.factorint(Mf):
                while order % ell == 0 and fpow(2, order // ell, psi) == 1:
                    order //= ell
            good &= psi == printed and irr and fpow(2, Mf, psi) == 1 and order == val
            if p == 37:
                good &= order == Mf // 3 and fpow(2, Mf // 3, psi) == 1
            ok &= good
            print(f'   table: f = {f}, g = 1, 2^f - 1 = {Mf} = {dict(sympy.factorint(Mf))}; psi_p irreducible and as printed: {psi == printed and irr}; '
                  f'order of y in F_2[y]/(psi_p) = {order} (stated {val}): {good}')
        else:
            recip = lambda q: int(bin(q)[2:][::-1], 2)
            real, used = [], set()
            for fi, fac in enumerate(facs):
                if fi in used:
                    continue
                real.append(fi)
                used.add(fi)
                rf = recip(fac)
                for fj, f2 in enumerate(facs):
                    if f2 == rf:
                        used.add(fj)
            assert len(real) == g
            Om = []
            for fi in real:
                fac = facs[fi]
                cof = ((1 << d) - 1) // Mf
                hgen = None
                for cand in range(2, 1 << min(d, 12)):
                    hc = fpow(cand, cof, fac)
                    if hc and fpow(hc, Mf, fac) == 1 and all(fpow(hc, Mf // q, fac) != 1 for q in sympy.factorint(Mf)):
                        hgen = hc
                        break
                logs, cur = {}, 1
                for e in range(Mf):
                    logs[cur] = e
                    cur = fmul(cur, hgen, fac)
                Om.append([logs[gam[(fi, o[0])]] for o in orbits])
            det = int(sympy.Matrix(Om).det())
            good &= det == val and gcd(det % Mf, Mf) == 1 and (1 << f) in (32, 1024, 128)
            ok &= good
            print(f'   table: f = {f}, g = {g}, 2^f - 1 = {Mf} = {dict(sympy.factorint(Mf))}; Omega = {Om} in fields of {1 << f} elements, '
                  f'determinant {det} (stated {val}), prime to 2^f - 1: {good}')
print('seconds: %.0f' % (time.time() - t0))
print('ALL HOLD:', ok)
