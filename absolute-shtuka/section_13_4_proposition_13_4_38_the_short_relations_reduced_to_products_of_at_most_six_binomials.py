"""At every prime with one orbit from 19 to 61, l(p) >= 7 reduces to at most five products of at most six binomials, each
different from 1 (25 December 2026; Proposition 13.4.38).

Let d be the order of gamma_1 in A_p+ = F_2^f.  Call a divisor D of 2^f - 1 short when it divides a number below 2^f - 1
with at most six binary digits 1; the short divisors are closed under taking divisors.  By Lemma 13.4.31(ii), l(p) <= 6
exactly when d is short, that is when d divides a maximal short divisor D, that is when gamma_1^D = 1.  By the Frobenius
map, gamma_1^D is the product of gamma_(2^i) over the binary digits i of D.

Pinned, all exact (polynomials over F_2 as bit strings, modulo z^p - 1):
- the maximal short divisors D at p = 19, 23, 29, 37, 47, 53, 59 and 61, each with at most six binary digits 1;
- for each, the product of the binomials z^t + z^-t over the classes t = +-2^i of its digits, reduced modulo z^p - 1, plus 1,
  is neither 0 nor 1 + z + ... + z^(p-1), so gamma_1^D differs from 1 in A_p; the number of its terms is printed;
- hence l(p) >= 7 at these eight primes, in agreement with Proposition 13.4.38 (l(p) = f, and 9 at 37).
"""
import itertools, math

ok = True


def pmul_mod(a, b, p):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        if a >> p:
            a = (a & ((1 << p) - 1)) | 1    # z^p = 1: the bit p moves to bit 0
        b >>= 1
    return r


for p in (19, 23, 29, 37, 47, 53, 59, 61):
    f, v = 1, 2 % p
    while v not in (1, p - 1):
        v = v * 2 % p
        f += 1
    Mf = (1 << f) - 1
    gs = set()
    for w in range(1, 7):
        for S in itertools.combinations(range(f), w):
            g_ = math.gcd(sum(1 << i for i in S), Mf)
            if g_ > 1:
                gs.add(g_)
    maximal = sorted(x for x in gs if not any(y != x and y % x == 0 for y in gs))
    N_all = (1 << p) - 1
    line_ok = all(bin(D).count('1') <= 6 for D in maximal)
    parts = []
    for D in maximal:
        bits = [i for i in range(f) if (D >> i) & 1]
        classes = [min(pow(2, i, p), p - pow(2, i, p)) for i in bits]
        P = 1
        for t in classes:
            g = (1 << t) | (1 << ((-t) % p))
            P = pmul_mod(P, g, p)
        Q = P ^ 1
        diff = Q != 0 and Q != N_all
        line_ok &= diff
        parts.append(f'D = {D} (classes {classes}): {bin(Q).count("1")} terms, differs from 1: {diff}')
    ok &= line_ok
    print(f'p = {p}: f = {f}; ' + '; '.join(parts) + f'; so l(p) >= 7: {line_ok}')
print('ALL HOLD:', ok)
