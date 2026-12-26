"""The parity condition at the levels 4p, second program: the weight criterion where gamma_1 is not primitive (25 December
2026; Theorem 13.4.33).

The first program, section_13_4_lemma_13_4_30_and_proposition_13_4_32_the_parity_condition_and_the_order_of_two.py, expected gamma_1 = z + 1/z to have order 2^m - 1 at
every prime from 19 to 61 with one orbit, and printed ALL HOLD: False because at p = 37 it does not.  The theorem needs less.

Lemma B' (Lemma 13.4.31(ii), proved by hand): let m >= 7 and q | 2^m - 1.  A sum of six powers of 2 is divisible by q exactly
when some v with 1 <= v <= 2^m - 2 and binary weight at most 6 is divisible by q.  (Merging equal powers, with 2^m = 1
modulo 2^m - 1, turns six powers into at most six distinct ones without changing the residue; splitting 2^a into two
copies of 2^(a-1) goes back.)  So with one orbit (g = 1) the parity condition fails at p when every multiple j q of
q = ord(gamma_1) with 1 <= j < (2^m - 1)/q has binary weight at least 7: the weight criterion (W_p).  It holds trivially
when gamma_1 is primitive.

Pinned, all exact (polynomials over F_2 as Python integers):
- psi_p, the minimal polynomial of z + 1/z over F_2, printed for every prime 19 <= p <= 61 with g = 1 (19, 23, 29, 37, 47,
  53, 59, 61), with the order q of its root and the index (2^m - 1)/q;
- the index is 1 at every one of these primes except 37, where q = (2^18 - 1)/3 = 87381 = 1 + 4 + ... + 4^8 and the proper
  multiples q and 2q have binary weight 9; so (W_p) holds at all eight;
- at p = 37, directly: no sum of six powers of 2 (exponents modulo 18) is divisible by 87381 (dynamic programming over
  the residues modulo 87381), and gamma_1^(87381) = 1 with gamma_1^(87381/r) != 1 for r = 3, 7, 19, 73.
"""
import sympy

x = sympy.Symbol('x')
ok = True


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


def fpow(a, e, f):
    r, a = 1, pmod(a, f)
    while e:
        if e & 1:
            r = pmod(clmul(r, a), f)
        a = pmod(clmul(a, a), f)
        e >>= 1
    return r


def minpoly_bits(a, f):
    """Minimal polynomial over F_2 of the element a of F_2[z]/f, from its Frobenius orbit (exact, over F_2[y])."""
    orbit, b = [], a
    while True:
        orbit.append(b)
        b = pmod(clmul(b, b), f)
        if b == a:
            break
    # prod (y + b) over the orbit, coefficients in F_2[z]/f, as a list of field elements (index = power of y)
    poly = [1]
    for b in orbit:
        new = [0] * (len(poly) + 1)
        for i, c in enumerate(poly):
            new[i + 1] ^= c
            new[i] ^= pmod(clmul(c, b), f)
        poly = new
    assert all(c in (0, 1) for c in poly)
    return sum(c << i for i, c in enumerate(poly))


def show(bits):
    terms = [('y^%d' % i if i > 1 else ('y' if i == 1 else '1')) for i in range(bits.bit_length() - 1, -1, -1) if bits >> i & 1]
    return ' + '.join(terms)


for p in (19, 23, 29, 37, 47, 53, 59, 61):
    m = 1
    v = 2 % p
    while v not in (1, p - 1):
        v = v * 2 % p
        m += 1
    fl = sympy.factor_list(sympy.cyclotomic_poly(p, x), x, modulus=2)[1]
    f = sum((int(c) % 2) << i for i, c in enumerate(sympy.Poly(fl[0][0], x).all_coeffs()[::-1]))
    gam = fpow(2, 1, f) ^ fpow(2, p - 1, f)
    psi = minpoly_bits(gam, f)
    M = (1 << m) - 1
    q = M
    for r, e in sympy.factorint(M).items():
        for _ in range(e):
            if q % r == 0 and fpow(gam, q // r, f) == 1:
                q //= r
    exact_order = fpow(gam, q, f) == 1 and all(fpow(gam, q // r, f) != 1 for r in sympy.factorint(q))
    weights = [bin(j * q).count('1') for j in range(1, M // q)]
    crit = all(w >= 7 for w in weights)
    ok &= exact_order and crit and psi.bit_length() - 1 == m
    print(f'p = {p}: m = {m}, psi_p = {show(psi)}')
    print(f'   order of gamma_1 = {q} = {dict(sympy.factorint(q))}, index (2^m - 1)/q = {M // q}, weights of the proper multiples {weights}: (W_p) {crit}')
    if p == 37:
        geo = q == sum(4 ** i for i in range(9)) == M // 3 == 87381
        reach = {0}
        for _ in range(6):
            reach = {(r + pow(2, e, q)) % q for r in reach for e in range(m)}
        direct = 0 not in reach
        ok &= geo and direct
        print(f'   p = 37: q = (2^18 - 1)/3 = 1 + 4 + ... + 4^8: {geo}; no sum of six powers of 2 is divisible by q (all {len(reach)} reachable residues): {direct}')
print('ALL HOLD:', ok)
