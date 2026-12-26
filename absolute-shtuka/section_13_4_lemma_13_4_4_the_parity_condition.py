"""section_13_4_lemma_13_4_4_the_parity_condition.py -- the parity lemma at n = 5, 9, 15, 21 (24 December 2026).

Statement checked here (the parity step of Lemma 13.4.4, Lemma 3, proved by hand in its proof):
  modulo 2, T_G(beta) is a unit of Z[i] times prod_k p(beta_k), p(x) = zeta^x + zeta^-x, because
  every weight is a unit of Z[i] and sum over sigma of prod_k zeta^(sigma_k beta_k) = prod_k p(beta_k);
  a closing word has T = 1 or i (mod 2); so prod_k p(beta_k) = 1 modulo every prime above 2.
  In the residue field F_(2^f), p(+-2^j) = theta^(2^j) with theta = xi + 1/xi (Frobenius), so
  writing beta_k = +-2^(j_k), a closing word has  sum_k 2^(j_k) = 0  modulo the order m_n of theta.

Computed exactly here:
  (1) 2 and -1 generate the units modulo n (Lemma 2, the Galois criterion);
  (2) the order m_n of theta in F_(2^f), the same for every primitive n-th root xi (every prime above 2);
  (3) the class-count vectors c (c_j = number of k with beta_k = +-2^j) allowed by the congruence;
  (4) the norm prod_j p(2^j) over the classes, from the minimal polynomial of 2cos(2 pi/n), exact (sympy).
"""
import sys
sys.dont_write_bytecode = True
import itertools
from math import gcd, comb
import sympy

PRIMPOLY = {2: 0b111, 4: 0b10011, 6: 0b1000011}   # x^2+x+1, x^4+x+1, x^6+x+1 (primitive over F_2)


def gf_mul(a, b, f):
    mod = PRIMPOLY[f]
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a >> f:
            a ^= mod
    return r


def gf_pow(a, e, f):
    r = 1
    while e:
        if e & 1:
            r = gf_mul(r, a, f)
        a = gf_mul(a, a, f)
        e >>= 1
    return r


def gf_order(a, f):
    q1 = 2 ** f - 1
    for d in sorted(sympy.divisors(q1)):
        if gf_pow(a, d, f) == 1:
            return d


def mult_order(a, n):
    k, x = 1, a % n
    while x != 1:
        x = x * a % n
        k += 1
    return k


def main():
    out = []
    pr = out.append
    for n in (5, 9, 15, 21):
        U = [u for u in range(1, n) if gcd(u, n) == 1]
        gen = {1}
        frontier = [1]
        while frontier:
            x = frontier.pop()
            for g in (2, n - 1):
                y = x * g % n
                if y not in gen:
                    gen.add(y)
                    frontier.append(y)
        pr("n = %d: units %d; <2, -1> has %d elements: %s" % (n, len(U), len(gen),
                                                            "2 and -1 generate" if gen == set(U) else "DO NOT generate"))
        f = mult_order(2, n)
        g = 0b10                                   # x, a primitive element of F_(2^f)
        assert gf_order(g, f) == 2 ** f - 1
        xi = gf_pow(g, (2 ** f - 1) // n, f)       # a primitive n-th root of unity
        assert gf_order(xi, f) == n
        orders = set()
        for u in U:
            xu = gf_pow(xi, u, f)
            th = xu ^ gf_pow(xu, n - 1, f)        # xi^u + xi^-u
            orders.add(gf_order(th, f))
        assert len(orders) == 1
        m = orders.pop()
        # classes +-2^j, j = 0 .. h-1, h = phi(n)/2
        h = len(U) // 2
        cls = [pow(2, j, n) for j in range(h)]
        assert len({min(c, n - c) for c in cls}) == h
        # check p(2^j) = theta^(2^j) in the residue field
        th = xi ^ gf_pow(xi, n - 1, f)
        for j in range(h):
            x = gf_pow(xi, pow(2, j, n), f)
            assert x ^ gf_pow(x, n - 1, f) == gf_pow(th, 2 ** j, f)
        pr("    residue field F_%d; theta = xi + 1/xi has order m_n = %d at every prime above 2;"
           " p(2^j) = theta^(2^j) checked for j < %d" % (2 ** f, m, h))
        allowed = []
        for c in itertools.product(range(7), repeat=h):
            if sum(c) != 6:
                continue
            if sum(c[j] * 2 ** j for j in range(h)) % m == 0:
                allowed.append(c)
        pr("    class-count vectors (c_j = number of beta_k = +-2^j, j = 0..%d) allowed: %d" % (h - 1, len(allowed)))
        nwords = 0
        for c in allowed:
            mult = 1
            rest = 6
            for cj in c:
                mult *= comb(rest, cj)
                rest -= cj
            nwords += mult * 2 ** 6
            pr("        c = %s   (sum 2^j c_j = %d)   arrangements x signs = %d x 64" %
               (c, sum(c[j] * 2 ** j for j in range(h)), mult))
        pr("    parity-allowed words beta: %d of %d, for each of the four tails (the tail is a separate"
           " coordinate, Proposition 13.4.3)" % (nwords, len(U) ** 6))
        x = sympy.Symbol('x')
        mp = sympy.minimal_polynomial(2 * sympy.cos(2 * sympy.pi / n), x)
        normv = (-1) ** sympy.degree(mp, x) * sympy.Poly(mp, x).all_coeffs()[-1]
        pr("    minimal polynomial of 2cos(2 pi/%d): %s;  prod over the %d classes of p(2^j) = %s" %
           (n, mp, h, normv))
        pr("")
    return out


if __name__ == '__main__':
    lines = main()
    print("\n".join(lines))
