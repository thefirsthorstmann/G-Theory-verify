"""Checks (27 December 2026): the constants and identities of
Lemmas 13.2.95a and 13.2.95b and of Proposition 13.2.95c, for the primes 2, 3, 5, 7, 11, 13.

Exact arithmetic only (integers, Fractions). Runtime: seconds. None of these checks
replaces a proof; each checks one displayed formula.

 (a) In Q[g]/(1 + g + ... + g^(p-1)), for every k = 1..p-1: with G = g^k,
     1 + G + ... + G^(p-1) = 0 and (G - 1) * sum_{b<p} b G^b = p.
     (G is the action of (gamma*)^(p^j) on the k-th eigenspace of Lemma 13.2.95b.)
 (b) v_p(n!) <= (n-1)/(p-1) for 1 <= n <= 5000, with equality exactly at the powers of p.
 (c) 2n - (n-1)/(p-1) >= n + 1 for 1 <= n <= 500: the coefficient bound of Step 3.
 (d) p^-2 < p^(-1/(p-1)) and p^(1/(p-1)) <= 2, compared after raising to the power p-1.
 (e) (p-1) * sum_{i=1..j} p^-(m+i) = p^-m - p^-(m+j) for 0 <= m <= 6, 1 <= j <= 8.
 (f) v_p(C(p, k)) = 1 for 0 < k < p, and the constant term of X^k = rho^-k (x-1)^k
     in powers of x is (-1)^k rho^-k (the trace of Lemma 13.2.95a(iii)).
 (g) for odd p the substitution x -> -x does not fix x^p, and for p = 2 it does.
"""
from fractions import Fraction as Fr
from math import comb

OK = True
def report(name, cond, detail=""):
    global OK
    OK = OK and bool(cond)
    print(("PASS " if cond else "FAIL ") + name + ((" : " + detail) if detail else ""))

def reduce_mod_phi(vec, p):
    """vec: coefficients of g^0..g^(p-1) modulo g^p - 1; reduce modulo 1 + g + ... + g^(p-1)."""
    top = vec[p - 1]
    return [vec[i] - top for i in range(p - 1)]

def vp(n, p):
    v = 0
    while n % p == 0:
        n //= p; v += 1
    return v

for p in (2, 3, 5, 7, 11, 13):
    good_a = True
    for k in range(1, p):
        ones = [0] * p
        for b in range(p): ones[(k * b) % p] += 1
        good_a = good_a and reduce_mod_phi(ones, p) == [0] * (p - 1)
        Q = [0] * p
        for b in range(p): Q[(k * b) % p] += b
        prod = [0] * p                      # (g^k - 1) * Q
        for e, c in enumerate(Q):
            prod[(e + k) % p] += c
            prod[e] -= c
        good_a = good_a and reduce_mod_phi(prod, p) == [p] + [0] * (p - 2)
    report("(a) p = %d: sum of the powers of G is 0 and (G - 1) Q(G) = p for k = 1..%d" % (p, p - 1), good_a)

    good_b, equal_at = True, []
    v = 0
    for n in range(1, 5001):
        v += vp(n, p)                       # v = v_p(n!)
        bound = Fr(n - 1, p - 1)
        good_b = good_b and v <= bound
        if v == bound: equal_at.append(n)
    powers = [p ** e for e in range(0, 20) if p ** e <= 5000]
    report("(b) p = %d: v_p(n!) <= (n-1)/(p-1), n <= 5000, equality exactly at the powers of p" % p,
           good_b and equal_at == powers, "equality at %s" % equal_at)

    report("(c) p = %d: 2n - (n-1)/(p-1) >= n + 1, n <= 500" % p,
           all(2 * n - Fr(n - 1, p - 1) >= n + 1 for n in range(1, 501)))

    report("(d) p = %d: p^-2 < p^(-1/(p-1)) and p^(1/(p-1)) <= 2" % p,
           Fr(1, p ** (2 * (p - 1))) < Fr(1, p) and p <= 2 ** (p - 1))

    good_e = all((p - 1) * sum(Fr(1, p ** (m + i)) for i in range(1, j + 1)) == Fr(1, p ** m) - Fr(1, p ** (m + j))
                 for m in range(0, 7) for j in range(1, 9))
    report("(e) p = %d: the exponent of the composite trace bound" % p, good_e)

    good_f = all(vp(comb(p, k), p) == 1 for k in range(1, p))
    # (x - 1)^k = sum_i C(k, i) (-1)^(k-i) x^i : constant term (-1)^k
    good_f = good_f and all(comb(k, 0) * (-1) ** k == (-1) ** k for k in range(0, p))
    report("(f) p = %d: v_p(C(p, k)) = 1 for 0 < k < p; constant term of (x - 1)^k is (-1)^k" % p, good_f)

    report("(g) p = %d: (-x)^p = x^p exactly when p = 2" % p, ((-1) ** p == 1) == (p == 2))

print("ALL PASS" if OK else "SOME FAIL")
