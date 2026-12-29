"""The relations among the elements gamma_t = z^t + z^(-t) of A_p = F_2[z]/(Phi_p), as an ideal.

Setting (27 December 2026).  p is an odd prime, G = (Z/p)^x / {+1, -1}, a cyclic group
of order n = (p - 1)/2, f is the order of 2 in G, g = n/f and M = 2^f - 1.

Choose a generator w of G with w^g = 2 in G.  Every class is t = w^a for one a modulo n, and
with a = j + g i (0 <= j < g) it is t = w^j 2^i, so gamma_t = gamma_(w^j)^(2^i) by the Frobenius
map.  A product of the gamma_t with whole exponents h(t) therefore equals

    prod_j gamma_(w^j)^(H_j),      H_j = sum_i 2^i h(w^j 2^i)   (mod M),

and the vector (H_0, ..., H_(g-1)) is read as the element sum_j H_j x^j of the ring

    Lambda_p = (Z/M)[x] / (x^g - 2),

in which the class w^a is the monomial x^a.  The exponent vectors of the products equal to 1
form an ideal R of Lambda_p (the Galois map z -> z^w multiplies by x).  The matrix Omega of the
paper is invertible modulo M exactly when R = 0.

This module gives: the set-up (f, g, M, w); the element prod_j gamma_(w^j)^(H_j) computed in
F_2[z]/(z^p - 1) as a product of binomials over the binary digits of the H_j; and the test of
whether it is 1 in A_p.  All arithmetic is exact.
"""
from math import gcd

import section_13_4_library_the_class_sums_and_the_exact_test_of_closing_at_an_odd_prime as C


def setup(p):
    """return (f, g, M, n, w): w a generator of G with w^g = +-2 modulo p, the least such"""
    n = (p - 1) // 2
    f = C.order_of_two_up_to_sign(p)
    g = n // f
    M = (1 << f) - 1
    for w in range(1, p):
        # order of w in G = (Z/p)^x / {+-1}
        x, o = w % p, 1
        while x not in (1, p - 1):
            x = (x * w) % p
            o += 1
        if o != n:
            continue
        if pow(w, g, p) in (2, p - 2):
            return f, g, M, n, w
    raise RuntimeError("no generator w with w^g = +-2")


def classes_of_exponent(p, w, j, H, f):
    """the classes 2^i w^j (as numbers in 1..(p-1)/2) over the binary digits i of H, 0 <= H < 2^f"""
    out = []
    base = pow(w, j, p)
    for i in range(f):
        if (H >> i) & 1:
            out.append(C.cls(base * pow(2, i, p), p))
    return out


def classes_of_vector(p, w, f, M, H):
    """the multiset of classes whose product of gammas is prod_j gamma_(w^j)^(H_j), H_j taken mod M"""
    out = []
    for j, Hj in enumerate(H):
        out += classes_of_exponent(p, w, j, Hj % M, f)
    return out


def element_of_vector(p, w, f, M, H):
    """prod_j gamma_(w^j)^(H_j) in F_2[z]/(z^p - 1) (a lift of the element of A_p)"""
    return C.product_of_gammas(classes_of_vector(p, w, f, M, H), p)


def vector_is_relation(p, w, f, M, H):
    return C.is_one_in_A(element_of_vector(p, w, f, M, H), p)


def weight(H, M):
    return sum(bin(h % M).count("1") for h in H)


def mul_mod(a, b, p):
    """product of two elements of F_2[z]/(z^p - 1)"""
    out = 0
    r = 0
    while b:
        if b & 1:
            out ^= C.rot(a, r, p)
        b >>= 1
        r += 1
    return out


def lambda_mul_x(H, M):
    """multiply the element sum_j H_j x^j of Lambda_p by x (x^g = 2)"""
    g = len(H)
    return [(2 * H[g - 1]) % M] + [H[j] % M for j in range(g - 1)]
