"""27 December 2026. Two exact checks over F2 of statements that the paper proves by hand.

CHECK 1 (Lemma 13.1.55t, in a box). For every alpha = n / (s^P (s+1)^P) with deg n < 2P + D + 1, put
a = alpha^2 + alpha. If s^2 a and s^4 a both lie in wp(F2(s)), wp(x) = x^2 + x, the lemma says that alpha
is regular at 0, 1 and infinity, hence constant, hence a = 0. The program counts the alpha with a != 0 for
which both conditions hold (the lemma says: none), and, as a control, those for which s^2 a alone lies in
wp(F2(s)) (the text's example alpha = s^2 + s is one, so the count must be positive).

CHECK 2 (Lemma 13.1.55r(b)). For random w1 = T^d + ..., w2 of degree < d in T over F2[s], d = 2, 3, with
M the matrix of the multiplication by w2 modulo w1, N = det M and g the element with g w2 = N modulo w1,
the Laurent coefficients c_j of g / w1 at infinity satisfy det(c_(i+j-1)) = N^(d-1), which is
det(xi_(i+j-1)) = 1/N for xi = g / (N w1).

Polynomials over F2 in one variable are Python integers (bit i = coefficient of s^i). No floating point.
"""
import random
import sys


def pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def ppow(a, n):
    r = 1
    for _ in range(n):
        r = pmul(r, a)
    return r


def pdivmod(a, b):
    q, db = 0, b.bit_length() - 1
    while a and a.bit_length() - 1 >= db:
        sh = a.bit_length() - 1 - db
        q ^= 1 << sh
        a ^= b << sh
    return q, a


def shift_s_plus_1(a):
    """a(s) -> a(s + 1), by Horner."""
    r = 0
    for i in range(a.bit_length() - 1, -1, -1):
        r = pmul(r, 3) ^ ((a >> i) & 1)
    return r


def polar_at_0(num, p, q):
    """Polar part at s = 0 of num / (s^p (s+1)^q), as a polynomial in t = 1/s (bits 1..p)."""
    if p == 0:
        return 0
    mask = (1 << p) - 1
    inv = 1
    for _ in range(q):                     # 1/(s+1) = 1 + s + s^2 + ... modulo s^p
        inv = pmul(inv, mask) & mask
    c = pmul(num & mask, inv) & mask       # c_i = coefficient of s^(i-p)
    out = 0
    for i in range(p):
        if (c >> i) & 1:
            out |= 1 << (p - i)
    return out


def in_wp_poly(y):
    """y in wp(F2[t]): constant term 0 and, for each odd i, the sum of the coefficients of t^(i 2^k) is 0."""
    if y & 1:
        return False
    d = y.bit_length()
    for i in range(1, d, 2):
        acc, j = 0, i
        while j < d:
            acc ^= (y >> j) & 1
            j *= 2
        if acc:
            return False
    return True


def in_wp(num, p, q):
    """num / (s^p (s+1)^q) in wp(F2(s)): its three parts lie in wp of the three polynomial rings."""
    den = pmul(1 << p, ppow(3, q))
    poly = pdivmod(num, den)[0]
    at0 = polar_at_0(num, p, q)
    at1 = polar_at_0(shift_s_plus_1(num), q, p)
    return in_wp_poly(poly) and in_wp_poly(at0) and in_wp_poly(at1)


def check_1(P, D):
    den = pmul(1 << P, ppow(3, P))
    both, only2, total = 0, 0, 0
    for n in range(1 << (2 * P + D + 1)):
        a_num = pmul(n, n) ^ pmul(n, den)          # a = a_num / den^2
        if a_num == 0:
            continue
        total += 1
        c2 = in_wp(a_num << 2, 2 * P, 2 * P)
        if c2:
            only2 += 1
            if in_wp(a_num << 4, 2 * P, 2 * P):
                both += 1
    return total, only2, both


def det(m):
    d = len(m)
    if d == 1:
        return m[0][0]
    r = 0
    for j in range(d):
        minor = [row[:j] + row[j + 1:] for row in m[1:]]
        r ^= pmul(m[0][j], det(minor))
    return r


def check_2(d, trials, rng):
    done = 0
    for _ in range(trials):
        p = [rng.getrandbits(4) for _ in range(d)]           # w1 = T^d + sum p_i T^i
        w2 = [rng.getrandbits(4) for _ in range(d)]
        cols, v = [], w2[:]
        for _j in range(d):                                    # columns of M: w2 T^j modulo w1
            cols.append(v[:])
            top = v[-1]
            v = [0] + v[:-1]
            v = [v[i] ^ pmul(top, p[i]) for i in range(d)]
        M = [[cols[j][i] for j in range(d)] for i in range(d)]
        N = det(M)
        if N == 0:
            continue
        g = []                                                 # g = adj(M) e_0: g_i = cofactor of M_(0,i)
        for i in range(d):
            minor = [row[:i] + row[i + 1:] for row in M[1:]]
            g.append(det(minor) if d > 1 else 1)
        gw = [0] * d                                           # verify g w2 = N modulo w1
        for i in range(d):
            for k in range(d):
                gw[k] ^= pmul(M[k][i], g[i])
        assert gw == [N] + [0] * (d - 1), "adjugate element"
        c, r = [None], g[:]
        for _j in range(2 * d - 1):                            # Laurent coefficients of g / w1
            cj = r[d - 1]
            c.append(cj)
            r = [pmul(cj, p[0])] + [r[i - 1] ^ pmul(cj, p[i]) for i in range(1, d)]
        H = [[c[i + j - 1] for j in range(1, d + 1)] for i in range(1, d + 1)]
        assert det(H) == ppow(N, d - 1), "Hankel determinant"
        done += 1
    return done


if __name__ == "__main__":
    assert in_wp(pmul(6, 6) ^ 6, 0, 0)                         # wp(s^2 + s) = s^4 + s
    assert in_wp(0b1001000, 0, 0)                              # s^6 + s^3 = wp(s^3)
    print("s^8 + s^5 in wp(F2(s)):", in_wp((1 << 8) ^ (1 << 5), 0, 0), "(the text says: no)")
    print("wp(1/s) = (s+1)/s^2 in wp:", in_wp(3, 2, 0), "(must be True)")
    for P, D in ((1, 3), (2, 4), (3, 4), (3, 6), (4, 6)):
        total, only2, both = check_1(P, D)
        print("CHECK 1  P=%d D=%d  alpha with a != 0: %d;  s^2 a in wp: %d;  s^2 a and s^4 a in wp: %d"
              % (P, D, total, only2, both))
        assert both == 0, "Lemma 13.1.55t fails in the box"
        sys.stdout.flush()
    rng = random.Random(20261227)
    for d in (2, 3):
        print("CHECK 2  degree %d: %d random pairs with N != 0, det Hankel = N^(d-1) in each"
              % (d, check_2(d, 2000, rng)))
    print("ALL CHECKS PASSED")
