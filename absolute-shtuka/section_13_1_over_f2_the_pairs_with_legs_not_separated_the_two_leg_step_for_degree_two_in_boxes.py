"""27 December 2026. The step of Theorem 13.1.55u for delta = 2 that uses both legs, checked in boxes.

WHAT IS TESTED. The hand proof takes functions alpha_1, alpha_2, alpha_3 of s1 and beta_1, beta_2, beta_3 of
s2 over F2 with
  (i)   wp(alpha_3) = s1^2 wp(alpha_1), and s1^2 wp(alpha_2) in wp(F2(s1)); the same for the beta_j in s2;
  (ii)  D = xi_1 xi_3 + xi_2^2 is the inverse of a polynomial N, where xi_j = alpha_j + beta_j;
  (iii) N xi_j is a polynomial for j = 1, 2, 3;
and shows that then wp(alpha_1) = wp(alpha_2) = 0 or wp(beta_1) = wp(beta_2) = 0 (wp(x) = x^2 + x). The search
of section_13_1_over_f2_the_pairs_with_legs_not_separated_the_fixed_vectors_of_degree_two_in_a_box never reached this step, because in its boxes the relations of one leg already had no solution. Here
the one-variable functions are taken directly: alpha = A / (s (s+1))^P with deg A <= 2P + D, all of them that
satisfy (i), and every pair of triples is tested for (ii) and (iii). The theorem says: no pair passes with both
legs non-degenerate. Pairs in which one leg has wp = 0 twice are counted apart; they must include the constant
solutions (D = 1), which shows that the test accepts a solution when there is one.

A polynomial over F2 in one variable is a Python integer (bit i = coefficient of s^i). The numerator of D over
the denominator (den den)^2 is the sum of four products x_k(s1) y_k(s2); it is the product of a polynomial u in
s1 and a polynomial v in s2 exactly when all its non-zero rows (coefficients of the powers of s1) are equal.
"""
import sys
import time


def pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def pmod(a, b):
    db = b.bit_length()
    while a and a.bit_length() >= db:
        a ^= b << (a.bit_length() - db)
    return a


def pdiv_exact(a, b):
    """Quotient a / b, or None when b does not divide a."""
    q, db = 0, b.bit_length()
    while a and a.bit_length() >= db:
        sh = a.bit_length() - db
        q ^= 1 << sh
        a ^= b << sh
    return None if a else q


def make_solver(den, E):
    """Solves X^2 + den X = target for a polynomial X of degree <= E (the map is F2-linear in X)."""
    piv = {}
    for i in range(E + 1):
        img, src = pmul(1 << i, 1 << i) ^ pmul(den, 1 << i), 1 << i
        while img:
            h = img.bit_length() - 1
            if h not in piv:
                piv[h] = (img, src)
                break
            img, src = img ^ piv[h][0], src ^ piv[h][1]

    def solve(target):
        src = 0
        while target:
            h = target.bit_length() - 1
            if h not in piv:
                return None
            target, src = target ^ piv[h][0], src ^ piv[h][1]
        return src
    return solve


def run_box(P, Dg):
    den = 1
    for _ in range(P):
        den = pmul(den, 0b110)                      # (s^2 + s)^P
    den2, top = pmul(den, den), 1 << (2 * P)        # top: the leading bit of den
    solve = make_solver(den, 2 * P + Dg + 1)
    chain = {}                                      # A -> A3 with wp(A3/den) = s^2 wp(A/den)
    for A in range(1 << (2 * P + Dg + 1)):
        X = solve((pmul(A, A) ^ pmul(A, den)) << 2)
        if X is not None:
            assert pmul(X, X) ^ pmul(X, den) == (pmul(A, A) ^ pmul(A, den)) << 2
            chain[A] = X
    firsts = sorted(chain)
    assert 0 in chain and den in chain and all((A ^ den) in chain for A in firsts)
    norm = lambda Z: Z ^ den if Z & top else Z      # the representative modulo a constant

    legs1 = []                                      # first leg, each alpha_j taken modulo a constant
    for A1 in firsts:
        if A1 & top:
            continue
        A3 = norm(chain[A1])
        for A2 in firsts:
            if A2 & top:
                continue
            xs = (pmul(A1, A3) ^ pmul(A2, A2), pmul(A1, den), pmul(A3, den), den2)
            L = max(x.bit_length() for x in xs)
            patlist = [sum(((xs[k] >> i) & 1) << k for k in range(4)) for i in range(L)]
            legs1.append((A1, A2, A3, patlist, sorted(set(patlist) - {0}), A1 == 0 and A2 == 0))
    legs2 = []
    for B1 in firsts:
        for B3 in (chain[B1], chain[B1] ^ den):
            for B2 in firsts:
                ys = (den2, pmul(B3, den), pmul(B1, den), pmul(B1, B3) ^ pmul(B2, B2))
                Yt = [0] * 16
                for p in range(1, 16):
                    low = p & -p
                    Yt[p] = Yt[p ^ low] ^ ys[low.bit_length() - 1]
                legs2.append((B1, B2, B3, Yt, B1 in (0, den) and B2 in (0, den)))

    n_pairs = n_rank1 = 0
    passed = {"both legs non-degenerate": [0, 0], "one leg degenerate": [0, 0]}   # counts for (ii), (ii)+(iii)
    for A1, A2, A3, patlist, pats, deg1 in legs1:
        for B1, B2, B3, Yt, deg2 in legs2:
            n_pairs += 1
            v, ok = 0, True
            for p in pats:
                r = Yt[p]
                if r:
                    if v == 0:
                        v = r
                    elif r != v:
                        ok = False
                        break
            if not ok or v == 0:
                continue
            n_rank1 += 1
            u = sum(1 << i for i, p in enumerate(patlist) if Yt[p])
            N1, N2 = pdiv_exact(den2, u), pdiv_exact(den2, v)
            if N1 is None or N2 is None:
                continue                            # 1/D is not a polynomial
            key = "one leg degenerate" if (deg1 or deg2) else "both legs non-degenerate"
            passed[key][0] += 1
            if all(pmod(pmul(N1, Z), den) == 0 for Z in (A1, A2, A3)) and \
               all(pmod(pmul(N2, Z), den) == 0 for Z in (B1, B2, B3)):
                passed[key][1] += 1
    return len(firsts), len(legs1), len(legs2), n_pairs, n_rank1, passed


if __name__ == "__main__":
    boxes = [(1, 3), (2, 4), (3, 4)] + ([(3, 6), (4, 6)] if "big" in sys.argv else [])
    for P, Dg in boxes:
        t0 = time.time()
        nf, n1, n2, n_pairs, n_rank1, passed = run_box(P, Dg)
        print("BOX P=%d D=%d: %d functions satisfy (i); %d x %d = %d pairs of triples; numerator a product"
              " u(s1) v(s2): %d" % (P, Dg, nf, n1, n2, n_pairs, n_rank1))
        for key in ("one leg degenerate", "both legs non-degenerate"):
            print("    %-26s (ii) holds: %d;  (ii) and (iii) hold: %d" % (key, passed[key][0], passed[key][1]))
        print("    seconds: %.0f" % (time.time() - t0))
        assert passed["one leg degenerate"][1] > 0, "the constant solutions were not found"
        assert passed["both legs non-degenerate"][1] == 0, "Theorem 13.1.55u (delta = 2) fails in this box"
    print("NO PAIR WITH BOTH LEGS NON-DEGENERATE SATISFIES (i), (ii) AND (iii)")
