"""
The trace of the step V = (Y sigma_r)^h at several levels, exactly, and whether it is rational.

Hypothesis (H3) of Lemma 13.1.111 reads "t = 8 tr V0 is an odd integer" (h = 6 at the levels 7 and 9).
At a level N with exponent r, h is the order of r modulo N and t_N = pi^h tr V = tr( piY sigma_r(piY) ... ) lies in
Z[zeta_4N]. Pinned, exactly, for every third turn and every momentum m from 1 to 2N - 1 not divisible by N:
  - whether t_N lies in Z[i] (it is fixed by every sigma_c), and then its value a + b i;
  - whether tr V = t_N / pi^h is a rational number, and then the value of 2^ceil(h/2) tr V as a fraction;
  - the number of distinct values of t_N over the crossings, and the momenta at which each value occurs.
(Second form of this program, 27 December 2026: the first form did not print the
momenta.)
At the levels 7 (exponent 3 or 5) and 9 (exponent 2 or 5) the values 8 tr V = -5 and 1 of Proposition 9.3 are
recovered. The program shares no code with any other program of this folder, apart from the library beside it.
"""
import sys
sys.dont_write_bytecode = True
from fractions import Fraction
from itertools import product
import section_13_10_library_the_ring_z_zeta_4n_exactly_and_modulo_a_power_of_two as L
import section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level as C

def gaussian(R, t):
    """(a, b) with t = a + b i when t lies in Z[i], else None."""
    N = R.N
    for c in range(1, N):
        if L.gcd(c, N) == 1 and not R.is_zero(R.sub(R.sigma(t, R.exponent(c)), t)):
            return None
    assert N < R.D
    a, b = t[0], t[N]
    assert R.is_zero(R.sub(t, R.gauss(a, b)))
    return a, b

def main():
    pairs = [(7, 3), (7, 5), (9, 11), (9, 5), (3, 5), (5, 3), (11, 7), (11, 101), (13, 7), (7, 9), (15, 17), (17, 3)]
    for N, r in pairs:
        R, h = L.Ring(N), L.order(r, N)
        et = R.exponent(r % N)
        values, in_zi, rational, where = set(), 0, 0, {}
        total = 0
        for a in product((1, -1), repeat=4):
            for m in range(1, 2 * N):
                if m % N == 0:
                    continue
                T = C.chain(R, C.crossing(R, a, m), et, h)
                t = L.m_tr(R, T)
                total += 1
                g = gaussian(R, t)
                where.setdefault(g, set()).add(m)
                if g is None:
                    values.add(("not in Z[i]", tuple(t)))
                    continue
                in_zi += 1
                # tr V = t / (1 + i)^h, with (1 + i)^2 = 2i
                z = complex(g[0], g[1])
                num = (Fraction(g[0]), Fraction(g[1]))
                p, q = Fraction(1), Fraction(0)
                for _ in range(h):                      # (p + q i)(1 + i)
                    p, q = p - q, p + q
                den = p * p + q * q                     # t / (p + q i) = t (p - q i) / den
                re = (num[0] * p + num[1] * q) / den
                im = (num[1] * p - num[0] * q) / den
                if im == 0:
                    rational += 1
                values.add((g, (re, im)))
        print("level %2d, exponent %3d (= %d mod N), h = %2d: crossings %3d; t in Z[i]: %3d; tr V rational: %3d; distinct t: %d"
              % (N, r, r % N, h, total, in_zi, rational, len(values)))
        shown = 0
        for v in sorted(values, key=str):
            if v[0] == "not in Z[i]":
                if shown < 1:
                    print("      a value outside Z[i], coordinates in 1, y, ..., y^(D-1), y = zeta_4N:", list(v[1]))
                    shown += 1
            else:
                (a_, b_), (re, im) = v
                print("      t = %d + %d i ;  tr V = %s + %s i ;  momenta: %s" % (a_, b_, re, im, sorted(where[(a_, b_)])))
        if None in where:
            print("      momenta with t outside Z[i]: %s" % sorted(where[None]))
    return 0

if __name__ == "__main__":
    sys.exit(main())
