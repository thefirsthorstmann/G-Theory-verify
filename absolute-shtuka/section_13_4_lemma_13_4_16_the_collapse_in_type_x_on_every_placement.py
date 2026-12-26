"""section_13_4_lemma_13_4_16_the_collapse_in_type_x_on_every_placement.py -- level 60, type X: the class sums in closed form at every
placement, of which Lemma 60.13 (A(1) at D = {3, 4}) is one case (24 December 2026). The program
puts the collapse in a form that covers every type-X placement (Lemma 13.4.16).

Builds on section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables.py (the class function A on Z/5 at 60, rebuilt there
from its definition: a set J of places enters A(r) with + when |J| = 0 mod 3 and with - when |J| = 2 mod 3, at
r = 2 (sum over J of beta' - sum off J of beta') mod 5) and on
section_13_4_lemma_13_4_14_the_five_value_rows_and_the_collapse_of_the_triples.py (Lemma 60.13), both in this folder.  Type X: beta' = 7 at a place z, 13 on a pair D, 1 on
the three places R.

Pinned, all exact, on all 60 type-X placements (z any place, D any pair of the other five) and all 64 sign vectors,
3,840 pairs, with e(X) = (-1)^E(X) for the hexagon edges inside X and s_X the product of the signs on X:
  - the sets of class 1 are the three sets D + {y}, entering with +, and the three pairs inside R, entering with -;
  - Lemma 13.4.16 (the collapse in type X): A(1) = sum over y in R of c_y s_y with
    c_y = e(D + {y}) s_D - e(R - {y}) s_R, and every c_y is 0 or +-2;
  - the other class sums are affine in the signs on R in the same way, the pairs inside R reduced by
    s_y s_y' = s_R s_y'':
      A(4) = Ps sum_y e(D + {y}) s_D s_y - sum_(x in D, y in R) (-1)^[x~y] s_x s_y - Ps s_z,
      A(2) = Ps - e(D) s_D + s_z sum_(x, y) e({z, x, y}) s_x s_y,
      A(3) = 1 - Ps sum_y s_y - s_z sum_x (-1)^[z~x] s_x + s_R sum_(x, y) e({x} + R - {y}) s_x s_y,
      A(0) = e(R) s_R + e({z} + D) s_z s_D - Ps (s_x1 + s_x2) - s_z sum_y (-1)^[z~y] s_y;
  - Lemma 60.13 is the case z = 1, D = {3, 4}, Ps = +1, s_R = -1: (c_2, c_5, c_6) = (s_D - 1, s_D + 1, 1 - s_D),
    so A(1) = 2 s_5 when s_3 s_4 = +1 and A(1) = 2(s_6 - s_2) = -2 s_2 (1 + s_5) when s_3 s_4 = -1;
  - the table of e(D + {y}) and e(R - {y}) at the six placements with z at place 1, up to the reflection that
    fixes place 1, is printed for use by hand.
The first draft of the closed forms put the empty set in class 0; it lies in class 3 (the sum of
beta' over the six places is 1 modulo 5, so r(empty set) = -2 = 3), and the check caught it before this program was
written.
READING, open (may or may not be physics in terms of our current understanding): none; these are statements about
cyclotomic sums.
"""
import sys, os, itertools, collections
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables as L


def e(X):
    return (-1) ** L.E(sorted(X))


def sp(s, X):
    p = 1
    for k in X:
        p *= s[k]
    return p


def forms(z, D, R, s):
    sD, sR, sz, Ps = sp(s, D), sp(s, R), s[z], L.prod(s)
    c = {y: e(set(D) | {y}) * sD - e(set(R) - {y}) * sR for y in R}
    a1 = sum(c[y] * s[y] for y in R)
    a4 = (Ps * sum(e(set(D) | {y}) * sD * s[y] for y in R)
          - sum((-1) ** L.adj(x, y) * s[x] * s[y] for x in D for y in R) - Ps * sz)
    a2 = Ps - e(D) * sD + sz * sum(e({z, x, y}) * s[x] * s[y] for x in D for y in R)
    a3 = (1 - Ps * sum(s[y] for y in R) - sz * sum((-1) ** L.adj(z, x) * s[x] for x in D)
          + sR * sum(e({x} | (set(R) - {y})) * s[x] * s[y] for x in D for y in R))
    a0 = (e(R) * sR + e({z} | set(D)) * sz * sD - Ps * sum(s[x] for x in D)
          - sz * sum((-1) ** L.adj(z, y) * s[y] for y in R))
    return [a0, a1, a2, a3, a4], c


def main():
    out = []
    ok = True
    n = 0; bad = collections.Counter(); setsok = 0; coef = collections.Counter()
    for z in range(6):
        for D in itertools.combinations([k for k in range(6) if k != z], 2):
            R = [k for k in range(6) if k != z and k not in D]
            bp = tuple(7 if k == z else (13 if k in D else 1) for k in range(6))
            cls1 = set()
            for J in L.SUBSETS:
                h = sum(J) % 3
                if h == 1:
                    continue
                r = (2 * sum((2 * J[k] - 1) * bp[k] for k in range(6))) % 5
                if r == 1:
                    cls1.add((frozenset(k for k in range(6) if J[k]), 1 if h == 0 else -1))
            expect = set([(frozenset(D) | {y}, 1) for y in R] +
                         [(frozenset(p), -1) for p in itertools.combinations(R, 2)])
            setsok += cls1 == expect
            for s in L.SIGNS:
                A, T = L.A60(bp, s)
                F, c = forms(z, D, R, s)
                n += 1
                for r in range(5):
                    bad[r] += F[r] != A[r]
                for y in R:
                    coef[c[y]] += 1
    out.append("type X: %d placements x 64 sign vectors = %d pairs" % (n // 64, n))
    out.append("  the sets of class 1 are D + {y} (+) and the pairs inside R (-) at %d of 60 placements" % setsok)
    out.append("  Lemma 13.4.16, A(1) = sum c_y s_y: mismatches %d; the coefficients c_y take the values %s"
               % (bad[1], dict(sorted(coef.items()))))
    out.append("  the affine forms of A(0), A(2), A(3), A(4): mismatches %s" % [bad[r] for r in (0, 2, 3, 4)])
    ok &= n == 3840 and setsok == 60 and all(bad[r] == 0 for r in range(5)) and set(coef) <= {-2, 0, 2}
    # Lemma 60.13 as the case z = 1, D = {3,4}, Ps = +1, s_R = -1 (places 1..6 are indices 0..5)
    z, D, R = 0, (2, 3), [1, 4, 5]
    bp = (7, 1, 13, 13, 1, 1)
    cases = 0
    for s in L.SIGNS:
        if L.prod(s) != 1 or sp(s, R) != -1:
            continue
        A, T = L.A60(bp, s)
        F, c = forms(z, D, R, s)
        sD = s[2] * s[3]
        ok &= (c[1], c[4], c[5]) == (sD - 1, sD + 1, 1 - sD)
        ok &= A[1] == (2 * s[4] if sD == 1 else -2 * s[1] * (1 + s[4])) == F[1]
        cases += 1
    out.append("  Lemma 60.13 as the case z = 1, D = {3,4}, Ps = +1, s_R = -1: (c_2, c_5, c_6) = (s_D - 1, s_D + 1,"
               " 1 - s_D) and the two closed forms hold on the %d sign vectors" % cases)
    ok &= cases == 16
    # the table for use by hand: z at place 1, D up to the reflection fixing place 1
    out.append("  the table, z at place 1 (places 1..6): D, R, then for y in R: e(D + {y}), e(R - {y})")
    for D in ((1, 5), (2, 4), (1, 2), (1, 3), (1, 4), (2, 3)):
        R = [k for k in range(1, 6) if k not in D]
        row = '  '.join("y=%d: %+d %+d" % (y + 1, e(set(D) | {y}), e(set(R) - {y})) for y in R)
        out.append("    D = {%d,%d}  R = {%s}  e(D) = %+d   %s" % (D[0] + 1, D[1] + 1, ','.join(str(y + 1) for y in R),
                                                             e(D), row))
    out.append("")
    out.append("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
