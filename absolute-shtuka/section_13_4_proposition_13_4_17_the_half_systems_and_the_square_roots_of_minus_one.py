"""section_13_4_proposition_13_4_17_the_half_systems_and_the_square_roots_of_minus_one.py -- why neither dictionary of Lemma
13.4.5 can be chosen at 20 so that the reflections and the scalings both act plainly: the two twists of Proposition
13.4.17 are one fact, 2^2 = -1 (mod 5), and at a prime p the reflections of the dictionary at the primes can act
plainly for some half system exactly when p = 3 (mod 4) (24 December 2026; written
after section_13_4_proposition_13_4_17_the_scalings_of_the_momenta.py and
section_13_4_proposition_13_4_17_the_dictionary_at_the_prime_5.py, which show the two twists at 20 on all tuples).

A half system H of (Z/p)^x holds exactly one of x and -x for every x; sgn_H(x) = +1 exactly when x lies in H, an odd
sign function, and every odd sign function is sgn_H for exactly one H.  D(H) is the set of x with
sgn_H(1/x) != sgn_H(x): the ratios at which a reflection, which inverts the ratio m_(k+1)/m_k at each edge, changes
the sign e_k of the dictionary at the primes (on all tuples at 20 this is the action of the reflection, by the second
program above).

Pinned, all exact:
  - at p = 5, for each of the 4 half systems, D(H) = {2, 3}, the square roots of -1 and the ratios between the
    classes +-1 and +-2; and for each of the 4 odd sign functions nu and u = 2, 3 (mod 5), nu(u m) nu(m) is not
    constant in m, so the scalings 13 and 17 twist the pair of Lemma 13.4.5(i) for every choice of representatives;
    both because 2^2 = -1 (mod 5);
  - at p = 5, 13, 17 (p = 1 mod 4) every half system has the two square roots of -1 in D(H), and the least |D(H)| is
    2, reached by 2^((p+3)/4) half systems (4, 16 and 32); at p = 3, 7, 11 (p = 3 mod 4) the least |D(H)| is 0,
    reached by 2^((p+1)/4) half systems (2, 4 and 8), among them the quadratic residues, whose sgn is the Legendre
    symbol and the only multiplicative one; no half system is multiplicative at p = 1 mod 4;
  - the half systems of Lemma 13.4.5(ii): H_7 = {1, 2, 4} and H_11 = {1, 3, 4, 5, 9} are the quadratic residues,
    with D empty; H_13 = {2^0, ..., 2^5} and H_17 = {1, ..., 8} have D nonempty (sizes printed).
The first trial of this program expected the least |D(H)| at p = 3 (mod 4) to be reached by the
quadratic residues alone and failed: inversion fixes the class of +-1 and pairs the other classes, so 2^((p+1)/4)
half systems reach it; the check now states that count.
READING, open (may or may not be physics in terms of our current understanding): none; these are statements about
sign functions on finite cyclic groups.
"""
import sys
from itertools import product
sys.dont_write_bytecode = True


def units(p):
    return list(range(1, p))


def half_systems(p):
    reps = list(range(1, (p - 1) // 2 + 1))
    for bits in product((0, 1), repeat=len(reps)):
        yield frozenset(x if b == 0 else p - x for x, b in zip(reps, bits))


def sgn(H, x, p):
    return 1 if x % p in H else -1


def inv(x, p):
    return pow(x, p - 2, p)


def D(H, p):
    return sorted(x for x in units(p) if sgn(H, inv(x, p), p) != sgn(H, x, p))


def multiplicative(H, p):
    return all(sgn(H, x * y, p) == sgn(H, x, p) * sgn(H, y, p) for x in units(p) for y in units(p))


def legendre(x, p):
    return 1 if pow(x, (p - 1) // 2, p) == 1 else -1


def main():
    out = []
    ok = True
    # p = 5
    p = 5
    ok &= (2 * 2) % p == p - 1 and inv(2, p) == (-2) % p
    out.append("p = 5: 2^2 = %d = -1 (mod 5), 1/2 = %d = -2 (mod 5)" % ((2 * 2) % p, inv(2, p)))
    Hs = list(half_systems(p))
    for H in Hs:
        d = D(H, p)
        ok &= d == [2, 3]
        twists = []
        for u in (2, 3):
            vals = {sgn(H, u * m, p) * sgn(H, m, p) for m in units(p)}
            twists.append(sorted(vals))
            ok &= vals == {-1, 1}
        out.append("  half system %s: D(H) = %s; nu(u m) nu(m) over m for u = 2, 3: %s" % (sorted(H), d, twists))
    roots = [x for x in units(p) if (x * x) % p == p - 1]
    out.append("  the square roots of -1 mod 5: %s; the ratios between the classes +-1 and +-2: %s" % (
        roots, sorted({(b * inv(a, p)) % p for a in (1, 4) for b in (2, 3)})))
    ok &= roots == [2, 3] and sorted({(b * inv(a, p)) % p for a in (1, 4) for b in (2, 3)}) == [2, 3]
    out.append("")
    # all primes
    for p in (3, 5, 7, 11, 13, 17):
        Hs = list(half_systems(p))
        sizes = [len(D(H, p)) for H in Hs]
        least = min(sizes)
        roots = [x for x in units(p) if (x * x) % p == p - 1]
        qr = frozenset((x * x) % p for x in units(p))
        mult = [H for H in Hs if multiplicative(H, p)]
        roots_in_all = all(set(roots) <= set(D(H, p)) for H in Hs)
        atleast = [H for H in Hs if len(D(H, p)) == least]
        out.append("p = %2d (p mod 4 = %d): %d half systems; least |D(H)| = %d, reached by %d; square roots of -1: %s, "
                   "in every D(H): %s; multiplicative half systems: %s" % (
                       p, p % 4, len(Hs), least, len(atleast), roots, roots_in_all,
                       [sorted(H) for H in mult]))
        if p % 4 == 1:
            ok &= least == 2 and roots_in_all and len(roots) == 2 and not mult and len(atleast) == 2 ** ((p + 3) // 4)
        else:
            ok &= least == 0 and not roots and len(atleast) == 2 ** ((p + 1) // 4) and qr in atleast and mult == [qr]
            ok &= all(sgn(qr, x, p) == legendre(x, p) for x in units(p))
    out.append("")
    # the half systems of Lemma 13.4.5(ii)
    paper = {7: {1, 2, 4}, 11: {1, 3, 4, 5, 9}, 13: {pow(2, k, 13) for k in range(6)}, 17: set(range(1, 9))}
    for p, H in paper.items():
        H = frozenset(H)
        ok &= all((x in H) != ((p - x) in H) for x in units(p))
        d = D(H, p)
        m = multiplicative(H, p)
        out.append("H_%d = %s: a half system; multiplicative: %s; D(H) = %s (%d ratios)" % (p, sorted(H), m, d, len(d)))
        if p in (7, 11):
            ok &= m and d == []
        else:
            ok &= (not m) and len(d) > 0
    out.append("")
    out.append("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
