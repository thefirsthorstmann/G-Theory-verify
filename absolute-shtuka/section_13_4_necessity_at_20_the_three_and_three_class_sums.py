"""section_13_4_necessity_at_20_the_three_and_three_class_sums.py -- the formulas for the three-and-three words at n = 5, and
the fractions of words the finite checks run over (24 December 2026).

Builds on: section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights.py and section_13_4_necessity_at_20_the_prime_above_5_and_the_one_class_words.py (class_sums, normalized_signs),
imported, not modified.

Pinned, all exact:
  - for each word with three entries = +-1 and three = +-2 (mod 5), tails I and Gc, with P the places of the +-1
    entries, s the normalized sign vector and R_(a,b) = sum over J with |J & P| = a, |J - P| = b of (-1)^q(J) s_J:
    the class sums are +-(W0, W1, W2) with W0 = 2 R_(0,1) + 2 R_(2,0), W1 = 1 + R_(1,2) + R_(3,1),
    W2 = R_(1,1) + R_(1,0) + R_(3,0), one common sign per word;
  - the parity-allowed fractions 46,080 / 2,985,984, 17,920 / 262,144 and 1,280 / 4,096, as per cents.
"""
import sys, os, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
import section_13_4_necessity_at_20_the_prime_above_5_and_the_one_class_words as L20


def q(J):
    return sum(J[k] * J[(k + 1) % 6] for k in range(6)) % 2


def main():
    out = []
    ok = True
    for tail in ('I', 'Gc'):
        bad = 0
        count = 0
        for beta in itertools.product(range(1, 5), repeat=6):
            P = [1 if x in (1, 4) else 0 for x in beta]
            if sum(P) != 3:
                continue
            count += 1
            s = L20.normalized_signs(beta, tail)
            R = {}
            for J in itertools.product((0, 1), repeat=6):
                a = sum(J[k] for k in range(6) if P[k])
                b = sum(J[k] for k in range(6) if not P[k])
                sJ = 1
                for k in range(6):
                    if J[k]:
                        sJ *= s[k]
                R[(a, b)] = R.get((a, b), 0) + (-1) ** q(J) * sJ
            pred = (2 * R[(0, 1)] + 2 * R[(2, 0)], 1 + R[(1, 2)] + R[(3, 1)], R[(1, 1)] + R[(1, 0)] + R[(3, 0)])
            W = L20.class_sums(beta, tail)
            if tuple(W[:3]) != pred and tuple(-w for w in W[:3]) != pred:
                bad += 1
        out.append("tail %s: %d three-and-three words; the formulas for W0, W1, W2 fail on %d" % (tail, count, bad))
        ok = ok and bad == 0 and count == 1280
    for num, den, n in ((46080, 2985984, 21), (17920, 262144, 15), (1280, 4096, 5)):
        f = Fraction(num, den) * 100
        out.append("n = %d: %d / %d = %s per cent (exact %s)" % (n, num, den, format(float(f), '.2f'), f))
    out.append("all checks passed" if ok else "A CHECK FAILED")
    return out


if __name__ == '__main__':
    print("\n".join(main()))
