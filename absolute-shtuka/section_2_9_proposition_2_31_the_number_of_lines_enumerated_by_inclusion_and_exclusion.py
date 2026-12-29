"""The size of the enumeration by formula (27 December 2026).

The enumeration of
section_2_9_proposition_2_31_every_admissible_line_on_eighteen_marks_and_its_least_exchange.c visits every closed line through the m = 3(K - 1) marks off the evenly spaced
triangle on 3K marks that has no chord between neighbouring marks, each once up to direction. This program counts
those lines by inclusion and exclusion, with no search, so that the leaf count of the enumeration is checked by an
independent route.

Pinned, all exact:
- The forbidden chords are the neighbouring pairs inside the three gaps: each gap holds K - 1 marks in a row and
  K - 2 forbidden chords, 3(K - 2) in all, and they form three disjoint paths.
- A set S of forbidden chords is a linear forest; with e = |S| chords in c nontrivial paths, the closed lines through
  the m marks that contain S number 2^(c-1) (m - e - 1)! when c >= 1 (contract each path to one mark, count the
  cycles on m - e points, (m - e - 1)!/2, and orient each path, 2^c), and (m - 1)!/2 when S is empty.
- The count with no forbidden chord is the alternating sum over S.
- The formula is checked against brute force on 9, 12 and 15 marks (every permutation on 9 and 12; on 15 against
  the 3,344,008 printed by the program of the no-uncrossing property).
"""
import itertools
from fractions import Fraction
from math import factorial


def gaps(K):
    return [[j * K + i for i in range(1, K)] for j in range(3)]


def count(K):
    m = 3 * (K - 1)
    per_gap = []
    # for one gap of K-1 marks in a row (K-2 edges): for every subset of its edges, (size, number of paths)
    E = K - 2
    sub = {}
    for mask in range(1 << E):
        e = bin(mask).count('1')
        # paths = maximal runs of consecutive chosen edges
        c = 0
        prev = False
        for i in range(E):
            cur = bool(mask >> i & 1)
            if cur and not prev:
                c += 1
            prev = cur
        sub[(e, c)] = sub.get((e, c), 0) + 1
    total = 0
    for (e1, c1), n1 in sub.items():
        for (e2, c2), n2 in sub.items():
            for (e3, c3), n3 in sub.items():
                e, c = e1 + e2 + e3, c1 + c2 + c3
                if c == 0:
                    term = Fraction(factorial(m - 1), 2)
                else:
                    term = Fraction(2 ** (c - 1) * factorial(m - e - 1))
                total += (-1) ** e * n1 * n2 * n3 * term
    assert total.denominator == 1
    return int(total)


def brute(K):
    m_marks = [x for x in range(3 * K) if x % K]
    adj = {(x, x + 1) for x in m_marks if x + 1 in m_marks}
    adj |= {(b, a) for a, b in adj}
    first, rest = m_marks[0], m_marks[1:]
    cnt = 0
    for perm in itertools.permutations(rest):
        if perm[0] > perm[-1]:
            continue
        line = (first,) + perm
        if any((line[t], line[(t + 1) % len(line)]) in adj for t in range(len(line))):
            continue
        cnt += 1
    return cnt


if __name__ == '__main__':
    for K in (3, 4):
        f, b = count(K), brute(K)
        print('K = %d, %d marks: formula %d, brute force %d, equal %s' % (K, 3 * K, f, b, f == b))
        assert f == b
    f = count(5)
    print('K = 5, 15 marks: formula %d; the program of the no-uncrossing property printed 3344008; equal %s' % (f, f == 3344008))
    assert f == 3344008
    for K in (6, 7, 8):
        m = 3 * (K - 1)
        print('K = %d, %d marks: closed lines through the %d marks off the triangle %d; with no chord between '
              'neighbours %d' % (K, 3 * K, m, factorial(m - 1) // 2, count(K)))
