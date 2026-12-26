"""section_13_4_lemma_13_4_15_the_marks_of_123645.py -- the numbers that the hand proof of the decision of the orbit
of 123645 ++-+-- by Lemma 13.4.15 quotes: the edges of the placement, the marks m(r) and signs g(r), the products
on the two cosets of the squares, c(r) a_r from Lemma 13.4.14, the pure pairs {2r, 4r} with their terms rho_r, and
the intervals of A(r) (24 December 2026; a printout for the paragraph that follows Lemma 13.4.15, written
after section_13_4_lemma_13_4_15_the_pure_pairs_and_the_last_orbit_of_the_range_test.py).

Builds on section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables.py and
section_13_4_lemma_13_4_14_the_five_value_rows_and_the_collapse_of_the_triples.py in this folder.

Pinned, all exact, at d = 1 2 3 6 4 5 (places 1 to 6), s = ++-+--:
  - the edges carry the values {1,2}, {2,3}, {3,6}, {6,4}, {4,5}, {5,1}; m(1..6) = 3, 4, 2, 4, 5, 2 and
    g(1..6) = +, -, -, -, +, -, so g(1) g(2) g(4) = g(3) g(6) g(5) = +1 and Ps = -1;
  - c(2) a_2 = -3 and c(5) a_5 = +3; rho_2 = -Ps g(2) g(1) = -1 ({4, 1} at the places 5 and 1, not adjacent) and
    rho_5 = Ps g(5) g(6) = +1 ({3, 6} at the places 3 and 4, adjacent); so A(2) lies in [-6, -2] and A(5) in
    [2, 6]; the values are A(2) = -4 and A(5) = 4.
READING, open (may or may not be physics in terms of our current understanding): none.
"""
import sys, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables as L
import section_13_4_lemma_13_4_14_the_five_value_rows_and_the_collapse_of_the_triples as V


def main():
    d, s = (1, 2, 3, 6, 4, 5), V.S('++-+--')
    out = []; ok = True
    pos = {d[k]: k for k in range(6)}
    edges = [(d[k], d[(k + 1) % 6]) for k in range(6)]
    marks = {r: 0 for r in range(1, 7)}
    for x, y in edges:
        for m in ((-(x + y)) % 7, (x + y) % 7, (2 * x + y) % 7, (x + 2 * y) % 7):
            if m:
                marks[m] += 1
    g = L.g_marks(d)
    ok &= all(g[r] == -(-1) ** marks[r] for r in range(1, 7))
    out.append("edges (values): %s" % ' '.join('{%d,%d}' % e for e in edges))
    out.append("m(1..6) = %s; g(1..6) = %s" % ([marks[r] for r in range(1, 7)],
                                              ' '.join('+' if g[r] > 0 else '-' for r in range(1, 7))))
    ok &= [marks[r] for r in range(1, 7)] == [3, 4, 2, 4, 5, 2] and [g[r] for r in range(1, 7)] == [1, -1, -1, -1, 1, -1]
    kQ, kN = g[1] * g[2] * g[4], g[3] * g[6] * g[5]
    Ps = L.prod(s)
    out.append("g(1)g(2)g(4) = %+d, g(3)g(6)g(5) = %+d, Ps = %+d" % (kQ, kN, Ps))
    ok &= kQ == kN == 1 and Ps == -1
    col = V.collapse(d, s)
    A = L.A84(d, s)
    for r in (2, 5):
        x, y = (2 * r) % 7, (4 * r) % 7
        adj = L.adj(pos[x], pos[y])
        rho = -Ps * (-1) ** adj * g[r] * g[y]
        ca = col[r][0] * col[r][1]
        out.append("r = %d: c(r) a_r = %+d; pure pair {%d, %d} at the places %d and %d, adjacent: %s; rho_r = %+d;"
                   " A(r) in [%d, %d]; A(r) = %d" % (r, ca, x, y, pos[x] + 1, pos[y] + 1, adj, rho, ca + rho - 2,
                                                    ca + rho + 2, A[r]))
    ok &= col[2][0] * col[2][1] == -3 and col[5][0] * col[5][1] == 3 and A[2] == -4 and A[5] == 4
    ok &= -Ps * (-1) ** L.adj(pos[4], pos[1]) * g[2] * g[1] == -1 and -Ps * (-1) ** L.adj(pos[3], pos[6]) * g[5] * g[6] == 1
    out.append("")
    out.append("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
