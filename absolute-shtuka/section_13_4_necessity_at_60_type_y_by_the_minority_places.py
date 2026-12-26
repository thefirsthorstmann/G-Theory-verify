"""section_13_4_necessity_at_60_type_y_by_the_minority_places.py -- the 44 real rows of type Y at level 60 replaced by a lemma in the two
places of the minority sign (24 December 2026).

Builds on the paragraph "Necessity at 60 is read from one class function on Z/5" of subsection 13.4 (type Y) and
Lemma 60.10, whose closed forms
are imported, with the class sums A(r), from section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables.py in this folder.

Pinned, all exact, on the three representative shapes cons P = {1,2,3}, alt P = {1,3,5}, pair P = {1,2,4}:
  - the real rows with sigma_P = +-3 are ++++++ and ------ only, and none of the six closes;
  - the real rows with sigma_P = +-1 are exactly the triples (p, q, eps): p in P and q in Q carry the minority sign,
    eps is the majority sign, and deg_P(p) = deg_Q(q) = d (the number of edges inside P at p, inside Q at q):
    10, 18 and 10 rows;
  - on them X = #E(P,Q) - 8 + 4d + 4[p~q], Y_Q = #E(Q) - 2d and s_P = -eps;
  - N depends on the distance of p and q and on eps alone: 9, 1, -15 at distances 1, 2, 3 for eps = +, and 5, -3, 13
    for eps = -;
  - the row closes iff N(dist, eps) = -11 + 2#E(P,Q) + 8#E(Q) - 8d + 8[p~q] - 4e(P)eps (the rational branch) or
    N(dist, eps) = 5 + 10X (the branch Q(sqrt 5)); this happens exactly at (p, q, eps) = (1,4,+), (3,6,+) for cons;
    (1,4,+), (3,6,+), (5,2,+) for alt; (1,5,+), (1,6,+), (2,6,+), (4,3,-) for pair: 2 + 3 + 4 = 9 rows, A.3's nine.
READING, open (may or may not be physics in terms of our current understanding): none.
"""
import sys, os, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables as L


def main():
    ok = True; out = []
    Nd = {(1, 1): 9, (2, 1): 1, (3, 1): -15, (1, -1): 5, (2, -1): -3, (3, -1): 13}
    expect = {'cons': {(1, 4, 1), (3, 6, 1)}, 'alt': {(1, 4, 1), (3, 6, 1), (5, 2, 1)},
              'pair': {(1, 5, 1), (1, 6, 1), (2, 6, 1), (4, 3, -1)}}
    for name, P in (('cons', (0, 1, 2)), ('alt', (0, 2, 4)), ('pair', (0, 1, 3))):
        Q = [k for k in range(6) if k not in P]
        bp = tuple(1 if k in P else 4 for k in range(6))
        eP = (-1) ** L.E(P)
        EPQ = sum(1 for a in P for b in Q if L.adj(a, b))
        EQ = sum(1 for a, b in itertools.combinations(Q, 2) if L.adj(a, b))
        degP = {p: sum(1 for x in P if x != p and L.adj(p, x)) for p in P}
        degQ = {q: sum(1 for x in Q if x != q and L.adj(q, x)) for q in Q}
        real_rows, closing, closing_by_formula = [], set(), set()
        for s in L.SIGNS:
            A, T = L.A60(bp, s)
            real = A[1] == A[4] and A[2] == A[3]
            if not real:
                continue
            real_rows.append(s)
            cl = A[1] == A[2] or A[1] + A[2] == 2 * A[0]
            sigma = sum(s[k] for k in P)
            if abs(sigma) == 3:
                ok &= s in ((1,) * 6, (-1,) * 6) and not cl
                continue
            eps = 1 if sigma > 0 else -1
            p = [k for k in P if s[k] != eps]; q = [k for k in Q if s[k] != eps]
            ok &= len(p) == 1 and len(q) == 1
            p, q = p[0], q[0]
            d = degP[p]
            ok &= degQ[q] == d
            X = sum(s[a] * s[b] for a in P for b in Q if L.adj(a, b))
            YQ = sum(s[a] * s[b] for a, b in itertools.combinations(Q, 2) if L.adj(a, b))
            pq = 1 if L.adj(p, q) else 0
            ok &= X == EPQ - 8 + 4 * d + 4 * pq and YQ == EQ - 2 * d and L.prod(s[k] for k in P) == -eps
            dist = min((p - q) % 6, (q - p) % 6)
            ok &= L.N60(s) == Nd[(dist, eps)]
            rat = Nd[(dist, eps)] == -11 + 2 * EPQ + 8 * EQ - 8 * d + 8 * pq - 4 * eP * eps
            r5 = Nd[(dist, eps)] == 5 + 10 * X
            ok &= (rat or r5) == cl
            if cl:
                closing.add((p + 1, q + 1, eps))
            if rat or r5:
                closing_by_formula.add((p + 1, q + 1, eps))
        # every (p, q, eps) with deg_P(p) = deg_Q(q) is a real row
        triples = {(p, q, e) for p in P for q in Q for e in (1, -1) if degP[p] == degQ[q]}
        ok &= len(real_rows) == len(triples) + 2
        ok &= closing == expect[name] == closing_by_formula
        out.append("%s: #E(P,Q) = %d, #E(Q) = %d, e(P) = %+d; real rows %d (2 with sigma = +-3, %d triples); "
                   "closing (p, q, eps): %s" % (name, EPQ, EQ, eP, len(real_rows), len(triples), sorted(closing)))
    out.append("all checks passed" if ok else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
