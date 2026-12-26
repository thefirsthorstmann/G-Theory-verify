"""section_13_4_necessity_at_84_the_product_lemma_and_the_fourteen_placements.py -- Lemma 21.4 by hand: the six-term formula, the product
lemma, the edge marks and the table of the fourteen placement orbits (24 December 2026).

Builds on: section_13_4_necessity_at_84_the_placements_of_the_residues_mod_7.py (AB, the class functions of Lemma 21.1), imported, not
modified.  Notation of the paragraph "Necessity at 84 is read from one class function on Z/7" of subsection 13.4: d a
bijection from the six places onto F_7^x, s the normalized signs, a_v = s at the place of the value v,
e(X) = (-1)^(number of hexagon edges inside the places of X), Ps = prod s.

Pinned, all exact:
  - the six-term formula, for r != 0:
        A(r) = sum over the 3 triples V of values with sum r of e(V) a_V  -  a_r  -  Ps * sum over the 2 pairs U with
               sum -r of e(U) a_U ,
        A(0) = 1 + Ps + e(Q) a_Q + e(N) a_N - Ps * sum over the 3 pairs {x, -x} of e a ,  Q = {1,2,4}, N = {3,5,6},
    equal to the class function A of Lemma 21.1 on all 46,080 pairs (d, s);
  - the monomial identity: a_r * prod_V a_V * prod_U a_U = Ps * a_r * a_(2r) for every r != 0 and every sign vector;
  - the edge marks: (-1)^N(r), N(r) the number of edges inside the three triples and the two pairs of r, equals
    (-1)^(number of marks at r), each hexagon edge {x, y} marking -(x+y), x+y, 2x+y and x+2y where these are nonzero,
    counted with multiplicity (the first draft merged coincident marks and failed on 648 placements; the run caught it);
  - the product lemma: every closing pair has g(r) a_r a_(2r) constant on the squares {1,2,4} and on the non-squares
    {3,5,6}, the two constants equal when A is rational; g(r) = -(-1)^N(r);
  - the fourteen orbits of placements under the dihedral group and the scalings, with their sizes, and at each
    representative the candidates of the product lemma with A(0..6): exactly five closing candidates, whose orbits are
    the 96 + 72 closing pairs of Lemma 21.4, equal to the pairs that close by Lemma 21.1's class functions.
    The table prints each of the 56 candidates once (four per orbit), with the verdict of both branches; a second edit
    before the hash was recorded replaced a first layout that printed the rational and Gauss rows separately (88 rows).
"""
import sys, os, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import section_13_4_necessity_at_84_the_placements_of_the_residues_mod_7 as L84

TR = {r: [V for V in itertools.combinations(range(1, 7), 3) if sum(V) % 7 == r] for r in range(7)}
PR = {r: [U for U in itertools.combinations(range(1, 7), 2) if sum(U) % 7 == r] for r in range(7)}
CHI = {1: 1, 2: 1, 4: 1, 3: -1, 5: -1, 6: -1}


def edges_of(d):
    return {frozenset((d[k], d[(k + 1) % 6])) for k in range(6)}


def e_of(X, edges):
    return (-1) ** sum(1 for p in itertools.combinations(X, 2) if frozenset(p) in edges)


def six_term_A(d, s):
    edges = edges_of(d)
    pos = {d[k]: k for k in range(6)}
    a = {v: s[pos[v]] for v in range(1, 7)}
    Ps = 1
    for x in s:
        Ps *= x
    def w(X):
        m = e_of(X, edges)
        for v in X:
            m *= a[v]
        return m
    A = [0] * 7
    A[0] = 1 + Ps + w((1, 2, 4)) + w((3, 5, 6)) - Ps * sum(w(U) for U in PR[0])
    for r in range(1, 7):
        A[r] = sum(w(V) for V in TR[r]) - a[r] - Ps * sum(w(U) for U in PR[(-r) % 7])
    return A, a, Ps


def g_direct(d):
    edges = edges_of(d)
    g = {}
    for r in range(1, 7):
        N = sum(sum(1 for p in itertools.combinations(V, 2) if frozenset(p) in edges) for V in TR[r])
        N += sum(1 for U in PR[(-r) % 7] if frozenset(U) in edges)
        g[r] = -(-1) ** N
    return g


def g_marks(d):
    marks = {r: 0 for r in range(1, 7)}
    for k in range(6):
        x, y = d[k], d[(k + 1) % 6]
        for m in ((-(x + y)) % 7, (x + y) % 7, (2 * x + y) % 7, (x + 2 * y) % 7):   # with multiplicity
            if m:
                marks[m] += 1
    return {r: -(-1) ** marks[r] for r in range(1, 7)}


def is_rational(A):
    return len(set(A[1:])) == 1


def is_gauss(A):
    return all(A[r] - A[0] == (A[1] - A[0]) * CHI[r] for r in range(1, 7)) and A[1] != A[3]


def candidates(g):
    kQ, kN = g[1] * g[2] * g[4], g[3] * g[6] * g[5]
    out = []
    for a1 in (1, -1):
        for a3 in (1, -1):
            a = {1: a1, 3: a3}
            a[2] = kQ * g[1] * a[1]; a[4] = kQ * g[2] * a[2]
            a[6] = kN * g[3] * a[3]; a[5] = kN * g[6] * a[6]
            assert a[1] == kQ * g[4] * a[4] and a[3] == kN * g[5] * a[5]
            out.append(a)
    return kQ, kN, out


D6 = [(rot, refl) for rot in range(6) for refl in (False, True)]


def act(h, d, s):
    (rot, refl), u = h
    dd, ss = [None] * 6, [None] * 6
    for k in range(6):
        k2 = ((-k if refl else k) + rot) % 6
        dd[k2] = (u * d[k]) % 7
        ss[k2] = s[k]
    return tuple(dd), tuple(ss)


def main():
    out = []
    ok = True
    perms = list(itertools.permutations(range(1, 7)))
    signs = list(itertools.product((1, -1), repeat=6))
    # 1. six-term formula against Lemma 21.1's class function; closing set by the class functions
    bad = 0
    closing = set()
    for d in perms:
        for s in signs:
            A, a, Ps = six_term_A(d, s)
            A0, B0 = L84.AB(d, s)
            if A != list(A0):
                bad += 1
            if is_rational(A) or is_gauss(A):
                closing.add((d, s))
    out.append("six-term formula equals Lemma 21.1's A on %d pairs; failures %d" % (len(perms) * len(signs), bad))
    ok = ok and bad == 0
    # 2. monomial identity
    bad = 0
    for s in signs:
        a = dict(zip(range(1, 7), s))
        Ps = 1
        for x in s:
            Ps *= x
        for r in range(1, 7):
            m = a[r]
            for V in TR[r]:
                for v in V:
                    m *= a[v]
            for U in PR[(-r) % 7]:
                for v in U:
                    m *= a[v]
            if m != Ps * a[r] * a[(2 * r) % 7]:
                bad += 1
    out.append("monomial identity a_r prod a_V prod a_U = Ps a_r a_2r: failures %d of 384" % bad)
    ok = ok and bad == 0
    # 3. edge marks
    bad = sum(1 for d in perms if g_direct(d) != g_marks(d))
    out.append("edge-mark rule equals the direct edge count on all 720 placements: failures %d" % bad)
    ok = ok and bad == 0
    # 4. product lemma on every closing pair
    bad = 0
    for (d, s) in closing:
        A, a, Ps = six_term_A(d, s)
        g = g_direct(d)
        val = {r: g[r] * a[r] * a[(2 * r) % 7] for r in range(1, 7)}
        okQ = len({val[1], val[2], val[4]}) == 1
        okN = len({val[3], val[5], val[6]}) == 1
        if not (okQ and okN) or (is_rational(A) and val[1] != val[3]):
            bad += 1
    out.append("closing pairs: %d (rational %d, Gauss %d); product lemma fails on %d"
               % (len(closing), sum(1 for p in closing if is_rational(six_term_A(*p)[0])),
                  sum(1 for p in closing if is_gauss(six_term_A(*p)[0])), bad))
    ok = ok and bad == 0 and len(closing) == 168
    # 5. the fourteen orbits and the table
    seen = set()
    reps = []
    for d in perms:
        if d in seen:
            continue
        orb = set()
        for h in D6:
            for u in range(1, 7):
                orb.add(act((h, u), d, (1,) * 6)[0])
        seen |= orb
        reps.append((min(orb), len(orb)))
    out.append("%d placement orbits, sizes %s, total %d" % (len(reps), [n for _, n in reps], sum(n for _, n in reps)))
    sg = lambda x: '+' if x == 1 else '-'
    found = set()
    rows = 0
    for d, size in reps:
        g = g_direct(d)
        kQ, kN, cands = candidates(g)
        out.append("d = %s (orbit %2d)  g(1..6) = %s  kQ %s  kN %s"
                   % (''.join(map(str, d)), size, ''.join(sg(g[r]) for r in range(1, 7)), sg(kQ), sg(kN)))
        # the same four sign vectors serve both branches; the rational branch needs kQ = kN in addition
        for a in cands:
            s = tuple(a[d[k]] for k in range(6))
            A, aa, Ps = six_term_A(d, s)
            verdict = 'neither'
            if kQ == kN and is_rational(A):
                verdict = 'CLOSES, rational, A = %d' % (A[0] - A[1])
                found.add((d, s))
            elif is_gauss(A):
                verdict = 'CLOSES, A = %d g7' % (A[1] - A[0])
                found.add((d, s))
            assert not (kQ != kN and is_rational(A))
            rows += 1
            out.append("    a(1..6) = %s  s = %s  Ps %s  A(0..6) = %s  %s"
                       % (''.join(sg(a[v]) for v in range(1, 7)), ''.join(sg(x) for x in s), sg(Ps),
                          ' '.join('%2d' % x for x in A), verdict))
    out.append("candidate rows printed: %d (four per placement orbit)" % rows)
    ok = ok and rows == 56
    # expand the closing candidates through their orbits
    expanded = set()
    for (d, s) in found:
        for h in D6:
            for u in range(1, 7):
                expanded.add(act((h, u), d, s))
    out.append("closing candidates %d; their orbits contain %d pairs; equal to the closing set: %s"
               % (len(found), len(expanded), expanded == closing))
    ok = ok and expanded == closing
    out.append("all checks passed" if ok else "A CHECK FAILED")
    return out


if __name__ == '__main__':
    print("\n".join(main()))
