"""section_13_4_lemma_13_4_15_the_pure_pairs_and_the_last_orbit_of_the_range_test.py -- level 84: a lemma that removes the orbit of
123645 ++-+-- without its pair sum, and the data the range test, the value involution and the sum rule cannot
separate from a closing pair (24 December 2026). The lemma is Lemma 13.4.15; the program also shows that no
test of the kinds tried (the range test, the value involution, the sum rule) removes the orbit.

Builds on section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables.py (the class functions, the marks g, the candidates of
the product lemma, B) and section_13_4_lemma_13_4_14_the_five_value_rows_and_the_collapse_of_the_triples.py (Lemma
21.14, the collapse, which is Lemma 13.4.14, and the range test after it), both in this folder.

Pinned, all exact:
  - the product lemma with its sign: on all 720 x 64 pairs (d, s) the six terms of A(r) multiply to
    g(r) Ps a_r a_(2r), with g(r) = -(-1)^m(r) and m(r) the number of hexagon edges {x, y} of values with r one of
    -(x + y), x + y, 2x + y, x + 2y modulo 7 (Lemma 21.7; the factor Ps is in the proof of Lemma 21.11);
  - Lemma 13.4.15 (the pure pairs): on each of the 2,880 candidates a_(2r) a_(4r) = g(r) g(4r) for every r off 0, so
    the pair {2r, 4r}, both values residues or both non-residues modulo 7, enters A(r) with the term
    -Ps (-1)^[2r ~ 4r] g(r) g(4r), read from the placement; with Lemma 13.4.14 this gives
    A(r) = c(r) a_r + rho_r + F_r with rho_r that term and F_r in {-2, 0, 2} (17,280 checks);
  - the sharpened range test (centre c(r) a_r + rho_r, half-width 2), with the sum rule and its residues, the
    relation B and the prime above 7, leaves of the 2,880 candidates exactly the 168 that close; with the range test
    after Lemma 13.4.14 (centre c(r) a_r, half-width 3) the same tests leave the 168 and the 72 of the orbit of 123645 ++-+--,
    and without a range test the 168 and 216;
  - on each of the 72 pairs of that orbit the two classes r with |c(r)| = 3 are a pair {r, -r} with
    c(r) a_r = -3 and c(-r) a_(-r) = +3 and pure terms rho_r = -1 and rho_(-r) = +1, so A(r) lies in [-6, -2] and
    A(-r) in [2, 6]: A is not constant off 0, and the rational branch, the only branch of the pairing type ADD,
    is excluded with no pair sum read; the values are A(r) = -4 and A(-r) = 4;
  - what the tests after Lemma 13.4.14 see: on each of the 72 pairs there are exactly 16 assignments of +-1 to the six
    transversal triples and the twelve pair terms that keep c(r) a_r, the product of the six terms of every A(r)
    (hence every residue modulo 4), the relation B, A(0) and N, and make A vanish off 0, a closing class function
    with alpha = 0 that passes the range test; so none of those tests, alone or together, removes the orbit;
    every one of the 16 changes the pure pair and the transversal triple at both extremal classes and keeps their
    mixed pairs, so one pure pair at one extremal class, a datum of the placement, is the smallest datum that
    decides the orbit.
The first trial of this program carried two no-op conditions in the enumeration of the
assignments; they were removed before this run, which counts the same 16.  The second trial checked the product as
g(r) a_r a_(2r), without the factor Ps, and failed on half of the 276,480 checks, the half with Ps = -1; the factor
is restored here, as Lemma 21.11 states it.
READING, open (may or may not be physics in terms of our current understanding): none; these are statements about
cyclotomic sums.
"""
import sys, os, itertools, collections
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables as L
import section_13_4_lemma_13_4_14_the_five_value_rows_and_the_collapse_of_the_triples as V

ROW = ((1, 2, 3, 6, 4, 5), V.S('++-+--'))


def pure_term(d, s, r, g, Ps):
    pos = {d[k]: k for k in range(6)}
    x, y = (2 * r) % 7, (4 * r) % 7
    return -Ps * (-1) ** L.adj(pos[x], pos[y]) * g[r] * g[(4 * r) % 7]


def part_product_sign(out):
    n = bad = 0
    for d in itertools.permutations(range(1, 7)):
        g = L.g_marks(d)
        for s in L.SIGNS:
            T, a, Ps, w = L.terms84(d, s)
            for r in range(1, 7):
                n += 1
                bad += L.prod(T[r]) != g[r] * Ps * a[r] * a[(2 * r) % 7]
    out.append("the product lemma with its sign: the six terms of A(r) multiply to g(r) Ps a_r a_(2r) on %d of %d"
               " (pair, class) checks" % (n - bad, n))
    return bad == 0 and n == 46080 * 6


def part_pure_pairs(out):
    n = bad = 0; Fvals = collections.Counter()
    for d in itertools.permutations(range(1, 7)):
        g = L.g_marks(d); pos = {d[k]: k for k in range(6)}
        for s in L.candidates(d):
            T, a, Ps, w = L.terms84(d, s)
            A = L.A84(d, s)
            col = V.collapse(d, s, check=False)
            for r in range(1, 7):
                n += 1
                x, y = (2 * r) % 7, (4 * r) % 7
                ok = a[x] * a[y] == g[r] * g[y]
                ok &= (min(x, y), max(x, y)) in L.PR[(-r) % 7]
                ok &= -Ps * w((min(x, y), max(x, y))) == pure_term(d, s, r, g, Ps)
                F = A[r] - col[r][0] * col[r][1] - pure_term(d, s, r, g, Ps)
                Fvals[F] += 1
                bad += not ok
    out.append("Lemma 13.4.15 (the pure pairs): a_(2r) a_(4r) = g(r) g(4r), the pair {2r, 4r} is a pair of sum -r,"
               " and its term is -Ps (-1)^[2r~4r] g(r) g(4r): %d of %d checks on the 2,880 candidates; the rest"
               " F_r = A(r) - c(r) a_r - rho_r takes the values %s" % (n - bad, n, dict(sorted(Fvals.items()))))
    return bad == 0 and n == 17280 and set(Fvals) <= {-2, 0, 2}


def passes(d, s, mode):
    """mode 0: no range test; 1: the range test after Lemma 13.4.14 (c(r) a_r +- 3); 2: sharpened (c(r) a_r + rho_r +- 2)."""
    A = L.A84(d, s); Nn = sum(A); Ps = L.prod(s); B = L.B84(d, s); kQ, kN = L.kappas(d); g = L.g_marks(d)
    col = V.collapse(d, s, check=False)

    def inrange(r, v):
        if mode == 0:
            return True
        if mode == 1:
            return abs(v - col[r][0] * col[r][1]) <= 3
        return abs(v - col[r][0] * col[r][1] - pure_term(d, s, r, g, Ps)) <= 2
    if kQ == kN and (Nn - A[0]) % 6 == 0:
        al = (Nn - A[0]) // 6
        if ((al - 1 - kQ * Ps) % 4 == 0 and all((A[r] - al) % 4 == 0 for r in range(1, 7))
                and all(B[r] == (0 if Ps == 1 else 2 * al) for r in range(1, 7))
                and all(inrange(r, al) for r in range(1, 7))):
            return True
    minus = [k for k in range(6) if s[k] < 0]
    consec = len(minus) == 3 and any(set(minus) == {q, (q + 1) % 6, (q + 2) % 6} for q in range(6))
    if Ps == -1 and Nn == 7 * A[0] and consec and all(B[r] == 2 * A[0] for r in range(7)):
        for mu in range(-7, 8, 2):
            if (all((A[r] - A[0] - mu * V.CHI7[r]) % 4 == 0 for r in range(1, 7))
                    and all(inrange(r, A[0] + mu * V.CHI7[r]) for r in range(1, 7))):
                return True
    return False


def orbit_of(d0, s0):
    return sorted(set(L.act(rot, refl, u, d0, s0) for rot in range(6) for refl in (False, True)
                      for u in range(1, 7)))


def part_range_tests(out):
    ok = True
    orbit = set(orbit_of(*ROW))
    res = {}
    for mode in (0, 1, 2):
        t = collections.Counter(); left = []
        for d in itertools.permutations(range(1, 7)):
            for s in L.candidates(d):
                rr, cc = L.closes84(L.A84(d, s))
                p = passes(d, s, mode)
                t[(rr or cc, p)] += 1
                if p and not (rr or cc):
                    left.append((d, s))
        res[mode] = (t, left)
        ok &= t[(True, True)] == 168 and t[(True, False)] == 0
    out.append("the 2,880 candidates, with the sum rule, its residues, B and the prime above 7:")
    out.append("  no range test: %d close and pass, %d pass without closing" % (res[0][0][(True, True)],
                                                                             len(res[0][1])))
    out.append("  the range test after Lemma 13.4.14: %d close and pass, %d pass without closing, the orbit of 123645"
               " ++-+--: %s" % (res[1][0][(True, True)], len(res[1][1]), set(res[1][1]) == orbit))
    out.append("  the sharpened range test: %d close and pass, %d pass without closing"
               % (res[2][0][(True, True)], len(res[2][1])))
    ok &= len(res[0][1]) == 216 and len(res[1][1]) == 72 and set(res[1][1]) == orbit and len(res[2][1]) == 0
    return ok


def part_orbit(out):
    ok = True
    orbit = orbit_of(*ROW)
    ok &= len(orbit) == 72
    shapes = collections.Counter(); comp_counts = collections.Counter(); always = collections.Counter()
    for d, s in orbit:
        T, a, Ps, w = L.terms84(d, s)
        A = L.A84(d, s); Nn = sum(A); B = L.B84(d, s); g = L.g_marks(d)
        col = V.collapse(d, s, check=False)
        ok &= L.pairing(d) == 'ADD' and Ps == -1 and Nn == A[0]
        ext = [r for r in range(1, 7) if abs(col[r][0]) == 3]
        ok &= len(ext) == 2 and (ext[0] + ext[1]) % 7 == 0
        lo_r = [r for r in ext if col[r][0] * col[r][1] == -3]
        hi_r = [r for r in ext if col[r][0] * col[r][1] == 3]
        ok &= len(lo_r) == 1 and len(hi_r) == 1
        r1, r2 = lo_r[0], hi_r[0]
        rho1, rho2 = pure_term(d, s, r1, g, Ps), pure_term(d, s, r2, g, Ps)
        iv1 = (-3 + rho1 - 2, -3 + rho1 + 2); iv2 = (3 + rho2 - 2, 3 + rho2 + 2)
        ok &= iv1 == (-6, -2) and iv2 == (2, 6) and A[r1] == -4 and A[r2] == 4
        shapes[(r1, r2, rho1, rho2, A[r1], A[r2])] += 1

        # the free terms of A(r): tau_r, the pure pair and the mixed pair of sum -r (raw weights)
        def free(r):
            x, y = (2 * r) % 7, (4 * r) % 7
            pure = (min(x, y), max(x, y))
            mixed = [U for U in L.PR[(-r) % 7] if U != pure][0]
            return col[r][2], w(pure), w(mixed)
        opts = {}
        for r in range(1, 7):
            base = col[r][0] * col[r][1]
            f = free(r)
            opts[r] = [(ta, pu, mi) for ta in (1, -1) for pu in (1, -1) for mi in (1, -1)
                       if base + ta - Ps * (pu + mi) == 0 and ta * pu * mi == f[0] * f[1] * f[2]]
        comps = []
        for choice in itertools.product(*[opts[r] for r in range(1, 7)]):
            ch = dict(zip(range(1, 7), choice))
            Pv = {(-r) % 7: ch[r][1] + ch[r][2] for r in range(1, 7)}
            Dv = {t: Pv[t] - a[t] for t in range(1, 7)}
            Bv = [B[0]] + [Dv[t] - Ps * Dv[(-t) % 7] for t in range(1, 7)]
            if Bv != B:
                continue
            Av = [A[0]] + [col[r][0] * col[r][1] + ch[r][0] - Ps * (ch[r][1] + ch[r][2]) for r in range(1, 7)]
            ok &= all(Av[r] == 0 and abs(Av[r] - col[r][0] * col[r][1]) <= 3 for r in range(1, 7))
            ok &= sum(Av) == Nn and all((Av[r] - A[r]) % 4 == 0 for r in range(1, 7))
            ok &= L.closes84(Av)[0]
            comps.append(ch)
        comp_counts[len(comps)] += 1
        for r in range(1, 7):
            f = free(r)
            for i, name in enumerate(('tau', 'pure', 'mixed')):
                nchg = sum(ch[r][i] != f[i] for ch in comps)
                kind = 'extremal' if r in ext else 'other'
                always[(kind, name, 'every' if nchg == len(comps) else ('none' if nchg == 0 else 'some'))] += 1
    out.append("the orbit of 123645 ++-+--: %d pairs, all of pairing type ADD with Ps = -1 and N = A(0)" % len(orbit))
    for k, v in sorted(shapes.items()):
        out.append("  %2d pairs: extremal classes r = %d (c a = -3, rho = %+d) and %d (c a = +3, rho = %+d);"
                   " A(r) in [-6, -2] and A(-r) in [2, 6]; values %d and %d" % (v, k[0], k[2], k[1], k[3], k[4], k[5]))
    out.append("  closing completions keeping c(r) a_r, the products, B, A(0) and N, per pair: %s" % dict(comp_counts))
    out.append("  terms changed by the completions (class kind, term, changed by): %s" % dict(sorted(always.items())))
    ok &= comp_counts == {16: 72}
    ok &= always[('extremal', 'tau', 'every')] == 144 and always[('extremal', 'pure', 'every')] == 144
    ok &= always[('extremal', 'mixed', 'none')] == 144
    ok &= all(v == 0 or k[0] == 'extremal' or k[2] != 'every' for k, v in always.items())
    return ok


def main():
    out = []
    ok = part_product_sign(out)
    ok &= part_pure_pairs(out)
    ok &= part_range_tests(out)
    ok &= part_orbit(out)
    out.append("")
    out.append("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
