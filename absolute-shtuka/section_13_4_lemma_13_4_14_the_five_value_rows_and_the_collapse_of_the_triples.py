"""section_13_4_lemma_13_4_14_the_five_value_rows_and_the_collapse_of_the_triples.py -- the four rows of Table 84.2
marked with a dagger and the row D = {3,4}, +++-+- at 60: a lemma that decides them, the kinds of invariant that cannot
separate them from their shadows, and the smallest invariant that does (24 December 2026).

Builds on section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables.py (class functions, candidates, B, the symmetries) and
level_84_the_fourteen_rows_against_the_lemmas.py (the shadows), both in this folder.

Pinned, all exact:
  - Lemma 21.14 (the collapse).  For r off 0, two of the three triples of sum r contain a value pair {x, -x}, and such a
    triple carries e pi_x a_r, with pi_x = a_x a_(-x) and e = -1 when the pair lies on an axis, e = +1 at distance two
    exactly when the place of r is the middle place or the place opposite it, and e = +1 on an edge exactly when the
    place of r is next to the edge; so A(r) = c(r) a_r + tau_r - Ps P(-r), with c(r) = -1 + sum e pi in {-3, -1, 1},
    tau_r = +-1 the transversal triple and P(-r) the two pairs of sum -r; checked on all 720 x 64 pairs (d, s);
  - the range test: A(r) lies in c(r) a_r + [-3, 3]; with the sum rule and its residues, the relation B and Lemma
    21.3 it leaves, of the 2880 candidates at 84, exactly the 168 closing ones and the 72 of the orbit of
    123645 ++-+--; without it the same tests leave the 168 and the 216 of the orbits of the four dagger rows;
  - the dagger rows: 123654 +-++-+ and -+--+- (AAA: c = -3 at every r, a_1 = -a_2, so alpha = 0, against
    alpha = 1 + kappa Ps = 2 mod 4); 125346 -+++-- (EEE: c(5) = c(6) = -3, a_5 = -a_6, so the value on N is 0 and
    mu = A(0) = -1, against mu = 1 mod 4 from the residue at r = 1); 123645 ++-+-- (ADD: c(2) = c(5) = -3, a_2 = -a_5,
    so alpha = 0, as the sum rule gives, and A(2) = 0 then needs P(5) = 2; P(5) = 0, read from D(5), a datum of B);
  - Lemma 60.13: at 60, type X, D = {3,4}, Ps = +1, s_R = -1, A(1) = 2 s_5 when s_3 s_4 = +1 and
    A(1) = -2 s_2 (1 + s_5) when s_3 s_4 = -1 (places 1 to 6); the row +++-+- has A(1) = -4, the shadow needs 0;
  - the kinds that cannot: each row and its shadow share N, A(0), every residue mod 4 and B; the shadows of
    123654 -+--+- and of 125346 -+++-- (mu = -3) are the class functions of closing pairs (125643 +--+--, 126345
    +++---); the stabilizer of each dagger placement among the 72 symmetries is trivial or the value involution with
    s fixed, acting on A as r -> -r (the relation B); the residue mod 8 separates but is not a function of the data of
    the product lemma (g(1..6) and the signs on the values) at 84, nor of the data of Lemma 60.12 at 60;
  - the difference row - shadow lies on the cubic characters of F_7^x (123654), on the quadratic and sextic ones
    (123645), on the sextic ones once mu is the quadratic projection (125346, mu = 1), on the quadratic character of
    F_5^x at 60; the moments sum_r r^j A(r) mod 7 (mod 5) are the reductions of these sums at a prime above 7 (5).
The first trial run tested the residues mod 8 and the character sums only; the collapse was found
after it.  The second trial expected 360 candidates left without the range test, a figure written before the count;
the count is 216, the orbits of the four dagger rows, and the expectation was corrected before the run in the folder.
READING, open (may or may not be physics in terms of our current understanding): none; these are statements about
cyclotomic sums.
"""
import sys, os, itertools, collections
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables as L

CHI7 = {1: 1, 2: 1, 4: 1, 3: -1, 5: -1, 6: -1}
LEG5 = {1: 1, 4: 1, 2: -1, 3: -1}
ROWS84 = [('123645', '++-+--'), ('123654', '+-++-+'), ('123654', '-+--+-'), ('125346', '-+++--')]
ROW60 = ((2, 3), '+++-+-')          # D = {3,4} (places 3 and 4, 1-based), z = place 1
VALUE_PAIRS = ((1, 6), (2, 5), (3, 4))


def S(st):
    return tuple(1 if ch == '+' else -1 for ch in st)


# ------------------------------------------------------------------ exact arithmetic in Z[w] and Z[i]
Z6 = [(1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)]    # powers of zeta_6 = 1 + w, w^2 = -1 - w
I4 = [(1, 0), (0, 1), (-1, 0), (0, -1)]                       # powers of i
LOG7 = {pow(3, k, 7): k for k in range(6)}                    # 3 is a primitive root mod 7
LOG5 = {pow(2, k, 5): k for k in range(4)}                    # 2 is a primitive root mod 5


def char_sum(f, j, p):
    """sum over r in F_p^x of f(r) psi^j(r): p = 7, psi(3) = zeta_6, as a + b w; p = 5, psi(2) = i, as a + b i"""
    a = b = 0
    for r in range(1, p):
        z = Z6[(j * LOG7[r]) % 6] if p == 7 else I4[(j * LOG5[r]) % 4]
        a += f[r] * z[0]; b += f[r] * z[1]
    return (a, b)


def reduce_at_prime(x, p):          # (7, w - 2): zeta_6 -> 3;  (5, i - 2): i -> 2
    return (x[0] + 2 * x[1]) % p


def moment(f, j, p):
    return sum(pow(r, j, p) * f[r] for r in range(1, p)) % p


# ------------------------------------------------------------------ Lemma 21.14, the collapse
def adjp(a, b):
    return (a - b) % 6 in (1, 5)


def e_rule(pk, pl, m):
    dist = min((pk - pl) % 6, (pl - pk) % 6)
    if dist == 3:
        return -1
    if dist == 2:
        mid = (pk + 1) % 6 if (pk + 2) % 6 == pl else (pl + 1) % 6
        return 1 if m in (mid, (mid + 3) % 6) else -1
    return 1 if (adjp(m, pk) or adjp(m, pl)) else -1


def collapse(d, s, check=True):
    """{r: (c(r), a_r, tau_r, P(-r))}; with check, the triple weights and A(r) are tested against the definition"""
    pos = {d[k]: k for k in range(6)}
    a = {v: s[pos[v]] for v in range(1, 7)}
    T, _, Ps, w = L.terms84(d, s)
    out = {}
    for r in range(1, 7):
        c = -1
        for x, y in VALUE_PAIRS:
            if r in (x, y):
                continue
            e = e_rule(pos[x], pos[y], pos[r])
            c += e * a[x] * a[y]
            if check and w(tuple(sorted((x, y, r)))) != e * a[x] * a[y] * a[r]:
                raise AssertionError((d, s, r))
        trans = [V for V in L.TR[r] if not any(set(p) <= set(V) for p in VALUE_PAIRS)]
        tau = w(trans[0])
        P = sum(w(U) for U in L.PR[(-r) % 7])
        if check and (len(trans) != 1 or sum(T[r]) != c * a[r] + tau - Ps * P):
            raise AssertionError((d, s, r))
        out[r] = (c, a[r], tau, P)
    return out


def passes(d, s, use_range):
    """the sum rule with its residues, B, Lemma 21.3 and (optionally) the range test; True if a branch survives"""
    A = L.A84(d, s); Nn = sum(A); Ps = L.prod(s); B = L.B84(d, s); kQ, kN = L.kappas(d)
    col = collapse(d, s, check=False)

    def inrange(r, v):
        return abs(v - col[r][0] * col[r][1]) <= 3
    if kQ == kN and (Nn - A[0]) % 6 == 0:
        al = (Nn - A[0]) // 6
        if ((al - 1 - kQ * Ps) % 4 == 0 and all((A[r] - al) % 4 == 0 for r in range(1, 7))
                and all(B[r] == (0 if Ps == 1 else 2 * al) for r in range(1, 7))
                and (not use_range or all(inrange(r, al) for r in range(1, 7)))):
            return True
    minus = [k for k in range(6) if s[k] < 0]
    consec = len(minus) == 3 and any(set(minus) == {q, (q + 1) % 6, (q + 2) % 6} for q in range(6))
    if Ps == -1 and Nn == 7 * A[0] and consec and all(B[r] == 2 * A[0] for r in range(7)):
        for mu in range(-7, 8, 2):
            if (all((A[r] - A[0] - mu * CHI7[r]) % 4 == 0 for r in range(1, 7))
                    and (not use_range or all(inrange(r, A[0] + mu * CHI7[r]) for r in range(1, 7)))):
                return True
    return False


def part_collapse(out):
    ok = True
    n = 0
    for d in itertools.permutations(range(1, 7)):
        for s in L.SIGNS:
            collapse(d, s); n += 1
    out.append("Lemma 21.14 (the collapse): the weights of the triples that contain a value pair and the identity"
               " A(r) = c(r) a_r + tau_r - Ps P(-r) hold on all %d pairs (d, s)" % n)
    ok &= n == 46080
    # AAA: c = -3 everywhere on the candidates with Ps = +1; kappa = +1; the non-constant pair signs
    aaa = [d for d in itertools.permutations(range(1, 7)) if L.pairing(d) == 'AAA']
    allm3 = True; kap = set(); nonconst = []; nonconst_close = 0
    for d in aaa:
        kap.add(L.kappas(d))
        pos = {d[k]: k for k in range(6)}
        for s in L.candidates(d):
            if L.prod(s) != 1:
                continue
            col = collapse(d, s, check=False)
            allm3 &= all(col[r][0] == -3 for r in range(1, 7))
            pair_signs = {s[pos[x]] for x in (1, 2, 3)}
            if len(pair_signs) > 1:
                nonconst.append((d, s))
                rr, cc = L.closes84(L.A84(d, s)); nonconst_close += rr or cc
    out.append("  AAA (%d placements): kappa_Q, kappa_N = %s on all; c(r) = -3 at every r for every candidate with"
               " Ps = +1: %s; candidates with Ps = +1 and pair signs not all equal: %d, of which close: %d"
               % (len(aaa), sorted(kap), allm3, len(nonconst), nonconst_close))
    ok &= len(aaa) == 48 and kap == {(1, 1)} and allm3 and len(nonconst) == 72 and nonconst_close == 0
    # the range test over all candidates
    tallies = {}
    surv = {}
    for use in (False, True):
        t = collections.Counter(); sv = []
        for d in itertools.permutations(range(1, 7)):
            for s in L.candidates(d):
                rr, cc = L.closes84(L.A84(d, s))
                p = passes(d, s, use)
                t[(rr or cc, p)] += 1
                if p and not (rr or cc):
                    sv.append((d, s))
        tallies[use] = t; surv[use] = sv
    out.append("  the 2880 candidates: closing and passing %d; not closing and passing the sum rule, its residues,"
               " B and Lemma 21.3: %d without the range test, %d with it"
               % (tallies[True][(True, True)], len(surv[False]), len(surv[True])))
    ok &= tallies[True][(True, True)] == 168 and tallies[False][(True, True)] == 168
    ok &= tallies[True][(True, False)] == 0 and len(surv[False]) == 216 and len(surv[True]) == 72
    # the 72 are the orbit of 123645 ++-+--
    orbit = set()
    d0, s0 = (1, 2, 3, 6, 4, 5), S('++-+--')
    for rot in range(6):
        for refl in (False, True):
            for u in range(1, 7):
                orbit.add(L.act(rot, refl, u, d0, s0))
    ok &= set(surv[True]) == orbit and len(orbit) == 72
    out.append("  the 72 that the range test leaves are the orbit of 123645 ++-+-- under the 72 symmetries: %s"
               % (set(surv[True]) == orbit))
    dag = set()
    for dn, st in ROWS84:
        for rot in range(6):
            for refl in (False, True):
                for u in range(1, 7):
                    dag.add(L.act(rot, refl, u, tuple(int(c) for c in dn), S(st)))
    by_type = collections.Counter(L.pairing(d) for d, s in surv[False])
    out.append("  the %d left without the range test, by pairing: %s; they are the orbits of the four dagger rows: %s"
               % (len(surv[False]), dict(sorted(by_type.items())), set(surv[False]) == dag))
    ok &= set(surv[False]) == dag and len(dag) == 216
    return ok


# ------------------------------------------------------------------ level 84, the rows
def shadows84(d, s):
    A = L.A84(d, s); Nn = sum(A); ty = L.pairing(d)
    if ty in ('DDE', 'EEE'):
        mus = [mu for mu in range(-7, 8, 2) if all(abs(A[0] + mu * CHI7[r]) <= 6 and
                                                   (A[r] - A[0] - mu * CHI7[r]) % 4 == 0 for r in range(1, 7))]
        return 'character', {mu: [A[0]] + [A[0] + mu * CHI7[r] for r in range(1, 7)] for mu in mus}
    al = (Nn - A[0]) // 6
    return 'rational', {None: [A[0]] + [al] * 6}


def part_rows84(out):
    ok = True
    out.append("")
    out.append("Level 84: the four rows marked with a dagger in Table 84.2")
    allc = []
    for d in itertools.permutations(range(1, 7)):
        g = L.g_marks(d)
        pos = {d[k]: k for k in range(6)}
        for s in L.candidates(d):
            A = L.A84(d, s)
            rr, cc = L.closes84(A)
            allc.append((d, s, tuple(g[r] for r in range(1, 7)), tuple(s[pos[v]] for v in range(1, 7)), A, rr or cc))
    groups = collections.defaultdict(set); gsize = collections.Counter()
    for d, s, g, a, A, cl in allc:
        gsize[(g, a)] += 1
        for r in range(1, 7):
            groups[(g, a, r)].add(A[r] % 8)
    amb = sum(1 for v in groups.values() if len(v) > 1)
    out.append("  residue mod 8 of A(r) against the data of the product lemma (g(1..6), the signs on the values, r):"
               " %d keys, %d carry two residues" % (len(groups), amb))
    ok &= amb == 180
    closing_A = collections.defaultdict(list)
    for d, s, g, a, A, cl in allc:
        if cl:
            closing_A[tuple(A)].append((d, s))
    for dn, st in ROWS84:
        d = tuple(int(c) for c in dn); s = S(st)
        A = L.A84(d, s); Ps = L.prod(s); ty = L.pairing(d); kQ, kN = L.kappas(d)
        branch, shs = shadows84(d, s)
        out.append("")
        out.append("  %s %s %s, Ps %+d, kappa %+d %+d: A(0..6) = %s, N = %d" % (dn, ty, st, Ps, kQ, kN, A, sum(A)))
        # the decision by the collapse
        col = collapse(d, s)
        out.append("    collapse: c(r) a_r for r = 1..6: %s; tau_r: %s; P(-r): %s"
                   % ([col[r][0] * col[r][1] for r in range(1, 7)], [col[r][2] for r in range(1, 7)],
                      [col[r][3] for r in range(1, 7)]))
        lo = {r: col[r][0] * col[r][1] - 3 for r in range(1, 7)}
        hi = {r: col[r][0] * col[r][1] + 3 for r in range(1, 7)}
        if branch == 'rational':
            al_lo = max(lo.values()); al_hi = min(hi.values())
            al = (sum(A) - A[0]) // 6
            out.append("    rational branch: alpha must lie in [%d, %d]; the sum rule gives alpha = %d, the residue"
                       " alpha = %d mod 4" % (al_lo, al_hi, al, (1 + kQ * Ps) % 4))
            if dn == '123654':
                ok &= (al_lo, al_hi) == (0, 0) and al != 0 and (1 + kQ * Ps) % 4 == 2
                out.append("    -> alpha = 0 is forced and excluded: no value is needed")
            else:
                ok &= (al_lo, al_hi) == (0, 0) and al == 0
                c2, a2, t2, P5 = col[2]
                need = [P for P in (-2, 0, 2) for t in (-1, 1) if c2 * a2 + t - Ps * P == 0]
                out.append("    -> alpha = 0, as the sum rule gives; A(2) = %d a_2 + tau_2 - Ps P(5) = 0 needs P(5) in"
                           " %s; P(5) = %d (D(5) = P(5) - a_5 = %d, a datum of B)"
                           % (c2, need, P5, P5 - s[d.index(5)]))
                ok &= need == [2] and P5 == 0 and (c2, a2) == (-3, 1)
        else:
            vN_lo = max(lo[r] for r in (3, 5, 6)); vN_hi = min(hi[r] for r in (3, 5, 6))
            vQ_lo = max(lo[r] for r in (1, 2, 4)); vQ_hi = min(hi[r] for r in (1, 2, 4))
            mus = sorted(shs)
            out.append("    character branch: the value A(0) - mu on N lies in [%d, %d], the value A(0) + mu on Q in"
                       " [%d, %d]; the residues give mu in %s" % (vN_lo, vN_hi, vQ_lo, vQ_hi, mus))
            ok &= (vN_lo, vN_hi) == (0, 0) and mus == [-3, 1, 5]
            mu_forced = A[0] - 0
            ok &= mu_forced == -1 and mu_forced not in mus
            out.append("    -> mu = A(0) = %d is forced and excluded (mu = 1 mod 4): no value is needed" % mu_forced)
        # shadows and the invariants that cannot separate
        B = L.B84(d, s)
        for mu, sh in shs.items():
            Bsh = [sh[r] - Ps * sh[(-r) % 7] for r in range(7)]
            agree = (sum(A) == sum(sh) and A[0] == sh[0] and all((A[r] - sh[r]) % 4 == 0 for r in range(1, 7))
                     and B == Bsh)
            ok &= agree
            hits = closing_A.get(tuple(sh), [])
            out.append("    shadow%s: %s; same N, A(0), residues mod 4 and B: %s; closing pairs with this class"
                       " function: %d%s" % ('' if mu is None else ' (mu = %+d)' % mu, sh, agree, len(hits),
                                            (', e.g. %s %s' % (''.join(map(str, hits[0][0])), L.sv(hits[0][1])))
                                            if hits else ''))
        real = {('123654', '-+--+-', None): 36, ('125346', '-+++--', -3): 36}
        for mu in shs:
            ok &= len(closing_A.get(tuple(shs[mu]), [])) == real.get((dn, st, mu), 0)
        # the separating component
        mu0 = None
        if branch == 'character':
            chi_sum = sum(CHI7[r] * (A[r] - A[0]) for r in range(1, 7))
            mu0 = chi_sum // 6
            ok &= chi_sum == 6
        sh = shs[mu0]
        Df = [A[r] - sh[r] for r in range(7)]
        sums = {j: char_sum(Df, j, 7) for j in range(6)}
        nz = [j for j in range(6) if sums[j] != (0, 0)]
        expect = {('rational', 1): [2, 4], ('rational', -1): [1, 3, 5], ('character', -1): [1, 5]}[(branch, Ps)]
        ok &= Df[0] == 0 and sum(Df) == 0 and nz == expect
        out.append("    row - shadow%s off 0: %s; character sums (a + b w) at j = 0..5: %s; carried by j = %s"
                   " (2, 4 cubic; 3 quadratic; 1, 5 sextic)" % ('' if mu0 is None else ' (mu = %d)' % mu0, Df[1:],
                                                                ' '.join(str(sums[j]) for j in range(6)), nz))
        mom = [moment(A, j, 7) for j in range(1, 6)]
        ok &= all(reduce_at_prime(char_sum(A, j, 7), 7) == mom[j - 1] for j in range(1, 6))
        out.append("    moments sum_r r^j A(r) mod 7, j = 1..5: row %s, shadow %s"
                   % (mom, [moment(sh, j, 7) for j in range(1, 6)]))
        # symmetries fixing the placement
        stab = [(rot, refl, u, 's' if ss == s else L.sv(ss)) for rot in range(6) for refl in (False, True)
                for u in range(1, 7) for dd, ss in [L.act(rot, refl, u, d, s)]
                if dd == d and (rot, refl, u) != (0, False, 1)]
        out.append("    symmetries other than the identity that fix the placement: %s" % (stab if stab else 'none'))
        ok &= stab == ([(3, False, 6, 's')] if dn == '123654' else [])
        # residues mod 8
        r8 = {mu: [r for r in range(1, 7) if (A[r] - shv[r]) % 8] for mu, shv in shs.items()}
        g = tuple(L.g_marks(d)[r] for r in range(1, 7))
        a = tuple(s[d.index(v)] for v in range(1, 7))
        twins = [r for r in range(1, 7) if len(groups[(g, a, r)]) > 1]
        out.append("    residues mod 8 of A: %s; r where a shadow differs mod 8: %s; candidates with the same data of"
                   " the product lemma: %d, carrying two residues at r = %s"
                   % ([x % 8 for x in A], {('-' if mu is None else mu): v for mu, v in r8.items()},
                      gsize[(g, a)], twins))
        if branch == 'character':
            per_r = {r: [mu for mu, shv in shs.items() if shv[r] == A[r]] for r in range(1, 7)}
            out.append("    shadows equal to the row at r: %s (one value never separates, two do)" % per_r)
            ok &= all(len(v) == 1 for v in per_r.values())
        else:
            ok &= len(r8[None]) > 0
    return ok


# ------------------------------------------------------------------ level 60
def part_row60(out):
    ok = True
    out.append("")
    out.append("Level 60, type X, Ps = +1: the row D = {3,4}, +++-+-")
    z = 0
    data = []
    for D in ((1, 5), (2, 3), (2, 4)):
        R = [k for k in range(6) if k != z and k not in D]
        bp = tuple(7 if k == z else (13 if k in D else 1) for k in range(6))
        x1, x2 = D
        EDR = sum(L.adj(x, y) for x in D for y in R)
        sRf = (-1) ** (int(L.adj(x1, x2)) + EDR)
        for s in L.SIGNS:
            if L.prod(s) != 1 or L.prod(s[k] for k in R) != sRf:
                continue
            A, T = L.A60(bp, s)
            data.append((D, s, A, s[x1] * s[x2]))
    ok &= len(data) == 48
    # Lemma 60.13 (places 1 to 6: s_2 = s[1], s_3 s_4 = s[2] s[3], s_5 = s[4])
    d34 = [x for x in data if x[0] == (2, 3)]
    lem = all(x[2][1] == (2 * x[1][4] if x[3] == 1 else -2 * x[1][1] * (1 + x[1][4])) for x in d34)
    out.append("  Lemma 60.13: A(1) = 2 s_5 (s_3 s_4 = +1), A(1) = -2 s_2 (1 + s_5) (s_3 s_4 = -1), on the %d sign"
               " vectors at D = {3,4}: %s" % (len(d34), lem))
    ok &= lem and len(d34) == 16 and all(L.prod(x[1][k] for k in (1, 4, 5)) == -1 for x in d34)
    s0 = S(ROW60[1])
    row = [x for x in d34 if x[1] == s0][0]
    A = row[2]; Nn = sum(A); al = (Nn - A[0]) // 4
    sh = [A[0]] + [al] * 4
    out.append("  the row: s_3 s_4 = %+d, s_2 = %+d, s_5 = %+d, so A(1) = %d; N = %d, A(0) = %d, the rational branch"
               " needs A(1) = (N - A(0))/4 = %d; the branch Q sqrt5 needs N = 5 A(0) = %d"
               % (row[3], s0[1], s0[4], A[1], Nn, A[0], al, 5 * A[0]))
    ok &= A[1] == -4 and al == 0 and Nn != 5 * A[0]
    agree = sum(sh) == Nn and sh[0] == A[0] and all((A[r] - sh[r]) % 4 == 0 for r in range(1, 5))
    hits = [x for x in data if list(x[2]) == sh]
    out.append("  shadow %s: same N, A(0), residues mod 4: %s; type-X sign vectors with this class function: %d"
               % (sh, agree, len(hits)))
    ok &= agree and A[1] == A[4] and A[2] == A[3]
    Df = [A[r] - sh[r] for r in range(5)]
    sums = {j: char_sum(Df, j, 5) for j in range(4)}
    nz = [j for j in range(4) if sums[j] != (0, 0)]
    out.append("  row - shadow off 0: %s = -4 (r/5); character sums (a + b i) at j = 0..3: %s; carried by j = %s"
               % (Df[1:], ' '.join(str(sums[j]) for j in range(4)), nz))
    ok &= nz == [2] and sums[2] == (-16, 0) and all(Df[r] == -4 * LEG5[r] for r in range(1, 5))
    mom = [moment(A, j, 5) for j in range(1, 4)]
    ok &= all(reduce_at_prime(char_sum(A, j, 5), 5) == mom[j - 1] for j in range(1, 4))
    out.append("  moments sum_r r^j A(r) mod 5, j = 1..3: row %s, shadow %s" % (mom, [moment(sh, j, 5) for j in
                                                                                    range(1, 4)]))
    grp = collections.defaultdict(set)
    for D, s, AA, sx in data:
        grp[(D, sx)].add(AA[1] % 8)
    out.append("  A(1) mod 8 over the sign vectors with the data of Lemma 60.12 of the row (D = {3,4},"
               " s_3 s_4 = -1): %s" % sorted(grp[((2, 3), -1)]))
    ok &= sorted(grp[((2, 3), -1)]) == [0, 4]
    return ok


def main():
    out = []
    ok = part_collapse(out)
    ok &= part_rows84(out)
    ok &= part_row60(out)
    out.append("")
    out.append("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
