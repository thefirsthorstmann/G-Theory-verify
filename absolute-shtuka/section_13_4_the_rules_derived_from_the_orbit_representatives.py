"""section_13_4_the_rules_derived_from_the_orbit_representatives.py -- the case wording of Rules 13.4.6 to 13.4.9 derived from the
orbit representatives of the theorems by hand, and checked (24 December 2026).

Builds on the necessity paragraphs of subsection 13.4: at 84 the five classes of closing pairs (Theorem 21), at 36
the equation in sixth roots of unity (Theorem 9), at 20 the zero lists and at 60 the closing rows; and on Lemma
13.4.5(i) and Rules 13.4.6 to 13.4.9.  The wording of each rule is the one coded in
section_13_4_rules_13_4_6_to_13_4_9_the_closing_rules_in_the_original_momenta.py, whose functions rule20, rule36, rule60 and rule84 are imported here
from this folder; those functions were checked independently against an exact enumeration at 36.

The derivation, in each case: translate the representative into (j, S) by Lemma 13.4.5(i); note that the case set is
invariant under the symmetries (the dihedral group of the hexagon, and at n = 9, 15, 21 the shift j -> j + 1); count the
case set by hand from its wording; then case set = orbit (or union of the stated orbits), because it contains them and
has their size.

Pinned, all exact:
  - 84: d_k = 3 * 5^(j_k) mod 7 (j = 0..5 -> 3, 1, 5, 4, 6, 2) and d(j + 3) = -d(j); the five representatives of
    Theorem 21 become j = (1,0,5,4,3,2) [S +, and S -], (1,5,3,0,2,4), (1,5,2,4,3,0), (1,5,0,2,3,4); each lies in its
    case; the case sets are invariant under the 72 symmetries, have 12, 12, 36, 36, 72 pairs, and each is the orbit of
    its representative; the AEE pairings split by their entry steps {t1, t2} into {1,2}, {1,5}, {2,4}, {4,5}, 36 j each;
  - 36: t = -j (mod 3); each of the representatives of Theorem 9 lies in the case of Rule 13.4.7 that the translation
    names; the case sets (72, 36, 36, 54, 72 pairs) are invariant under the 36 symmetries and are the saturations of
    the representatives; in the adjacent case the reading holds from exactly one place of A;
  - 60: the closing rows of A.3 (type Y: cons ++-++-, -++-++; alt ++-++-, +-++-+, -++-++; pair +-+++-, -++++-,
    -+++-+, --++--; type X: D = {3,4} ++-++-, D = {2,5} -++--+) lie in the five cases, whose sets (12, 24, 96, 48, 48)
    are invariant under the 48 symmetries and are their saturations;
  - 20: for the representatives P = {1,2,3}, {1,3,5}, {1,2,4} the zero lists of A.2 (6 + 10, 10 + 10, 4 + 8 sign
    vectors for I + Gc, recomputed here from the class sums) equal the case sets of Rule 13.4.6 on that P; the one-class
    case is Lemma 20.2; the case sets are invariant under the dihedral group and have 18, 40, 96 and 144 pairs.
Correction (24 December 2026): the first run of this program failed at one check: it took the type-51
representatives of Theorem 9 (c) with the minus sign at distance 1 and 2 from the odd place p, where the theorem
says 2 and 3; the saturation check caught it, and the representatives were corrected before any statement was
drawn from the run.
READING, open (may or may not be physics in terms of our current understanding): none.
"""
import sys, os, itertools, collections
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import section_13_4_rules_13_4_6_to_13_4_9_the_closing_rules_in_the_original_momenta as R3

SIGNS = list(itertools.product((1, -1), repeat=6))
HEX = {frozenset((k, (k + 1) % 6)) for k in range(6)}


def prod(v):
    p = 1
    for x in v:
        p *= x
    return p


def sv(s):
    return ''.join('+' if x > 0 else '-' for x in s)


def tail(s):
    o, e = sum(s[k] < 0 for k in (0, 2, 4)) % 2, sum(s[k] < 0 for k in (1, 3, 5)) % 2
    return {(0, 0): 'I', (1, 0): 'Ga', (0, 1): 'Gb', (1, 1): 'Gc'}[(o, e)]


def E(X):
    return sum(1 for p in itertools.combinations(sorted(X), 2) if frozenset(p) in HEX)


DIH = [(r, f) for r in range(6) for f in (False, True)]


def move(j, S, r, f, c, J):
    jj, SS = [None] * 6, [None] * 6
    for k in range(6):
        k2 = ((-k if f else k) + r) % 6
        jj[k2] = (j[k] + c) % J
        SS[k2] = S[k]
    return tuple(jj), tuple(SS)


def case_sets(rule, J, distinct=False):
    sets = collections.defaultdict(set)
    js = itertools.permutations(range(J)) if distinct else itertools.product(range(J), repeat=6)
    for j in js:
        for S in SIGNS:
            lab = rule(j, S)
            if lab:
                sets[lab].add((tuple(j), S))
    return sets


def invariant(cs, J, shifts):
    for (j, S) in cs:
        for r, f in DIH:
            for c in (range(J) if shifts else (0,)):
                if move(j, S, r, f, c, J) not in cs:
                    return False
    return True


def saturation(reps, J, shifts):
    out = set()
    for j, S in reps:
        for r, f in DIH:
            for c in (range(J) if shifts else (0,)):
                out.add(move(j, S, r, f, c, J))
    return out


def main():
    out = []; ok = True
    # ---------------------------------------------------------------- 84
    j2d = {j: (3 * pow(5, j, 7)) % 7 for j in range(6)}
    d2j = {v: k for k, v in j2d.items()}
    ok &= [j2d[j] for j in range(6)] == [3, 1, 5, 4, 6, 2] and all(j2d[(j + 3) % 6] == (-j2d[j]) % 7 for j in range(6))
    out.append("84: j -> d = 3*5^j mod 7: %s; d(j+3) = -d(j)" % [j2d[j] for j in range(6)])
    reps84 = [('132645', '++++++', '84: (i) progression, S all +'), ('132645', '------', '84: (i) progression, S all -'),
              ('124356', '--++--', '84: (ii) steps 2 and 4'), ('125643', '+--+--', '84: (ii) steps 4 and odd'),
              ('123546', '-+++--', '84: (iii) edge and steps 4 and odd')]
    cs84 = case_sets(R3.rule84, 6, distinct=True)
    sizes = {'84: (i) progression, S all +': 12, '84: (i) progression, S all -': 12, '84: (ii) steps 2 and 4': 36,
             '84: (ii) steps 4 and odd': 36, '84: (iii) edge and steps 4 and odd': 72}
    for dn, sn, lab in reps84:
        j = tuple(d2j[int(c)] for c in dn)
        S = tuple(1 if c == '+' else -1 for c in sn)
        got = R3.rule84(j, S)
        orb = saturation([(j, S)], 6, True)
        ok &= got == lab and len(cs84[lab]) == sizes[lab] and invariant(cs84[lab], 6, True) and orb == cs84[lab]
        out.append("  %s %s -> j = %s, S = %s: %s; case set %d pairs, invariant, equal to the orbit: %s"
                   % (dn, sn, j, sn, got, len(cs84[lab]), orb == cs84[lab]))
    ok &= set(cs84) == set(sizes)
    # the entry steps of the AEE pairings
    steps = collections.Counter()
    for j in itertools.permutations(range(6)):
        pairs = collections.defaultdict(list)
        for k in range(6):
            pairs[j[k] % 3].append(k)
        pl = [tuple(v) for v in pairs.values()]
        ds = sorted(R3.dist(*p) for p in pl)
        if ds == [1, 1, 3]:
            a = [p for p in pl if R3.dist(*p) == 3][0][0]
            t1, t2 = (j[(a + 1) % 6] - j[a]) % 6, (j[(a + 5) % 6] - j[a]) % 6
            steps[tuple(sorted((t1, t2)))] += 1
    ok &= steps == {(1, 2): 36, (1, 5): 36, (2, 4): 36, (4, 5): 36}
    out.append("  AEE pairings by entry steps {t1, t2}: %s" % dict(steps))
    # ---------------------------------------------------------------- 36
    cs36 = case_sets(R3.rule36, 3)
    out.append("36: case labels and sizes: %s" % {k: len(v) for k, v in sorted(cs36.items())})
    T = lambda t: tuple((-x) % 3 for x in t)          # j = -t
    st = lambda txt: tuple(1 if c == '+' else -1 for c in txt)
    reps36 = []
    for t in ((0, 0, 1, 1, 2, 2), (0, 1, 0, 2, 1, 2), (0, 1, 2, 0, 1, 2)):
        for s in ('++++++', '------'):
            reps36.append((T(t), st(s), 'a'))
    reps36.append((T((0, 0, 1, 2, 1, 2)), st('+--+++'), 'b'))
    reps36.append((T((0, 0, 1, 2, 2, 1)), st('-+++++'), 'c222'))
    reps36.append((T((0, 0, 1, 2, 1, 2)), st('+++-++'), 'c222'))
    reps36.append((T((0, 0, 0, 0, 2, 0)), st('-+++++'), 'c51'))     # odd place p = 5, the minus sign at distance 2
    reps36.append((T((0, 0, 0, 0, 2, 0)), st('+-++++'), 'c51'))     # and at distance 3
    for t in ((0, 1, 2, 0, 1, 2), (0, 0, 1, 1, 2, 2), (0, 1, 1, 2, 2, 0)):
        for s in ('-+-+-+', '+-+-+-'):
            reps36.append((T(t), st(s), 'd'))
    labs = collections.defaultdict(list)
    for j, S, kind in reps36:
        labs[kind].append(R3.rule36(j, S))
    out.append("  representatives of Theorem 9 (translated by j = -t) fall in: %s"
               % {k: sorted(set(map(str, v))) for k, v in labs.items()})
    ok &= all(None not in v for v in labs.values())
    for lab, cs in cs36.items():
        reps = [(j, S) for j, S, kind in reps36 if R3.rule36(j, S) == lab]
        sat = saturation(reps, 3, True)
        inv = invariant(cs, 3, True)
        ok &= inv and sat == cs
        out.append("  %s: %d pairs, invariant %s, saturation of its representatives %s" % (lab, len(cs), inv, sat == cs))
    # the adjacent case: the reading holds from exactly one place of A
    adj_lab = [k for k in cs36 if 'adjacent' in k]
    exact_one = True
    for j, S in cs36[adj_lab[0]]:
        minus = [k for k in range(6) if S[k] < 0]
        good = 0
        for a, b in ((minus[0], minus[1]), (minus[1], minus[0])):
            dd = (a - b) % 6
            seq = [(j[(a + dd * i) % 6] - j[a]) % 3 for i in range(6)]
            good += seq == [0, 0, 1, 2, 1, 2]
        exact_one &= good == 1
    ok &= exact_one and len(adj_lab) == 1
    out.append("  adjacent case: the reading holds from exactly one place of A on all %d pairs: %s"
               % (len(cs36[adj_lab[0]]), exact_one))
    # ---------------------------------------------------------------- 60
    cs60 = case_sets(R3.rule60, 4)
    out.append("60: case labels and sizes: %s" % {k: len(v) for k, v in sorted(cs60.items())})
    reps60 = []
    for P, ss in (((0, 1, 2), ('++-++-', '-++-++')), ((0, 2, 4), ('++-++-', '+-++-+', '-++-++')),
                  ((0, 1, 3), ('+-+++-', '-++++-', '-+++-+', '--++--'))):
        j = tuple(0 if k in P else 2 for k in range(6))
        reps60 += [(j, st(x)) for x in ss]
    for D, x in (((2, 3), '++-++-'), ((1, 4), '-++--+')):
        j = tuple(3 if k == 0 else (1 if k in D else 0) for k in range(6))
        reps60.append((j, st(x)))
    ok &= all(R3.rule60(j, S) for j, S in reps60)
    for lab, cs in cs60.items():
        reps = [(j, S) for j, S in reps60 if R3.rule60(j, S) == lab]
        sat = saturation(reps, 4, True)
        inv = invariant(cs, 4, True)
        ok &= inv and sat == cs
        out.append("  %s: %d pairs, %d representatives from A.3, invariant %s, saturation %s"
                   % (lab, len(cs), len(reps), inv, sat == cs))
    ok &= sum(len(v) for v in cs60.values()) == 228
    # ---------------------------------------------------------------- 20
    cs20 = case_sets(R3.rule20, 2)
    out.append("20: case labels and sizes: %s" % {k: len(v) for k, v in sorted(cs20.items())})
    for lab, cs in cs20.items():
        ok &= invariant(cs, 2, False)
    ok &= sum(len(v) for v in cs20.values()) == 298
    for name, P in (('consecutive', (0, 1, 2)), ('alternate', (0, 2, 4)), ('pair', (0, 1, 3))):
        j = tuple(0 if k in P else 1 for k in range(6))
        ZI, ZG = set(), set()
        for s in SIGNS:
            if tail(s) not in ('I', 'Gc'):
                continue
            R = collections.Counter()
            for J in itertools.product((0, 1), repeat=6):
                X = [k for k in range(6) if J[k]]
                a = sum(1 for k in X if k in P); b = len(X) - a
                R[(a, b)] += (-1) ** E(X) * prod(s[k] for k in X)
            W1 = 1 + R[(1, 2)] + R[(3, 1)]
            W2 = R[(1, 1)] + R[(1, 0)] + R[(3, 0)]
            f, g = W1 - W2, W1 + W2
            if tail(s) == 'I' and f == 0:
                ZI.add(s)
            if tail(s) == 'Gc' and f * g == 0:
                ZG.add(s)
        rule_set = {s for s in SIGNS if R3.rule20(j, s)}
        ok &= rule_set == ZI | ZG
        out.append("  P = %s (%s): zeros of A.2: I %d, Gc %d; equal to the rule's case set on this P: %s"
                   % ([k + 1 for k in P], name, len(ZI), len(ZG), rule_set == ZI | ZG))
        ok &= (len(ZI), len(ZG)) == {'consecutive': (6, 10), 'alternate': (10, 10), 'pair': (4, 8)}[name]
    # the one-class words: Lemma 20.2
    for jj in ((0,) * 6, (1,) * 6):
        rs = {s for s in SIGNS if R3.rule20(jj, s)}
        l202 = {s for s in SIGNS if sum(x < 0 for x in s) == 2 and
                (([k for k in range(6) if s[k] < 0][1] - [k for k in range(6) if s[k] < 0][0]) % 2 == 0 and tail(s) == 'I'
                 or ([k for k in range(6) if s[k] < 0][1] - [k for k in range(6) if s[k] < 0][0]) == 3)}
        ok &= rs == l202
    out.append("  one class: the rule's case equals Lemma 20.2 (two minus signs of the same parity, tail I, or opposite,"
               " tail Gc)")
    out.append("all checks passed" if ok else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
