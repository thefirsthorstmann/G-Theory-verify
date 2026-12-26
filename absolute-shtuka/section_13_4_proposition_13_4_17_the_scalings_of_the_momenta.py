"""section_13_4_proposition_13_4_17_the_scalings_of_the_momenta.py -- level 20: no scaling of the momenta acts on the
pairs (j, S) as the shift does at 36, 60 and 84; the scalings 13 and 17 act as a twisted shift, which preserves the
closing set and every case of Rule 13.4.6 (24 December 2026). The program decides, with a proof, whether a
scaling of the momenta acts on (j, S) as the shift does at 36, 60 and 84 (Proposition 13.4.17).

Builds on section_13_4_rules_13_4_6_to_13_4_9_the_closing_rules_in_the_original_momenta.py in this folder (the dictionary m -> (j, S) of Lemma 13.4.5(i),
and the rule at 20, Rule 13.4.6); the recorded closing list at 20
(data/closing_words/closing_words_at_020.txt) is read as data.
At n = 5: j_k = 0 when m_k = +-1 and 1 when m_k = +-2 (mod 5); nu_k = +1 exactly when m_k = 1 or 2 (mod 5);
chi_k = +1 exactly when 5 m_k = 1 (mod 4); S_k = -chi_k nu_(k-1) nu_(k+1).

Pinned, all exact:
  - on all 262,144 tuples, each of the eight units u of Z/20 acts on the 4,096 pairs (j, S) as a map of pairs:
    u = 1, 9 fix (j, S); u = 13, 17 (u = +-2 mod 5, u = 1 mod 4) send (j, S) to (j + 1, S'), with
    S'_k = q_(k-1) q_(k+1) S_k and q_k = -1 at the places of class 1, +1 at those of class 0; u = 11, 19 send S to
    -S; u = 3, 7 send (j, S) to (j + 1, -S'); the four units u = 3 mod 4 exchange the tails I and Gc, Ga and Gb;
  - the twisted shift fixes S on 256 of the 4,096 pairs, those whose class-1 places are none, all, the odd or the
    even places, so neither 13 nor 17 acts as j -> j + 1 with S fixed;
  - the units u = 1 mod 4 keep all 19,072 recorded closing tuples closing; the units u = 3 mod 4 keep 13,312, and
    the recorded closing tuples number 7,424 = 16 x 464 with tail I and 11,648 = 16 x 728 with tail Gc;
  - per residue: with u = 2 mod n and u = 1 mod 4, nu(u m) = -nu(m) for every unit m modulo n at n = 9, 15 and 21
    (nu read modulo 3), so the shift fixes S there; at n = 5 the ratio nu(2m)/nu(m) is +1 at m = +-1 and -1 at
    m = +-2;
  - no odd function nu on (Z/5)^x (nu(-m) = -nu(m), four functions) has nu(u m) = e nu(m) for u = 2 or 3 and a sign
    e; and no change of representatives, nu' = nu f(j) with f a sign on the two classes (four functions), makes
    the scaling by 17 fix S' (checked on all 4,096 pairs);
  - Rule 13.4.6 (rule20) is invariant under the twisted shift, and the twisted shift maps each of its six cases to
    itself; the plain shift (j + 1, S) does not preserve it;
  - the 298 closing pairs form 32 orbits under the dihedral group and 27 under the dihedral group with the twisted
    shift.
READING, open (may or may not be physics in terms of our current understanding): none; these are statements about
a finite group action and a recorded list.
"""
import sys, os, itertools, collections
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import section_13_4_rules_13_4_6_to_13_4_9_the_closing_rules_in_the_original_momenta as C

N = 20


def twisted(j, S):
    q = [(-1) ** j[k] for k in range(6)]
    return tuple((x + 1) % 2 for x in j), tuple(S[k] * q[(k - 1) % 6] * q[(k + 1) % 6] for k in range(6))


def dihedral_images(j, S):
    out = []
    for r in range(6):
        for f in (False, True):
            jj = [None] * 6; SS = [None] * 6
            for k in range(6):
                k2 = ((-k if f else k) + r) % 6
                jj[k2] = j[k]; SS[k2] = S[k]
            out.append((tuple(jj), tuple(SS)))
    return out


def tail_of_m(m):
    chi = [1 if (5 * x) % 4 == 1 else -1 for x in m]
    O, E = chi[0] * chi[2] * chi[4], chi[1] * chi[3] * chi[5]
    return {(-1, -1): 'I', (1, -1): 'Ga', (-1, 1): 'Gb', (1, 1): 'Gc'}[(O, E)]


def nu(m, n):
    if n == 5:
        return 1 if m % 5 in (1, 2) else -1
    return 1 if m % 3 == 1 else -1


def main():
    out = []
    ok = True
    U = C.units(N)
    ok &= U == [1, 3, 7, 9, 11, 13, 17, 19]
    rec = set()
    with open(os.path.join(C.ARCH, "closing_words_at_020.txt")) as f:
        for line in f:
            if line.strip():
                rec.add(tuple(int(x) for x in line.split()))
    ok &= len(rec) == 19072
    tuples = list(itertools.product(U, repeat=6))
    pair = {m: C.dictionary(m, N) for m in tuples}
    ok &= len(tuples) == 262144
    out.append("level 20: %d tuples, %d pairs (j, S), %d recorded closing tuples" % (len(tuples), len(set(pair.values())),
                                                                               len(rec)))
    kinds = {}
    for u in U:
        act = {}
        func = True
        for m in tuples:
            p = pair[m]; q = pair[tuple((u * x) % N for x in m)]
            if p in act and act[p] != q:
                func = False
            act[p] = q
        desc = collections.Counter(); fixS = 0; tails = set()
        for (j, S), (j2, S2) in act.items():
            shift = all((j2[k] - j[k]) % 2 == 1 for k in range(6))
            same = j2 == j
            tw = twisted(j, S)[1]
            if S2 == S:
                d = 'S'
            elif S2 == tw:
                d = "S'"
            elif S2 == tuple(-x for x in S):
                d = '-S'
            elif S2 == tuple(-x for x in tw):
                d = "-S'"
            else:
                d = 'other'
            # for the pairs where S' = S the labels coincide; record the label for the generic pair
            desc[('j+1' if shift else ('j' if same else 'other'), d)] += 1
            fixS += S2 == S
            tails.add((C.tail_of_S(S), C.tail_of_S(S2)))
        kept = sum(1 for m in rec if tuple((u * x) % N for x in m) in rec)
        top = desc.most_common(1)[0][0]
        kinds[u] = (top, fixS, kept)
        out.append("  u = %2d (%d mod 5, %d mod 4): a map of pairs: %s; (j, S) -> %s on %d of 4096 pairs; fixes S on %d;"
                   " tails %s; closing tuples kept closing: %d"
                   % (u, u % 5, u % 4, func, top, desc[top], fixS,
                      'kept' if all(a == b for a, b in tails) else 'I<->Gc, Ga<->Gb', kept))
        ok &= func
    ok &= kinds[1] == (('j', 'S'), 4096, 19072) and kinds[9] == (('j', 'S'), 4096, 19072)
    ok &= kinds[13] == (('j+1', "S'"), 256, 19072) and kinds[17] == (('j+1', "S'"), 256, 19072)
    ok &= kinds[11][0] == ('j', '-S') and kinds[19][0] == ('j', '-S')
    ok &= kinds[3][0] == ('j+1', "-S'") and kinds[7][0] == ('j+1', "-S'")
    ok &= all(kinds[u][2] == 13312 for u in (3, 7, 11, 19))
    # the pairs with S' = S: class-1 places none, all, odd or even
    fixed_j = set()
    for j in itertools.product((0, 1), repeat=6):
        if twisted(j, (1,) * 6)[1] == (1,) * 6:
            fixed_j.add(j)
    ok &= fixed_j == {(0,) * 6, (1,) * 6, (1, 0, 1, 0, 1, 0), (0, 1, 0, 1, 0, 1)}
    out.append("  the twisted shift fixes S exactly when the class-1 places are none, all, the odd or the even places:"
               " %s" % (len(fixed_j) == 4))
    bytail = collections.Counter(tail_of_m(m) for m in rec)
    out.append("  recorded closing tuples by tail: %s" % dict(sorted(bytail.items())))
    ok &= bytail == {'I': 7424, 'Gc': 11648} and 7424 == 16 * 464 and 11648 == 16 * 728
    # per residue at n = 5, 9, 15, 21
    for n in (5, 9, 15, 21):
        Nn = 4 * n
        u = [x for x in range(Nn) if x % n == 2 % n and x % 4 == 1][0]
        ratios = {m: nu(u * m, n) * nu(m, n) for m in range(1, n) if C.gcd(m, n) == 1}
        out.append("  n = %2d, u = %2d: nu(u m)/nu(m) over the units m mod n takes the values %s"
                   % (n, u, sorted(set(ratios.values()))))
        if n == 5:
            ok &= ratios == {1: 1, 4: 1, 2: -1, 3: -1}
        else:
            ok &= set(ratios.values()) == {-1}
    # no odd eigenfunction at 5
    found = 0
    for v in itertools.product((1, -1), repeat=2):
        f = {1: v[0], 4: -v[0], 2: v[1], 3: -v[1]}
        for uu in (2, 3):
            for e in (1, -1):
                found += all(f[(uu * m) % 5] == e * f[m] for m in (1, 2, 3, 4))
    out.append("  odd functions nu on (Z/5)^x with nu(u m) = e nu(m), u = 2 or 3: %d" % found)
    ok &= found == 0
    # no change of representatives makes 17 fix S'
    pairs = [(j, S) for j in itertools.product((0, 1), repeat=6) for S in itertools.product((1, -1), repeat=6)]
    good_f = 0
    for fv in itertools.product((1, -1), repeat=2):
        def renorm(j, S):
            return tuple(S[k] * fv[j[(k - 1) % 6]] * fv[j[(k + 1) % 6]] for k in range(6))
        if all(renorm(*twisted(j, S)) == renorm(j, S) for j, S in pairs):
            good_f += 1
    out.append("  changes of representatives f on the two classes that make the scaling by 17 fix S': %d of 4" % good_f)
    ok &= good_f == 0
    # Rule 13.4.6 and the twisted shift
    closing = {p: C.rule20(*p) for p in pairs}
    cp = set(p for p in pairs if closing[p])
    inv = all(closing[twisted(*p)] == closing[p] for p in pairs)
    plain = all((((tuple((x + 1) % 2 for x in p[0]), p[1])) in cp) == (p in cp) for p in pairs)
    out.append("  Rule 13.4.6: %d closing pairs; the twisted shift maps each case to itself: %s; the plain shift"
               " preserves the rule: %s" % (len(cp), inv, plain))
    ok &= len(cp) == 298 and inv and not plain
    # the rule's pairs are the image of the recorded list
    img = set(pair[m] for m in rec)
    ok &= img == cp
    out.append("  the image of the recorded list under m -> (j, S) is the rule's set: %s" % (img == cp))

    def orbits(with_tw):
        seen = set(); sizes = []
        for p in sorted(cp):
            if p in seen:
                continue
            orb = {p}; stack = [p]
            while stack:
                x = stack.pop()
                for y in dihedral_images(*x) + ([twisted(*x)] if with_tw else []):
                    if y not in orb:
                        orb.add(y); stack.append(y)
            seen |= orb; sizes.append(len(orb))
        return sorted(sizes)
    o1, o2 = orbits(False), orbits(True)
    out.append("  orbits of the closing pairs: %d under the dihedral group %s; %d with the twisted shift %s"
               % (len(o1), o1, len(o2), o2))
    ok &= len(o1) == 32 and len(o2) == 27 and sum(o1) == sum(o2) == 298
    out.append("")
    out.append("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
