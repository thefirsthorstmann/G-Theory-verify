"""section_13_4_proposition_13_4_17_the_dictionary_at_the_prime_5.py -- level 20 read with the dictionary of Lemma 13.4.5(ii),
the dictionary at the primes, taken at p = 5 with the half system H_5 = {1, 2}: there every scaling u = 1 (mod 4)
fixes the sign vector and multiplies the classes by u, so 13 and 17 act as the shift does at 36, 60 and 84, while
the reflections of the hexagon act on that sign vector with a twist (24 December 2026;
Proposition 13.4.17: whether a scaling of the momenta acts on the pair as the shift does at 36, 60 and 84;
written after section_13_4_proposition_13_4_17_the_scalings_of_the_momenta.py, which
answers for the pair (j, S) of Lemma 13.4.5(i), when the dictionary at the primes was seen to apply at 5 as well).

Builds on section_13_4_rules_13_4_6_to_13_4_9_the_closing_rules_in_the_original_momenta.py in this folder (the dictionary of Lemma 13.4.5(i) and Rule
13.4.6) and on the recorded closing list at 20 (data/closing_words/closing_words_at_020.txt), read as data.  The dictionary at 5: c_k in H_5 = {1, 2}
with c_k = +-m_k (mod 5), sgn(x) = +1 exactly when x mod 5 is in H_5, e_k = sgn(m_(k+1)/m_k), and
S2_k = -chi_k e_(k-1) e_k.

Pinned, all exact, on all 262,144 tuples and the 4,096 pairs:
  - each pair (c, S2) is the image of exactly 64 tuples, and the closing tuples map onto 298 pairs;
  - S2_k = S_k phi_k with phi_k = sgn(h_k/h_(k-1)) sgn(h_(k+1)/h_k), h the representatives in H_5 of Lemma
    13.4.5(i); sgn(h_k/h_(k-1)) = -1 exactly when the class goes from 2 at the place k-1 to 1 at the place k; phi
    depends on the classes at three consecutive places;
  - every unit u = 1 (mod 4) fixes S2 and multiplies the classes by u: 9 fixes the pair, 13 and 17 exchange the
    classes 1 and 2 with S2 fixed, the plain shift, and they keep the closing pairs;
  - the rotations act on S2 by permuting it; the reflection k -> -k does not (it keeps the closing pairs only with
    the twist sgn(x) sgn(1/x) = -1 at the edges between the two classes, which is checked), while on the pair
    (j, S) of Lemma 13.4.5(i) the reflections permute S and the scalings 13 and 17 twist it;
  - the closing pairs form 27 orbits under the rotations, the twisted reflections and the plain shift, as under
    the dihedral group and the twisted shift on (j, S).
READING, open (may or may not be physics in terms of our current understanding): none; these are statements about
a finite group action and a recorded list.
"""
import sys, os, itertools, collections
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import section_13_4_rules_13_4_6_to_13_4_9_the_closing_rules_in_the_original_momenta as C

N = 20
H5 = (1, 2)


def sgn(x):
    return 1 if x % 5 in H5 else -1


def inv5(x):
    return pow(x % 5, -1, 5)


def prime_dictionary(m):
    chi = [1 if (5 * x) % 4 == 1 else -1 for x in m]
    c = tuple(x % 5 if x % 5 in H5 else (-x) % 5 for x in m)
    e = [sgn(m[(k + 1) % 6] * inv5(m[k])) for k in range(6)]
    S2 = tuple(-chi[k] * e[(k - 1) % 6] * e[k] for k in range(6))
    return c, S2


def main():
    out = []
    ok = True
    U = C.units(N)
    rec = set()
    with open(os.path.join(C.ARCH, "closing_words_at_020.txt")) as f:
        for line in f:
            if line.strip():
                rec.add(tuple(int(x) for x in line.split()))
    tuples = list(itertools.product(U, repeat=6))
    P2 = {m: prime_dictionary(m) for m in tuples}
    P1 = {m: C.dictionary(m, N) for m in tuples}
    fib = collections.Counter(P2.values())
    ok &= len(fib) == 4096 and set(fib.values()) == {64}
    cp2 = set(P2[m] for m in rec)
    # closing is a property of pairs: no pair has both closing and non-closing preimages
    mixed = sum(1 for m in tuples if (P2[m] in cp2) != (m in rec))
    ok &= len(cp2) == 298 and mixed == 0
    out.append("the dictionary at 5: 4,096 pairs (c, S2), each the image of %s tuples; the closing tuples map onto %d"
               " pairs, and closing is a property of the pair (exceptions: %d)" % (sorted(set(fib.values())), len(cp2),
                                                                                  mixed))
    # relation to Lemma 13.4.5(i)
    bad = 0
    for m in tuples:
        (j, S), (c, S2) = P1[m], P2[m]
        h = [x % 5 if x % 5 in H5 else (-x) % 5 for x in m]
        phi = [sgn(h[k] * inv5(h[(k - 1) % 6])) * sgn(h[(k + 1) % 6] * inv5(h[k])) for k in range(6)]
        bad += S2 != tuple(S[k] * phi[k] for k in range(6))
        bad += tuple(0 if x == 1 else 1 for x in c) != j
    ok &= bad == 0
    ok &= [sgn(b * inv5(a)) for a, b in ((1, 1), (1, 2), (2, 1), (2, 2))] == [1, 1, -1, 1]
    out.append("  S2_k = S_k sgn(h_k/h_(k-1)) sgn(h_(k+1)/h_k) and c = 2^j: exceptions %d; sgn(h_k/h_(k-1)) = -1 only"
               " for the classes (2, 1) at (k-1, k)" % bad)
    # scalings
    for u in U:
        if u % 4 != 1:
            continue
        func = True; act = {}
        for m in tuples:
            p = P2[m]; q = P2[tuple((u * x) % N for x in m)]
            if p in act and act[p] != q:
                func = False
            act[p] = q
        plain = all(q[1] == p[1] and q[0] == tuple((u * x) % 5 if (u * x) % 5 in H5 else (-u * x) % 5 for x in p[0])
                    for p, q in act.items())
        keeps = all((act[p] in cp2) == (p in cp2) for p in act)
        out.append("  u = %2d: a map of pairs %s; fixes S2 and multiplies the classes by u: %s; keeps the closing pairs:"
                   " %s" % (u, func, plain, keeps))
        ok &= func and plain and keeps
    # rotations and reflections on (c, S2)
    def perm(p, idx):
        c, S2 = p
        cc = [None] * 6; SS = [None] * 6
        for k in range(6):
            cc[idx[k]] = c[k]; SS[idx[k]] = S2[k]
        return tuple(cc), tuple(SS)
    rot_ok = all(all((perm(p, [(k + r) % 6 for k in range(6)]) in cp2) == (p in cp2) for p in fib) for r in range(6))
    refl_idx = [(-k) % 6 for k in range(6)]
    refl_plain = all((perm(p, refl_idx) in cp2) == (p in cp2) for p in fib)
    # the reflection on tuples, read in the dictionary: compare with the twisted permutation
    def refl_tw(p):
        c, S2 = p
        # under k -> -k the ratio across the edge {k, k+1} is inverted; sgn(1/x) = -sgn(x) exactly when x = +-2,
        # that is when the edge joins the two classes
        t = [(-1) if c[k] != c[(k + 1) % 6] else 1 for k in range(6)]          # twist of e_k at the edge {k, k+1}
        S3 = tuple(S2[k] * t[(k - 1) % 6] * t[k] for k in range(6))
        return perm((c, S3), refl_idx)
    tw_bad = 0
    for m in tuples:
        mm = tuple(m[(-k) % 6] for k in range(6))
        tw_bad += P2[mm] != refl_tw(P2[m])
    refl_tw_ok = all((refl_tw(p) in cp2) == (p in cp2) for p in fib)
    out.append("  rotations permute S2 and keep the closing pairs: %s; the plain reflection keeps them: %s; the"
               " reflection with the twist at the edges between the classes is the reflection of the tuples"
               " (exceptions on all 262,144 tuples: %d) and keeps them: %s" % (rot_ok, refl_plain, tw_bad, refl_tw_ok))
    ok &= rot_ok and not refl_plain and tw_bad == 0 and refl_tw_ok

    def shift(p):
        return tuple(3 - x for x in p[0]), p[1]
    seen = set(); sizes = []
    for p in sorted(cp2):
        if p in seen:
            continue
        orb = {p}; stack = [p]
        while stack:
            x = stack.pop()
            nb = [perm(x, [(k + r) % 6 for k in range(6)]) for r in range(6)] + [refl_tw(x), shift(x)]
            for y in nb:
                if y not in orb:
                    orb.add(y); stack.append(y)
        seen |= orb; sizes.append(len(orb))
    out.append("  orbits of the closing pairs under the rotations, the twisted reflection and the plain shift: %d %s"
               % (len(sizes), sorted(sizes)))
    ok &= len(sizes) == 27 and sum(sizes) == 298
    out.append("")
    out.append("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
