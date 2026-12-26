"""section_13_4_necessity_at_28_44_52_and_68_the_class_conditions_modulo_4.py -- Lemma N.12: the class conditions modulo 4 are affine-linear over F2 in the bits of alpha.

Written 24 December 2026.  Run: python3 section_13_4_necessity_at_28_44_52_and_68_the_class_conditions_modulo_4.py > outputs/section_13_4_necessity_at_28_44_52_and_68_the_class_conditions_modulo_4.out.txt
Builds on section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums.py (class sums M(c), called N(c) there; the hexagon edges; E(x)).

Notation.  alpha_k = (-1)^(b_k) with b_k in F2.  For a flip set S, l(S) = sum_{k in S} b_k + E(S) (mod 2), so that
sgn(S) = (-1)^l(S).  For a class c: K(c) its size, n_c(k) = #{S in c : k in S} (mod 2),
e_c = sum_{S in c} E(S) (mod 2) = sum over the six edges of #{S in c containing the edge} (mod 2), and
L_c = sum_k n_c(k) b_k + e_c (mod 2).

Pinned, all exact (integer arithmetic), on every placement of the listed types and all 64 sign data:
  - M(c) = K(c) - 2 L_c (mod 4) for every class c (Lemma N.12);
  - L_c equals sum_{S in c} l(S) (mod 2), the affine form being its expansion;
  - l(S') = l(S) + sum_k b_k (mod 2) for the complement S' of every S (the parity form of Lemma N.3); this does not
    depend on the placement and is checked once, on all 64 sign data and all 64 flip sets.
Runtime about 30 seconds.
Types: p = 7, u.{1,1,1,1,1,2} and {1,1,2,2,3,3}; p = 11, {1,1,1,3,4,5}; p = 13, {1,...,6};
p = 17, {1,1,1,4,4,4} and {1,1,1,2,2,8}.
"""
import sys, os, itertools, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums import X6, SIG, EDGES, E, val, classsums

TYPES = [(7, (1, 1, 1, 1, 1, 2)), (7, (1, 1, 2, 2, 3, 3)), (11, (1, 1, 1, 3, 4, 5)), (13, (1, 2, 3, 4, 5, 6)),
         (17, (1, 1, 1, 4, 4, 4)), (17, (1, 1, 1, 2, 2, 8))]

# the complement parity does not depend on the placement: check it once, on all 64 sign data and all 64 flip sets
cok = True
for al in SIG:
    b = [0 if v == 1 else 1 for v in al]
    tb = sum(b) % 2
    for x in X6:
        xc = tuple(1 - v for v in x)
        l1 = (sum(b[k] for k in range(6) if x[k]) + E(x)) % 2
        l2 = (sum(b[k] for k in range(6) if xc[k]) + E(xc)) % 2
        if l2 != (l1 + tb) % 2:
            cok = False
print('complement parity l(S\') = l(S) + sum b, on 64 x 64 (sign datum, flip set):', cok)

allok = cok
for p, ty in TYPES:
    placements = sorted(set(itertools.permutations(ty)))
    nchecks = 0
    ok = True
    for t in placements:
        cls = collections.defaultdict(list)
        for x in X6:
            cls[val(t, x, p)].append(x)
        K = {c: len(cls[c]) for c in cls}
        n = {c: [sum(x[k] for x in cls[c]) % 2 for k in range(6)] for c in cls}
        e = {c: sum(E(x) for x in cls[c]) % 2 for c in cls}
        for al in SIG:
            b = [0 if v == 1 else 1 for v in al]
            M = classsums(t, al, p)
            for c in cls:
                L = (sum(n[c][k] * b[k] for k in range(6)) + e[c]) % 2
                Ldirect = sum((sum(b[k] for k in range(6) if x[k]) + E(x)) % 2 for x in cls[c]) % 2
                if L != Ldirect or (M[c] - (K[c] - 2 * L)) % 4 != 0:
                    ok = False
                nchecks += 1
    print('p = %2d, type %s: %4d placements x 64 sign data, %6d class checks: Lemma N.12 holds: %s'
          % (p, ty, len(placements), nchecks, ok))
    allok &= ok
print('ALL HOLD:', allok)
