"""section_13_4_necessity_at_68_the_class_sets_of_the_written_proof.py -- level 68 (p = 17): the exact class sets that the written proof of Theorem N.7 uses.

Written 24 December 2026.  Run: python3 section_13_4_necessity_at_68_the_class_sets_of_the_written_proof.py > outputs/section_13_4_necessity_at_68_the_class_sets_of_the_written_proof.out.txt
Builds on section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums.py.  This program tests exactly the
classes the proof uses, on every placement of each type (not only orbit representatives).

Pinned, all exact:
  - type {1,1,1,4,4,4}, tail Gc: no sign datum has M(13) = chi(13) y and M(7) = chi(7) y for any y in {1, -1, 3, -3},
    the classes (1,0) and (0,1) of the proof (the profile of Gc is built into the sign data);
  - type {1,1,1,2,2,8}, tails I and Gc: no sign datum meets the pattern on the six classes c = 15 - 2m,
    m = 0, 1, 2, 5, 6, 7, that is c = 15, 13, 11, 5, 3, 1 (target 1 for tail I, chi(c) for tail Gc, as forced by
    the class of the empty set);
  - type {1,1,1,2,2,8}: with only the classes m = 0, 7, 1, 6 (c = 15, 1, 13, 3) imposed, the survivors have
    |R n ends| in {0, 2} for tail I and = 1 for tail Gc, as the proof states.
"""
import sys, os, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums import ALPHAS, classsums, chi

p = 17
bad_gc = 0
for t in set(itertools.permutations((1, 1, 1, 4, 4, 4))):
    for al in ALPHAS['Gc']:
        N = classsums(t, al, p)
        for y in (1, -1, 3, -3):
            if N[13] == chi(13, p) * y and N[7] == chi(7, p) * y:
                bad_gc += 1
print('type (1,1,1,4,4,4), tail Gc: (placement, alpha, y) passing the classes 13 and 7:', bad_gc)

used = [15, 13, 11, 5, 3, 1]
bad = {'I': 0, 'Gc': 0}
ends_ok = {'I': True, 'Gc': True}
first = {'I': 0, 'Gc': 0}
for t in set(itertools.permutations((1, 1, 1, 2, 2, 8))):
    z = t.index(8)
    ends = {(z - 1) % 6, (z + 1) % 6}
    R = {k for k in range(6) if t[k] == 1}
    nends = len(R & ends)
    for tail in ('I', 'Gc'):
        for al in ALPHAS[tail]:
            N = classsums(t, al, p)
            tg = (lambda c: 1) if tail == 'I' else (lambda c: chi(c, p))
            if all(N[c] == tg(c) for c in used):
                bad[tail] += 1
            if all(N[c] == tg(c) for c in (15, 1, 13, 3)):
                first[tail] += 1
                if tail == 'I' and nends not in (0, 2):
                    ends_ok['I'] = False
                if tail == 'Gc' and nends != 1:
                    ends_ok['Gc'] = False
print('type (1,1,1,2,2,8): sign data passing the classes 15, 13, 11, 5, 3, 1:', bad)
print('type (1,1,1,2,2,8): sign data passing the classes 15, 1, 13, 3:', first, '; |R n ends| as the proof states:', ends_ok)
