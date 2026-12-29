"""In the first embedding of the figure in the torus (Section 4) the crossed pairing crosses at 3, 4, 5, 6, 9 and the
closed pairing at 1, 2, 7, 8, so every setting with no crossed switch at the first five marks and no closed switch at
the other four crosses at no mark. This program re-derives those pairings from the nine faces printed in Section 4 and
lists the settings among them that are one stroke, with those that fail U'."""
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from section_2_9_the_weight_of_a_crossed_switch_the_polygon_and_the_premises_left_out import strokes, chords
from itertools import product
L, T = (1, 4, 2, 8, 5, 7), (3, 6, 9)
faces = [(1,2,4), (2,3,4), (5,6,7), (5,7,8), (9,6,3), (3,6,5,4), (9,1,4,5,8), (9,3,2,8,7,1), (9,8,2,1,7,6)]
near = {m: {} for m in range(1, 10)}
for f in faces:
    for i, m in enumerate(f): 
        a, b = f[i-1], f[(i+1) % len(f)]; near[m].setdefault(a, set()).add(b); near[m].setdefault(b, set()).add(a)
clean = {}
for m in range(1, 10):
    fa, ba = m % 9+1, (m-2) % 9+1
    n, f = sorted((x for c in chords(L)+chords(T) if m in c for x in c if x != m), key=lambda x: (x-m) % 9)
    opp = {'C': (fa, ba), 'O': (fa, n), 'X': (fa, f)}
    clean[m] = ''.join(s for s, (a, b) in opp.items() if b in near[m][a])      # neighbours around the mark: no crossing
print("pairings that cross at no mark:", clean)
ok = [w for w in product(*(clean[m] for m in range(1, 10))) if len(strokes(9, (T, L), dict(zip(range(1, 10), w)))) == 1]
u = [w for w in ok if len({w[2], w[5], w[8]}) == 1 and len({w[i] for i in (0, 1, 3, 4, 6, 7)}) == 1]
print("one stroke:", len(ok), " meeting U':", [''.join(w) for w in u], " failing U', no closed switch:", [''.join(w) for w in ok if w not in u and 'C' not in w][:6])
