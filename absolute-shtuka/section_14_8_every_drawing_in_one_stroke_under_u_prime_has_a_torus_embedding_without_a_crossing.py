"""Proposition F3 (b), by an exhaustive count. For each of the 42 drawings in one stroke under U', every cyclic order of
the four ends at the nine marks in which the drawing's own pairing joins neighbouring ends (4 orders a mark, 4^9 in all;
one of the two reversals is run and the count doubled) is traced, and those with nine faces, genus one, are counted.
Euler: 9 marks - 18 segments + 9 faces = 0. The engine is that of r3."""
import io, contextlib, itertools
with contextlib.redirect_stdout(io.StringIO()):
    import importlib; r3 = importlib.import_module("section_14_8_the_premises_left_out_with_the_polygon_admitted")
T, SIX = r3.T, r3.SIX
def ends(l):
    at = r3.Fig(9, (T, l)).at
    return {m: (2*(m-1), 2*((m-2) % 9)+1, *(h for _, h in sorted(at[m]))) for m in at}          # f, b, nearer, farther
def crossing(o, w):
    """o: cyclic order of (f, b, p, q) as indices 0..3 beginning with 0; the pairing w crosses if f is opposite its mate"""
    return o[2] == {'O': 2, 'C': 1, 'X': 3}[w]
ORD = [(0,)+p for p in itertools.permutations((1, 2, 3))]
tot, res = 0, []
for l in r3.lines_through(SIX):
    for a, b in r3.AB:
        w = r3.sw((T, a), (l, b))
        if r3.Fig(9, (T, l)).curves(w) != 1: continue
        E, choices = ends(l), []
        for m in range(1, 10):
            c = [o for o in ORD if not crossing(o, w[m])]; assert len(c) == 4
            if m == 1: c = [o for o in c if o[1] < o[3]]
            choices.append([[(E[m][o[i]], E[m][o[(i+1) % 4]]) for i in range(4)] for o in c])
        nxt, n9, nmin = [0]*36, 0, 99
        for ch in itertools.product(*choices):
            for q in ch:
                for x, y in q: nxt[x] = y
            seen, f = 0, 0
            for h in range(36):
                if not seen >> h & 1:
                    f += 1
                    while not seen >> h & 1: seen |= 1 << h; h = nxt[h ^ 1]
            assert f <= 9; n9 += f == 9
        tot += 1; res.append((2*n9, l, a+b)); print(l, a+b, "torus embeddings whose own pairing crosses at no mark:", 2*n9, flush=True)
print("drawings", tot, "| with at least one", sum(r[0] > 0 for r in res), "| least", min(res)[0])
