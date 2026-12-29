"""What the fewest crossings leave when one premise is removed, the polygon admitted as the scalar (row 19 proves its
exclusion from links 12, 15, 16 and 17, so it is not available without them). An engine of its own; no other program is read.
Rows 15, 16, 17 (without C, U', P4); row 10 (without S, on 6 to 11 marks); row 11 (without V, on 25 marks, polygons);
row 9 (no vector); row 5 (a line there and back on four marks). Exact, by integers."""
from itertools import permutations, combinations, product
import sys

def chords(l): return [(l[i], l[(i+1) % len(l)]) for i in range(len(l))]
def lines_through(s):
    s = sorted(s)
    return [(s[0],)+p for p in permutations(s[1:]) if p[0] < p[-1]]
def X(ls):
    c = [tuple(sorted(x)) for l in ls for x in chords(l)]
    return sum(a < c2 < b < d or c2 < a < d < b for (a, b), (c2, d) in combinations(c, 2))
def poly(l): return list(l) == sorted(l)              # lines_through writes the polygon in increasing order
class Fig:
    """ends of a segment s are 2s and 2s+1; arc i (0..n-1) runs from mark i+1 to its successor"""
    def __init__(self, n, ls):
        at = {m: [] for m in range(1, n+1)}; s = n
        for l in ls:
            for a, b in chords(l): at[a].append(((b-a) % n, 2*s)); at[b].append(((a-b) % n, 2*s+1)); s += 1
        self.N, self.at, self.n = s, at, n
    def curves(self, w):
        mate = [0]*(2*self.N)
        for m, e in self.at.items():
            f, b = 2*(m-1), 2*((m-2) % self.n)+1
            if not e: P = ((f, b),)
            else:
                (_, p), (_, q) = sorted(e)
                P = {'O': ((f, p), (q, b)), 'C': ((f, b), (p, q)), 'X': ((f, q), (p, b))}[w[m]]
            for x, y in P: mate[x] = y; mate[y] = x
        seen, k = [0]*self.N, 0
        for s in range(self.N):
            if not seen[s]:
                k += 1; h = 2*s
                while not seen[h >> 1]: seen[h >> 1] = 1; h = mate[h ^ 1]
        return k
def sw(*p): return {m: a for s, a in p for m in s}
def maps_keeping(n, vec):
    ch = {frozenset(c) for c in chords(vec)}
    G = [{m: (m+k-1) % n+1 for m in range(1, n+1)} for k in range(n)]+[{m: (k-m-1) % n+1 for m in range(1, n+1)} for k in range(n)]
    return [g for g in G if {frozenset((g[a], g[b])) for a, b in chords(vec)} == ch]
def orbits(S, G):
    S, o = set(S), []
    while S: x = frozenset(g[min(S)] for g in G); o.append(x); S -= x
    return o
def show(name, r):
    for lab, q in (("polygon admitted", r), ("polygon excluded", [z for z in r if not z[-1]])):
        if q:
            m = min(z[0] for z in q); w = sorted({z[1:-1] for z in q if z[0] == m}); print("  ", name, "|", lab, "| least", m, "|", len(w), w[:12])
        else: print("  ", name, "|", lab, "| none")
T, SIX = (3, 6, 9), (1, 2, 4, 5, 7, 8); AB = list(product('OCX', repeat=2))
extra = lambda a, b, v, l: len(v)*(a == 'X')+len(l)*(b == 'X')

def rows_15_to_17():
    print("ROWS 15 TO 17, nine marks, triangle 3-6-9")
    r = [(X((T, l))+extra(a, b, T, l), l, a+b, poly(l)) for k in range(3, 7) for s in combinations(SIX, k) for l in lines_through(s) for F in [Fig(9, (T, l))] for a, b in AB if F.curves(sw((T, a), (l, b))) == 1]
    show("without C ", r)
    r = [(X((T, l))+extra(a, b, T, l), l, a+b, Fig(9, (T, l)).curves(sw((T, a), (l, b))), poly(l)) for l in lines_through(SIX) for a, b in AB]
    show("without P4", r)
    for want in (True, False):
        c = [l for l in lines_through(SIX) if poly(l) == want]; m = min(X((T, l)) for l in c); res = {}
        for l in c:                                        # a crossed switch only adds, so the least is sought with none
            if X((T, l)) == m:
                F = Fig(9, (T, l)); res[l] = [''.join(w) for w in product('OC', repeat=9) if F.curves(dict(zip(range(1, 10), w))) == 1]
        print("   without U' |", "polygon" if want else "other lines", "| least", m, "|", {l: len(v) for l, v in res.items()}, "| closed switches", sorted({w.count('C') for v in res.values() for w in v}))

def row_10():
    print("ROW 10, without S: any triangle as the vector; C with the maps that keep it, U', P4; up to turns")
    for n in range(6, 12):
        r = []
        for a, b in combinations(range(1, n), 2):
            v = (a, b, n)
            g = (a, b-a, n-b)
            if g != min((g[i:]+g[:i] for i in range(3))): continue      # one triangle of each class under the turns
            orb = orbits(set(range(1, n+1))-set(v), maps_keeping(n, v))
            for k in range(1, len(orb)+1):
                for o in combinations(orb, k):
                    s = sorted(set().union(*o))
                    if len(s) < 3 or (n > 10 and len(s) > 7): continue
                    for l in lines_through(s):
                        c = X((v, l))
                        if c > 12: continue
                        F = Fig(n, (v, l)); r += [(c+extra(x, y, v, l), v, l, x+y, poly(l)) for x, y in AB if F.curves(sw((v, x), (l, y))) == 1]
        show("n = %d" % n, r)

def row_11():
    print("ROW 11, without V, 25 marks: the closed lines through 5, 10, 15, 20, 25, a polygon as the scalar")
    for v in ((5, 10, 15, 20, 25), (5, 15, 25, 10, 20), (25, 5, 15, 10, 20), (25, 10, 5, 20, 15)):
        G = maps_keeping(25, v); orb = orbits(set(range(1, 26))-set(v), G); r = []
        for k in range(1, len(orb)+1):
            for o in combinations(orb, k):
                l = tuple(sorted(set().union(*o)))
                if len(l) < 3: continue
                F = Fig(25, (v, l)); r += [(X((v, l))+extra(a, b, v, l), l, a+b, True) for a, b in AB if F.curves(sw((v, a), (l, b))) == 1]
        print("   vector", v, "own crossings", X((v,)), "maps", len(G))
        if r:
            m = min(z[0] for z in r); w = [z[1:3] for z in r if z[0] == m]; print("      least", m, len(w), w[:4])
        else: print("      no polygon is one stroke")

def row_9():
    print("ROW 9, no vector, nine marks, one closed line")
    r = []
    for k in range(3, 10):
        q = []
        for s in combinations(range(1, 10), k):
            if s[0] != 1: continue                         # up to a turn
            for l in lines_through(s):
                c = X((l,))
                if c > 9: continue
                F = Fig(9, (l,)); q += [(c+k*(a == 'X'), l, a, poly(l)) for a in 'OCX' if F.curves({m: a for m in l}) == 1]
        show("through %d marks" % k, q)
    show("through 1-2-4-5-7-8", [(X((l,))+6*(a == 'X'), l, a, poly(l)) for l in lines_through(SIX) for a in 'OCX' if Fig(9, (l,)).curves({m: a for m in SIX}) == 1])

def row_5():
    print("ROW 5, four marks: vector 4-2 there and back, scalar 1-3 there and back; the two chords of a pair side by side")
    print("   sub-returns through 4 by the steps 1, 2, 3:", [sorted({(4+k*j-1) % 4+1 for j in range(4)}) for k in (1, 2, 3)])
    # segments: arcs 0..3, chords p, q of 4-2 (4, 5) and r, s of 1-3 (6, 7); side by side, the nearer at one end is the farther at the other
    for a, b in AB:
        mate = {}
        near = {2: 2*4, 4: 2*5+1, 1: 2*6, 3: 2*7+1}; far = {2: 2*5, 4: 2*4+1, 1: 2*7, 3: 2*6+1}
        for m in (1, 2, 3, 4):
            f, k = 2*(m-1), 2*((m-2) % 4)+1; w = a if m in (2, 4) else b
            for x, y in {'O': ((f, near[m]), (far[m], k)), 'C': ((f, k), (near[m], far[m])), 'X': ((f, far[m]), (near[m], k))}[w]: mate[x] = y; mate[y] = x
        seen, c = set(), 0
        for s in range(8):
            if s not in seen:
                c += 1; h = 2*s
                while h >> 1 not in seen: seen.add(h >> 1); h = mate[h ^ 1]
        print("   switches", a+b, "curves", c, "crossings", 4+2*(a == 'X')+2*(b == 'X'))
if __name__ == '__main__':
    for f in (rows_15_to_17, row_5, row_11, row_9, row_10): f(); sys.stdout.flush()
