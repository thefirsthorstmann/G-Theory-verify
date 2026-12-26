"""section_13_4_library_the_orbits_of_the_closing_two_axis_words.py -- orbits of the beta-sets C_G(n) under their symmetry group (23 Dec 2026).

A signed permutation g = (P, s) acts by (g beta)_j = s_j beta_{P[j]}.  It is a symmetry carrying
tail G to tail G2 when omega_G2(sigma) = c * omega_G(tau) for all sigma, with tau_{P[j]} = sigma_j s_j
and one constant c in {+1, -1} (then T_G2(g beta) = c T_G(beta) for every beta and level): an exact
check on the 64 weights, done here over the 12 * 64 signed permutations of the dihedral group.
Gamma_G = {g : G -> G} x (units u mod n), units acting by beta -> u beta (Galois; they fix i,
which suffices for closing).
"""
import sys, os, collections, itertools
from math import gcd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_4_library_the_two_axis_words_by_symbolic_expansion import weight_table

TAILS = ['I', 'Ga', 'Gb', 'Gc']

def dihedral():
    perms = set()
    base = list(range(6))
    for k in range(6):
        r = base[k:] + base[:k]
        perms.add(tuple(r)); perms.add(tuple(r[::-1]))
    return sorted(perms)

def symmetries(G, G2):
    """All (P, s, c) with T_G2(g beta) = c T_G(beta) identically."""
    w1 = weight_table(G); w2 = weight_table(G2)
    out = []
    for P in dihedral():
        for s in itertools.product([1, -1], repeat=6):
            c = None; ok = True
            for sig in itertools.product([1, -1], repeat=6):
                tau = [0] * 6
                for j in range(6):
                    tau[P[j]] = sig[j] * s[j]
                a = w2[sig]; b = w1[tuple(tau)]
                if b == (0, 0) and a == (0, 0):
                    continue
                if c is None:
                    if a == b: c = 1
                    elif a == (-b[0], -b[1]): c = -1
                    else: ok = False; break
                elif a != (c * b[0], c * b[1]):
                    ok = False; break
            if ok:
                out.append((P, s, c))
    return out

_SYM = {}
def sym(G):
    if G not in _SYM:
        _SYM[G] = [(P, s) for P, s, c in symmetries(G, G)]
    return _SYM[G]

def group(tail, n):
    U = [u for u in range(1, n) if gcd(u, n) == 1]
    return [(P, s, u) for (P, s) in sym(tail) for u in U]

def act(g, b, n):
    P, s, u = g
    return tuple((u * s[j] * b[P[j]]) % n for j in range(6))

def orbit_reps(C, tail, n):
    G = group(tail, n)
    S = set(C); seen = set(); out = []
    for b in sorted(S):
        if b in seen: continue
        orb = {act(g, b, n) for g in G}
        assert orb <= S, (tail, n, b)
        seen |= orb
        out.append((min(orb), len(orb)))
    return out

def load(tail, n, d=None):
    d = d or os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "section_13_4_the_closing_two_axis_words_at_the_odd_levels")
    return [tuple(map(int, l.split())) for l in open(os.path.join(d, "C_%s_%d.txt" % (tail, n)))]

if __name__ == "__main__":
    for G in TAILS:
        for G2 in TAILS:
            S = symmetries(G, G2)
            if S:
                print("symmetries %s -> %s: %d" % (G, G2, len(S)))
    for G in ['Gc', 'Ga']:
        print(G, "self-symmetries:", [(P, s) for P, s in sym(G)][:48])
    for n in [3,5,7,9,11,13,15,17,21]:
        for t in ['I','Ga','Gc']:
            C = load(t, n)
            if not C: continue
            ob = orbit_reps(C, t, n)
            print("n=%2d %-2s |C|=%4d orbits=%3d sizes=%s" % (n, t, len(C), len(ob), dict(collections.Counter(s for _, s in ob))))
