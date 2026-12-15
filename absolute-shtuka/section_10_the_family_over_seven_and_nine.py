"""Checks Propositions 10.1 to 10.5 and Proposition 9.3 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

The object: the curve C = G_m over F2; level N over 2 is V(Phi_N): the legs P+ = V(T^3 + T + 1) and P- = V(T^3 + T^2 + 1) at
seven, the one leg Q = V(Phi9) at nine. The base S = Q = Spec F64. The legs x+- : S -> P+- are roots in F64. The partial
Frobenii are Frob x 1 and 1 x Frob on C x C. The lattices are L_n = Pi_n O^2 with Pi_n = M sigma_b(M) ... sigma_b^(n-1)(M),
M = 2F0 E_z(1), sigma_b fixing i, at a place over 2; distances in the tree of PGL2, in units of pi = 1 + i. The digits
label the points of V(Phi7) through d(r) = floor(10r/7); the units of nine label the points of S. All exact:
- F1, F2 (Proposition 10.1): the points of V(Phi7) and V(Phi9) over F(2^r), r = 1 to 6; the legs x+ and x- on the base.
- F3, F4 (Proposition 10.4): F7(k) = 2k mod 9 except at k = 2 and 7, so F9 = (4 5) after F7; the three lines F7 keeps.
- F5, F6 (Proposition 10.2): F2[T]/Phi7 has 36 ring endomorphisms and 18 automorphisms; Y7 carries 18 systems of partial
  Frobenii, two of them leg by leg; Y9 carries 6; the stabilizers.
- F7 to F11 (Proposition 10.3): the nine pairs of legs in three Frobenius orbits; the alternating walks; the mirror
  chords; the letter on the chords; the legs at nine.
- F12, F13, F14 (Proposition 10.5): d(L0, Ln) for n = 0 to 12 at seven and at nine, every step 2; the control
  M = 2F0.
- F17 (Proposition 9.3, as used in the proof of Proposition 10.5): Pi_6/8 = +-8V has characteristic polynomial
  y^2 +- 5y + 64 at level 7 and y^2 +- y + 64 at level 9, for both letters; tr Pi_6.
- F15: the mirror on the two rings, and the idempotents.

The lines printed under FOUND AFTER THE RUN, NOT REGISTERED were observed after the checks were fixed; they are not
counted toward the exit status. Exit status 0 when every counted check holds. Runtime under one second.
"""
import sys, itertools
OUT = []
def claim(name, ok, *detail):
    OUT.append(bool(ok)); print(("HOLDS " if ok else "FAILS ") + name)
    for line in detail: print("       " + line)

# ---------------------------------------------------------------- digits, marks and lines, as in the checks of Section 2
d = {r: 10 * r // 7 for r in range(1, 7)}                      # remainders 1..6 -> digits 1, 2, 4, 5, 7, 8
A, B = {1, 2, 5}, {4, 7, 8}
U9 = [1, 2, 4, 5, 7, 8]
F7 = {d[r]: d[2 * r % 7] for r in range(1, 7)}
F9 = {k: 2 * k % 9 for k in U9}
FA = {k: (F7[k] if k in A else k) for k in U9}                 # the Frobenius on leg + alone
FB = {k: (F7[k] if k in B else k) for k in U9}                 # the Frobenius on leg - alone
delta = {d[r]: d[3 * r % 7] for r in range(1, 7)}               # the letter sigma_3 on the digits
D = [1, 4, 2, 8, 5, 7]
S45 = {4: 5, 5: 4}
MIRROR = {frozenset((k, 9 - k)) for k in (1, 2, 4)}
def canon(s):
    s = list(s); return min(tuple(t[j:] + t[:j]) for t in (s, s[::-1]) for j in range(len(s)))
ch = lambda s: {frozenset((s[i], s[(i + 1) % len(s)])) for i in range(len(s))}
def cross(c, e):
    (a, b), (x, y) = sorted(c), sorted(e)
    return len({a, b, x, y}) == 4 and ((a < x < b) != (a < y < b))
def selfcross(s):
    C = sorted(tuple(sorted(c)) for c in ch(s))
    return sum(cross(c, e) for c, e in itertools.combinations(C, 2))
def cycle_of(chords):
    adj = {}
    for c in chords:
        a, b = tuple(c); adj.setdefault(a, []).append(b); adj.setdefault(b, []).append(a)
    if len(adj) != 6 or any(len(v) != 2 for v in adj.values()): return None
    start = min(adj); path = [start]; prev, cur = start, adj[start][0]
    while cur != start:
        path.append(cur); prev, cur = cur, [x for x in adj[cur] if x != prev][0]
    return path if len(path) == 6 else None
comp = lambda p, q: {k: p[q[k]] for k in q}                    # p after q
def it(p, n, x):
    for _ in range(n): x = p[x]
    return x
s = lambda w: "".join(map(str, w))

# ---------------------------------------------------------------- rings F2[T]/(m), elements as bit masks
def pm(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
def pr(a, m):
    dm = m.bit_length() - 1
    while a.bit_length() - 1 >= dm: a ^= m << (a.bit_length() - 1 - dm)
    return a
class Ring2:
    def __init__(R, m): R.m = m; R.n = m.bit_length() - 1; R.q = 1 << R.n
    def mul(R, a, b): return pr(pm(a, b), R.m)
    def pw(R, a, e):
        r = 1
        while e:
            if e & 1: r = R.mul(r, a)
            a = R.mul(a, a); e >>= 1
        return r
    def ev(R, p, a):                                         # the F2-polynomial p evaluated at a
        r, x = 0, 1
        while p:
            if p & 1: r ^= x
            x = R.mul(x, a); p >>= 1
        return r
PHI7, PHI9, PP, PM = 0b1111111, 0b1001001, 0b1011, 0b1101   # Phi7, Phi9, T^3+T+1, T^3+T^2+1
def rank2(vecs):
    rows, r = list(vecs), 0
    for bit in reversed(range(8)):
        piv = next((i for i in range(r, len(rows)) if rows[i] >> bit & 1), None)
        if piv is None: continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i] >> bit & 1: rows[i] ^= rows[r]
        r += 1
    return r

# ================================================================ the base and the legs
IRR = {1: 0b10, 2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101, 6: PHI9}
fields, pts7, pts9 = True, {}, {}
for r, m in IRR.items():
    R = Ring2(m)
    fields &= all(R.pw(a, R.q - 1) == 1 for a in range(1, R.q))
    pts7[r] = sum(R.ev(PHI7, a) == 0 for a in range(R.q)); pts9[r] = sum(R.ev(PHI9, a) == 0 for a in range(R.q))
F64 = Ring2(PHI9)
roots_p = [a for a in range(64) if F64.ev(PP, a) == 0]
roots_m = [a for a in range(64) if F64.ev(PM, a) == 0]
roots9 = [a for a in range(64) if F64.ev(PHI9, a) == 0]
ordm = lambda a, n: next(k for k in range(1, n) if pow(a, k, n) == 1)
least = min(r for r in range(1, 13) if r % ordm(2, 7) == 0 and r % ordm(2, 9) == 0)
claim("F1: the least field over which every leg over 2 of levels 7 and 9 is a point is F64; over S = Spec F64 there are "
      "3 + 3 maps to V(Phi7) and 6 to V(Phi9)",
      fields and pts7 == {1: 0, 2: 0, 3: 6, 4: 0, 5: 0, 6: 6} and pts9 == {1: 0, 2: 0, 3: 0, 4: 0, 5: 0, 6: 6}
      and least == 6 and (len(roots_p), len(roots_m), len(roots9)) == (3, 3, 6),
      f"points of V(Phi7) over F(2^r), r = 1..6: {list(pts7.values())}; of V(Phi9): {list(pts9.values())}; "
      f"orders of 2: {ordm(2, 7)} and {ordm(2, 9)}")

t = 0b10                                                      # the class of T in F64 = F2[T]/Phi9
zb = min(roots_p)                                             # reference primitive seventh root, a root of T^3+T+1
zp = [F64.pw(zb, r) for r in range(7)]
assert sorted(zp[1:]) == sorted(a for a in range(64) if F64.ev(PHI7, a) == 0)
lab7 = {zp[r]: d[r] for r in range(1, 7)}                    # geometric points of V(Phi7) -> digits
psi = {j: (lambda a, j=j: F64.ev(a, F64.pw(t, j))) for j in U9}   # geometric points of S, T -> t^j
kof = {pow(2, k, 9): k for k in range(6)}
psi_frob = all(psi[j](a) == F64.pw(a, 2 ** kof[j]) for j in U9 for a in range(64))
frobS = all(psi[j](F64.mul(a, a)) == psi[2 * j % 9](a) for j in U9 for a in range(64))
xp = {j: lab7[psi[j](zb)] for j in U9}                       # leg x+ : S -> P+, T -> zb
xm = {j: lab7[psi[j](min(roots_m))] for j in U9}             # leg x- : S -> P-
equiv = all(xp[2 * j % 9] == F7[xp[j]] and xm[2 * j % 9] == F7[xm[j]] for j in U9)
fib = lambda x: {frozenset(j for j in U9 if x[j] == v) for v in set(x.values())}
claim("F2: a leg S -> P+ is Frobenius-equivariant, its fibres are the mirror pairs, and with x+(1) = 1 it is the "
      "identity on A and the mirror on B",
      psi_frob and frobS and equiv and fib(xp) == MIRROR and fib(xm) == MIRROR and set(xp.values()) == A
      and set(xm.values()) == B and [xp[j] for j in (1, 2, 4, 8, 7, 5)] == [1, 2, 5, 1, 2, 5]
      and all(xp[k] == k for k in A) and all(xp[k] == 9 - k for k in B),
      f"x+ on j = 1, 2, 4, 8, 7, 5: {[xp[j] for j in (1, 2, 4, 8, 7, 5)]}; x- : {[xm[j] for j in (1, 2, 4, 8, 7, 5)]}")

sg = {k: "+" if F7[k] == 2 * k % 9 else "-" if F7[k] == -2 * k % 9 else "?" for k in U9}
claim("F3: F7(k) = +-2k mod 9 with the sign - exactly at k = 2 and 7; F9 = (4 5) after F7",
      sg == {1: "+", 2: "-", 4: "+", 5: "+", 7: "-", 8: "+"} and all(F9[k] == S45.get(F7[k], F7[k]) for k in U9),
      f"signs {sg}")

lines = sorted({canon(p) for p in itertools.permutations(U9)})
kept = [L for L in lines if canon([F7[k] for k in L]) == L]
f4all = all(canon([F9[k] for k in L]) == canon([S45.get(k, k) for k in L]) for L in kept)
img9 = [F9[k] for k in D]
claim("F4: F9(L) = (4 5)(L) for every line F7 keeps; F9(D) = 1-5-2-8-4-7, and the middle chords lie on both",
      f4all and canon(img9) == canon([1, 5, 2, 8, 4, 7]) and {frozenset((2, 8)), frozenset((7, 1))} <= ch(D) & ch(img9),
      f"{len(lines)} lines, {len(kept)} kept by F7: {[s(L) for L in kept]}")

# ================================================================ partial Frobenius: Drinfeld's category over Spec F2 x Spec F2
R7 = Ring2(PHI7)
endo7 = [y for y in range(64) if R7.ev(PHI7, y) == 0]
aut7 = [y for y in endo7 if rank2([R7.pw(y, k) for k in range(6)]) == 6]
perm7 = lambda y: {d[r]: lab7[F64.ev(y, zp[r])] for r in range(1, 7)}
P7 = [perm7(y) for y in aut7]
allp = [dict(zip(U9, p)) for p in itertools.permutations(U9)]
cent7 = [p for p in allp if comp(p, F7) == comp(F7, p)]
sys7 = [(p, q) for p in P7 for q in P7 if comp(p, q) == F7 and comp(q, p) == F7]
def one_leg(p, legs):                                          # p moves the leg 'legs' alone, fixing the other
    other = B if legs == A else A
    return all(p[k] in legs for k in legs) and any(p[k] != k for k in legs) and all(p[k] == k for k in other)
legwise = [(p, q) for p, q in sys7 if (one_leg(p, A) and one_leg(q, B)) or (one_leg(p, B) and one_leg(q, A))]
swapping = [(p, q) for p, q in sys7 if all(p[k] in B for k in A)]
F64aut = roots9
perm9 = lambda y: {j: next(jj for jj in U9 if F64.pw(t, jj) == psi[j](y)) for j in U9}
P9 = [perm9(y) for y in F64aut]
sys9 = [(p, q) for p in P9 for q in P9 if comp(p, q) == F9 and comp(q, p) == F9]
claim("F5: 18 systems of partial Frobenii on Y7, 6 on Y9; exactly 2 move each leg alone, (F_A, F_B) in either order, "
      "with F_A F_B = F7; 9 exchange the legs, among them (sigma_3, sigma_3)",
      len(endo7) == 36 and len(aut7) == 18 and len(cent7) == 18 and all(p in cent7 for p in P7)
      and len({tuple(sorted(p.items())) for p in P7}) == 18 and perm7(R7.mul(t, t)) == F7
      and len(sys7) == 18 and len(sys9) == 6 and len(P9) == 6 and perm9(F64.mul(t, t)) == F9
      and len(legwise) == 2 and {(tuple(sorted(p.items())), tuple(sorted(q.items()))) for p, q in legwise}
      == {(tuple(sorted(FA.items())), tuple(sorted(FB.items()))), (tuple(sorted(FB.items())), tuple(sorted(FA.items())))}
      and comp(FA, FB) == F7 and len(swapping) == 9 and (delta, delta) in sys7,
      f"ring endomorphisms of F2[T]/Phi7 {len(endo7)}, automorphisms {len(aut7)}, centralizer of F7 in S6 {len(cent7)}; "
      f"systems {len(sys7)} (leg by leg {len(legwise)}, exchanging {len(swapping)}); on Y9 {len(sys9)}")

stA = {frozenset((m, n) for m in range(3) for n in range(3) if it(FA, m, it(FB, n, k)) == k) for k in A}
stB = {frozenset((m, n) for m in range(3) for n in range(3) if it(FA, m, it(FB, n, k)) == k) for k in B}
ext9 = []
for a in range(6):
    p, q = {k: it(F9, a, k) for k in U9}, {k: it(F9, (1 - a) % 6, k) for k in U9}
    H = {(m, n) for m in range(6) for n in range(6) if it(p, m, it(q, n, 1)) == 1}
    if all((m, 0) in H and (0, n) in H for m, n in H): ext9.append(a)
p3, q4 = {k: it(F9, 3, k) for k in U9}, {k: it(F9, 4, k) for k in U9}
orb = lambda p, x: {it(p, n, x) for n in range(6)}
claim("F6: (F_A, F_B) has stabilizers 3Z x Z on A and Z x 3Z on B (an external product); at 9 exactly a = 0, 1, 3, 4 "
      "give external products, and (phi^3, phi^4) is Spec F4 x Spec F8 with phi^3 the mirror and phi^4 = x7",
      stA == {frozenset((0, n) for n in range(3))} and stB == {frozenset((m, 0) for m in range(3))}
      and ext9 == [0, 1, 3, 4] and all(p3[k] == 9 - k for k in U9) and all(q4[k] == 7 * k % 9 for k in U9)
      and len(orb(p3, 1)) == 2 and len(orb(q4, 1)) == 3,
      f"external products at nine for a in {ext9}")

# ================================================================ the walk, one foot then the other
pairs = [(r, q) for r in (1, 2, 4) for q in (3, 5, 6)]
cls = {(r, q): q * pow(r, -1, 7) % 7 for r, q in pairs}
chd = lambda rq: frozenset((d[rq[0]], d[rq[1]]))
classes = {b: {chd(rq) for rq in pairs if cls[rq] == b} for b in (3, 5, 6)}
frob_orbits = {frozenset((it_r, it_q) for it_r, it_q in [(r * 2 ** k % 7, q * 2 ** k % 7) for k in range(3)])
               for r, q in pairs}
F8 = Ring2(PP)
def tmul(x, y):                                               # F8[U]/(U^3+U^2+1) = F2[T,U]/(T^3+T+1, U^3+U^2+1)
    c = [0] * 5
    for i in range(3):
        for j in range(3): c[i + j] ^= F8.mul(x[i], y[j])
    for k in (4, 3):
        v, c[k] = c[k], 0
        c[k - 1] ^= v; c[k - 3] ^= v
    return tuple(c[:3])
ALL = list(itertools.product(range(8), repeat=3))
idem = [e for e in ALL if tmul(e, e) == e]
nonzero = [e for e in idem if e != (0, 0, 0)]
prim = [e for e in nonzero if not any(f != e and tmul(e, f) == f for f in nonzero)]
def evp(x, r, q):                                              # value at the geometric point T -> z^r, U -> z^q
    val, uq = 0, 1
    for l in range(3):
        val ^= F64.mul(F64.ev(x[l], zp[r]), uq); uq = F64.mul(uq, zp[q])
    return val
supp = {frozenset(rq for rq in pairs if evp(e, *rq) == 1) for e in prim}
F1c = {cls[(r, q)]: cls[(2 * r % 7, q)] for r, q in pairs}
F2c = {cls[(r, q)]: cls[(r, 2 * q % 7)] for r, q in pairs}
claim("F7: the nine pairs form three classes b = 3, 5, 6, the three closed points of P+ x P- (each Spec F8); F1 carries "
      "3 -> 5 -> 6 -> 3, F2 carries 3 -> 6 -> 5 -> 3, the total Frobenius fixes every class",
      {b: len(v) for b, v in classes.items()} == {3: 3, 5: 3, 6: 3}
      and frob_orbits == {frozenset(rq for rq in pairs if cls[rq] == b) for b in (3, 5, 6)}
      and len(idem) == 8 and len(prim) == 3 and all(len({tmul(e, x) for x in ALL}) == 8 for e in prim)
      and supp == {frozenset(rq for rq in pairs if cls[rq] == b) for b in (3, 5, 6)}
      and all(evp(e, *rq) in (0, 1) for e in prim for rq in pairs)
      and all(cls[(r, q)] == F1c[cls[(r, q)]] * pow(4, -1, 7) % 7 for r, q in pairs)
      and F1c == {3: 5, 5: 6, 6: 3} and F2c == {3: 6, 6: 5, 5: 3}
      and all(cls[(2 * r % 7, 2 * q % 7)] == cls[(r, q)] for r, q in pairs),
      f"class 3 {sorted(map(sorted, classes[3]))}, class 5 {sorted(map(sorted, classes[5]))}, "
      f"class 6 {sorted(map(sorted, classes[6]))}; idempotents of the 512-element ring {len(idem)}, primitive {len(prim)}")

def walk(r, q, first, steps=6):
    pos = [(r, q)]
    for k in range(steps):
        if (k % 2 == 0) == (first == 1): r = 2 * r % 7
        else: q = 2 * q % 7
        pos.append((r, q))
    return pos
w1, w2 = walk(1, 3, 1), walk(1, 3, 2)
c1, c2 = [chd(p) for p in w1], [chd(p) for p in w2]
stay = all(len(c1[k] & c1[k + 1]) == 1 for k in range(6))
three = {}
for (r, q) in pairs:
    for first in (1, 2):
        w = walk(r, q, first)
        L = cycle_of({chd(p) for p in w[:6]})
        three.setdefault(frozenset(cls[p] for p in w[:6]), set()).add(canon(L))
claim("F8: from a class-3 pair with leg + first, the six positions are the six chords of D, each once; leg - first "
      "passes the three mirror chords; the three alternating walks trace 142857, 145728 and 172458",
      len(set(c1[:6])) == 6 and set(c1[:6]) == ch(D) and c1[6] == c1[0] and stay and MIRROR <= set(c2[:6])
      and three == {frozenset((3, 5)): {canon(D)}, frozenset((3, 6)): {canon([1, 4, 5, 7, 2, 8])},
                    frozenset((5, 6)): {canon([1, 7, 2, 4, 5, 8])}},
      f"leg + first: {[s(sorted(c)) for c in c1]}; leg - first: {[s(sorted(c)) for c in c2]}",
      "lines by the classes they alternate: " + "; ".join(str(sorted(k)) + " " + s(next(iter(v))) for k, v in three.items()))

six = ("142857", "147285", "147528", "148527", "152847", "174258")
six_lines = {canon([int(c) for c in f]) for f in six}
L3 = {k: next(iter(v)) for k, v in three.items()}
mc = {s(L): len(ch(L) & MIRROR) for L in L3.values()}
inb = {s(L): L in six_lines for L in L3.values()}
sc = {s(L): selfcross(L) for L in L3.values()}
claim("F9: of the three only 142857 has no mirror chord and only it is among the six lines drawn in one stroke (Proposition 2.8); its self-crossings are 3 "
      "against 2 and 2",
      mc == {"142857": 0, "145728": 3, "172458": 3} and inb == {"142857": True, "145728": False, "172458": False}
      and sc == {"142857": 3, "145728": 2, "172458": 2},
      f"mirror chords {mc}; in the list {inb}; self-crossings {sc}")

F1ch = lambda c: frozenset(FA[k] for k in c)
F2ch = lambda c: frozenset(FB[k] for k in c)
dch = lambda c: frozenset(delta[k] for k in c)
on3 = all(dch(c) == F1ch(c) for c in ch(D) if c in classes[3])
on5 = all(dch(c) == F2ch(c) for c in ch(D) if c in classes[5])
trail = all(dch(frozenset((D[i], D[(i + 1) % 6]))) == frozenset((D[(i + 1) % 6], D[(i + 2) % 6])) for i in range(6))
claim("F10: on D's chords the letter sigma_3 is the partial Frobenius of the trailing foot (F1 on class 3, F2 on "
      "class 5) and it carries mirror chords to mirror chords; the middle chords sit three steps apart in the walk",
      delta == dict(zip(D, D[1:] + D[:1])) and all(c in classes[3] | classes[5] for c in ch(D)) and on3 and on5
      and trail and {dch(c) for c in MIRROR} == MIRROR and (c1.index(frozenset((1, 7))) - c1.index(frozenset((2, 8)))) % 6 == 3,
      f"sigma_3 = {s(D)} read as a cycle; positions of 2-8 and 7-1 in the walk: "
      f"{c1.index(frozenset((2, 8)))} and {c1.index(frozenset((1, 7)))}")

y1 = y2 = 1; seq = [(1, 1)]
for k in range(12):
    if k % 2 == 0: y1 = 2 * y1 % 9
    else: y2 = 2 * y2 % 9
    seq.append((y1, y2))
apart = [frozenset(seq[k]) for k in range(1, 13, 2)]
claim("F11: two legs at nine that start together meet at every other step, one Frobenius step apart in between, and the "
      "apart chords are the six chords of 1-2-4-8-7-5, each once in twelve steps; at seven the feet never meet",
      all(seq[k][0] == seq[k][1] for k in range(0, 13, 2)) and all(seq[k][0] == 2 * seq[k][1] % 9 for k in range(1, 13, 2))
      and len(set(apart)) == 6 and set(apart) == ch([1, 2, 4, 8, 7, 5]) and not (A & B),
      f"apart positions {[s(p) for p in seq[1:13:2]]}")

# ================================================================ the lattices: Z[zeta_N][i], exact
PHI = {7: [1, 1, 1, 1, 1, 1, 1], 9: [1, 0, 0, 1, 0, 0, 1]}
def polmod(c, N):
    c = list(c)
    for k in range(len(c) - 1, 5, -1):
        q = c[k]
        if q:
            c[k] = 0
            for j in range(6): c[k - 6 + j] -= q * PHI[N][j]
    return tuple((c + [0] * 6)[:6])
class Cyc:
    def __init__(R, N): R.N = N
    def add(R, a, b): return tuple(x + y for x, y in zip(a, b))
    def neg(R, a): return tuple(-x for x in a)
    def mul(R, a, b):
        c = [0] * 11
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y: c[i + j] += x * y
        return polmod(c, R.N)
    def mono(R, e, coef=1):
        c = [0] * R.N; c[e % R.N] = coef; return polmod(c, R.N)
    def sig(R, a, b):
        c = [0] * R.N
        for k, x in enumerate(a): c[b * k % R.N] += x
        return polmod(c, R.N)
def gmul(R, p, q):
    (a, b), (c, e) = p, q
    return (R.add(R.mul(a, c), R.neg(R.mul(b, e))), R.add(R.mul(a, e), R.mul(b, c)))
gadd = lambda R, p, q: (R.add(p[0], q[0]), R.add(p[1], q[1]))
gneg = lambda R, p: (R.neg(p[0]), R.neg(p[1]))
gsig = lambda R, p, b: (R.sig(p[0], b), R.sig(p[1], b))
gnorm = lambda R, p: R.add(R.mul(p[0], p[0]), R.mul(p[1], p[1]))      # u^2 + v^2, the norm to Z[zeta_N]
def mmul(R, X, Y):
    return tuple(tuple(gadd(R, gmul(R, X[i][0], Y[0][j]), gmul(R, X[i][1], Y[1][j])) for j in range(2)) for i in range(2))
msig = lambda R, X, b: tuple(tuple(gsig(R, X[i][j], b) for j in range(2)) for i in range(2))
mdet = lambda R, X: gadd(R, gmul(R, X[0][0], X[1][1]), gneg(R, gmul(R, X[0][1], X[1][0])))
madj = lambda R, X: ((X[1][1], gneg(R, X[0][1])), (gneg(R, X[1][0]), X[0][0]))

K = 160                                                       # working precision 2^K; the root is lifted two bits further
sq = 1
for k in range(3, K + 2):
    if (sq * sq + 7) % (1 << (k + 1)): sq += 1 << (k - 1)
assert (sq * sq + 7) % (1 << (K + 2)) == 0 and sq % 4 == 1
MP = 1 << K
e0 = (sq - 1) // 2 % MP; e1 = (-1 - e0) % MP
FAC = {"+": [-1 % MP, e1, -e0 % MP, 1], "-": [-1 % MP, e0, -e1 % MP, 1]}     # x^3 - e0 x^2 + e1 x - 1 and partner
prodF = [0] * 7
for i in range(4):
    for j in range(4): prodF[i + j] = (prodF[i + j] + FAC["+"][i] * FAC["-"][j]) % MP
assert prodF == [1] * 7 and e0 % 2 == 0
def red3(c, F):
    c = [x % MP for x in c]
    for k in range(len(c) - 1, 2, -1):
        q = c[k]
        if q:
            c[k] = 0
            for j in range(3): c[k - 3 + j] = (c[k - 3 + j] - q * F[j]) % MP
    return c[:3]
def v2(x, cap):
    return cap if x == 0 else (x & -x).bit_length() - 1
INF = 10 ** 9
def vplace(w, place):
    if place == "9": return min(v2(x, INF) for x in w)
    return min(v2(x, K) for x in red3(list(w), FAC[place]))
def dist(R, X, place):
    vp = lambda g: vplace(gnorm(R, g), place)
    return vp(mdet(R, X)) - 2 * min(vp(X[i][j]) for i in range(2) for j in range(2))
R7c, R9c = Cyc(7), Cyc(9)
eta0 = R7c.add(R7c.add(R7c.mono(1), R7c.mono(2)), R7c.mono(4)); eta1 = R7c.add(R7c.add(R7c.mono(3), R7c.mono(5)), R7c.mono(6))
assert R7c.mul(eta0, eta1) == (2, 0, 0, 0, 0, 0)
assert (vplace(eta0, "+"), vplace(eta0, "-"), vplace(eta1, "+"), vplace(eta1, "-")) == (1, 0, 0, 1)
assert vplace(gnorm(R7c, (R7c.mono(0), R7c.mono(0))), "+") == 1 == vplace(gnorm(R9c, (R9c.mono(0), R9c.mono(0))), "9")

def setup(R, momentum=1):
    z0, one = R.mono(0, 0), R.mono(0, 1)
    I2 = (((one, z0), (z0, z0)), ((z0, z0), (one, z0)))
    twoF0 = (((one, one), (one, one)), ((R.neg(one), one), (one, R.neg(one))))
    zeta = R.mono(4, -1) if R.N == 7 else R.mono(5, -1)          # zeta_14 = -x^4, zeta_18 = -x^5
    zinv = R.mono(3, -1) if R.N == 7 else R.mono(4, -1)
    assert R.mul(zeta, zinv) == one and R.mul(zeta, zeta) == R.mono(1)
    zN = one
    for _ in range(R.N): zN = R.mul(zN, zeta)
    assert zN == R.neg(one)
    E = (((zinv, z0), (z0, z0)), ((z0, z0), (zeta, z0)))
    M = mmul(R, twoF0, E) if momentum else twoF0
    return I2, twoF0, M
def chain(R, b, n_max=12, momentum=1):
    I2, twoF0, M = setup(R, momentum)
    P, S = [I2], M
    for n in range(n_max):
        P.append(mmul(R, P[-1], S)); S = msig(R, S, b)
    return P, M

lat = {}
for N, R, letters, places in ((7, R7c, (3, 5), ("+", "-")), (9, R9c, (2, 5), ("9",))):
    for b in letters:
        P, M = chain(R, b)
        ok_alg = (msig(R, msig(R, msig(R, msig(R, msig(R, msig(R, M, b), b), b), b), b), b) == M
                  and mmul(R, P[2], msig(R, P[1], b * b)) == P[3] and mmul(R, P[6], P[6]) == P[12]
                  and all(mdet(R, P[n]) == ((4 ** n, 0, 0, 0, 0, 0), (0,) * 6) for n in range(13)))
        for pl in places:
            d0 = [dist(R, P[n], pl) for n in range(13)]
            st = [dist(R, mmul(R, madj(R, P[n]), P[n + 1]), pl) for n in range(12)]
            wi = [dist(R, mmul(R, madj(R, P[n]), P[n + 2]), pl) for n in range(11)]
            lat[(N, b, pl)] = (d0, st, wi, ok_alg)
def lat_ok(N, b, pl):
    d0, st, wi, ok = lat[(N, b, pl)]
    return ok and d0 == [2 * n for n in range(13)] and st == [2] * 12 and wi == [4] * 11
claim("F12: at level 7, b = 3 and 5, both places: every step one coroot (2), d(L0, Ln) = 2n to n = 12, det = 4^n; "
      "Lafforgue's partial Frobenius carries (L0 -> L1 -> L2) to (L1 -> L2 -> L3 = Phi^2 L1), windows 4",
      all(lat_ok(7, b, pl) for b in (3, 5) for pl in ("+", "-")),
      *[f"N=7 b={b} place {pl}: d(L0,Ln) = {lat[(7, b, pl)][0]}" for b in (3, 5) for pl in ("+", "-")])
claim("F13: at level 9, b = 2 and 5, the one place: every step 2 and d(L0, Ln) = 2n to n = 12",
      all(lat_ok(9, b, "9") for b in (2, 5)),
      *[f"N=9 b={b}: d(L0,Ln) = {lat[(9, b, '9')][0]}" for b in (2, 5)])

P0, _ = chain(R7c, 3, n_max=3, momentum=0)
c0 = [dist(R7c, P0[n], pl) for pl in ("+", "-") for n in (1, 2, 3)]
I2_, twoF0_, _ = setup(R7c)
cube = mmul(R7c, mmul(R7c, twoF0_, twoF0_), twoF0_)
claim("F14: control, momentum 0 (M = 2F0, fixed by every letter): d(L0, Ln) = 2, 2, 0 for n = 1, 2, 3 at level 7",
      c0 == [2, 2, 0, 2, 2, 0] and cube == tuple(tuple(((-8 if i == j else 0, 0, 0, 0, 0, 0), (0,) * 6) for j in range(2)) for i in range(2)),
      f"distances at P+ then P-: {c0}; (2F0)^3 = -8 I")

R7r = Ring2(PHI7)
mu7 = lambda a: R7r.ev(a, R7r.pw(t, 6)); mu9 = lambda a: F64.ev(a, F64.pw(t, 8))
fix7 = [a for a in range(64) if mu7(a) == a]; fix9 = [a for a in range(64) if mu9(a) == a]
idem7 = [a for a in range(64) if R7r.mul(a, a) == a]; idem9 = [a for a in range(64) if F64.mul(a, a) == a]
claim("F15: the mirror T -> 1/T is an involution of F2[T]/Phi7 and F2[T]/Phi9 fixing 8 elements of 64, free on points; "
      "it exchanges P+ and P- at 7 and is phi^3 at 9; a -> a^8 is the identity at 7 and the mirror at 9; F64 = F8 (x) F4",
      all(mu7(mu7(a)) == a and mu9(mu9(a)) == a for a in range(64)) and len(fix7) == 8 and len(fix9) == 8
      and all(R7r.mul(mu7(a), mu7(b)) == mu7(R7r.mul(a, b)) for a in range(64) for b in range(64))
      and all(9 - d[r] == d[7 - r] for r in range(1, 7)) and {9 - k for k in A} == B
      and int(bin(PP)[2:][::-1], 2) == PM and all(mu9(a) == F64.pw(a, 8) for a in range(64))
      and all(R7r.pw(a, 8) == a for a in range(64)) and sum(F64.pw(a, 4) == a for a in range(64)) == 4
      and sum(F64.pw(a, 8) == a for a in range(64)) == 8 and all(j != 9 - j for j in U9)
      and len(idem7) == 4 and len(idem9) == 2 and all(R7r.pw(a, 7) == 1 for a in fix7 if a),
      f"fixed elements {len(fix7)} and {len(fix9)}; idempotents {len(idem7)} (split) and {len(idem9)} (connected)")

tr = {}
for N, R, letters in ((7, R7c, (3, 5)), (9, R9c, (2, 5))):
    for b in letters:
        P, _ = chain(R, b, n_max=6)
        tr[(N, b)] = gadd(R, P[6][0][0], P[6][1][1])
rational = all(v[1] == (0,) * 6 and v[0][1:] == (0,) * 5 for v in tr.values())
tv = {k: v[0][0] for k, v in tr.items()}
claim("F17: Pi_6/8 = +-8U has characteristic polynomial y^2 +- 5y + 64 at level 7 and y^2 +- y + 64 at level 9, for both "
      "letters (Proposition 9.3)",
      rational and all(abs(tv[(7, b)]) == 40 for b in (3, 5)) and all(abs(tv[(9, b)]) == 8 for b in (2, 5)),
      f"traces of Pi_6 by (level, letter), det 4^6 = 4096: {tv}; middle coefficient of the polynomial of Pi_6/8: "
      + str({k: -v // 8 for k, v in tv.items()}))

# ---------------- found after the run, NOT registered and not counted
alt = {next(iter(v)) for v in three.values()}
line_of = lambda p, L: canon([p[k] for k in L])
orbitA = [canon(D)]
while len(orbitA) < 4: orbitA.append(line_of(FA, orbitA[-1]))
orbitB = [canon(D)]
while len(orbitB) < 4: orbitB.append(line_of(FB, orbitB[-1]))
mid = [frozenset((2, 8)), frozenset((7, 1))]
def mid_image(p):
    c, e = [frozenset(p[k] for k in x) for x in mid]
    return s(sorted(c)) + " & " + s(sorted(e)), cross(c, e), frozenset(9 - k for k in c) == e
legchord = {j: frozenset((xp[j], xm[j])) for j in U9}
over = {s(sorted(c)): sorted(j for j in U9 if legchord[j] == c) for c in set(legchord.values())}
legcls = {next(b for b in (3, 5, 6) if legchord[j] in classes[b]) for j in U9}
perclass = {}
for tp in roots_p:
    for tq in roots_m:
        b = next(b for b in (3, 5, 6) if frozenset((lab7[tp], lab7[tq])) in classes[b])
        perclass[b] = perclass.get(b, 0) + 1
frob_letters = {(N, b): next(k for k in range(1, 7) if pow(b, k, N) == 2) for N, b in ((7, 3), (7, 5), (9, 2), (9, 5))}
frob_disp = {(N, b): lat[(N, b, "+" if N == 7 else "9")][0][frob_letters[(N, b)]] for N, b in frob_letters}
print("\n     FOUND AFTER THE RUN, NOT REGISTERED:")
print(f"     (a) the lines F7 keeps are exactly the three alternating walks: {sorted(map(s, kept)) == sorted(map(s, alt))};"
      f" F_A applied to the marks carries {' -> '.join(map(s, orbitA))}, F_B carries {' -> '.join(map(s, orbitB))}")
print(f"     (b) the middle pair 2-8 & 7-1 under F_A, F_B, F7, F9 -> (image, crossing, mirror pair): "
      f"{[mid_image(p) for p in (FA, FB, F7, F9)]}")
print(f"     (c) the chosen legs' chord over the base points: {over}, all in class {legcls}; "
      f"the nine pairs of legs (t+, t-) by class: {perclass}")
print(f"     (d) U = +Phi^6: Pi_6/8 has the polynomials of Proposition 9.3 with no sign change (traces {tv})")
print(f"     (e) the Frobenius at 2 in letters {frob_letters}; its displacement of the standard lattice on the chain {frob_disp}")

print(f"\n{sum(OUT)} of {len(OUT)} registered claims hold")
sys.exit(0 if all(OUT) else 1)
