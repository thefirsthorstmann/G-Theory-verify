"""The closing pairs at p = 5, 7, 11, 13, 17 recomputed from Theorem 13.4.27, the
scaling-invariant rho_k = delta_k t_(k+1)/t_(k-1) (mod p), and the 63 rules of family V (registered
before any table of sign data was read).

A pair is (t, delta): t in {1..n}^6, n = (p-1)/2, delta in {+1,-1}^6 (bit b_k = 1 for delta_k = -1), places 0..5.
Class sums (Lemma 13.4.26): c(J) = sum_{k not in J} t_k - sum_{k in J} t_k, sgn(J) = (-1)^E(J) prod_{k in J}
delta_k, E(J) = number of hexagon edges inside J, A(r) = sum of sgn(J) over c(J) = r (mod p).
Closing (Theorem 13.4.27): (R) tail I or Gc and A(r) = A(1) (mod 16) for r != 0; or (L) [tail Gc and p = 1 (4),
or tail Ga, Gb and p = 3 (4)] and A(r) - A(0) = (r/p)(A(1) - A(0)) (mod 16) for r != 0.
Tail: (product of delta over places 1,3,5 ; over places 2,4,6) = (+,+) I, (-,+) Ga, (+,-) Gb, (-,-) Gc.
Controls: the four rows of the table after Theorem 13.4.27; the counts 298, 288, 60, 228, 96; the counts per
multiset of Proposition 13.4.36; the numbers and sizes of the orbits of G_p of Proposition 13.4.37.
"""
import itertools, sys
from math import comb
from fractions import Fraction

EDGE = [(k, (k + 1) % 6) for k in range(6)]
EPAR = [sum(1 for a, b in EDGE if (J >> a) & 1 and (J >> b) & 1) & 1 for J in range(64)]
POP = [bin(x).count("1") for x in range(64)]
DIH = []
for s in range(6):
    DIH.append(tuple((k + s) % 6 for k in range(6)))
    DIH.append(tuple((s - k) % 6 for k in range(6)))

def class_sums(p, t, b):
    A = [0] * p
    T = sum(t)
    for J in range(64):
        c = T - 2 * sum(t[k] for k in range(6) if (J >> k) & 1)
        A[c % p] += -1 if (EPAR[J] + POP[J & b]) & 1 else 1
    return A

def tail(b):
    o = POP[b & 0b010101] & 1           # places 1,3,5 are indices 0,2,4
    e = POP[b & 0b101010] & 1
    return {(0, 0): "I", (1, 0): "Ga", (0, 1): "Gb", (1, 1): "Gc"}[(o, e)]

def legendre(r, p):
    return 1 if pow(r, (p - 1) // 2, p) == 1 else -1

def closes(p, t, b):
    A = class_sums(p, t, b); G = tail(b)
    if G in ("I", "Gc") and all((A[r] - A[1]) % 16 == 0 for r in range(1, p)):
        return "rational"
    if (G == "Gc" and p % 4 == 1) or (G in ("Ga", "Gb") and p % 4 == 3):
        if all((A[r] - A[0] - legendre(r, p) * (A[1] - A[0])) % 16 == 0 for r in range(1, p)):
            return "character"
    return None

def gamma_product_is_one(p, t):
    mask = (1 << p) - 1; a = 1
    for x in t:
        a = (((a << x) | (a >> (p - x))) ^ ((a << (p - x)) | (a >> x))) & mask
    return a == mask ^ 1

def rho(p, t, b):
    return tuple(((-1) ** ((b >> k) & 1) * t[(k + 1) % 6] * pow(t[(k - 1) % 6], -1, p)) % p for k in range(6))

def act(p, t, b, perm, u):
    n = (p - 1) // 2
    t2 = [t[perm[k]] for k in range(6)]; b2 = sum(((b >> perm[k]) & 1) << k for k in range(6))
    s = []; t3 = []
    for x in t2:
        y = u * x % p
        if y <= n: t3.append(y); s.append(0)
        else: t3.append(p - y); s.append(1)
    b3 = 0
    for k in range(6):
        b3 |= (((b2 >> k) & 1) ^ s[(k - 1) % 6] ^ s[(k + 1) % 6]) << k
    return tuple(t3), b3

def orbits(p, pairs):
    n = (p - 1) // 2; seen = set(); out = []
    for pr in pairs:
        if pr in seen: continue
        orb = {act(p, pr[0], pr[1], perm, u) for perm in DIH for u in range(1, n + 1)}
        assert orb <= pairs, "not stable under G_p"
        seen |= orb; out.append(orb)
    return out

# control rows of the table after Theorem 13.4.27: (p, t, delta as +/-, tail, A)
ROWS = [(5, (1, 1, 1, 1, 1, 1), "++++--", "Gc", [4, 3, -5, -5, 3]),
        (7, (1, 1, 1, 1, 1, 2), "+---++", "Ga", [0, -7, 1, -1, 1, -1, 7]),
        (11, (1, 1, 3, 1, 4, 5), "+-+++-", "I", [2, 3, 3, 3, 3, -5, -5, 3, 3, 3, 3])]
ok = True
for p, t, d, G, A in ROWS:
    b = sum(1 << k for k in range(6) if d[k] == "-")
    got = class_sums(p, t, b)
    good = got == A and tail(b) == G and closes(p, t, b) is None
    ok &= good
    print("control row p=%d: class sums %s, tail %s, not closing: %s" % (p, got, tail(b), good))

SYM = {"1": (1, 1), "-1": (-1, 1), "2": (2, 1), "-2": (-2, 1), "1/2": (1, 2), "-1/2": (-1, 2),
       "4": (4, 1), "-4": (-4, 1), "1/4": (1, 4), "-1/4": (-1, 4)}
GENS = [("1",), ("-1",), ("2", "1/2"), ("-2", "-1/2"), ("4", "1/4"), ("-4", "-1/4")]
EXPECT = {5: (298, 27), 7: (288, 13), 11: (60, 1), 13: (228, 7), 17: (96, 2)}
fits = {}; data = {}; logprob = Fraction(1)
for p in (5, 7, 11, 13, 17):
    n = (p - 1) // 2
    adm = [t for t in itertools.product(range(1, n + 1), repeat=6) if gamma_product_is_one(p, t)]
    allpairs = {(t, b) for t in adm for b in range(64)}
    closing = {}
    for t, b in allpairs:
        br = closes(p, t, b)
        if br: closing[(t, b)] = br
    cl = set(closing)
    # closing pairs on placements that are not admissible must not exist (Lemma 13.4.30): checked at p <= 13
    extra = 0
    if p <= 13:
        for t in itertools.product(range(1, n + 1), repeat=6):
            if not gamma_product_is_one(p, t):
                extra += sum(1 for b in range(64) if closes(p, t, b))
    orb = orbits(p, cl); allorb = orbits(p, allpairs)
    sizes = sorted(len(o) for o in orb)
    permult = {}
    for t, b in cl: permult[tuple(sorted(t))] = permult.get(tuple(sorted(t)), 0) + 1
    good = (len(cl), len(orb)) == EXPECT[p] and extra == 0
    ok &= good
    print("\np=%d: admissible placements %d, pairs %d, closing pairs %d in %d orbits of G_p (sizes %s); closing on other placements: %d; control %s"
          % (p, len(adm), len(allpairs), len(cl), len(orb), sizes, extra, good))
    print("  closing pairs per multiset of classes:", sorted(permult.items()))
    print("  branches and tails:", sorted({(closing[x], tail(x[1])): 0 for x in cl}))
    # invariance of rho under scalings, covariance under rotations
    inv = all(rho(p, *act(p, t, b, DIH[0], u)) == rho(p, t, b) for (t, b) in list(allpairs)[:4000] for u in range(1, n + 1))
    print("  rho unchanged by every scaling (first 4000 pairs):", inv); ok &= inv
    N = len(allorb); k = len(orb)
    print("  N_p = %d orbits of G_p on the admissible pairs; C(N_p, k_p) = %d" % (N, comb(N, k)))
    logprob *= Fraction(1, comb(N, k))
    vals = sorted({r for x in cl for r in rho(p, *x)})
    print("  values of rho on the closing pairs:", vals)
    # family V
    res = {name: (num * pow(den, -1, p)) % p for name, (num, den) in SYM.items()}
    fits[p] = []
    for mask in range(1, 64):
        names = [s for i in range(6) if (mask >> i) & 1 for s in GENS[i]]
        V = {res[s] for s in names}
        pred = {x for x in allpairs if all(r in V for r in rho(p, *x))}
        if pred == cl: fits[p].append(mask)
    print("  rules of family V that give exactly the closing pairs at this level: %d of 63 %s" % (len(fits[p]), fits[p]))
    data[p] = (adm, cl)
common = set(range(1, 64))
for p in fits: common &= set(fits[p])
print("\nrules of family V that fit all five levels:", sorted(common))
print("null model: 63 * prod_p 1/C(N_p, k_p) = %s = about 2^(%.1f)" % (63 * logprob, __import__("math").log2(63 * logprob)))
print("CONTROLS:", "PASS" if ok else "FAIL")
