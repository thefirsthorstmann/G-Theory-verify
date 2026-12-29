"""Derived from the first program section_13_4_proposition_13_4_45g_the_least_degree_of_the_equations_in_the_six_bits (its closing criterion and its span test are that program's code,
copied unchanged above the marker); the part below the marker is the independent part. Question 2, statement D2 (registered before the run): for every placement t at p = 5, 7, 11, 13,
17 the set S(t) of closing sign data, a subset of F_2^6 in the bits b_k (delta_k = (-1)^(b_k)), and the least
degree D such that S(t) is the common zero set of the polynomials of degree <= D that vanish on it.

A point y lies in the common zero set of the polynomials of degree <= D vanishing on X exactly when the
evaluation vector of y on the monomials of degree <= D is in the F_2-span of the evaluation vectors of the
points of X.  So X is cut out in degree <= D exactly when no y outside X has that property.
The closing pairs are recomputed from Theorem 13.4.27 on the placements with prod gamma_(t_k) = 1 (the others
carry none: Lemma 13.4.30; section_13_4_proposition_13_4_37_the_orbits_of_the_closing_pairs_the_invariant_rho_and_the_family_v checks this at p <= 13).
Null model: for each size m that occurs, 2000 random m-subsets of F_2^6 (seed 20261227) and the fraction that
is cut out in degree <= 2 and <= 1.  A model for comparison only.
"""
import itertools, random
EDGE = [(k, (k + 1) % 6) for k in range(6)]
EPAR = [sum(1 for a, b in EDGE if (J >> a) & 1 and (J >> b) & 1) & 1 for J in range(64)]
POP = [bin(x).count("1") for x in range(64)]

def class_sums(p, t, b):
    A = [0] * p; T = sum(t)
    for J in range(64):
        c = T - 2 * sum(t[k] for k in range(6) if (J >> k) & 1)
        A[c % p] += -1 if (EPAR[J] + POP[J & b]) & 1 else 1
    return A
def tail(b):
    return (POP[b & 0b010101] & 1, POP[b & 0b101010] & 1)
def closes(p, t, b):
    A = class_sums(p, t, b); G = tail(b)
    if G in ((0, 0), (1, 1)) and all((A[r] - A[1]) % 16 == 0 for r in range(1, p)): return True
    if (G == (1, 1) and p % 4 == 1) or (G in ((1, 0), (0, 1)) and p % 4 == 3):
        leg = lambda r: 1 if pow(r, (p - 1) // 2, p) == 1 else -1
        return all((A[r] - A[0] - leg(r) * (A[1] - A[0])) % 16 == 0 for r in range(1, p))
    return False
def gamma_product_is_one(p, t):
    mask = (1 << p) - 1; a = 1
    for x in t:
        a = (((a << x) | (a >> (p - x))) ^ ((a << (p - x)) | (a >> x))) & mask
    return a == mask ^ 1

MONO = {D: [m for m in range(64) if POP[m] <= D] for D in range(7)}
def ev(y, D):
    v = 0
    for i, m in enumerate(MONO[D]):
        if m & y == m: v |= 1 << i
    return v
def in_span(basis, v):
    for bvec in basis:                       # basis kept reduced: each has a distinct leading bit
        if v ^ bvec < v: v ^= bvec
    return v == 0
def make_basis(vectors):
    basis = []
    for v in vectors:
        for bvec in basis:
            if v ^ bvec < v: v ^= bvec
        if v:
            basis.append(v); basis.sort(reverse=True)
    return basis
def least_degree(X):
    Xs = set(X)
    for D in range(7):
        basis = make_basis([ev(x, D) for x in X])
        if all(not in_span(basis, ev(y, D)) for y in range(64) if y not in Xs):
            return D
def cut_out(X, D):
    Xs = set(X); basis = make_basis([ev(x, D) for x in X])
    return all(not in_span(basis, ev(y, D)) for y in range(64) if y not in Xs)


# ---- independent part (27 December 2026) ----
# For each placement t at p = 5 with |S(t)| >= 12: the affine hull of S(t) (dimension k), and a null model
# conditioned on it: the fraction of random |S|-subsets of the hull (seed 1227, 4000 samples) cut out in degree <= 2
# in F_2^6. Also the exact count over ALL m-subsets of F_2^6 for m <= 3, and of the hull when it is small.
import itertools, random
def affine_hull(X):
    x0 = X[0]; basis = make_basis([x ^ x0 for x in X[1:]])
    pts = set()
    for c in range(1 << len(basis)):
        v = x0
        for i, b in enumerate(basis):
            if c >> i & 1: v ^= b
        pts.add(v)
    return len(basis), sorted(pts)
for m in (1, 2, 3):
    ok = sum(cut_out(list(X), 2) for X in itertools.combinations(range(64), m))
    print("all %d-subsets of F_2^6: cut out in degree <= 2: %d of %d" % (m, ok, len(list(itertools.combinations(range(64), m)))))
rng = random.Random(1227)
p = 5; n = 2; seen = {}
for t in itertools.product(range(1, n + 1), repeat=6):
    if not gamma_product_is_one(p, t): continue
    X = [b for b in range(64) if closes(p, t, b)]
    if len(X) < 12: continue
    k, H = affine_hull(X)
    key = (len(X), k)
    if key in seen: seen[key][0] += 1; continue
    good = sum(cut_out(rng.sample(H, len(X)), 2) for _ in range(4000))
    seen[key] = [1, good]
    print("p=5 t=%s |S|=%d hull dim %d (%d points); S cut out in deg<=2: %s; random %d-subsets of the hull cut out: %d of 4000"
          % (t, len(X), k, len(H), cut_out(X, 2), len(X), good))
print("summary (|S|, hull dim): [placements, cut-out count of 4000 random]:", seen)
