"""The companion, for the tail Gc, of the identity of the two triples; the closing pairs that the
two identities give at level 20; and the words of type Y at level 60 that the identity gives.

Places are 0, ..., 5 here (place k + 1 of the paper), read cyclically.  For a sign datum delta and
a set J, sgn(J) = (-1)^E(J) prod_{k in J} delta_k (Lemma 13.4.26 of version 8).  For three places
R and the other three R', the fibre sum A(i, j) is the sum of sgn(J) over the sets J with i
places in R and j in R'.

Pinned, all exact:
 (1) for the 12 sets R with exactly one hexagon edge, and delta of tail Gc with -1 at the two
     places off the edges and -1 at exactly one end of each edge (2 sign data on each R), every
     fibre sum A(i, j) is a_i a_j with a = (1, -1, 1, -1); for delta of tail I with +1 at the two
     places off the edges it is 1 (the identity of the text, checked again here);
 (2) at p = 5, on the classes {1, 1, 1, 2, 2, 2}, the closing sign data number 20, 16 and 12 on a
     placement whose class 1 sits on alternate places, on three consecutive places, or on an
     edge and an isolated place (2, 6 and 12 placements; 40 + 96 + 144 = 280 pairs).  On each of
     the twelve placements of the last kind, the two sign data of the identity close in the
     rational branch with A(0) - A(1) = 1, and the two of the companion close in the character
     branch with the class sums A(0), ..., A(4) = 0, 1, -1, -1, 1, that is mu = 1.  These
     24 + 24 pairs are exactly the closing pairs on {1, 1, 1, 2, 2, 2} whose fibre sums are the
     products of the one-block sums.  On one class the companion gives the class sums
     -4, -1, 3, 3, -1 (or their image under r -> 2r), which do not close;
 (3) at n = 15, in the form of Lemma 13.4.4 with the representatives (-2)^j = 1, 13, 4, 7 of the
     classes j = 0, 1, 2, 3 (the representatives that are 1 modulo 3, as in Lemma 13.4.5(i)),
     the pairs (classes, sign vector S) of type Y for which the square of
     V = sum_J (-1)^E(J) S_J zeta_15^(sigma_J . beta') is a whole number are 12, 24 and 96 on the
     three kinds of placements, with the sets A of minus signs of Rule 13.4.8; on the third kind
     the sign vectors of the identity are A = {x1, x3} and {x2, x4}, and there V = 1.

Exact integer arithmetic.  Run time a few seconds.
"""
import sys
import time
from itertools import combinations, product

import section_13_4_library_the_class_sums_and_the_exact_test_of_closing_at_an_odd_prime as C

t0 = time.time()
ok = True


def check(name, cond):
    global ok
    ok &= bool(cond)
    print(f"   {name}: {bool(cond)}")


def edges_inside(S):
    return [(k, (k + 1) % 6) for k in range(6) if k in S and (k + 1) % 6 in S]


def fibre_sums(R, delta):
    A = [[0] * 4 for _ in range(4)]
    for J in range(64):
        i = sum(1 for k in R if (J >> k) & 1)
        j = C.POPCOUNT[J] - i
        A[i][j] += C.sign_of_set(J, delta)
    return A


def is_product(A):
    return all(A[i][j] == A[i][0] * A[0][j] for i in range(4) for j in range(4))


ONE_EDGE = [frozenset(R) for R in combinations(range(6), 3) if len(edges_inside(set(R))) == 1]


def off_edge_place(S):
    e = edges_inside(S)[0]
    return [k for k in S if k not in e][0]


def sign_data_of(R, tail_name, off_sign):
    """delta of the given tail, with off_sign at the two places off the edges and -1 at exactly
    one end of each of the two edges"""
    Rp = frozenset(range(6)) - R
    out = []
    for delta in C.ALL_DELTAS:
        if C.tail(delta) != tail_name:
            continue
        if delta[off_edge_place(R)] != off_sign or delta[off_edge_place(Rp)] != off_sign:
            continue
        (a, b), (c, d) = edges_inside(R)[0], edges_inside(Rp)[0]
        if delta[a] * delta[b] == -1 and delta[c] * delta[d] == -1:
            out.append(delta)
    return out


print("(1) the identity and its companion")
check("there are 12 sets R with exactly one edge, and their complements have one edge too",
      len(ONE_EDGE) == 12 and all(frozenset(range(6)) - R in ONE_EDGE for R in ONE_EDGE))
good_I = good_Gc = True
n_I = n_Gc = 0
for R in ONE_EDGE:
    dI = sign_data_of(R, "I", 1)
    dGc = sign_data_of(R, "Gc", -1)
    n_I += len(dI)
    n_Gc += len(dGc)
    for delta in dI:
        good_I &= fibre_sums(R, delta) == [[1] * 4 for _ in range(4)]
    for delta in dGc:
        a = [1, -1, 1, -1]
        good_Gc &= fibre_sums(R, delta) == [[a[i] * a[j] for j in range(4)] for i in range(4)]
check(f"tail I, +1 off the edges: {n_I} pairs (R, delta), 2 on each R, and every fibre sum is 1", good_I and n_I == 24)
check(f"tail Gc, -1 off the edges: {n_Gc} pairs (R, delta), 2 on each R, and A(i, j) = a_i a_j with a = (1, -1, 1, -1)",
      good_Gc and n_Gc == 24)
# the other choices of the sign off the edges
other = 0
for R in ONE_EDGE:
    for delta in sign_data_of(R, "I", -1) + sign_data_of(R, "Gc", 1):
        other += is_product(fibre_sums(R, delta))
check("with the tail I and -1 off the edges, or the tail Gc and +1 off the edges, no fibre sums are products", other == 0)

print()
print("(2) level 20, the classes {1, 1, 1, 2, 2, 2}")
p = 5
by_kind = {}
n_identity = n_companion = n_split = 0
good2 = True
for R in combinations(range(6), 3):
    R = frozenset(R)
    t = tuple(1 if k in R else 2 for k in range(6))
    kind = {0: "alternate places", 2: "three consecutive places", 1: "an edge and an isolated place"}[len(edges_inside(R))]
    closing = [delta for delta in C.ALL_DELTAS if C.branch(p, t, delta) is not None]
    by_kind.setdefault(kind, []).append(len(closing))
    split_here = [delta for delta in closing if is_product(fibre_sums(R, delta))]
    n_split += len(split_here)
    if kind == "an edge and an isolated place":
        dI = sign_data_of(R, "I", 1)
        dGc = sign_data_of(R, "Gc", -1)
        for delta in dI:
            A = C.class_sums(p, t, delta)
            good2 &= C.branch(p, t, delta) == "rational" and A[0] - A[1] == 1
        for delta in dGc:
            A = C.class_sums(p, t, delta)
            good2 &= C.branch(p, t, delta) == "character" and A == [0, 1, -1, -1, 1]
            for one in ((1,) * 6, (2,) * 6):
                B = C.class_sums(p, one, delta)
                good2 &= C.branch(p, one, delta) is None and B in ([-4, -1, 3, 3, -1], [-4, 3, -1, -1, 3])
        n_identity += len(dI)
        n_companion += len(dGc)
        good2 &= sorted(split_here) == sorted(dI + dGc)
    else:
        good2 &= split_here == []
for kind, counts in by_kind.items():
    print(f"      class 1 on {kind}: {len(counts)} placements, closing sign data on each: {sorted(set(counts))}, pairs {sum(counts)}")
check("the closing sign data number 20, 16 and 12 on the 2, 6 and 12 placements, 280 pairs in all",
      {k: (len(v), set(v)) for k, v in by_kind.items()} == {"alternate places": (2, {20}),
                                                             "three consecutive places": (6, {16}),
                                                             "an edge and an isolated place": (12, {12})}
      and sum(sum(v) for v in by_kind.values()) == 280)
check(f"the identity gives {n_identity} closing pairs in the rational branch with A(0) - A(1) = 1, the companion {n_companion} "
      f"in the character branch with the class sums 0, 1, -1, -1, 1, and these are the {n_split} closing pairs whose fibre sums "
      f"are products; on one class the companion does not close",
      good2 and n_identity == 24 and n_companion == 24 and n_split == 48)

print()
print("(3) level 60, type Y, in the form of Lemma 13.4.4")
n = 15
PHI15 = [1, -1, 0, 1, -1, 1, 0, -1, 1]          # 1 - z + z^3 - z^4 + z^5 - z^7 + z^8


def reduce_mod_phi15(v):
    """v: integer coefficients of z^0..z^14 (already modulo z^15 - 1); the remainder modulo
    Phi_15, coefficients of z^0..z^7"""
    v = list(v)
    for d in range(len(v) - 1, 7, -1):
        c = v[d]
        if c:
            for i, a in enumerate(PHI15):
                v[d - 8 + i] -= c * a
    return v[:8]


check("z^15 = 1 modulo Phi_15 = 1 - z + z^3 - z^4 + z^5 - z^7 + z^8", reduce_mod_phi15([0] * 15 + [1]) == [1] + [0] * 7)


def trace_sum(beta, S):
    v = [0] * n
    for J in range(64):
        e = sum(beta[k] if (J >> k) & 1 else -beta[k] for k in range(6))
        v[e % n] += C.sign_of_set(J, S)
    return v


def square(v):
    out = [0] * n
    for i, x in enumerate(v):
        if x:
            for j, y in enumerate(v):
                if y:
                    out[(i + j) % n] += x * y
    return out


def whole(v):
    r = reduce_mod_phi15(v)
    return r[0] if all(x == 0 for x in r[1:]) else None


REP = {0: 1, 1: 13, 2: 4, 3: 7}                 # (-2)^j modulo 15
check("the representatives (-2)^j are 1 modulo 3 and are the classes of 2^j up to sign",
      all(REP[j] % 3 == 1 and REP[j] % 15 in ((2 ** j) % 15, (-(2 ** j)) % 15) and REP[j] == pow(-2, j, 15) for j in range(4)))


def labels(P):
    """u, v, x1..x4 of Rule 13.4.6 for a set P that is an edge and an isolated place"""
    Q = frozenset(range(6)) - P
    u = off_edge_place(P)
    v = [k for k in Q if (k - 1) % 6 in P and (k + 1) % 6 in P][0]
    x1 = [k for k in ((u - 1) % 6, (u + 1) % 6) if k != v][0]
    d = (x1 - u) % 6
    xs = [(u + i * d) % 6 for i in (1, 2, 3, 4)]
    assert (u + 5 * d) % 6 == v
    return u, v, xs


totals = {"alternate places": 0, "three consecutive places": 0, "an edge and an isolated place": 0}
good3 = True
zero_square = 0
values = set()
n_identity15 = 0
good_identity15 = True
for c in (0, 1):
    for P in combinations(range(6), 3):
        P = frozenset(P)
        beta = [REP[c] if k in P else REP[c + 2] for k in range(6)]
        kind = {0: "alternate places", 2: "three consecutive places", 1: "an edge and an isolated place"}[len(edges_inside(P))]
        closing_A = []
        for S in C.ALL_DELTAS:
            w = whole(square(trace_sum(beta, S)))
            if w is not None:
                if w == 0:
                    zero_square += 1
                values.add(w)
                closing_A.append(frozenset(k for k in range(6) if S[k] == -1))
        totals[kind] += len(closing_A)
        if kind == "alternate places":
            expected = [frozenset({k, k + 3}) for k in range(3)]
        elif kind == "three consecutive places":
            mid = [k for k in P if (k - 1) % 6 in P and (k + 1) % 6 in P][0]
            expected = [frozenset({k, k + 3}) for k in range(3) if mid not in (k, k + 3)]
        else:
            u, v, x = labels(P)
            expected = [frozenset({x[1], x[2]}), frozenset({x[0], x[2]}), frozenset({x[1], x[3]}), frozenset(x)]
            for S in sign_data_of(P, "I", 1):
                n_identity15 += 1
                A = frozenset(k for k in range(6) if S[k] == -1)
                r = reduce_mod_phi15(trace_sum(beta, S))
                good_identity15 &= A in (frozenset({x[0], x[2]}), frozenset({x[1], x[3]})) and r == [1] + [0] * 7
        good3 &= sorted(map(sorted, closing_A)) == sorted(map(sorted, expected))
print(f"      pairs of type Y with a whole square, by the kind of the places of a class: {totals}")
print(f"      the whole squares that occur: {sorted(values)}; squares equal to 0: {zero_square}")
check("they number 12, 24 and 96, with the sets A of Rule 13.4.8", good3 and list(totals.values()) == [12, 24, 96])
check(f"the sign vectors of the identity are A = {{x1, x3}} and {{x2, x4}}, {n_identity15} pairs, and there V = 1",
      good_identity15 and n_identity15 == 48)

print()
print("ALL HOLD:", ok)
print(f"({time.time() - t0:.1f} s)")
sys.exit(0 if ok else 1)
