"""The pairs (partition of the six places, sign datum) whose signed sums split over the blocks,
and the closing pairs at the levels 4p that they give.

For a sign datum delta and a set J of places, sgn(J) = (-1)^E(J) prod_{k in J} delta_k, with
E(J) the number of hexagon edges inside J (Lemma 13.4.26 of version 8).  For a partition of the
places into blocks b_1, ..., b_m the fibre sums are

    A(i_1, ..., i_m) = sum of sgn(J) over the sets J with |J meet b_c| = i_c for every c.

The pair (partition, delta) is called split here when A(i_1, ..., i_m) is the product of the
one-block sums A(0, ..., i_c, ..., 0).  Then, for any classes t_c on the blocks and any odd
modulus n, the class sums satisfy

    sum_r A(r) zeta^r = prod_c phi_c(zeta^(t_c)),   phi_c(u) = sum_i A(i e_c) u^(|b_c| - 2i),

an identity that does not know the modulus.

Pinned, all exact:
 (1) the identity of Proposition 13.4.43: for three places R with exactly one edge, R' the other
     three, and delta of tail I with +1 at the two places off the edges and -1 at exactly one
     end of each edge, the pair ({R, R'}, delta) is split with
     phi(u) = u^3 + u + u^-1 + u^-3 on both blocks (12 sets R, 2 sign data; 12 pairs
     (partition, delta), since R and R' give one partition);
 (2) the list of all split pairs with at least two blocks, up to rotation and reflection;
 (3) the value prod_c phi_c at p = 5, 7, 11, 13, 17 for the identity (1): it is 1 at 5 for all
     classes, -1 at 17 exactly when the classes are a and 4a up to sign, and not rational at 7,
     11, 13 and at the other classes at 17;
 (4) at each p, the number of closing pairs whose partition by equal classes is split with its
     sign datum, and the number of those given by the identity (1);
 (5) at 44 and 52 no closing pair is split; at 68 every closing pair is, by the identity (1).

Exact arithmetic (integers; values in Z[zeta_p] as coefficient vectors modulo Phi_p).
Run time about a minute.
"""
import sys
import time
from itertools import product
from collections import Counter

import section_13_4_library_the_class_sums_and_the_exact_test_of_closing_at_an_odd_prime as C

t0 = time.time()
ok = True


def check(name, cond):
    global ok
    ok &= bool(cond)
    print(f"   {name}: {bool(cond)}")


def set_partitions(n):
    """all set partitions of range(n) as tuples of block labels in restricted growth form"""
    def rec(prefix, m):
        if len(prefix) == n:
            yield tuple(prefix)
            return
        for lab in range(m + 1):
            yield from rec(prefix + [lab], max(m, lab + 1))
    yield from rec([], 0)


PARTS = list(set_partitions(6))
SGN = {delta: [C.sign_of_set(J, delta) for J in range(64)] for delta in C.ALL_DELTAS}


def fibre_sums(lab, delta):
    m = max(lab) + 1
    A = Counter()
    sg = SGN[delta]
    for J in range(64):
        idx = [0] * m
        for k in range(6):
            if (J >> k) & 1:
                idx[lab[k]] += 1
        A[tuple(idx)] += sg[J]
    return m, A


def is_split(lab, delta):
    m, A = fibre_sums(lab, delta)
    sizes = [lab.count(c) for c in range(m)]
    one = []
    for c in range(m):
        one.append([A[tuple(i if d == c else 0 for d in range(m))] for i in range(sizes[c] + 1)])
    for idx in product(*[range(s + 1) for s in sizes]):
        v = 1
        for c in range(m):
            v *= one[c][idx[c]]
        if A[idx] != v:
            return False, None
    return True, one


def canon_partition(lab):
    """relabel blocks in order of first appearance"""
    seen = {}
    out = []
    for x in lab:
        if x not in seen:
            seen[x] = len(seen)
        out.append(seen[x])
    return tuple(out)


def dihedral_images(lab, delta):
    for rot in range(6):
        for refl in (False, True):
            perm = [((-k if refl else k) + rot) % 6 for k in range(6)]     # new place of old place k
            lab2 = [0] * 6
            del2 = [0] * 6
            for k in range(6):
                lab2[perm[k]] = lab[k]
                del2[perm[k]] = delta[k]
            yield canon_partition(lab2), tuple(del2)


print("(1) the identity of the text")
count1 = 0
identity_pairs = set()
good1 = True
for a in range(6):
    for R in ({a, (a + 1) % 6, (a + 3) % 6}, {a, (a + 1) % 6, (a + 4) % 6}):
        Rp = set(range(6)) - R
        def edge_and_isolated(S):
            e = [(k, (k + 1) % 6) for k in range(6) if k in S and (k + 1) % 6 in S]
            assert len(e) == 1
            iso = [k for k in S if k not in e[0]][0]
            return e[0], iso
        eR, bR = edge_and_isolated(R)
        eRp, bRp = edge_and_isolated(Rp)
        lab = canon_partition(tuple(0 if k in R else 1 for k in range(6)))
        for delta in C.ALL_DELTAS:
            if C.tail(delta) != "I" or delta[bR] != 1 or delta[bRp] != 1:
                continue
            if delta[eR[0]] * delta[eR[1]] != -1 or delta[eRp[0]] * delta[eRp[1]] != -1:
                continue
            sp, one = is_split(lab, delta)
            good1 &= sp and one == [[1, 1, 1, 1], [1, 1, 1, 1]]
            identity_pairs.add((lab, delta))
            count1 += 1
check(f"the {count1} pairs (R, delta) of the identity (12 sets R, 2 sign data) are split with one-block sums 1, 1, 1, 1; "
      f"as pairs (partition, delta) they are {len(identity_pairs)}, since R and R' give one partition",
      good1 and count1 == 24 and len(identity_pairs) == 12)

print()
print("(2) all split pairs with at least two blocks, up to rotation and reflection")
split = {}
for lab in PARTS:
    if max(lab) == 0:
        continue
    for delta in C.ALL_DELTAS:
        sp, one = is_split(lab, delta)
        if sp:
            split[(lab, delta)] = one
print(f"      split pairs with at least two blocks: {len(split)}")
seen = set()
classes = []
for key in sorted(split):
    if key in seen:
        continue
    orb = set(dihedral_images(*key))
    seen |= orb
    classes.append((key, len(orb)))
by_blocks = Counter()
for (lab, delta), size in classes:
    one = split[(lab, delta)]
    by_blocks[max(lab) + 1] += size
    print(f"      blocks {lab}, delta {''.join('+' if d == 1 else '-' for d in delta)}, tail {C.tail(delta)}, "
          f"orbit of {size}; one-block sums {one}; in the identity (1): {(lab, delta) in identity_pairs}")
print(f"      split pairs by the number of blocks: {sorted(by_blocks.items())}")
check("every pair of the identity (1) is in the list, and the list is closed under rotation and reflection",
      identity_pairs <= set(split) and sum(s for _, s in classes) == len(split))


# values in Z[zeta_p]: vectors of length p modulo the all-ones vector
def laurent_value(coeffs, t, p):
    """sum_i coeffs[i] zeta^(t (n - 2i)) as a vector of length p, n = len(coeffs) - 1"""
    n = len(coeffs) - 1
    v = [0] * p
    for i, c in enumerate(coeffs):
        v[(t * (n - 2 * i)) % p] += c
    return v


def mul(a, b, p):
    out = [0] * p
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[(i + j) % p] += x * y
    return out


def rational_value(v):
    """the rational number equal to the element, or None; the element is sum v_r zeta^r"""
    w = [x - v[1] for x in v]
    if all(x == 0 for x in w[1:]):
        return w[0]
    return None


print()
print("(3) the value of the identity (1) at the primes")
phi = [1, 1, 1, 1]
for p in (5, 7, 11, 13, 17):
    h = (p - 1) // 2
    vals = Counter()
    for a in range(1, h + 1):
        for b in range(1, h + 1):
            v = rational_value(mul(laurent_value(phi, a, p), laurent_value(phi, b, p), p))
            rel = "b = 4a up to sign" if C.cls(4 * a, p) == b else ("b = a/4 up to sign" if C.cls(4 * b, p) == a else "other")
            vals[(rel if p == 17 else "all", v)] += 1
    print(f"      p = {p}: (classes, rational value or None): {sorted(vals.items(), key=str)}")
    if p == 5:
        check("at 5 the value is 1 for all classes", set(vals) == {("all", 1)})
    elif p == 17:
        check("at 17 the value is -1 when the classes are a and 4a up to sign, and not rational otherwise",
              all((v == -1) == (rel != "other") and (v is None) == (rel == "other") for rel, v in vals))
    else:
        check(f"at {p} the value is rational for no classes", set(v for _, v in vals) == {None})

# at fifteenth roots of unity: the value with the classes a and 4a
from sympy import symbols, Poly, cyclotomic_poly
zz = symbols("z")
Phi15 = Poly(cyclotomic_poly(15, zz), zz)
val15 = []
for a in (1, 2, 4, 7):
    v = mul(laurent_value(phi, a, 15), laurent_value(phi, (4 * a) % 15, 15), 15)
    P = Poly(sum(c * zz**r for r, c in enumerate(v)) - 1, zz)
    val15.append(P.rem(Phi15).is_zero)
check("at the fifteenth roots of unity the value is 1 when the classes are a and 4a (a = 1, 2, 4, 7)", all(val15))

print()
print("(4), (5) the closing pairs whose partition by equal classes is split")
summary = {}
identity_deltas = {d for _, d in identity_pairs}
for p in (5, 7, 11, 13, 17):
    h = (p - 1) // 2
    total = n_one = n_split = n_id = 0
    for t in product(range(1, h + 1), repeat=6):
        if not C.is_one_in_A(C.product_of_gammas(t, p), p):
            continue
        lab = canon_partition(t)
        for delta in C.ALL_DELTAS:
            if C.branch(p, t, delta) is None:
                continue
            total += 1
            if max(lab) == 0:
                # one class: the hexagon is one block, where splitting says nothing; the pair is
                # given by the identity when its sign datum is one of the identity's
                n_one += 1
                if delta in identity_deltas:
                    n_id += 1
                continue
            if (lab, delta) in split:
                n_split += 1
                if (lab, delta) in identity_pairs:
                    n_id += 1
    summary[p] = (total, n_one, n_split, n_id)
    print(f"      p = {p}: closing pairs {total}; on one class {n_one}; on two or more classes with a split partition {n_split}; "
          f"given by the identity (1): {n_id}")
check("the closing pairs number 298, 288, 60, 228, 96", [summary[p][0] for p in (5, 7, 11, 13, 17)] == [298, 288, 60, 228, 96])
check("at 68 all 96 closing pairs are given by the identity (1)", summary[17] == (96, 0, 96, 96))
check("at 44 and at 52 no closing pair is split", summary[11][1:] == (0, 0, 0) and summary[13][1:] == (0, 0, 0))
check("at 20 the identity (1) gives 36 closing pairs, 12 of them on one class", summary[5][3] == 36)

print()
print("ALL HOLD:", ok)
print(f"({time.time() - t0:.1f} s)")
sys.exit(0 if ok else 1)
