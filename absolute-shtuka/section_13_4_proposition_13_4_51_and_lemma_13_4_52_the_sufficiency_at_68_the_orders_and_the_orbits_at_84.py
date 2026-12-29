"""The statements used in the proofs by hand of steps 4, 7 and 8, of the sufficiency at 68 and
of the fourteen orbits at 84, each checked exactly.

The proofs are written in the paper; this program checks every statement
those proofs use, so that a slip of the hand would show here.

(A) Step 7, the orders of theta = z + 1/z modulo 2 at n = 5, 9, 15 and 21.
    - n = 5: theta^2 + theta + 1 = 0 in F_2[z]/(Phi_5), so theta has order 3.
    - n = 9: theta^8 = theta and theta is not 1, so theta has order 7.
    - n = 15: theta^16 = theta; theta^3 + 1 and theta^5 + 1 have the supports {0, 1, 3, 12, 14}
      and {0, 3, 5, 10, 12}; neither is of the form u(r mod 5) + v(r mod 3), as one mixed
      difference shows; so theta has order 15.
    - n = 21: theta^64 = theta; theta^9 + 1 and theta^21 + 1 have the supports {0, 7, 9, 12, 14}
      and {0, 2, 8, 10, 11, 13, 19}; neither is of the form u(r mod 7) + v(r mod 3); so theta
      has order 63.
    - the criterion used: for n = 15 and 21 an element of F_2[z]/(z^n - 1) is divisible by Phi_n
      exactly when its coefficients are u(r mod a) + v(r mod 3) with a = 5 or 7.

(B) Step 8 and Proposition 13.4.36(i) at 17: the multisets of six classes modulo 17 whose
    product of gammas is 1 are exactly the twelve that merge to one orbit of doubling.

(C) Step 4, the two counts at 36: among the 90 vectors t in which each value of Z/3 occurs
    twice, the six edge sums take each value twice exactly when the three pairs of equal values
    are three edges (2 matchings), three axes (1) or an axis and two short diagonals (3);
    6 labellings each give 36 vectors, and the first two kinds give the 18 with distinct values
    on the odd places.

(D) Sufficiency at 68: for every word of Proposition 13.4.40 all sixteen fibre sums are 1, and
    the quantities of the hand proof hold: the six sums named there, A(1,1) = 1 by the four
    edges between R and R', and the sum of all class sums equal to +16.

(E) The fourteen orbits at 84: the 72 symmetries fix 720, 6 (four elements), 18 (four), 48 (one)
    and 48 (three) placements, 1008 in all, so there are 1008/72 = 14 orbits; the stabilisers
    have orders 6 (12 placements), 3 (24), 2 (36 + 144) and 1 (504), so the orbit sizes are
    12, 24, 36 five times and 72 seven times.

Exact arithmetic.  Run time a few seconds.
"""
import sys
import time
from itertools import product, permutations, combinations, combinations_with_replacement
from collections import Counter

import section_13_4_library_the_class_sums_and_the_exact_test_of_closing_at_an_odd_prime as C

t0 = time.time()
ok = True


def check(name, cond):
    global ok
    ok &= bool(cond)
    print(f"   {name}: {bool(cond)}")


# ------------------------------------------------------------------ F_2 polynomials as integers
def pdeg(a):
    return a.bit_length() - 1


def pmod(a, m):
    dm = pdeg(m)
    while a and pdeg(a) >= dm:
        a ^= m << (pdeg(a) - dm)
    return a


def pmul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def cyclotomic_mod2(n):
    """Phi_n over F_2, from z^n - 1 = prod over d | n of Phi_d"""
    from sympy import cyclotomic_poly, Poly, symbols
    zz = symbols("z")
    co = Poly(cyclotomic_poly(n, zz), zz).all_coeffs()
    v = 0
    for c in co:
        v = (v << 1) | (int(c) & 1)
    return v


def from_support(S, n):
    v = 0
    for r in S:
        v ^= 1 << (r % n)
    return v


def gamma_product(ts, n):
    x = 1
    for t in ts:
        x = C.rot(x, t, n) ^ C.rot(x, -t, n)
    return x


print("(A) step 7: the orders of theta = z + 1/z modulo 2")
# n = 5
n = 5
Phi = cyclotomic_mod2(5)
theta = from_support([1, 4], 5)
theta2 = gamma_product([2], 5)
check("n = 5: theta^2 + theta + 1 is Phi_5, so it vanishes", (theta ^ theta2 ^ 1) == Phi)
# n = 9
n = 9
Phi = cyclotomic_mod2(9)
theta = from_support([1, 8], 9)
theta8 = gamma_product([8], 9)
check("n = 9: theta^8 = theta as elements of F_2[z]/(z^9 - 1)", theta8 == theta)
check("n = 9: theta + 1 = z^8 (z^2 + z + 1) is not divisible by Phi_9", pmod(theta ^ 1, Phi) != 0)
check("n = 9: theta^7 = 1 modulo Phi_9", pmod(gamma_product([1, 2, 4], 9) ^ 1, Phi) == 0)


def coset_form_set(n, a):
    """all elements u(r mod a) + v(r mod 3) of F_2[z]/(z^n - 1), n = 3a"""
    out = set()
    for u in product((0, 1), repeat=a):
        for v in product((0, 1), repeat=3):
            x = 0
            for r in range(n):
                if u[r % a] ^ v[r % 3]:
                    x |= 1 << r
            out.add(x)
    return out


def mixed_difference(x, n, a, i0, i1, j0, j1):
    """x as a function a(i, j) of (r mod 3, r mod a); return a(i0,j0)+a(i0,j1)+a(i1,j0)+a(i1,j1) mod 2"""
    def val(i, j):
        for r in range(n):
            if r % 3 == i and r % a == j:
                return (x >> r) & 1
    return val(i0, j0) ^ val(i0, j1) ^ val(i1, j0) ^ val(i1, j1)


for n, a, powers in ((15, 5, (3, 5)), (21, 7, (9, 21))):
    Phi = cyclotomic_mod2(n)
    # the multiples of Phi_n in F_2[z]/(z^n - 1) are Phi_n q for deg q < n - deg Phi_n
    multiples = {pmul(Phi, q) for q in range(1 << (n - pdeg(Phi)))}
    cs = coset_form_set(n, a)
    check(f"n = {n}: the multiples of Phi_{n} are exactly the {len(cs)} elements u(r mod {a}) + v(r mod 3)",
          multiples == cs)
    bits = n.bit_length()
    ordfield = {15: 16, 21: 64}[n]
    check(f"n = {n}: theta^{ordfield} = theta in F_2[z]/(z^{n} - 1)",
          gamma_product([ordfield % n], n) == gamma_product([1], n))
    full_order_exp = ordfield - 1
    # theta^e as a product over the binary digits of e
    def theta_pow(e):
        return gamma_product([pow(2, i, n) for i in range(e.bit_length()) if (e >> i) & 1], n)
    check(f"n = {n}: theta^{full_order_exp} = 1 modulo Phi_{n}", pmod(theta_pow(full_order_exp) ^ 1, Phi) == 0)
    for e in powers:
        x = theta_pow(e) ^ 1
        print(f"      theta^{e} + 1 has the support {C.support(x, n)}")
        check(f"n = {n}: theta^{e} is not 1 modulo Phi_{n}", pmod(x, Phi) != 0 and x not in cs)

# the supports and the mixed differences quoted in the text
check("n = 15: support of theta^3 + 1 is {0, 1, 3, 12, 14}", C.support(gamma_product([1, 2], 15) ^ 1, 15) == [0, 1, 3, 12, 14])
check("n = 15: its mixed difference at rows 1, 2 and columns 0, 1 is 1",
      mixed_difference(gamma_product([1, 2], 15) ^ 1, 15, 5, 1, 2, 0, 1) == 1)
check("n = 15: support of theta^5 + 1 is {0, 3, 5, 10, 12}", C.support(gamma_product([1, 4], 15) ^ 1, 15) == [0, 3, 5, 10, 12])
check("n = 15: its mixed difference at rows 0, 1 and columns 1, 2 is 1",
      mixed_difference(gamma_product([1, 4], 15) ^ 1, 15, 5, 0, 1, 1, 2) == 1)
check("n = 21: support of theta^9 + 1 is {0, 7, 9, 12, 14}", C.support(gamma_product([1, 8], 21) ^ 1, 21) == [0, 7, 9, 12, 14])
check("n = 21: its mixed difference at rows 0, 1 and columns 1, 2 is 1",
      mixed_difference(gamma_product([1, 8], 21) ^ 1, 21, 7, 0, 1, 1, 2) == 1)
check("n = 21: support of theta^21 + 1 is {0, 2, 8, 10, 11, 13, 19}",
      C.support(gamma_product([1, 4, 16], 21) ^ 1, 21) == [0, 2, 8, 10, 11, 13, 19])
check("n = 21: its mixed difference at rows 0, 1 and columns 0, 1 is 1",
      mixed_difference(gamma_product([1, 4, 16], 21) ^ 1, 21, 7, 0, 1, 0, 1) == 1)

print()
print("(B) step 8 and Proposition 13.4.36(i) at 17")
p = 17
good = []
for ms in combinations_with_replacement(range(1, 9), 6):
    if C.is_one_in_A(C.product_of_gammas(ms, p), p):
        good.append(ms)
orbits = [frozenset(C.cls(r * pow(2, i, p), p) for i in range(4)) for r in (1, 3)]
merge_ok = True
for ms in combinations_with_replacement(range(1, 9), 6):
    # merge equal classes: t, t -> 2t, repeatedly
    cnt = Counter(ms)
    changed = True
    while changed:
        changed = False
        for t in list(cnt):
            if cnt[t] >= 2:
                cnt[t] -= 2
                if cnt[t] == 0:
                    del cnt[t]
                cnt[C.cls(2 * t, p)] += 1
                changed = True
                break
    merged = frozenset(cnt)
    is_one_orbit = all(v == 1 for v in cnt.values()) and merged in orbits
    merge_ok &= (is_one_orbit == (ms in good))
check(f"p = 17: {len(good)} multisets of six classes have product 1, and they are those merging to one orbit",
      len(good) == 12 and merge_ok)
check("p = 17: gamma_1 gamma_4 (= gamma_1^5) and gamma_1 gamma_2 (= gamma_1^3) are not 1, each with 4 terms",
      not C.is_one_in_A(C.product_of_gammas([1, 4], p), p) and not C.is_one_in_A(C.product_of_gammas([1, 2], p), p)
      and len(C.support(C.product_of_gammas([1, 4], p), p)) == 4 and len(C.support(C.product_of_gammas([1, 2], p), p)) == 4)

print()
print("(C) step 4: the two counts at 36")
vectors = [t for t in product(range(3), repeat=6) if all(t.count(v) == 2 for v in range(3))]
check("there are 90 vectors t with each value twice", len(vectors) == 90)


def edge_sums_balanced(t):
    return sorted((t[k] + t[(k + 1) % 6]) % 3 for k in range(6)) == [0, 0, 1, 1, 2, 2]


def matching_of(t):
    return frozenset(frozenset(k for k in range(6) if t[k] == v) for v in range(3))


def kind(m):
    d = sorted(min((b - a) % 6, (a - b) % 6) for a, b in (sorted(pr) for pr in m))
    return {(1, 1, 1): "three edges", (1, 1, 3): "an axis and two edges", (3, 3, 3): "three axes",
            (2, 2, 3): "an axis and two short diagonals", (1, 2, 2): "an edge and two short diagonals"}[tuple(d)]


by_matching = {}
for t in vectors:
    by_matching.setdefault(matching_of(t), []).append(edge_sums_balanced(t))
check("15 matchings, 6 labellings each, and the condition depends only on the matching",
      len(by_matching) == 15 and all(len(v) == 6 and len(set(v)) == 1 for v in by_matching.values()))
kinds = Counter(kind(m) for m in by_matching)
goodkinds = Counter(kind(m) for m, v in by_matching.items() if v[0])
print("      matchings by kind:", dict(kinds))
print("      matchings whose edge sums take each value twice, by kind:", dict(goodkinds))
check("the kinds are 2, 3, 1, 3 and 6 matchings; the balanced ones are the 2, 1 and 3",
      kinds == Counter({"three edges": 2, "an axis and two edges": 3, "three axes": 1,
                        "an axis and two short diagonals": 3, "an edge and two short diagonals": 6})
      and goodkinds == Counter({"three edges": 2, "three axes": 1, "an axis and two short diagonals": 3}))
n36 = sum(1 for t in vectors if edge_sums_balanced(t))
n18 = sum(1 for t in vectors if edge_sums_balanced(t) and len({t[0], t[2], t[4]}) == 3)
check(f"balanced vectors: {n36} (expected 36); of them with distinct values on the odd places: {n18} (expected 18)",
      n36 == 36 and n18 == 18)
check("the 18 are exactly those whose pairs are three edges or three axes",
      all((len({t[0], t[2], t[4]}) == 3) == (kind(matching_of(t)) in ("three edges", "three axes"))
          for t in vectors if edge_sums_balanced(t)))

print()
print("(D) sufficiency at 68")
p = 17
words = 0
all_one = True
hand_ok = True
for (a, b) in ((1, 4), (2, 8), (3, 5), (6, 7)):
    for Rset in combinations(range(6), 3):
        Rp = [k for k in range(6) if k not in Rset]
        def edges_in(S):
            return [(k, (k + 1) % 6) for k in range(6) if k in S and (k + 1) % 6 in S]
        if len(edges_in(Rset)) != 1 or len(edges_in(Rp)) != 1:
            continue
        for which, (cR, cRp) in enumerate(((a, b), (b, a))):
            if which == 1:
                continue    # the set R runs over all triples, so (b, a) is the same word with R and R' exchanged
            t = [cR if k in Rset else cRp for k in range(6)]
            eR, eRp = edges_in(Rset)[0], edges_in(Rp)[0]
            isoR = [k for k in Rset if k not in eR][0]
            isoRp = [k for k in Rp if k not in eRp][0]
            for delta in C.ALL_DELTAS:
                if C.tail(delta) != "I":
                    continue
                if delta[isoR] != 1 or delta[isoRp] != 1:
                    continue
                if delta[eR[0]] * delta[eR[1]] != -1 or delta[eRp[0]] * delta[eRp[1]] != -1:
                    continue
                words += 1
                # the sixteen fibre sums
                fib = Counter()
                for J in range(64):
                    i = sum(1 for k in Rset if (J >> k) & 1)
                    j = sum(1 for k in Rp if (J >> k) & 1)
                    fib[(i, j)] += C.sign_of_set(J, delta)
                all_one &= all(fib[(i, j)] == 1 for i in range(4) for j in range(4))
                A = C.class_sums(p, t, delta)
                all_one &= (A[0] == 0 and all(A[r] == 1 for r in range(1, p)))
                # the hand quantities
                sR = sum(delta[k] for k in Rset)
                sRp = sum(delta[k] for k in Rp)
                between = sum(delta[k] * delta[(k + 1) % 6] for k in range(6)
                              if (k in Rset) != ((k + 1) % 6 in Rset))
                hand_ok &= (sR == 1 and sRp == 1 and fib[(1, 1)] == sR * sRp - 2 * between and between == 0)
                hand_ok &= (sum(A) == 16)
check(f"the words of Proposition 13.4.40 number {words} (expected 96)", words == 96)
check("at each of them the sixteen fibre sums are 1, A(0) = 0 and A(r) = 1 off 0", all_one)
check("at each of them the sums over R and R' are 1, the four edges between R and R' sum to 0, "
      "A(1,1) = 1 - 2.0 = 1, and the sum of the class sums is +16", hand_ok)
# the bijection (i, j) -> residue for both signs of the second class
check("the residues 15 - 2i - 8j and -9 - 2i + 8j (0 <= i, j <= 3) are the sixteen nonzero residues, once each",
      sorted((15 - 2 * i - 8 * j) % 17 for i in range(4) for j in range(4)) == list(range(1, 17))
      and sorted((-9 - 2 * i + 8 * j) % 17 for i in range(4) for j in range(4)) == list(range(1, 17)))

print()
print("(E) the fourteen orbits of placements at 84")
placements = list(permutations(range(6)))


def act(elem, j):
    """elem = (kind, c, h): kind 'r': k -> k + c; kind 's': k -> c - k; then add h to the classes.
    (g.j)(k) = j(g^-1 k) + h"""
    kind_, c, h = elem
    if kind_ == "r":
        return tuple((j[(k - c) % 6] + h) % 6 for k in range(6))
    return tuple((j[(c - k) % 6] + h) % 6 for k in range(6))


group = [(kd, c, h) for kd in ("r", "s") for c in range(6) for h in range(6)]
check("the group has 72 elements", len(group) == 72)
fixcount = {}
for el in group:
    fixcount[el] = sum(1 for j in placements if act(el, j) == j)
total_fixed = sum(fixcount.values())
nz = Counter()
for el, c in fixcount.items():
    if c:
        nz[(el[0], "c=%d" % el[1], "h=%d" % el[2], c)] += 1
print("      elements with fixed placements (kind, c, h, number fixed):")
for key in sorted(nz):
    print("        ", key)
expected_fix = {("r", 0, 0): 720, ("r", 1, 1): 6, ("r", 1, 5): 6, ("r", 5, 1): 6, ("r", 5, 5): 6,
                ("r", 2, 2): 18, ("r", 2, 4): 18, ("r", 4, 2): 18, ("r", 4, 4): 18,
                ("r", 3, 3): 48, ("s", 1, 3): 48, ("s", 3, 3): 48, ("s", 5, 3): 48}
check("the fixed-point counts are 720; 6 four times; 18 four times; 48 for the half turn with the shift 3;"
      " 48 for each reflection through two edge midpoints with the shift 3; 0 otherwise",
      all(fixcount[el] == expected_fix.get(el, 0) for el in group))
check(f"the sum of the fixed-point counts is {total_fixed} = 72 x 14", total_fixed == 1008 and total_fixed == 72 * 14)
# orbits and stabilisers
seen = set()
sizes = []
for j in placements:
    if j in seen:
        continue
    orb = {act(el, j) for el in group}
    seen |= orb
    sizes.append(len(orb))
check(f"orbit sizes: {sorted(Counter(sizes).items())}", Counter(sizes) == Counter({12: 1, 24: 1, 36: 5, 72: 7}))
stab = Counter(sum(1 for el in group if act(el, j) == j) for j in placements)
check(f"placements by the order of their stabiliser: {sorted(stab.items())}",
      stab == Counter({6: 12, 3: 24, 2: 180, 1: 504}))
ap = [j for j in placements if all((j[(k + 1) % 6] - j[k]) % 6 == (j[1] - j[0]) % 6 for k in range(6))]
check("the 12 placements with stabiliser of order 6 are those with one step 1 or 5 at every edge",
      len(ap) == 12 and all(sum(1 for el in group if act(el, j) == j) == 6 for j in ap))
c_only = [j for j in placements if act(("r", 3, 3), j) == j and j not in ap]
d_any = [j for j in placements if any(act(("s", c, 3), j) == j for c in (1, 3, 5))]
check(f"fixed by the half turn with the shift 3 and not of one step: {len(c_only)} (expected 36);"
      f" fixed by a reflection with the shift 3: {len(d_any)} (expected 144)", len(c_only) == 36 and len(d_any) == 144)

print()
print("ALL HOLD:", ok)
print(f"({time.time() - t0:.1f} s)")
sys.exit(0 if ok else 1)
