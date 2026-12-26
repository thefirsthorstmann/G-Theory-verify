"""Proposition 13.4.28 and the paragraph on the twists at 20, 52 and 68, checked in the form the paper states them
(25 December 2026; a corrected version of section_13_4_proposition_13_4_28_gausss_lemma_for_every_half_system.py,
which expected the product of sgn_H(1/x) over H to be (-1/p), the signs +1, -1 at p = 5 for u = 3 as well as u = 2,
and the scaling formula of the class sums without the one sign for the whole word).

A half system H modulo an odd prime p holds one member of each pair {x, -x} of nonzero residues; sgn_H(x) = +1 for x
in H and -1 for x in -H.

Pinned, all exact (integers modulo p), at p = 5, 7, 11, 13 and 17 and for every half system H (4, 8, 32, 64 and 256):
- (i) for every unit u, prod_{t in H} sgn_H(u t) = (u/p);
- (ii) the number of t in H with 1/t outside H is odd exactly when p = 1 (mod 4); the involution of H that sends t to
  the member of H congruent to +-1/t has as fixed points the member of H in {1, -1}, with 1/t = t in H, and, exactly
  when p = 1 (mod 4), the member of H among the square roots of -1, with 1/t = -t outside H;
- (iii) when p = 1 (mod 4), for every H, multiplication by every non-square and the inversion t -> 1/t keep sgn_H at
  some members of H and reverse it at others; when p = 3 (mod 4), on the half system of the nonzero squares, every
  multiplication and the inversion keep sgn_H at every member or reverse it at every member;
- the first reading: with the classes in H = {1, ..., (p - 1)/2}, a scaling by a unit u replaces t_k by the member
  t'_k of H with u t_k = s_k t'_k, s_k = sgn_H(u t_k), and delta_k by s_(k-1) s_(k+1) delta_k, and moves the class sums
  from r to u r up to one sign for the whole word: for every unit u modulo p, on 3,000 seeded random pairs at each p;
  and, as a consequence, the closing pairs (all placements) are carried onto closing pairs by a generator;
- the second reading: for every H and every nonzero x, the reflection x -> 1/x changes sgn_H exactly when x = +-t with
  t in H and 1/t outside H, the members counted in (ii);
- at 28 and 44 the half systems H_7 = {1, 2, 4} and H_11 = {1, 3, 4, 5, 9} of Lemma 13.4.5(ii) are the nonzero
  squares, on which (iii) removes both twists;
- at 20, with H = {1, 2} and u = 13 or 17, s_k = +-q_k with q = -1 at the class 2 (m = +-2 modulo 5) and +1 at the
  class 1, the sign + for u = 17 and - for u = 13, so that s_(k-1) s_(k+1) = q_(k-1) q_(k+1);
- both twists come from the square roots of -1: the fixed point in (ii) with 1/t outside H has t^2 = -1, and
  2^2 = -1 (mod 5).
"""
import itertools, random
import numpy as np
from sympy import jacobi_symbol, primitive_root

ok = True


def legendre(u, p):
    return int(jacobi_symbol(u % p, p))


def half_systems(p):
    h = (p - 1) // 2
    for choice in itertools.product([0, 1], repeat=h):
        yield frozenset((x if c == 0 else p - x) for x, c in zip(range(1, h + 1), choice))


def sgn(H, x, p):
    return 1 if x % p in H else -1


def member(H, x, p):
    return x % p if x % p in H else (-x) % p


for p in (5, 7, 11, 13, 17):
    nH = 0
    i_ok = ii_ok = fix_ok = iii_ok = second_ok = True
    squares = frozenset((x * x) % p for x in range(1, p))
    nonsq = [u for u in range(1, p) if legendre(u, p) == -1]
    for H in half_systems(p):
        nH += 1
        for u in range(1, p):
            prod = 1
            for t in H:
                prod *= sgn(H, u * t, p)
            i_ok &= (prod == legendre(u, p))
        outside = sum(1 for t in H if pow(t, -1, p) not in H)
        ii_ok &= ((outside % 2 == 1) == (p % 4 == 1))
        fixed = [t for t in H if member(H, pow(t, -1, p), p) == t]
        expect = {member(H, 1, p)}
        if p % 4 == 1:
            expect.add(member(H, int([x for x in range(1, p) if (x * x) % p == p - 1][0]), p))
        fix_ok &= set(fixed) == expect
        for t in fixed:
            inv = pow(t, -1, p)
            fix_ok &= (inv == t and t in H) if (t * t) % p == 1 else (inv == (-t) % p and inv not in H and (t * t) % p == p - 1)
        if p % 4 == 1:
            for u in nonsq:
                iii_ok &= len({sgn(H, u * t, p) for t in H}) == 2
            iii_ok &= len({sgn(H, pow(t, -1, p), p) for t in H}) == 2
        for x in range(1, p):
            t = member(H, x, p)
            changes = sgn(H, pow(x, -1, p), p) != sgn(H, x, p)
            second_ok &= changes == (pow(t, -1, p) not in H)
    if p % 4 == 3:
        H = squares
        for u in range(1, p):
            iii_ok &= len({sgn(H, u * t, p) for t in H}) == 1
        iii_ok &= len({sgn(H, pow(t, -1, p), p) for t in H}) == 1
    good = i_ok and ii_ok and fix_ok and iii_ok and second_ok
    ok &= good
    print(f"p = {p:2d}: half systems {nH}; (i) Gauss's lemma for every H and u: {i_ok}; (ii) the count of t with 1/t outside H is odd "
          f"exactly when p = 1 (mod 4): {ii_ok}, the fixed points of the involution as stated: {fix_ok}; (iii) as stated: {iii_ok}; "
          f"the second reading: {second_ok}")

h7 = frozenset({1, 2, 4}) == frozenset((x * x) % 7 for x in range(1, 7))
h11 = frozenset({1, 3, 4, 5, 9}) == frozenset((x * x) % 11 for x in range(1, 11))
ok &= h7 and h11
print(f"H_7 = {{1, 2, 4}} and H_11 = {{1, 3, 4, 5, 9}} are the nonzero squares: {h7 and h11}")

# the twisted shift at 20 (Proposition 13.4.17(i))
H5 = frozenset({1, 2})
q = {1: 1, 2: -1}
for u, eps in ((17, 1), (13, -1)):
    s = {t: sgn(H5, u * t, 5) for t in (1, 2)}
    good = all(s[t] == eps * q[t] for t in (1, 2))
    ok &= good
    print(f"p = 5, H = {{1, 2}}, u = {u}: s_k = {'+' if eps == 1 else '-'}q_k at both classes: {good}")
sq5 = (2 * 2) % 5 == 4
ok &= sq5
print(f"2^2 = -1 (mod 5): {sq5}")

# the first reading: the class sums under a scaling, up to one sign for the whole word
SUBS = np.array(list(itertools.product([0, 1], repeat=6)), dtype=np.int64)
EDGE = np.array([sum(int(x[k]) * int(x[(k + 1) % 6]) for k in range(6)) for x in SUBS])


def class_sums(t, alpha, p):
    t = np.asarray(t, dtype=np.int64)
    c = (int(t.sum()) - 2 * (SUBS @ t)) % p
    bits = (np.asarray(alpha) < 0).astype(np.int64)
    sg = 1 - 2 * ((SUBS @ bits + EDGE) % 2)
    return np.bincount(c, weights=sg, minlength=p).astype(np.int64)


random.seed(20261225)
for p in (5, 7, 11, 13, 17):
    h = (p - 1) // 2
    H = frozenset(range(1, h + 1))
    formula_ok = True
    signs_seen = set()
    for trial in range(3000):
        t = [random.randint(1, h) for _ in range(6)]
        alpha = [random.choice([1, -1]) for _ in range(6)]
        M = class_sums(t, alpha, p)
        for u in range(1, p):
            s = [sgn(H, u * tk, p) for tk in t]
            t2 = [member(H, u * tk, p) for tk in t]
            a2 = [alpha[k] * s[(k - 1) % 6] * s[(k + 1) % 6] for k in range(6)]
            M2 = class_sums(t2, a2, p)
            moved = np.array([M2[(u * c) % p] for c in range(p)])
            if np.array_equal(moved, M):
                signs_seen.add(1)
            elif np.array_equal(moved, -M):
                signs_seen.add(-1)
            else:
                formula_ok = False
    # closing pairs carried onto closing pairs by a generator (all placements)
    u = int(primitive_root(p))
    ALPH = np.array(list(itertools.product([1, -1], repeat=6)), dtype=np.int64)
    SGv = 1 - 2 * (((ALPH < 0).astype(np.int64) @ SUBS.T + EDGE[None, :]) % 2)
    PRO = [(int(a[0] * a[2] * a[4]), int(a[1] * a[3] * a[5])) for a in ALPH]
    TL = [{(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}[x] for x in PRO]
    chi = np.array([0] + [legendre(c, p) for c in range(1, p)])
    rat_t = np.array([g in ('I', 'Gc') for g in TL])
    leg_t = np.array([(g == 'Gc' and p % 4 == 1) or (g in ('Ga', 'Gb') and p % 4 == 3) for g in TL])
    index = {tuple(int(x) for x in a): i for i, a in enumerate(ALPH)}

    def closing_mask(t):
        c = (int(sum(t)) - 2 * (SUBS @ np.array(t, dtype=np.int64))) % p
        oh = np.zeros((64, p), dtype=np.int64)
        oh[np.arange(64), c] = 1
        Mv = SGv @ oh
        r = np.all(Mv[:, 1:] == Mv[:, [1]], axis=1)
        l = np.all((Mv[:, 1:] - Mv[:, [0]]) == chi[None, 1:] * (Mv[:, [1]] - Mv[:, [0]]), axis=1)
        return (r & rat_t) | (l & leg_t)

    nclose = 0
    carried = True
    for t in itertools.product(range(1, h + 1), repeat=6):
        mask = closing_mask(t)
        if not mask.any():
            continue
        s = [sgn(H, u * tk, p) for tk in t]
        t2 = tuple(member(H, u * tk, p) for tk in t)
        mask2 = closing_mask(t2)
        for ai in np.nonzero(mask)[0]:
            alpha = ALPH[ai]
            nclose += 1
            a2 = tuple(int(alpha[k] * s[(k - 1) % 6] * s[(k + 1) % 6]) for k in range(6))
            carried &= bool(mask2[index[a2]])
    ok &= formula_ok and carried
    print(f"p = {p:2d}: the first reading, class sums moved from r to u r up to one sign for the whole word, every unit u, "
          f"3,000 random pairs: {formula_ok} (signs that occur: {sorted(signs_seen)}); generator u = {u}: closing pairs {nclose}, "
          f"every one carried onto a closing pair: {carried}")
print("ALL HOLD:", ok)
