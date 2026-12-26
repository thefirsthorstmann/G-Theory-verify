"""The twist of a half system, second program: three checks of the first program corrected
(25 December 2026; Proposition 13.4.28(ii) and the paragraph on the twists at 20, 52 and 68).

The first program, section_13_4_proposition_13_4_28_gausss_lemma_for_every_half_system.py (run at 00:21 UTC, output kept unchanged), printed
ALL HOLD: False.  Its three failing checks were slips in the statements checked, not in Gauss's lemma:
- it checked prod_{x in H} sgn_H(1/x) = (-1/p); the product is -(-1/p).  The involution x -> (the member of H
  congruent to +-1/x) pairs the members of H; a pair contributes +1, the fixed point 1 contributes +1, and the
  fixed point with x^2 = -1, present exactly when p = 1 (mod 4), contributes -1.  So the number of x in H with
  1/x not in H is odd exactly when p = 1 (mod 4), as the first docstring said in words;
- it checked s_k = q_k at p = 5 for u = 2 and u = 3; for u = 3, s_k = -q_k.  The factor that enters the sign datum
  is s_(k-1) s_(k+1) = q_(k-1) q_(k+1) for both, and 13 = 3, 17 = 2 (mod 5);
- it checked that the class sums of the scaled pair are those of the pair moved from c to u c; they are, up to one
  sign for the whole pair, w(eps)/w(eps') in the notation of Lemma N.1 (the weights on the hexagon), as the
  paragraph after Proposition 13.4.28 states.  The first program took the scaling formula of Lemma N.5 without this
  sign; the closing statement of Lemma N.5 does not depend on it, and the first program's check that every closing
  pair is carried onto a closing pair passed at every prime.

Pinned, all exact (integers modulo p):
- for p = 5, 7, 11, 13, 17 and every half system H, the number of x in H with 1/x not in H is odd exactly when
  p = 1 (mod 4), and prod_{x in H} sgn_H(1/x) = -(-1/p);
- at p = 5 with H = {1, 2}: for u = 2 and u = 3, s_k = sgn_H(u t_k) is a constant multiple of q_k (q = +1 at t = 1,
  -1 at t = 2), so s_(k-1) s_(k+1) = q_(k-1) q_(k+1) at every place of every placement;
- for p = 5, 7, 11, 13, 17, a generator u and H = {1, ..., (p - 1)/2}, on 3,000 seeded random pairs each, the class
  sums of the scaled pair at u c equal the class sums of the pair at c times one sign for the whole pair; the number
  of pairs with each sign is printed.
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


for p in (5, 7, 11, 13, 17):
    good = True
    nH = 0
    for H in half_systems(p):
        nH += 1
        n_out = sum(1 for x in H if pow(x, -1, p) not in H)
        prod = 1
        for x in H:
            prod *= sgn(H, pow(x, -1, p), p)
        good &= ((n_out % 2 == 1) == (p % 4 == 1)) and prod == -legendre(-1, p)
    ok &= good
    print(f"p = {p:2d}: {nH} half systems; the number of x in H with 1/x outside H is odd exactly when p = 1 (mod 4), "
          f"and the product of sgn_H(1/x) is -(-1/p), for every H: {good}")

H5 = frozenset({1, 2})
q = {1: 1, 2: -1}
for u in (2, 3):
    s = {t: sgn(H5, u * t, 5) for t in (1, 2)}
    const = s[1] * q[1] == s[2] * q[2]
    factor_ok = True
    for t in itertools.product((1, 2), repeat=6):
        for k in range(6):
            a, b = t[(k - 1) % 6], t[(k + 1) % 6]
            factor_ok &= (s[a] * s[b] == q[a] * q[b])
    ok &= const and factor_ok
    print(f"p = 5, H = {{1, 2}}, u = {u}: s = {s[1]:+d} q at t = 1 and {s[2] * q[2]:+d} q at t = 2 (a constant multiple: {const}); "
          f"s_(k-1) s_(k+1) = q_(k-1) q_(k+1) at every place of all 64 placements: {factor_ok}")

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
    u = int(primitive_root(p))
    signs = {1: 0, -1: 0}
    good = True
    for trial in range(3000):
        t = [random.randint(1, h) for _ in range(6)]
        alpha = [random.choice([1, -1]) for _ in range(6)]
        s = [sgn(H, u * tk, p) for tk in t]
        t2 = [(u * tk) % p if (u * tk) % p in H else (-u * tk) % p for tk in t]
        a2 = [alpha[k] * s[(k - 1) % 6] * s[(k + 1) % 6] for k in range(6)]
        M = class_sums(t, alpha, p)
        M2 = class_sums(t2, a2, p)
        moved = np.array([M2[(u * c) % p] for c in range(p)])
        if np.array_equal(moved, M):
            signs[1] += 1
        elif np.array_equal(moved, -M):
            signs[-1] += 1
        else:
            good = False
    ok &= good
    print(f"p = {p:2d}, generator u = {u}: on 3,000 random pairs the scaled class sums at u c are +- the class sums at c, "
          f"one sign per pair: {good}; sign + on {signs[1]}, sign - on {signs[-1]}")
print("ALL HOLD:", ok)
