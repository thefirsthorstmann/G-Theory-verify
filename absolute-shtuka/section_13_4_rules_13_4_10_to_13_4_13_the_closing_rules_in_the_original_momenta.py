"""section_13_4_rules_13_4_10_to_13_4_13_the_closing_rules_in_the_original_momenta.py -- the closing rules at the levels 28, 44, 52 and 68,
stated on the six-tuple m of the paper's original momenta and derived from the orbit representatives
(24 December 2026).

The program states the closing six-tuples at each level by a rule in the original momenta, through a dictionary at
n = 7, 11, 13 and 17 and the method of the rules at 84, 60, 36 and 20, derives the wording of each rule from orbit
representatives, and checks its count against the enumerated closing count for that level.

Builds on: Proposition 13.4.3, whose map m -> (G, beta) is re-implemented here; the normalization of Lemma
13.4.5(ii) and the symmetries of Lemma N.5; the necessity at 68, 44, 28 and 52 (Theorems N.7 to N.10). Nothing is
imported. Read as data only: the enumerated closing two-axis words C_<G>_<p>.txt
(data/section_13_4_the_closing_two_axis_words_at_the_odd_levels/), the recorded decisions at the representative
placements (data/section_13_4_the_decisions_at_the_representative_placements_at_28_44_52_and_68.txt: every sign datum
of every tail that has a pattern, 64 at 7 and 11, 32 at 13 and 17, where Ga and Gb have none by Lemma N.4), and the
archive's recorded closing lists (version 7, data/closing_words/closing_words_at_0NN.txt).

The dictionary at the primes (Lemma 13.4.5(ii)).  Let N = 4p, p in {7, 11, 13, 17}, and fix a half system H_p of the
units modulo p (one member of each pair {x, -x}); write sgn(x) = +1 if x mod p lies in H_p and -1 otherwise.
For a six-tuple m of units modulo N, with places k around the hexagon,
    c_k   the member of H_p congruent to +-m_k (mod p)                     (the class of m_k),
    chi_k = +1 if p m_k = 1 (mod 4), else -1,
    e_k   = sgn(m_(k+1) / m_k)                                             (the edge {k, k+1}),
    S_k   = -chi_k e_(k-1) e_k .
The half systems: H_7 = {1, 2, 4} and H_11 = {1, 3, 4, 5, 9}, the squares, so that e_k is the Legendre symbol of
m_k m_(k+1); H_13 = {1, 2, 4, 8, 3, 6} = {2^0, ..., 2^5}; H_17 = {1, ..., 8}.  At 13 the class is written
j_k in Z/6 with m_k = +-2^(j_k) (mod 13).
Relation to Lemma 13.4.5(ii): let t_k in {1, ..., (p-1)/2} be the representative of +-m_k and mu_k = +1 iff m_k mod p
<= (p-1)/2.  Then (t, alpha) with alpha_k = -chi_k mu_(k-1) mu_(k+1) is the normalized pair of Lemma 13.4.5(ii) of the two-axis word
8 beta(m) of Proposition 13.4.3, its tail is read from the profile of alpha, and
    S_k = alpha_k phi_k(t),   phi_k(t) = sgn(t_k / t_(k-1)) sgn(t_(k+1) / t_k),
because e_k = mu_k mu_(k+1) sgn(t_(k+1) / t_k).  The profile of phi is (sigma, sigma) with sigma = e_1 ... e_6, so
the tail is read from the profile of S times sigma; at 7 and 11 sigma = 1.  The pair (c, S) is unchanged in S by m -> u m for every unit
u = 1 (mod 4) (the ratios m_(k+1)/m_k and chi do not move), and c moves to the class of u c.  Each pair (c, S) is
the image of exactly 64 tuples (the signs of m_k mod p are free; chi, hence m_k mod 4, follows).

Pinned, all exact:
- Lemma 13.4.5(ii) on 2,000 random tuples per level: (t, alpha) equals the normalization of 8 beta(m) with the tail of
  Proposition 13.4.3; T_G(8 beta)^2 = +-F(t, alpha)^2 exactly in Z[zeta_4p]; S = alpha phi(t), with the tail read from
  (c, S); and S is unchanged by m -> u m for a random unit u = 1 (mod 4).
- Rules 13.4.10 to 13.4.13 (as worded in the docstrings of rule28, rule44, rule52, rule68 below) are satisfied by
  exactly 288, 60, 228 and 96 pairs (c, S); the preimages, 64 tuples each, are 18,432, 3,840, 14,592 and 6,144
  tuples, with 1,536, 192, 608 and 192 having m_1 = 1, and kappa distributed as in Table A.1 of version 7: the
  counts quoted from Table A.1 and from the controls run of 20 December are compared, not reconstructed.
- Each preimage equals the archive's recorded closing list, and equals the set of tuples that Proposition 13.4.3 maps
  into the enumerated sets C_G(p) (16 times the number of the enumerated closing words).
- The derivation: at every representative placement of the recorded decisions the rule picks out exactly the closing
  sign data, translated by S = alpha phi(t); each rule set is invariant under the rotations and reflections of the
  hexagon (acting on the pair (t, alpha) by permutation, Lemma N.5) and under m -> u m (u = 1 mod 4); the rotations
  permute S, and so do the reflections except at 68, where they also reverse S at the four ends of the two edges
  inside the classes; and the representative placements meet every orbit of placements of the types of
  Lemma N.2 exactly once.  The orbits of each case are listed.

READING, open (may or may not be physics in terms of our current understanding): none is offered here; this
program restates a classification.
"""
import sys
sys.dont_write_bytecode = True
import os
import itertools
import collections
import random
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights as op4b_core

OP4 = os.path.join(HERE, "data")
ARCH = os.path.join(HERE, "data",
                    "closing_words")

PRIMES = (17, 11, 7, 13)
HSET = {7: (1, 2, 4), 11: (1, 3, 4, 5, 9), 13: (1, 2, 4, 8, 3, 6), 17: (1, 2, 3, 4, 5, 6, 7, 8)}
GEN = {7: 3, 11: 2, 13: 2, 17: 3}            # primitive roots, for the scaling
# Quoted, not reconstructed: version 7, Table A.1 (closing, with m_1 = 1, kappa with multiplicities), which the
# controls run of 20 December (controls_run_output_2026-12-20.txt
# lines 21, 24, and sweep_3_to_120_run_output_2026-12-20.txt lines 56, 73) repeats.
QUOTED = {28: (18432, 1536, {7: 5376, 25: 768, 49: 5760, 63: 5376, 81: 384, 175: 768}),
          44: (3840, 192, {11: 3840}),
          52: (14592, 608, {9: 5376, 13: 6912, 117: 2304}),
          68: (6144, 192, {1: 6144})}

failures = []


def check(cond, msg):
    if not cond:
        failures.append(msg)
        print("  FAIL:", msg)


def units(N):
    return [u for u in range(1, N) if gcd(u, N) == 1]


def sgn(x, p):
    return 1 if x % p in HSET[p] else -1


def crep(x, p):
    x %= p
    return x if x in HSET[p] else (-x) % p


def sv(S):
    return ''.join('+' if s > 0 else '-' for s in S)


def tail_of(S):
    return {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}[(S[0] * S[2] * S[4], S[1] * S[3] * S[5])]


def edge_product(c, p):
    """sigma = e_1 ... e_6 = the product of sgn(c_(k+1) / c_k) over the six edges (the signs of m cancel)."""
    out = 1
    for k in range(6):
        out *= sgn(c[(k + 1) % 6] * pow(c[k], -1, p), p)
    return out


def tail_from(c, S, p):
    """The tail of Proposition 13.4.3 read from (c, S): the profile of S times sigma (phi has the profile (sigma, sigma))."""
    s = edge_product(c, p)
    return {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}[(S[0] * S[2] * S[4] * s,
                                                                         S[1] * S[3] * S[5] * s)]


# ----------------------------------------------------------------------------- the dictionary

def pair(m, p):
    """(c, S) of Lemma 13.4.5(ii)."""
    chi = [1 if (p * x) % 4 == 1 else -1 for x in m]
    e = [sgn(m[(k + 1) % 6] * pow(m[k], -1, p), p) for k in range(6)]
    c = tuple(crep(x, p) for x in m)
    S = tuple(-chi[k] * e[(k - 1) % 6] * e[k] for k in range(6))
    return c, S


def t_alpha(m, p):
    """The normalization of Lemma 13.4.5(ii) through the plain dictionary: t in {1..(p-1)/2}, alpha_k = -chi_k mu_(k-1) mu_(k+1)."""
    h = (p - 1) // 2
    chi = [1 if (p * x) % 4 == 1 else -1 for x in m]
    mu = [1 if 1 <= x % p <= h else -1 for x in m]
    t = tuple(x % p if 1 <= x % p <= h else (-x) % p for x in m)
    alpha = tuple(-chi[k] * mu[(k - 1) % 6] * mu[(k + 1) % 6] for k in range(6))
    return t, alpha


def walk(m, N):
    """(G, beta) of Proposition 13.4.3."""
    n = N // 4
    inv8 = pow(8, -1, n)
    eps = [1 if (n * x) % 4 == 1 else -1 for x in m]
    O = eps[0] * eps[2] * eps[4]
    E = eps[1] * eps[3] * eps[5]
    s = (1, -eps[0], -eps[1], eps[0] * eps[2], eps[1] * eps[3], -eps[0] * eps[2] * eps[4])
    beta = tuple((s[k] * m[k] * inv8) % n for k in range(6))
    G = {(-1, -1): 'I', (1, -1): 'Ga', (-1, 1): 'Gb', (1, 1): 'Gc'}[(O, E)]
    return G, beta


def op4_normalize(beta, G, p):
    """The normalization of Lemma 13.4.5(ii): beta_k = eps_k t_k, t_k in {1..(p-1)/2}; alpha_k = eps_(k-1) eps_(k+1) gamma_k."""
    h = (p - 1) // 2
    eps = [1 if 1 <= b % p <= h else -1 for b in beta]
    t = tuple(b % p if 1 <= b % p <= h else (-b) % p for b in beta)
    gamma = {'I': (1,) * 6, 'Ga': (-1, 1, 1, 1, 1, 1), 'Gb': (1, 1, 1, 1, 1, -1), 'Gc': (-1, 1, 1, 1, 1, -1)}[G]
    alpha = tuple(eps[(k - 1) % 6] * eps[(k + 1) % 6] * gamma[k] for k in range(6))
    return t, alpha


def phi(t, p):
    return tuple(sgn(t[k] * pow(t[(k - 1) % 6], -1, p), p) * sgn(t[(k + 1) % 6] * pow(t[k], -1, p), p)
                 for k in range(6))


def from_op4(t, alpha, p):
    """The pair (t, alpha) of Lemma 13.4.5(ii) in the rule's normalization: c = class of t, S = alpha phi(t)."""
    ph = phi(t, p)
    return tuple(crep(x, p) for x in t), tuple(alpha[k] * ph[k] for k in range(6))


def tuple_from(c, S, p, mu):
    """The tuple m modulo 4p with m_k = mu_k c_k (mod p) and the given S."""
    N = 4 * p
    r = [(mu[k] * c[k]) % p for k in range(6)]
    e = [sgn(r[(k + 1) % 6] * pow(r[k], -1, p), p) for k in range(6)]
    m = []
    for k in range(6):
        chi = -S[k] * e[(k - 1) % 6] * e[k]
        r4 = (p % 4) if chi == 1 else ((3 * p) % 4)          # chi = +1 iff p m = 1 (mod 4)
        m.append([x for x in range(N) if x % p == r[k] and x % 4 == r4][0])
    return tuple(m)


def F_exponents(h, S, n):
    K = 4 * n
    out = []
    for J in itertools.product((0, 1), repeat=6):
        s = (-1) ** op4b_core.cycle_q(J)
        for k in range(6):
            if J[k]:
                s *= S[k]
        e = sum((2 * J[k] - 1) * h[k] for k in range(6))
        out.append(((0 if s == 1 else 2 * n) + 4 * e) % K)
    return out


def square_vector(ex, K):
    v = [0] * K
    for a in ex:
        for b in ex:
            v[(a + b) % K] += 1
    return op4b_core.reduce_mod_phi(v, K)


def check_dictionary(p, trials=2000, seed=20261224):
    N = 4 * p
    K = 4 * p
    rng = random.Random(seed + N)
    U = units(N)
    U1 = [u for u in U if u % 4 == 1]
    bad_norm = bad_T = bad_phi = bad_scale = 0
    for _ in range(trials):
        m = tuple(rng.choice(U) for _ in range(6))
        G, beta = walk(m, N)
        b8 = tuple((8 * b) % p for b in beta)
        t, alpha = t_alpha(m, p)
        if op4_normalize(b8, G, p) != (t, alpha) or tail_of(alpha) != G:
            bad_norm += 1
        T2 = square_vector(op4b_core.T_exponents(b8, p, G), K)
        F2 = square_vector(F_exponents(t, alpha, p), K)
        if T2 != F2 and T2 != [-a for a in F2]:
            bad_T += 1
        if pair(m, p) != from_op4(t, alpha, p) or tail_from(*pair(m, p), p) != G:
            bad_phi += 1
        u = rng.choice(U1)
        c, S = pair(m, p)
        c2, S2 = pair(tuple((u * x) % N for x in m), p)
        if S2 != S or c2 != tuple(crep(u * x, p) for x in c):
            bad_scale += 1
    print("  Lemma 13.4.5(ii) on %d random tuples: the normalization of 8 beta %d failures; T^2 = +-F^2 %d failures;"
          " S = alpha phi(t) and the tail read from (c, S) %d failures; S unchanged by m -> um (u = 1 mod 4) %d failures"
          % (trials, bad_norm, bad_T, bad_phi, bad_scale))
    check(bad_norm == bad_T == bad_phi == bad_scale == 0, "dictionary at %d" % N)


# ----------------------------------------------------------------------------- hexagon helpers

def adj(a, b):
    return (a - b) % 6 in (1, 5)


def dist(a, b):
    d = (a - b) % 6
    return min(d, 6 - d)


def class_places(c):
    out = collections.defaultdict(list)
    for k, x in enumerate(c):
        out[x].append(k)
    return out


def pairing_type(pairs):
    return ''.join(sorted({1: 'E', 2: 'D', 3: 'A'}[dist(*pr)] for pr in pairs))


# ----------------------------------------------------------------------------- the rules

def rule68(c, S):
    """Rule 13.4.13.  The six classes lie in one coset {c, 4c} of the fourth roots of unity modulo 17, each class on
    three places, and the places of one class (equivalently of either) contain exactly one edge of the hexagon.
    S is + on exactly one of the two edges inside the classes and - at the other four places.  Tail I, kappa 1."""
    p = 17
    cp = class_places(c)
    if len(cp) != 2:
        return None
    x, y = cp
    if crep(4 * x, p) != y or len(cp[x]) != 3:
        return None
    edges = []
    for cl in (x, y):
        P = cp[cl]
        inside = [(a, b) for a, b in itertools.combinations(P, 2) if adj(a, b)]
        if len(inside) != 1:
            return None
        edges.append(set(inside[0]))
    plus = {k for k in range(6) if S[k] == 1}
    if plus == edges[0] or plus == edges[1]:
        return '68'
    return None


def rule44(c, S):
    """Rule 13.4.11.  One class c is on three places A that contain exactly one edge {a1, a2} and an isolated place a3;
    the class 4c is at the common neighbour of the edge and of a3, the class 3c at the other neighbour of the edge,
    the class 5c at the other neighbour of a3 (and 9c is absent).  S is - exactly at the places of 3c and of 5c and
    at a3.  Tails Ga and Gb, kappa 11."""
    p = 11
    cp = class_places(c)
    big = [x for x in cp if len(cp[x]) == 3]
    if len(cp) != 4 or len(big) != 1:
        return None
    x = big[0]
    A = cp[x]
    inside = [(a, b) for a, b in itertools.combinations(A, 2) if adj(a, b)]
    if len(inside) != 1:
        return None
    a1, a2 = inside[0]
    a3 = [a for a in A if a not in (a1, a2)][0]
    others = [k for k in range(6) if k not in A]
    nb_edge = [k for k in others if adj(k, a1) or adj(k, a2)]
    nb_iso = [k for k in others if adj(k, a3)]
    w = [k for k in others if k in nb_edge and k in nb_iso]
    if len(w) != 1:
        return None
    w = w[0]
    x3 = [k for k in nb_edge if k != w]
    x5 = [k for k in nb_iso if k != w]
    if len(x3) != 1 or len(x5) != 1:
        return None
    x3, x5 = x3[0], x5[0]
    if (c[w], c[x3], c[x5]) != (crep(4 * x, p), crep(3 * x, p), crep(5 * x, p)):
        return None
    minus = {k for k in range(6) if S[k] == -1}
    if minus == {x3, x5, a3}:
        return '44'
    return None


def rule28(c, S):
    """Rule 13.4.10.  Classes c in {1, 2, 4}; '2c' is the class of 2m.
    (a) Five places carry one class c and the sixth place x carries 2c: S is + at x and at x+3, - at x-1 and x+1,
        and - at exactly one of x-2 and x+2.  Ga or Gb, kappa 7.
    Each class on two places (type 222), by the pairing of the places into the three pairs of equal class:
    (b) three edges: S constant on each pair with an odd number of pairs at - (Gc, kappa 49); or S all + (I, 25);
        or S alternating, kappa 7 when the - signs stand at the first place of each pair read in the direction in
        which the class doubles from pair to pair, kappa 63 otherwise (Ga or Gb).
    (c) an edge {a, a+1} with class c, the other four places alternating 2c and 4c: (i) + only at the place of 2c
        not adjacent to the edge (kappa 63); (ii) - exactly at a, a+1 and the place of 2c adjacent to the edge
        (kappa 7); (iii) - exactly at the place of 4c adjacent to the edge and at the end of the edge next to it
        (Gc, kappa 49).
    (d) an axis with class z and two edges: S - at exactly one place of the edge with class 2z, + elsewhere.
        Ga or Gb, kappa 63.
    (e) three axes: S constant (+: I, kappa 81; -: Gc, kappa 49) or alternating (Ga or Gb, kappa 175).
    The pairing by an axis and two pairs at distance two: nothing closes."""
    p = 7
    cp = class_places(c)
    sizes = sorted(len(v) for v in cp.values())
    minus = {k for k in range(6) if S[k] == -1}
    if sizes == [1, 5]:
        x5 = [cl for cl in cp if len(cp[cl]) == 5][0]
        x1 = [cl for cl in cp if len(cp[cl]) == 1][0]
        if x1 != crep(2 * x5, p):
            return None
        x = cp[x1][0]
        if S[x] == 1 and S[(x + 3) % 6] == 1 and S[(x - 1) % 6] == -1 and S[(x + 1) % 6] == -1 \
                and S[(x - 2) % 6] * S[(x + 2) % 6] == -1:
            return '28a'
        return None
    if sizes != [2, 2, 2]:
        return None
    pairs = {cl: tuple(cp[cl]) for cl in cp}
    pt = pairing_type(pairs.values())
    if pt == 'EEE':
        if all(S[a] == S[b] for a, b in pairs.values()):
            nminus = sum(1 for a, b in pairs.values() if S[a] == -1)
            if nminus % 2 == 1:
                return '28b-const-Gc'
            if nminus == 0:
                return '28b-I'
            return None
        if all(S[k] == -S[(k + 1) % 6] for k in range(6)):
            # the direction in which the class doubles: from the pair at {a, a+1} the next pair in the + direction
            a = [k for k in range(6) if c[k] == c[(k + 1) % 6]][0]
            plus_doubles = c[(a + 2) % 6] == crep(2 * c[a], p)
            firsts = [k for k in range(6) if c[k] == c[(k + 1) % 6]] if plus_doubles else \
                     [k for k in range(6) if c[k] == c[(k - 1) % 6]]
            if all(S[k] == -1 for k in firsts):
                return '28b-alt-7'
            return '28b-alt-63'
        return None
    if pt == 'DDE':
        cl_e = [cl for cl, pr in pairs.items() if dist(*pr) == 1][0]
        a, b = sorted(pairs[cl_e])
        if (b - a) % 6 != 1:
            a, b = b, a                                  # the edge {a, a+1}
        two = crep(2 * cl_e, p)
        four = crep(4 * cl_e, p)
        two_adj = [k for k in pairs[two] if adj(k, a) or adj(k, b)]
        two_far = [k for k in pairs[two] if k not in two_adj]
        four_adj = [k for k in pairs[four] if adj(k, a) or adj(k, b)]
        if len(two_adj) != 1 or len(four_adj) != 1:
            return None
        end_next = a if adj(four_adj[0], a) else b
        if minus == set(range(6)) - {two_far[0]}:
            return '28c-i'
        if minus == {a, b, two_adj[0]}:
            return '28c-ii'
        if minus == {four_adj[0], end_next}:
            return '28c-iii'
        return None
    if pt == 'AEE':
        z = [cl for cl, pr in pairs.items() if dist(*pr) == 3][0]
        edge = set(pairs[crep(2 * z, p)])
        if len(minus) == 1 and minus <= edge:
            return '28d'
        return None
    if pt == 'AAA':
        if len(minus) == 0:
            return '28e-I'
        if len(minus) == 6:
            return '28e-Gc'
        if all(S[k] == -S[(k + 1) % 6] for k in range(6)):
            return '28e-alt'
        return None
    return None


LOG2_13 = {pow(2, j, 13): j for j in range(6)}


def rule52(c, S):
    """Rule 13.4.12.  j_k in Z/6 with m_k = +-2^(j_k) (mod 13); six distinct classes; the places are paired by j mod 3
    (m_l = +-5 m_k, a fourth root of unity); steps j_(k+1) - j_k mod 6.
    (i) three axes, the step the same at every edge and equal to +-1: S constant; all -: I, kappa 9; all +: Gc,
        kappa 13.
    (ii) an axis {a, a+3} and the edges {a+1, a+2}, {a+4, a+5}; t1 = j_(a+1) - j_a, t2 = j_(a-1) - j_a:
        one of t1, t2 is 2: S - on the edge entered by the step 2, + elsewhere; I, kappa 9.
        {t1, t2} = {4, 5}: S + on the edge entered by the step 5, - elsewhere; Gc, kappa 117.
    (iii) three edges, the steps alternating between 3 (inside each pair) and one value +-1 (between pairs):
        S all -; Gc, kappa 13.
    (iv) an axis {a, a+3} and the pairs {a-1, a+1}, {a+2, a+4} at distance two, the step along an edge joining
        the two pairs at distance two even: S + on the axis, - elsewhere; Gc, kappa 13.
    Nothing else closes."""
    if any(x not in LOG2_13 for x in c):
        return None
    j = [LOG2_13[x] for x in c]
    if len(set(j)) != 6:
        return None
    pairs = [tuple(k for k in range(6) if j[k] % 3 == r) for r in range(3)]
    pt = pairing_type(pairs)
    st = [(j[(k + 1) % 6] - j[k]) % 6 for k in range(6)]
    minus = {k for k in range(6) if S[k] == -1}
    if pt == 'AAA':
        if len(set(st)) == 1 and st[0] in (1, 5):
            if len(minus) == 6:
                return '52i-I'
            if len(minus) == 0:
                return '52i-Gc'
        return None
    if pt == 'AEE':
        ax = [pr for pr in pairs if dist(*pr) == 3][0]
        reads = []
        for a in ax:
            t1 = (j[(a + 1) % 6] - j[a]) % 6
            t2 = (j[(a - 1) % 6] - j[a]) % 6
            reads.append((t1, t2, a))
        # the wording remark: the set {t1, t2} is the same from both places of the axis
        check({reads[0][0], reads[0][1]} == {reads[1][0], reads[1][1]}, "AEE steps from both axis places")
        t1, t2, a = reads[0]
        if 2 in (t1, t2):
            edge = {(a + 1) % 6, (a + 2) % 6} if t1 == 2 else {(a - 1) % 6, (a - 2) % 6}
            if minus == edge:
                return '52ii-2'
            return None
        if {t1, t2} == {4, 5}:
            edge = {(a + 1) % 6, (a + 2) % 6} if t1 == 5 else {(a - 1) % 6, (a - 2) % 6}
            if {k for k in range(6) if S[k] == 1} == edge:
                return '52ii-45'
            return None
        return None
    if pt == 'EEE':
        inside = [k for k in range(6) if st[k] == 3]
        between = [st[k] for k in range(6) if st[k] != 3]
        if len(inside) == 3 and len(set(between)) == 1 and between[0] in (1, 5) and len(minus) == 6:
            return '52iii'
        return None
    if pt == 'ADD':
        ax = [pr for pr in pairs if dist(*pr) == 3][0]
        a = ax[0]
        if (j[(a + 2) % 6] - j[(a + 1) % 6]) % 2 == 0 and {k for k in range(6) if S[k] == 1} == set(ax):
            return '52iv'
        return None
    return None


RULES = {7: rule28, 11: rule44, 13: rule52, 17: rule68}
# The tail and kappa each case is stated to carry (checked against the computation).
STATED = {'68': ({'I'}, {1}), '44': ({'Ga', 'Gb'}, {11}),
          '28a': ({'Ga', 'Gb'}, {7}), '28b-const-Gc': ({'Gc'}, {49}), '28b-I': ({'I'}, {25}),
          '28b-alt-7': ({'Ga', 'Gb'}, {7}), '28b-alt-63': ({'Ga', 'Gb'}, {63}),
          '28c-i': ({'Ga', 'Gb'}, {63}), '28c-ii': ({'Ga', 'Gb'}, {7}), '28c-iii': ({'Gc'}, {49}),
          '28d': ({'Ga', 'Gb'}, {63}), '28e-I': ({'I'}, {81}), '28e-Gc': ({'Gc'}, {49}),
          '28e-alt': ({'Ga', 'Gb'}, {175}),
          '52i-I': ({'I'}, {9}), '52i-Gc': ({'Gc'}, {13}), '52ii-2': ({'I'}, {9}), '52ii-45': ({'Gc'}, {117}),
          '52iii': ({'Gc'}, {13}), '52iv': ({'Gc'}, {13})}


# ----------------------------------------------------------------------------- the symmetries

def h0rep(x, p):
    x %= p
    return x if x <= (p - 1) // 2 else p - x


def to_op4(cS, p):
    """The inverse of from_op4: t = representative in {1..(p-1)/2}, alpha = S phi(t)."""
    c, S = cS
    t = tuple(h0rep(x, p) for x in c)
    ph = phi(t, p)
    return t, tuple(S[k] * ph[k] for k in range(6))


def act_perm(cS, p, idx):
    """A symmetry of the hexagon, acting on the pair (t, alpha) by simultaneous permutation (Lemma N.5)."""
    t, al = to_op4(cS, p)
    return from_op4(tuple(t[i] for i in idx), tuple(al[i] for i in idx), p)


ROT = [1, 2, 3, 4, 5, 0]
REF = [(-k) % 6 for k in range(6)]


def act_rot(cS, p):
    return act_perm(cS, p, ROT)


def act_ref(cS, p):
    return act_perm(cS, p, REF)


def plain(cS, idx):
    c, S = cS
    return tuple(c[i] for i in idx), tuple(S[i] for i in idx)


def act_scale(cS, p):
    """m -> u m with u = 1 (mod 4), u = GEN[p] (mod p): S fixed, c -> class of u c (Lemma 13.4.5(ii))."""
    c, S = cS
    return tuple(crep(GEN[p] * x, p) for x in c), S


def act_scale_by_tuples(cS, p):
    N = 4 * p
    u = [x for x in range(N) if x % p == GEN[p] and x % 4 == 1][0]
    m = tuple_from(cS[0], cS[1], p, (1,) * 6)
    return pair(tuple((u * x) % N for x in m), p)


def orbits(R, p):
    left = set(R)
    out = []
    while left:
        x = min(left)
        orb = {x}
        fr = [x]
        while fr:
            y = fr.pop()
            for z in (act_rot(y, p), act_ref(y, p), act_scale(y, p)):
                if z not in orb:
                    orb.add(z)
                    fr.append(z)
        out.append(orb)
        left -= orb
    return out


def placement_orbits(placements, p):
    left = set(placements)
    out = []
    while left:
        x = min(left)
        orb = {x}
        fr = [x]
        while fr:
            y = fr.pop()
            for z in (y[1:] + y[:1], tuple(y[(-k) % 6] for k in range(6)), tuple(crep(GEN[p] * v, p) for v in y)):
                if z not in orb:
                    orb.add(z)
                    fr.append(z)
        out.append(orb)
        left -= orb
    return out


# ----------------------------------------------------------------------------- the recorded decisions (data)

def read_certificates(p):
    """{placement t (the normalization of Lemma 13.4.5(ii)): {tail: set of closing alpha}} and the number of data tested."""
    blocks = collections.defaultdict(lambda: collections.defaultdict(set))
    tested = collections.Counter()
    hdr_p = None
    pl = None
    with open(os.path.join(OP4, "section_13_4_the_decisions_at_the_representative_placements_at_28_44_52_and_68.txt")) as f:
        for line in f:
            if line.startswith("=== p = "):
                hdr_p = int(line.split()[3])
                pl = None
            elif line.startswith("-- placement"):
                inside = line[line.index("(") + 1:line.index(")")]
                pl = tuple(int(x) for x in inside.split(","))
            elif hdr_p == p and pl is not None and line.startswith("   ") and len(line.split()) >= 2:
                w = line.split()
                if w[0] in ('I', 'Ga', 'Gb', 'Gc') and len(w[1]) == 6 and set(w[1]) <= set('+-'):
                    tested[pl] += 1
                    blocks[pl][w[0]]  # make the key exist
                    if w[2] == 'CLOSES':
                        blocks[pl][w[0]].add(tuple(1 if ch == '+' else -1 for ch in w[1]))
    return blocks, tested


LEMMA_N2_TYPES = {7: [(1, 1, 1, 1, 1, 2), (1, 1, 2, 2, 3, 3)], 11: [(1, 1, 1, 3, 4, 5)],
                  13: [(1, 2, 3, 4, 5, 6)], 17: [(1, 1, 1, 4, 4, 4), (1, 1, 1, 2, 2, 8)]}


def type_multisets(p):
    """The class multisets of Lemma N.2 types u.T (written in the normalization of Lemma 13.4.5(ii)), in the classes of H_p."""
    out = set()
    for T in LEMMA_N2_TYPES[p]:
        for u in range(1, p):
            out.add(tuple(sorted(crep(u * x, p) for x in T)))
    return out


def kappa_of(c, S, p):
    m = tuple_from(c, S, p, (1,) * 6)
    G, beta = walk(m, 4 * p)
    return op4b_core.kappa(beta, p, G), G


# ----------------------------------------------------------------------------- one level

def load_C(p):
    out = {}
    for G in ('I', 'Ga', 'Gb', 'Gc'):
        with open(os.path.join(OP4, "section_13_4_the_closing_two_axis_words_at_the_odd_levels", "C_%s_%d.txt" % (G, p))) as f:
            out[G] = set(tuple(map(int, l.split())) for l in f if l.strip())
    return out


def level(p):
    N = 4 * p
    rule = RULES[p]
    print("\n=== Level %d (p = %d), half system %s ===" % (N, p, HSET[p]))
    check_dictionary(p)
    # the rule's set of pairs
    R = {}
    for c in itertools.product(HSET[p], repeat=6):
        for S in itertools.product((1, -1), repeat=6):
            lab = rule(c, S)
            if lab:
                R[(c, S)] = lab
    labels = collections.Counter(R.values())
    print("  pairs (c, S) satisfying Rule %d: %d; preimage %d tuples (64 each)" % (N, len(R), 64 * len(R)))
    qc, q1, qk = QUOTED[N]
    check(64 * len(R) == qc, "count at %d" % N)
    # the recorded list
    rec = set()
    with open(os.path.join(ARCH, "closing_words_at_%03d.txt" % N)) as f:
        for l in f:
            if l.strip():
                rec.add(tuple(int(x) % N for x in l.split()))
    img = collections.Counter(pair(m, p) for m in rec)
    check(set(img) == set(R), "recorded image equals the rule's set at %d" % N)
    check(set(img.values()) == {64}, "fibres at %d" % N)
    print("  recorded list: %d tuples; image under m -> (c, S) equals the rule's set: %s; fibres all 64: %s"
          % (len(rec), set(img) == set(R), set(img.values()) == {64}))
    # the enumerated sets through Proposition 13.4.3
    C = load_C(p)
    total = 16 * sum(len(C[G]) for G in C)
    bad = 0
    pre = set()
    for (c, S) in R:
        for mu in itertools.product((1, -1), repeat=6):
            m = tuple_from(c, S, p, mu)
            if pair(m, p) != (c, S):
                bad += 1
                continue
            G, beta = walk(m, N)
            if beta not in C[G]:
                bad += 1
            pre.add(m)
    check(bad == 0 and len(pre) == total and pre == rec, "enumerated sets at %d" % N)
    n1 = sum(1 for m in pre if m[0] == 1)
    check(n1 == q1, "m_1 = 1 count at %d" % N)
    print("  the enumerated sets: 16 * sum |C_G(%d)| = %d; every preimage tuple maps by Proposition 13.4.3 into C_G(p): %s;"
          " preimage = recorded list: %s; with m_1 = 1: %d (quoted %d)" % (p, total, bad == 0, pre == rec, n1, q1))
    # kappa and tails per case
    kap = collections.defaultdict(collections.Counter)
    tails = collections.defaultdict(collections.Counter)
    kdist = collections.Counter()
    for (c, S), lab in R.items():
        k, G = kappa_of(c, S, p)
        kap[lab][k] += 1
        tails[lab][G] += 1
        kdist[k] += 64
        check(G == tail_from(c, S, p), "tail read from (c, S) at %d" % N)
        if p in (7, 11):
            check(edge_product(c, p) == 1, "sigma = 1 at %d" % N)
    for lab in sorted(labels):
        st_t, st_k = STATED[lab]
        ok = set(tails[lab]) == st_t and set(kap[lab]) == st_k
        check(ok, "stated tail and kappa of case %s" % lab)
        print("    case %-14s pairs %4d  tails %-22s kappa %-14s stated as given: %s"
              % (lab, labels[lab], dict(sorted(tails[lab].items())), dict(sorted(kap[lab].items())), ok))
    check(dict(kdist) == qk, "kappa distribution at %d" % N)
    print("  kappa over the preimage: %s; quoted from Table A.1: %s; equal: %s"
          % (dict(sorted(kdist.items())), dict(sorted(qk.items())), dict(kdist) == qk))
    # invariance and orbits
    Rs = set(R)
    inv = all(act_rot(x, p) in Rs and act_ref(x, p) in Rs and act_scale(x, p) in Rs for x in Rs)
    agree = all(act_scale(x, p) == act_scale_by_tuples(x, p) for x in Rs)
    rot_plain = all(act_rot(x, p) == plain(x, ROT) for x in Rs)
    ref_plain = all(act_ref(x, p) == plain(x, REF) for x in Rs)
    check(inv and agree and rot_plain, "invariance at %d" % N)
    check(ref_plain == (p != 17), "the reflection acts plainly on S exactly at 28, 44 and 52")
    orbs = orbits(Rs, p)
    print("  the rule set is invariant under rotation, reflection and m -> um: %s (scaling on pairs = scaling on"
          " tuples: %s; rotation permutes S: %s; reflection permutes S: %s); %d orbits:"
          % (inv, agree, rot_plain, ref_plain, len(orbs)))
    if p == 17:
        okf = True
        for x in Rs:
            a = act_ref(x, p)
            b = plain(x, REF)
            ends = {k for k in range(6) if (b[0][(k - 1) % 6] == b[0][k]) != (b[0][(k + 1) % 6] == b[0][k])}
            okf = okf and a[0] == b[0] and {k for k in range(6) if a[1][k] != b[1][k]} == ends
        check(okf, "the reflection at 68")
        print("    at 68 the reflection permutes S and then reverses it at the four ends of the two edges inside the"
              " classes: %s" % okf)
    for o in sorted(orbs, key=lambda o: (R[min(o)], -len(o))):
        labs = {R[x] for x in o}
        rep = min(o)
        check(len(labs) == 1, "orbit inside one case at %d" % N)
        print("    case %-14s orbit %3d  e.g. c = %s S = %s" % (R[rep], len(o), rep[0], sv(rep[1])))
    # the derivation from the representatives
    blocks, tested = read_certificates(p)
    print("  the recorded decisions at %d: %d representative placements; data tested per placement %s (64 = the 16 sign"
          " data of each tail; 32 = those of I and Gc, Ga and Gb having no pattern at 13 and 17 by Lemma N.4)"
          % (N, len(blocks), sorted(set(tested.values()))))
    check(sorted(set(tested.values())) == ([32] if p in (13, 17) else [64]), "certificates complete at %d" % N)
    ok_all = True
    reps_closing = []
    for t in sorted(blocks):
        c = tuple(crep(x, p) for x in t)
        closing = set()
        for G, als in blocks[t].items():
            for al in als:
                cc, S = from_op4(t, al, p)
                closing.add(S)
                reps_closing.append((t, G, al, cc, S))
        ruled = {S for S in itertools.product((1, -1), repeat=6) if rule(c, S)}
        if ruled != closing:
            ok_all = False
            print("    MISMATCH at placement", t, sorted(map(sv, ruled)), sorted(map(sv, closing)))
    check(ok_all, "rule = closing data at every representative placement at %d" % N)
    print("  at every representative placement the rule picks out exactly the closing sign data: %s" % ok_all)
    print("  the closing representatives, (t, alpha, tail) -> (c, S) -> case, kappa:")
    for t, G, al, cc, S in reps_closing:
        k, GG = kappa_of(cc, S, p)
        extra = ''
        if p == 13:
            extra = ' j = %s' % (tuple(LOG2_13[x] for x in cc),)
        print("    t = %s alpha = %s %-2s -> c = %s%s S = %s -> %s, kappa %s" % (t, sv(al), G, cc, extra, sv(S),
                                                                              rule(cc, S), k))
        check(GG == G and rule(cc, S) is not None, "representative translates at %d" % N)
    # the representative placements meet every orbit of placements of the types of Lemma N.2
    tm = type_multisets(p)
    allpl = [c for c in itertools.product(HSET[p], repeat=6) if tuple(sorted(c)) in tm]
    porb = placement_orbits(allpl, p)
    reps = {tuple(crep(x, p) for x in t) for t in blocks}
    ok_meet = all(len(o & reps) == 1 for o in porb) and reps <= set(allpl)
    ok_types = all(tuple(sorted(c)) in tm for (c, S) in R)
    check(ok_meet and ok_types, "representatives meet every orbit at %d" % N)
    print("  placements of the types of Lemma N.2: %d in %d orbits under the symmetries; each orbit holds exactly"
          " one representative placement: %s (orbit sizes %s); every rule pair has such a type: %s"
          % (len(allpl), len(porb), ok_meet, sorted(len(o) for o in porb), ok_types))
    return R


def main():
    print("The rules at 28, 44, 52 and 68 in the original momenta (exact arithmetic).")
    for p in PRIMES:
        level(p)
    print("\nFAIL lines: %d" % len(failures))
    print("ALL CHECKS PASSED" if not failures else "SOME CHECKS FAILED")
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
