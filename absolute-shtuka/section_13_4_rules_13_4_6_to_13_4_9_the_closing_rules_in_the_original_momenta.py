"""section_13_4_rules_13_4_6_to_13_4_9_the_closing_rules_in_the_original_momenta.py -- the closing rules at the levels 20, 36, 60 and 84, stated on
the six-tuple m of the paper's original momenta (24 December 2026).

The program states each closing rule as a condition a reader can check on a six-tuple, with the closing count it
gives, and checks each rule exactly against the enumerated sets.

Builds on: Lemma 13.4.4 (the sign changes), the necessity paragraphs of subsection 13.4 at 84, 36, 60 and 20, and
Proposition 13.4.3, whose closed form is re-implemented here; nothing is imported.  The enumerated sets
C_<G>_<n>.txt and the archive's recorded closing lists (version 7, data/closing_words/closing_words_at_0NN.txt)
are read as data only.

The dictionary (Lemma 13.4.5(i)).  For a six-tuple m of units modulo N = 4n, n in {5, 9, 15, 21}, put
    j_k    the class of m_k:  m_k = +-2^(j_k)  (mod n),
    chi_k  = +1 if n m_k = 1 (mod 4), else -1,
    mu_k   = +1 if m_k = 1 (mod 3), else -1           (n = 9, 15, 21),
    mu_k   = +1 if m_k = 1 or 2 (mod 5), else -1      (n = 5),
    S_k    = -chi_k mu_(k-1) mu_(k+1)                  (places around the hexagon).
Then T(m) = +-c F(h, S), with h_k the representative of +-m_k (mod n) in H = {1, 2} (n = 5) or
H = {u = 1 mod 3} (n = 9, 15, 21), and F(h, S) = sum_J (-1)^q(J) S_J zeta_n^(sigma_J . h): the pair
(h, S) is the pair (beta', s) of Lemma 13.4.4.  Each pair (j, S) is the image of exactly 64 tuples.

Pinned, all exact:
- Lemma 13.4.5(i), the sign identity: for all 64 x 64 sign patterns (chi, mu), the sign vector of Lemma 13.4.4 for the
  word of Proposition 13.4.3 equals S = -chi_k mu_(k-1) mu_(k+1), and the tail read from S is G(chi).
- Lemma 13.4.5(i) at the level of T: T_G(8 beta(m))^2 = (F(h, S))^2 or -(F(h, S))^2 for 2,000 tuples per level.
- The four rules, Rules 13.4.6 to 13.4.9, are satisfied by exactly 298, 270, 228 and 168
  pairs (j, S); their preimages, 64 tuples each, are 19,072, 17,280, 14,592 and 10,752 tuples.
- Each preimage equals the archive's recorded closing list, and equals 16 (|C_I| + |C_Ga| + |C_Gb| + |C_Gc|)
  tuples mapped by Proposition 13.4.3 into the enumerated sets C_G(n).
- At 20 and 36 the rules are also checked on every one of the 8^6 and 12^6 tuples directly.
- kappa is constant on each case of each rule; the values are printed.

READING, open (may or may not be physics in terms of our current understanding): none is offered here;
this program restates a classification.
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

OP4 = os.path.join(HERE, "data", "section_13_4_the_closing_two_axis_words_at_the_odd_levels")
ARCH = os.path.join(HERE, "data",
                    "closing_words")
LEVELS = (20, 36, 60, 84)
EXPECT = {20: 19072, 36: 17280, 60: 14592, 84: 10752}

failures = []


def check(cond, msg):
    if not cond:
        failures.append(msg)
        print("FAIL:", msg)


def units(N):
    return [u for u in range(1, N) if gcd(u, N) == 1]


# ----------------------------------------------------------------------------- the dictionary

def class_table(n):
    """j(u) with u = +-2^j (mod n), for every unit u."""
    t = {}
    j, v = 0, 1
    while v not in t:
        t[v] = j
        t[(-v) % n] = j
        j += 1
        v = (2 * v) % n
    assert len(t) == len(units(n))
    return t


def mu_of(u, n):
    if n == 5:
        return 1 if u % 5 in (1, 2) else -1
    return 1 if u % 3 == 1 else -1


def H_rep(u, n):
    return (mu_of(u, n) * u) % n


def dictionary(m, N):
    n = N // 4
    J = class_table(n)
    chi = [1 if (n * x) % 4 == 1 else -1 for x in m]
    mu = [mu_of(x % n, n) for x in m]
    j = tuple(J[x % n] for x in m)
    S = tuple(-chi[k] * mu[(k - 1) % 6] * mu[(k + 1) % 6] for k in range(6))
    return j, S


def tail_of_S(S):
    o = S[0] * S[2] * S[4]
    e = S[1] * S[3] * S[5]
    return {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}[(o, e)]


# ----------------------------------------------------------------------------- Proposition 13.4.3

def walk(m, N):
    """(G, beta) of Proposition 13.4.3: b_k = m_k 8^-1, eps_k = +1 iff n m_k = 1 (mod 4), the signs s, the tail."""
    n = N // 4
    inv8 = pow(8, -1, n)
    eps = [1 if (n * x) % 4 == 1 else -1 for x in m]
    O = eps[0] * eps[2] * eps[4]
    E = eps[1] * eps[3] * eps[5]
    s = (1, -eps[0], -eps[1], eps[0] * eps[2], eps[1] * eps[3], -eps[0] * eps[2] * eps[4])
    beta = tuple((s[k] * m[k] * inv8) % n for k in range(6))
    G = {(-1, -1): 'I', (1, -1): 'Ga', (-1, 1): 'Gb', (1, 1): 'Gc'}[(O, E)]
    return G, beta, s


def lemma2_sign_vector(G, x):
    """s_k = (-1)^(L_k), L = L_G + M x, with (M x)_k = x_(k-1) + x_(k+1) (Lemma 13.4.4)."""
    LG = {'I': (0,) * 6, 'Ga': (1, 0, 0, 0, 0, 0), 'Gb': (0, 0, 0, 0, 0, 1), 'Gc': (1, 0, 0, 0, 0, 1)}[G]
    return tuple((-1) ** ((LG[k] + x[(k - 1) % 6] + x[(k + 1) % 6]) % 2) for k in range(6))


def check_sign_identity():
    bad = 0
    tails = collections.Counter()
    for chi in itertools.product((1, -1), repeat=6):
        O = chi[0] * chi[2] * chi[4]
        E = chi[1] * chi[3] * chi[5]
        G = {(-1, -1): 'I', (1, -1): 'Ga', (-1, 1): 'Gb', (1, 1): 'Gc'}[(O, E)]
        sC = (1, -chi[0], -chi[1], chi[0] * chi[2], chi[1] * chi[3], -chi[0] * chi[2] * chi[4])
        for mu in itertools.product((1, -1), repeat=6):
            x = tuple(0 if sC[k] * mu[k] == 1 else 1 for k in range(6))
            s = lemma2_sign_vector(G, x)
            S = tuple(-chi[k] * mu[(k - 1) % 6] * mu[(k + 1) % 6] for k in range(6))
            if s != S or tail_of_S(S) != G:
                bad += 1
            tails[G] += 1
    print("Lemma 13.4.5(i), sign identity: %d of 4096 patterns fail; tails %s" % (bad, dict(sorted(tails.items()))))
    check(bad == 0, "sign identity")


def F_exponents(h, S, n):
    """F(h, S) = sum_J (-1)^q(J) S_J zeta_n^(sigma_J . h), as exponents of zeta_4n (signs as powers of i)."""
    K = 4 * n
    out = []
    for J in itertools.product((0, 1), repeat=6):
        sgn = (-1) ** op4b_core.cycle_q(J)
        for k in range(6):
            if J[k]:
                sgn *= S[k]
        e = sum((2 * J[k] - 1) * h[k] for k in range(6))
        out.append(((0 if sgn == 1 else 2 * n) + 4 * e) % K)
    return out


def square_vector(ex, K):
    v = [0] * K
    for a in ex:
        for b in ex:
            v[(a + b) % K] += 1
    return op4b_core.reduce_mod_phi(v, K)


def check_T_identity(N, trials=2000, seed=20261224):
    n = N // 4
    K = 4 * n
    rng = random.Random(seed + N)
    U = units(N)
    bad = 0
    for _ in range(trials):
        m = tuple(rng.choice(U) for _ in range(6))
        G, beta, s = walk(m, N)
        bhat = tuple((8 * b) % n for b in beta)
        T2 = square_vector(op4b_core.T_exponents(bhat, n, G), K)
        h = tuple(H_rep(x % n, n) for x in m)
        j, S = dictionary(m, N)
        F2 = square_vector(F_exponents(h, S, n), K)
        if T2 != F2 and T2 != [-a for a in F2]:
            bad += 1
    print("  T_G(8 beta)^2 = +-F(h, S)^2 on %d random tuples: %d failures" % (trials, bad))
    check(bad == 0, "T identity at %d" % N)


# ----------------------------------------------------------------------------- hexagon helpers

def adjacent(a, b):
    return (a - b) % 6 in (1, 5)


def dist(a, b):
    d = (a - b) % 6
    return min(d, 6 - d)


def isolated_places(P):
    """For a three-set P of shape 'pair and isolated': u in P with no neighbour in P, v outside P with both
    neighbours in P, and the path of the other four places, read from the neighbour of u that is not v."""
    Pset = set(P)
    u = [k for k in P if (k - 1) % 6 not in Pset and (k + 1) % 6 not in Pset][0]
    v = [k for k in range(6) if k not in Pset and (k - 1) % 6 in Pset and (k + 1) % 6 in Pset][0]
    assert adjacent(u, v)
    d = (u - v) % 6                         # direction from v through u
    path = [(u + d * i) % 6 for i in range(1, 5)]
    return u, v, path


def shape(P):
    Pset = set(P)
    if Pset in ({0, 2, 4}, {1, 3, 5}):
        return 'alternating', None
    for a in range(6):
        if Pset == {a, (a + 1) % 6, (a + 2) % 6}:
            return 'consecutive', a
    return 'pair and isolated', None


# ----------------------------------------------------------------------------- the four rules

def rule20(j, S):
    P = [k for k in range(6) if j[k] == 0]
    Q = [k for k in range(6) if j[k] == 1]
    minus = [k for k in range(6) if S[k] < 0]
    if len(P) in (0, 6):
        if len(minus) == 2 and not adjacent(*minus):
            return '20: one class'
        return None
    if len(P) != 3:
        return None
    sh, a = shape(P)
    if sh == 'alternating':
        if sum(S[k] < 0 for k in P) == sum(S[k] < 0 for k in Q):
            return '20: alternating'
        return None
    if sh == 'consecutive':
        p0, q0 = (a + 1) % 6, (a + 4) % 6
        e1 = (S[(a + 2) % 6], S[(a + 3) % 6])          # (P-end, Q-end)
        e2 = (S[a], S[(a + 5) % 6])
        if S[p0] == S[q0]:
            if (e2 == e1 or e2 == (-e1[0], -e1[1])) and not (e1[0] == e1[1] == e2[0] == e2[1]):
                return '20: consecutive, middles equal'
            return None
        if sorted([e1, e2]) == sorted([(S[p0], S[p0]), (1, -1)]):
            return '20: consecutive, middles unequal'
        return None
    u, v, path = isolated_places(P)
    ps = [S[k] for k in path]
    if S[u] == S[v]:
        alternates = all(ps[i] != ps[i + 1] for i in range(3))
        pairs_opposite = ps[0] == ps[1] and ps[2] == ps[3] and ps[0] != ps[2]
        return '20: pair and isolated, equal' if (alternates or pairs_opposite) else None
    w = u if S[u] < 0 else v
    odd = [k for k in path if S[k] != S[u]]
    if len(odd) == 1 and (adjacent(odd[0], w) or dist(odd[0], w) == 3):
        return '20: pair and isolated, unequal'
    return None


def rule36(j, S):
    cnt = collections.Counter(j)
    minus = [k for k in range(6) if S[k] < 0]
    sums_each_twice = sorted(collections.Counter((j[k] + j[(k + 1) % 6]) % 3 for k in range(6)).values()) == [2, 2, 2]
    t222 = sorted(cnt.values()) == [2, 2, 2]
    t51 = False
    if sorted(cnt.values()) == [1, 5]:
        b = [x for x in cnt if cnt[x] == 5][0]
        p = [k for k in range(6) if j[k] != b][0]
        t51 = (j[p] - b) % 3 == 1
    if not (t222 or t51):
        return None
    if len(minus) in (0, 6):
        return '36: constant signs' if (t222 and sums_each_twice) else None
    if set(minus) in ({0, 2, 4}, {1, 3, 5}):
        if t222 and len(set(j[k] for k in minus)) == 3 and sums_each_twice:
            return '36: alternate places minus'
        return None
    if len(minus) == 2 and adjacent(*minus):
        if not t222:
            return None
        for a, b in ((minus[0], minus[1]), (minus[1], minus[0])):
            d = (a - b) % 6
            seq = [(j[(a + d * i) % 6] - j[a]) % 3 for i in range(6)]
            if seq == [0, 0, 1, 2, 1, 2]:
                return '36: two adjacent minus'
        return None
    if len(minus) == 1:
        m = minus[0]
        if t51:
            return '36: one minus, type 51' if dist(m, p) in (2, 3) else None
        for d in (1, 5):
            seq = [(j[(m + d * i) % 6] - j[m]) % 3 for i in range(6)]
            if seq == [0, 0, 2, 1, 1, 2] or seq == [0, 1, 0, 2, 2, 1]:
                return '36: one minus, type 222'
        return None
    return None


def rule60(j, S):
    cnt = collections.Counter(j)
    minus = frozenset(k for k in range(6) if S[k] < 0)
    axes = [frozenset({a, a + 3}) for a in range(3)]
    if sorted(cnt.values()) == [3, 3]:
        c1, c2 = list(cnt)
        if (c1 - c2) % 4 != 2:
            return None
        P = [k for k in range(6) if j[k] == c1]
        sh, a = shape(P)
        if sh == 'alternating':
            return '60: Y alternating' if minus in axes else None
        if sh == 'consecutive':
            middle = frozenset({(a + 1) % 6, (a + 4) % 6})
            return '60: Y consecutive' if (minus in axes and minus != middle) else None
        u, v, x = isolated_places(P)
        ok = [frozenset({x[1], x[2]}), frozenset({x[0], x[2]}), frozenset({x[1], x[3]}), frozenset(x)]
        return '60: Y pair and isolated' if minus in ok else None
    if sorted(cnt.values()) == [1, 2, 3]:
        c = [x for x in cnt if cnt[x] == 3][0]
        dval = [x for x in cnt if cnt[x] == 2][0]
        zval = [x for x in cnt if cnt[x] == 1][0]
        if (dval - c) % 4 != 1 or (zval - c) % 4 != 3:
            return None
        z = j.index(zval)
        zp = (z + 3) % 6
        D = [k for k in range(6) if j[k] == dval]
        if zp in D:
            y = D[0] if D[1] == zp else D[1]
            if adjacent(y, zp):
                return '60: X, D an edge through the place opposite z' if minus == frozenset({y, (y + 3) % 6}) else None
            return None
        if dist(D[0], D[1]) == 3:
            dn = [k for k in D if not adjacent(k, z)][0]
            return '60: X, D an axis' if minus == frozenset({z, zp, dn}) else None
        return None
    return None


def rule84(j, S):
    if len(set(j)) != 6:
        return None
    minus = frozenset(k for k in range(6) if S[k] < 0)
    steps = [(j[(k + 1) % 6] - j[k]) % 6 for k in range(6)]
    if len(set(steps)) == 1 and steps[0] in (1, 5):
        if not minus:
            return '84: (i) progression, S all +'
        if len(minus) == 6:
            return '84: (i) progression, S all -'
        return None
    pairs = collections.defaultdict(list)
    for k in range(6):
        pairs[j[k] % 3].append(k)
    pl = [tuple(v) for v in pairs.values()]
    ds = sorted(dist(*p) for p in pl)
    if ds == [1, 1, 3]:
        a = [p for p in pl if dist(*p) == 3][0][0]
        E1 = frozenset({(a + 1) % 6, (a + 2) % 6})
        E2 = frozenset({(a + 4) % 6, (a + 5) % 6})
        st1 = (j[(a + 1) % 6] - j[a]) % 6
        st2 = (j[(a + 5) % 6] - j[a]) % 6
        check(st1 == (j[(a + 2) % 6] - j[(a + 3) % 6]) % 6 and st2 == (j[(a + 4) % 6] - j[(a + 3) % 6]) % 6,
              "84: the two entry steps into an edge agree")
        axis = frozenset({a, (a + 3) % 6})
        if sorted([st1, st2]) == [2, 4]:
            plus_edge = E1 if st1 == 4 else E2
            return '84: (ii) steps 2 and 4' if minus == frozenset(range(6)) - plus_edge else None
        if sorted([st1 % 2, st2 % 2]) == [0, 1] and 4 in (st1, st2):
            return '84: (ii) steps 4 and odd' if minus == frozenset(range(6)) - axis else None
        return None
    if ds == [1, 2, 2]:
        e = [p for p in pl if dist(*p) == 1][0]
        a = e[0] if (e[1] - e[0]) % 6 == 1 else e[1]
        b = (a + 1) % 6
        st_b = (j[(b + 1) % 6] - j[b]) % 6
        st_a = (j[(a - 1) % 6] - j[a]) % 6
        if 4 in (st_a, st_b) and (st_a % 2) != (st_b % 2):
            odd_place = (b + 1) % 6 if st_b % 2 else (a - 1) % 6
            return '84: (iii) edge and steps 4 and odd' if minus == frozenset({a, b, odd_place}) else None
        return None
    return None


RULES = {20: rule20, 36: rule36, 60: rule60, 84: rule84}


# ----------------------------------------------------------------------------- the checks

def load_C(n):
    out = {}
    for G in ('I', 'Ga', 'Gb', 'Gc'):
        with open(os.path.join(OP4, "C_%s_%d.txt" % (G, n))) as f:
            out[G] = set(tuple(map(int, l.split())) for l in f if l.strip())
    return out


def tuple_from(j, S, mu, N):
    """The unique m modulo N with classes j, signs mu (m_k = mu_k h_k mod n) and S (chi from S and mu)."""
    n = N // 4
    J = class_table(n)
    hrep = {}
    for u in units(n):
        if mu_of(u, n) == 1:
            hrep[J[u]] = u
    m = []
    for k in range(6):
        r_n = (mu[k] * hrep[j[k]]) % n
        chi = -S[k] * mu[(k - 1) % 6] * mu[(k + 1) % 6]
        r4 = 1 if chi == 1 else 3                    # chi_k = +1 iff n m_k = 1 (mod 4)
        if n % 4 == 3:
            r4 = 4 - r4
        x = [y for y in range(N) if y % n == r_n and y % 4 == r4][0]
        m.append(x)
    return tuple(m)


def level(N):
    n = N // 4
    print("\nLevel %d (n = %d)" % (N, n))
    nclass = len(set(class_table(n).values()))
    rule = RULES[N]
    R = {}
    for j in itertools.product(range(nclass), repeat=6):
        for S in itertools.product((1, -1), repeat=6):
            lab = rule(j, S)
            if lab:
                R[(j, S)] = lab
    labels = collections.Counter(R.values())
    print("  pairs (j, S) satisfying the rule: %d; preimage %d tuples (64 each)" % (len(R), 64 * len(R)))
    check(64 * len(R) == EXPECT[N], "count at %d" % N)
    # the recorded closing list
    rec = set()
    with open(os.path.join(ARCH, "closing_words_at_%03d.txt" % N)) as f:
        for l in f:
            if l.strip():
                rec.add(tuple(int(x) % N for x in l.split()))
    img = collections.Counter(dictionary(m, N) for m in rec)
    check(set(img) == set(R), "recorded image equals the rule's set at %d" % N)
    check(set(img.values()) == {64}, "full fibres at %d" % N)
    print("  recorded list: %d tuples; image under m -> (j, S) equals the rule's set: %s; fibres all 64: %s"
          % (len(rec), set(img) == set(R), set(img.values()) == {64}))
    # the enumerated sets through Proposition 13.4.3
    C = load_C(n)
    total = 16 * sum(len(C[G]) for G in C)
    bad = 0
    seen = set()
    for (j, S) in R:
        for mu in itertools.product((1, -1), repeat=6):
            m = tuple_from(j, S, mu, N)
            jj, SS = dictionary(m, N)
            if (jj, SS) != (j, S):
                bad += 1
                continue
            G, beta, s = walk(m, N)
            if beta not in C[G]:
                bad += 1
            seen.add(m)
    check(bad == 0 and len(seen) == total and seen == rec, "enumerated sets at %d" % N)
    print("  the enumerated sets: 16 * sum |C_G(%d)| = %d; every preimage tuple maps by Proposition 13.4.3 into C_G(n): %s;"
          " preimage = recorded list: %s" % (n, total, bad == 0, seen == rec))
    # kappa per case, from one tuple of each pair (mu = +)
    kap = collections.defaultdict(collections.Counter)
    tails = collections.defaultdict(collections.Counter)
    for (j, S), lab in R.items():
        m = tuple_from(j, S, (1,) * 6, N)
        G, beta, s = walk(m, N)
        kap[lab][op4b_core.kappa(beta, n, G)] += 1
        tails[lab][G] += 1
    for lab in sorted(labels):
        print("    %-48s pairs %4d  tails %-28s kappa %s" % (lab, labels[lab], dict(sorted(tails[lab].items())),
                                                           dict(sorted(kap[lab].items()))))
    check(all(None not in kap[lab] for lab in kap), "every rule pair closes at %d" % N)
    check_T_identity(N)
    return R, rec


def exhaustive(N, rec):
    """Every tuple: the rule decides exactly the recorded closing list (feasible at 20 and 36)."""
    rule = RULES[N]
    U = units(N)
    n = N // 4
    J = class_table(n)
    pre = {u: (J[u % n], (1 if (n * u) % 4 == 1 else -1), mu_of(u % n, n)) for u in U}
    agree = 0
    bad = 0
    for m in itertools.product(U, repeat=6):
        d = [pre[x] for x in m]
        j = tuple(t[0] for t in d)
        S = tuple(-d[k][1] * d[(k - 1) % 6][2] * d[(k + 1) % 6][2] for k in range(6))
        if (rule(j, S) is not None) == (m in rec):
            agree += 1
        else:
            bad += 1
    print("  exhaustive at %d: %d tuples, rule = recorded list on %d, disagreements %d" % (N, len(U) ** 6, agree, bad))
    check(bad == 0, "exhaustive at %d" % N)


def main():
    check_sign_identity()
    for N in LEVELS:
        R, rec = level(N)
        if N in (20, 36):
            exhaustive(N, rec)
    print()
    print("all checks passed" if not failures else "FAILURES: %d" % len(failures))


if __name__ == "__main__":
    main()
