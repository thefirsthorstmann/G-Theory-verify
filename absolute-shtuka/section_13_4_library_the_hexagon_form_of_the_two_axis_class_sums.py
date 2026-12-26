"""section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums.py -- the hexagon form of the two-axis class sums (Open problem 4, necessity).

Written 24 December 2026.

Conventions (each a choice):
  places 1..6 are the vertices 0..5 of a hexagon; place k is adjacent to k-1 and k+1 (6 and 1 adjacent);
  odd places 1, 3, 5 (vertices 0, 2, 4) carry the X rotations, even places the Z rotations;
  a two-axis word beta at odd prime level p is written beta_k = eps_k * t_k with t_k the least positive
  representative of the class {beta_k, -beta_k} and eps_k = +-1 (another representative changes eps only).

The hexagon-form lemma (checked here exactly on the weight tables of section_13_4_library_the_two_axis_words_by_symbolic_expansion.py):
  for every sign vector sigma = eps * (-1)^x, x in {0,1}^6,
      w_G(sigma) = w_G(eps) * prod_{k: x_k = 1} alpha_k * (-1)^{E(x)},
  with E(x) the number of hexagon edges with both ends in x, alpha_k = eps_{k-1} eps_{k+1} gamma_k, and
  gamma = (1,1,1,1,1,1) for I, (-1,1,1,1,1,1) for Ga, (1,1,1,1,1,-1) for Gb, (-1,1,1,1,1,-1) for Gc.
  The sign data alpha then satisfy prod_{odd places} alpha = gamma_1 gamma_3 gamma_5 and
  prod_{even places} alpha = gamma_2 gamma_4 gamma_6 (the profile of the tail).
So T_G(beta) = w_G(eps) * sum_x prod alpha^x (-1)^E(x) zeta^{sum_k t_k (1 - 2 x_k)}, and the class sums are
  N(c) = sum over x with sum_k t_k (1 - 2 x_k) = c (mod p) of prod alpha^x (-1)^E(x),   W(c) = w_G(eps) N(c).
"""
import itertools, math, collections

SIG = list(itertools.product([1, -1], repeat=6))
X6 = list(itertools.product([0, 1], repeat=6))
EDGES = [(k, (k + 1) % 6) for k in range(6)]
GAMMA = {'I': (1, 1, 1, 1, 1, 1), 'Ga': (-1, 1, 1, 1, 1, 1), 'Gb': (1, 1, 1, 1, 1, -1), 'Gc': (-1, 1, 1, 1, 1, -1)}
CONST = {'I': 1, 'Ga': 1j, 'Gb': 1j, 'Gc': -1}
PROFILE = {'I': (1, 1), 'Ga': (-1, 1), 'Gb': (1, -1), 'Gc': (-1, -1)}


def E(x):
    return sum(x[a] * x[b] for a, b in EDGES)


def w_closed(tail, s):
    """closed form of the weights: w_I(s) = (s1 s3)^[s2=+] (s3 s5)^[s4=+] (s5 s1)^[s6=+], times the tail factor."""
    s1, s2, s3, s4, s5, s6 = s
    v = (s1 * s3) ** (s2 == 1) * (s3 * s5) ** (s4 == 1) * (s5 * s1) ** (s6 == 1)
    v = CONST[tail] * v
    for k in range(6):
        if GAMMA[tail][k] == -1:
            v *= s[k]
    return v


def alpha_of(eps, tail):
    return tuple(eps[(k - 1) % 6] * eps[(k + 1) % 6] * GAMMA[tail][k] for k in range(6))


def profile(alpha):
    return (math.prod(alpha[k] for k in (0, 2, 4)), math.prod(alpha[k] for k in (1, 3, 5)))


ALPHAS = {t: [a for a in SIG if profile(a) == PROFILE[t]] for t in GAMMA}


def sgn(alpha, x):
    """the sign prod alpha^x (-1)^E(x) of the configuration x"""
    return math.prod(alpha[k] for k in range(6) if x[k]) * (-1) ** E(x)


def val(t, x, p):
    return sum(t[k] * (1 - 2 * x[k]) for k in range(6)) % p


def classsums(t, alpha, p):
    N = collections.Counter()
    for x in X6:
        N[val(t, x, p)] += sgn(alpha, x)
    return N


def classsizes(t, p):
    S = collections.Counter()
    for x in X6:
        S[val(t, x, p)] += 1
    return S


def chi(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def targets(p, tail):
    """the class-sum patterns N = W / w_G(eps) allowed by the paragraph after Proposition 13.4.3 (|T| <= 16, T odd, T != 0, T in Z or
    Z sqrt(p*)), as a list of (name, dict c -> N(c)).  For I and Gc the sum of N is 16 nu, resp. 0, with
    nu = w_G(eps) = +-1; for Ga and Gb the sum is 0."""
    out = []
    if tail in ('I', 'Gc'):
        tot = 16 if tail == 'I' else 0
        for nu in (1, -1):
            for a in range(-15, 16, 2):
                b = nu * tot - (p - 1) * a
                T = b - a
                if T % 2 and abs(T) <= 16 and T != 0:
                    out.append((('rational', nu, a, b), {c: (b if c == 0 else a) for c in range(p)}))
        if tail == 'Gc' and p % 4 == 1:
            for y in (1, -1, 3, -3, 5, -5):
                out.append((('legendre', y), {c: y * chi(c, p) for c in range(p)}))
    else:
        if p % 4 == 3:
            for y in (1, -1, 3, -3, 5, -5):
                out.append((('legendre', y), {c: y * chi(c, p) for c in range(p)}))
    return out


def pattern(N, p, tail):
    for name, tg in targets(p, tail):
        if all(N[c] == tg[c] for c in range(p)):
            return name
    return None


# symmetries of the hexagon: g maps vertex k to g[k]
def rot(j):
    return tuple((k + j) % 6 for k in range(6))


def ref(j):
    return tuple((j - k) % 6 for k in range(6))


D6 = [rot(j) for j in range(6)] + [ref(j) for j in range(6)]


def act(g, t):
    new = [None] * 6
    for k in range(6):
        new[g[k]] = t[k]
    return tuple(new)


def canon(v, p):
    return min(v % p, (-v) % p)


def placement_orbits(ty, p, galois=True):
    """orbits of the placements of the multiset ty (class representatives) under D6 and the scalings u
    that carry the multiset to itself (the Galois action beta -> u beta, read on classes)."""
    units = range(1, p) if galois else [1]
    seen, reps = set(), []
    for t in sorted(set(itertools.permutations(ty))):
        if t in seen:
            continue
        orb = set()
        for g in D6:
            for u in units:
                tt = tuple(canon(u * v, p) for v in act(g, t))
                if sorted(tt) == sorted(ty):
                    orb.add(tt)
        seen |= orb
        reps.append((t, len(orb)))
    return reps


def eps_for(alpha, tail):
    return [e for e in SIG if alpha_of(e, tail) == tuple(alpha)]
