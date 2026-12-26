"""section_13_4_necessity_at_84_the_placements_of_the_residues_mod_7.py -- necessity at level 84 (n = 21), 24 December 2026.

Builds on: Proposition 13.4.3 (level 84 reduces to two-axis words at n = 21);
section_13_4_lemma_13_4_4_the_parity_condition.py (the parity step of Lemma 13.4.4, Lemma 3); the paragraph "Necessity at 84 is read from one class function on Z/7" of subsection 13.4
(the proofs by hand).

Pinned, all exact:
  - (Lemma 3, parity) a closing word has beta_k = eps_k 2^(pi(k)) with pi a bijection onto Z/6; these are
    the 46,080 parity-allowed words, built here from (pi, eps) and not by running over all 12^6 words.
  - (Lemma 21.1, the splitting) with beta'_k the representative of +-beta_k that is 1 mod 3, the signs
    s_k = (-1)^(L_k), L = L_tail + sum over flipped k of (e_(k-1) + e_(k+1)), and d_k = 3 beta'_k mod 7,
        T_G(beta) = c . (A + zeta_3 B),  A = R0 + R3 + R6 - R1 - R4,  B = R2 + R5 - R1 - R4,
        R_h = sum over J with |J| = h of (-1)^q(J) s_J zeta_7^(d_J),
    with c in {+-1, +-i}, c^2 = 1 for tails I, Gc and -1 for Ga, Gb.  Checked on 2,000 random words of every
    tail (all words, not only parity-allowed ones; there a factor prod x_k^-1 enters, also checked).
  - (Lemma 21.2) on the parity-allowed words d is a bijection onto the nonzero residues mod 7, and the map
    beta -> (d, s) is four to one; the closing condition is U = A + zeta_3 B with U^2 rational, decided on the
    integer class functions of A and B on Z/7 (Q, Q sqrt(-3), Q sqrt(-7), Q sqrt(21)).
  - (Lemma 21.3, the prime above 7) reducing modulo 1 - zeta_7, sigma(X) = sum_r X(r) mod 7 depends on s alone; U in
    Q sqrt(-7) needs sigma(A) = sigma(B) = 0, which for prod s = -1 leaves only the sign vectors whose three minus signs
    are consecutive; U in Q sqrt(-3) needs sigma(B) = 2 sigma(A); U in Q sqrt(21) needs sigma(A) = sigma(B) = 0.
  - (Lemma 21.4, the residual check) over all 720 x 64 pairs (d, s): the pairs that close are 84 + 36 + 36 + 12,
    in five classes under the dihedral group of the hexagon and the scalings d -> u d, and through the
    four-to-one map they give exactly the enumerated closing sets C_G(21): 336, 144, 144, 48 words.

READING, open (may or may not be physics in terms of our current understanding): none is offered here.
"""
import sys, os, random, cmath, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights import units, kappa, T_float, TAILS
from collections import defaultdict, Counter

n = 21
OP4 = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'section_13_4_the_closing_two_axis_words_at_the_odd_levels')
LTAIL = {'I': (0, 0, 0, 0, 0, 0), 'Ga': (1, 0, 0, 0, 0, 0), 'Gb': (0, 0, 0, 0, 0, 1), 'Gc': (1, 0, 0, 0, 0, 1)}
SUBSETS = [J for J in itertools.product((0, 1), repeat=6)]


def load(t):
    return {tuple(map(int, l.split())) for l in open(os.path.join(OP4, 'C_%s_%d.txt' % (t, n))) if l.strip()}


def qform(J):
    return sum(J[k] * J[(k + 1) % 6] for k in range(6)) % 2


def tail_of_signs(s):
    odd = sum(1 for k in (0, 2, 4) if s[k] == -1) % 2
    even = sum(1 for k in (1, 3, 5) if s[k] == -1) % 2
    return {(0, 0): 'I', (1, 0): 'Ga', (0, 1): 'Gb', (1, 1): 'Gc'}[(odd, even)]


def to_ds(beta, tail):
    L = list(LTAIL[tail])
    bp = []
    for k, x in enumerate(beta):
        if x % 3 == 1:
            bp.append(x)
        else:
            bp.append((-x) % n)
            L[(k - 1) % 6] ^= 1
            L[(k + 1) % 6] ^= 1
    s = tuple((-1) ** l for l in L)
    d = tuple((3 * b) % 7 for b in bp)
    return d, s, bp


def R_classfunctions(d, s):
    """R_h as integer class functions on Z/7 (index r = exponent of zeta_7)."""
    R = [[0] * 7 for _ in range(7)]
    for J in SUBSETS:
        h = sum(J)
        sign = (-1) ** qform(J)
        for k in range(6):
            if J[k]:
                sign *= s[k]
        e = sum(d[k] for k in range(6) if J[k]) % 7
        R[h][e] += sign
    return R


def AB(d, s):
    R = R_classfunctions(d, s)
    A = [R[0][r] + R[3][r] + R[6][r] - R[1][r] - R[4][r] for r in range(7)]
    B = [R[2][r] + R[5][r] - R[1][r] - R[4][r] for r in range(7)]
    return A, B


CHI = [0, 1, 1, -1, 1, -1, -1]          # the Legendre symbol (r/7)


def form_of(X):
    """X as an element of Q(zeta_7): ('zero',), ('rational', v), ('gauss', lam) meaning lam*g_7, or None."""
    off = [X[r] - X[0] for r in range(1, 7)]
    if all(v == 0 for v in off):
        return ('zero', 0)
    if all(v == off[0] for v in off):
        return ('rational', -off[0])          # sum_{r != 0} c zeta^r = -c
    lam = off[0] * CHI[1]
    if all(off[r - 1] == lam * CHI[r] for r in range(1, 7)):
        return ('gauss', lam)
    return None


def decide(d, s):
    """U = A + zeta_3 B; U^2 rational?  Returns the form of U or None."""
    A, B = AB(d, s)
    fa, fb = form_of(A), form_of(B)
    if fa is None or fb is None:
        return None
    # U in Q: B = 0, A rational (nonzero).  U in Q sqrt(-3) = Q (1 + 2 zeta_3): A = lam, B = 2 lam.
    # U in Q sqrt(-7) = Q g_7: B = 0, A = lam g_7.  U in Q sqrt(21) = Q (1 + 2 zeta_3) g_7: A = lam g_7, B = 2 lam g_7.
    if fb[0] == 'zero' and fa[0] == 'rational':
        return ('Q', fa[1])
    if fb[0] == 'zero' and fa[0] == 'gauss':
        return ('Q sqrt(-7)', fa[1])
    if fa[0] == 'rational' and fb[0] == 'rational' and fb[1] == 2 * fa[1]:
        return ('Q sqrt(-3)', fa[1])
    if fa[0] == 'gauss' and fb[0] == 'gauss' and fb[1] == 2 * fa[1]:
        return ('Q sqrt(21)', fa[1])
    return None


def check_splitting(out):
    """T_G(beta) = c * prod x_k^-1 * (A + zeta_3 B) on random words, c in {+-1, +-i}."""
    rnd = random.Random(20261224)
    U = units(n)
    z3 = cmath.exp(2j * cmath.pi / 3)
    z7 = cmath.exp(2j * cmath.pi / 7)
    worst = 0
    cvals = defaultdict(set)
    for tail in TAILS:
        for _ in range(2000):
            beta = tuple(rnd.choice(U) for _ in range(6))
            d, s, bp = to_ds(beta, tail)
            A, B = AB(d, s)
            Av = sum(A[r] * z7 ** r for r in range(7))
            Bv = sum(B[r] * z7 ** r for r in range(7))
            px = z7 ** ((-5 * sum(bp)) % 7)
            val = px * (Av + z3 * Bv)
            T = T_float(beta, n, tail)
            c = T / val
            cr = complex(round(c.real), round(c.imag))
            worst = max(worst, abs(c - cr))
            cvals[tail].add(cr)
    out.append("Lemma 21.1 (the splitting T = c prod x^-1 (A + zeta_3 B)), 2,000 random words per tail:"
               " max |c - nearest Gaussian integer| = %.1e" % worst)
    for tail in TAILS:
        out.append("    tail %-2s: c in %s" % (tail, sorted(cvals[tail], key=lambda z: (z.real, z.imag))))
    assert worst < 1e-9
    for tail in TAILS:
        target = {1, -1} if tail in ('I', 'Gc') else {1j, -1j}
        assert cvals[tail] <= target, (tail, cvals[tail])


def parity_allowed_words():
    for pi in itertools.permutations(range(6)):
        for eps in itertools.product((1, -1), repeat=6):
            yield tuple((e * pow(2, p, n)) % n for e, p in zip(eps, pi))


def dihedral(v):
    for k in range(6):
        yield tuple(v[(k + i) % 6] for i in range(6))
        yield tuple(v[(k - i) % 6] for i in range(6))


def canon(d, s):
    best = None
    for u in range(1, 7):
        du = tuple((u * x) % 7 for x in d)
        for dd, ss in zip(dihedral(du), dihedral(s)):
            key = (dd, ss)
            if best is None or key < best:
                best = key
    return best


def main():
    out = []
    check_splitting(out)
    out.append("")
    # Lemma 21.2: the parity-allowed words and the four-to-one map to (d, s)
    fibres = defaultdict(set)
    for beta in parity_allowed_words():
        # the tail is fixed by the sign pattern of beta through Proposition 13.4.3; here every tail is tried and the
        # sign vector s it gives determines the tail back (tail_of_signs), so each (beta, tail) is one word
        for tail in TAILS:
            d, s, bp = to_ds(beta, tail)
            assert sorted(d) == [1, 2, 3, 4, 5, 6]
            assert (5 * sum(bp)) % 7 == 0                  # prod x_k^-1 = 1 on parity-allowed words
            assert tail_of_signs(s) == tail
            fibres[(d, s)].add((beta, tail))
    sizes = Counter(len(v) for v in fibres.values())
    out.append("Lemma 21.2: parity-allowed words x tails = %d; distinct (d, s) = %d; fibre sizes %s"
               % (sum(len(v) for v in fibres.values()), len(fibres), dict(sizes)))
    out.append("    (every d is a bijection onto {1..6}, and prod x_k^-1 = 1 on every parity-allowed word)")
    out.append("")
    def minus_shape(s):
        a = sum(1 for x in s if x == -1)
        b = sum(1 for k in range(6) if s[k] != s[(k + 1) % 6])
        return a, b
    # Lemma 21.3 precisely: reduction modulo the prime above 7 (zeta_7 = 1).  sigma(X) = sum_r X(r) depends on s only.
    def sig(s):
        A, B = AB((1, 2, 3, 4, 5, 6), s)
        return sum(A) % 7, sum(B) % 7
    for t in TAILS:
        svs = [sv for sv in itertools.product((1, -1), repeat=6) if tail_of_signs(sv) == t]
        for sv in svs:
            for d in itertools.islice(itertools.permutations(range(1, 7)), 0, 720, 97):
                Ad, Bd = AB(d, sv)
                assert (sum(Ad) % 7, sum(Bd) % 7) == sig(sv)
        if t in ('I', 'Gc'):
            q21 = [sv for sv in svs if sig(sv) == (0, 0)]
            out.append("Lemma 21.3, tail %-2s: sigma(B) = 0 for all %d sign vectors (the branch Q needs nothing); the branch"
                       " Q sqrt(21) needs sigma(A) = sigma(B) = 0: %d sign vectors pass" % (t, len(svs), len(q21)))
        else:
            q7 = [sv for sv in svs if sig(sv) == (0, 0)]
            q3 = [sv for sv in svs if sig(sv)[1] == (2 * sig(sv)[0]) % 7]
            out.append("Lemma 21.3, tail %-2s: branch Q sqrt(-7) (sigma(A) = sigma(B) = 0): %d of %d sign vectors pass, shapes %s;"
                       " branch Q sqrt(-3) (sigma(B) = 2 sigma(A)): %d pass, shapes %s"
                       % (t, len(q7), len(svs), sorted(set(minus_shape(x) for x in q7)), len(q3),
                          sorted(set(minus_shape(x) for x in q3))))
    out.append("")
    # Lemma 21.4: decide every (d, s)
    sols = defaultdict(list)
    forms = defaultdict(Counter)
    for (d, s) in sorted(fibres):
        f = decide(d, s)
        if f is not None:
            t = tail_of_signs(s)
            sols[t].append((d, s))
            forms[t][f] += 1
    allpairs = Counter(tail_of_signs(s) for (d, s) in fibres)
    for t in TAILS:
        out.append("Lemma 21.4, tail %-2s: %d pairs (d, s); %d close; forms of U: %s"
                   % (t, allpairs[t], len(sols[t]), dict(forms[t])))
    out.append("")
    for t in ('Ga', 'Gb'):
        shapes = Counter(minus_shape(s) for d, s in sols[t])
        out.append("Lemma 21.3, tail %s: (number of minus signs, number of sign changes) of the closing s: %s"
                   % (t, dict(shapes)))
    out.append("")
    # classes under D6 x scalings
    for t in TAILS:
        cl = Counter(canon(d, s) for d, s in sols[t])
        out.append("closing classes, tail %-2s (canonical form under the dihedral group and d -> u d):" % t)
        for (d, s), c in sorted(cl.items()):
            out.append("    d = %s   s = %s   pairs in tail %s: %d" % (d, ''.join('+' if x == 1 else '-' for x in s), t, c))
    allcl = Counter()
    for t in TAILS:
        for d, s in sols[t]:
            allcl[canon(d, s)] += 1
    out.append("classes over all four tails: %d" % len(allcl))
    out.append("")
    # orbit counts of all pairs, for the size of the residual check
    orb = defaultdict(set)
    for (d, s) in fibres:
        orb[tail_of_signs(s) in ('I', 'Gc')].add(canon(d, s))
    out.append("size of the residual check: %d orbits of pairs with prod s = +1 (tails I, Gc), %d with prod s = -1"
               " (tails Ga, Gb)" % (len(orb[True]), len(orb[False])))
    out.append("")
    # cross-check: back to words, against the enumerated sets and the exact kappa
    for t in TAILS:
        words = set()
        for d, s in sols[t]:
            for (beta, tail) in fibres[(d, s)]:
                assert tail == t
                words.add(beta)
        C = load(t)
        exact_ok = all(kappa(b, n, t) is not None for b in words)
        out.append("tail %-2s: words from the closing (d, s): %d; the enumerated C_%s(21): %d; equal: %s; exact kappa whole on"
                   " all: %s" % (t, len(words), t, len(C), words == C, exact_ok))
        assert words == C and exact_ok
    # and no parity-allowed word outside these closes (exact kappa on one word per (d, s) pair)
    bad = 0
    for (d, s), fib in fibres.items():
        beta, t = next(iter(fib))
        closes = kappa(beta, n, t) is not None
        if closes != (decide(d, s) is not None):
            bad += 1
    out.append("exact kappa against the class-function decision, one word per pair (d, s), %d pairs: %d disagreements"
               % (len(fibres), bad))
    assert bad == 0
    out.append("all checks passed")
    return out


if __name__ == '__main__':
    print("\n".join(main()))
