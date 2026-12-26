"""section_13_4_library_necessity_at_60_and_20_the_residual_check.py -- necessity at levels 60 (n = 15) and 20 (n = 5), 24 December 2026.

Builds on: Proposition 13.4.3 and the paragraph after it, and the closing of the Galois-symmetric words
(Proposition C.5); section_13_4_lemma_13_4_4_the_parity_condition.py; the paragraphs "Necessity at 60 is read from
one class function on Z/5" and "Necessity at 20 is read at the prime above 5" of subsection 13.4.

Pinned, all exact:
  - Sym_G, the signed permutations g of the six places with w_G o g = c w_G for a constant c (so that
    T_G(g beta) = c T_G(beta) for every beta), computed from the closed-form weights: 48 for I and Gc, 24 for Ga and Gb.
  - The parity-allowed words (Lemma 3): 17,920 of 262,144 at n = 15 and 1,408 of 4,096 at n = 5, built from the
    allowed class counts and not by running over all words; they are stable under Gamma_G = Sym_G x units.
  - (Lemma 15.R and Lemma 5.R, the residual checks) every Gamma_G-orbit of parity-allowed words is decided exactly
    (T^2 reduced modulo Phi_4n); the union of the closing orbits is the enumerated closing set C_G(n), for every
    tail.  Tail Ga (and Gb) at n = 5 needs no check: the paragraph after Proposition 13.4.3.
  - The same check at n = 9 and 21, for comparison with the reductions of the two other programs.

READING, open (may or may not be physics in terms of our current understanding): none is offered here.
"""
import sys, os, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights import units, kappa, weight_table, TAILS
from collections import Counter, defaultdict

OP4 = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'section_13_4_the_closing_two_axis_words_at_the_odd_levels')


def load(t, n):
    return {tuple(map(int, l.split())) for l in open(os.path.join(OP4, 'C_%s_%d.txt' % (t, n))) if l.strip()}


def sym_group(tail):
    """Signed permutations (perm, eps): (g beta)_k = eps_k beta_(perm^-1(k)).  T(g beta) = sum_tau w(sigma(tau)) zeta^(tau.beta)
    with sigma_k = tau_(perm^-1(k)) eps_k; g is a symmetry iff w(sigma(tau)) = c w(tau) for all tau."""
    W = weight_table(tail)
    keys = list(W)
    G = []
    for perm in itertools.permutations(range(6)):
        inv = [0] * 6
        for k in range(6):
            inv[perm[k]] = k
        for eps in itertools.product((1, -1), repeat=6):
            c = None
            ok = True
            for j in keys:
                tau = [2 * x - 1 for x in j]
                sig = [tau[inv[k]] * eps[k] for k in range(6)]
                jj = tuple((x + 1) // 2 for x in sig)
                a, b = W[jj]
                x, y = W[j]
                # find c with (a + bi) = c (x + yi), c a unit of Z[i]
                cand = None
                for cr, ci in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    if (cr * x - ci * y, cr * y + ci * x) == (a, b):
                        cand = (cr, ci)
                        break
                if cand is None or (c is not None and cand != c):
                    ok = False
                    break
                c = cand
            if ok:
                G.append((perm, eps))
    return G


def act(g, beta, n):
    perm, eps = g
    out = [0] * 6
    for m in range(6):
        out[perm[m]] = (eps[perm[m]] * beta[m]) % n
    return tuple(out)


def parity_allowed(n):
    U = units(n)
    h = len(U) // 2
    m = {5: 3, 9: 7, 15: 15, 21: 63}[n]
    cls = [pow(2, j, n) for j in range(h)]
    words = []
    for J in itertools.product(range(h), repeat=6):
        if sum(2 ** j for j in J) % m:
            continue
        for eps in itertools.product((1, -1), repeat=6):
            words.append(tuple((e * cls[j]) % n for e, j in zip(eps, J)))
    return words


def orbits(words, G, n):
    U = units(n)
    left = set(words)
    reps = []
    while left:
        w = min(left)
        orb = set()
        for g in G:
            gw = act(g, w, n)
            for u in U:
                orb.add(tuple((u * x) % n for x in gw))
        assert orb <= set(words) or not (orb - set(words))
        left -= orb
        reps.append((w, orb))
    return reps


def main():
    out = []
    pr = out.append
    SYM = {}
    for tail in TAILS:
        SYM[tail] = sym_group(tail)
        pr("Sym_%s: %d signed permutations" % (tail, len(SYM[tail])))
    pr("")
    for n in (15, 5, 9, 21):
        P = parity_allowed(n)
        Pset = set(P)
        pr("n = %d: parity-allowed words %d of %d" % (n, len(P), len(units(n)) ** 6))
        for tail in TAILS:
            if n == 5 and tail in ('Ga', 'Gb'):
                pr("    tail %-2s: no closing word (the paragraph after Proposition 13.4.3); no check" % tail)
                continue
            C = load(tail, n)
            assert C <= Pset, "a closing word outside the parity-allowed set"
            reps = orbits(P, SYM[tail], n)
            for w, orb in reps:
                assert orb <= Pset
            closing = []
            for w, orb in reps:
                k = kappa(w, n, tail)
                if k is not None:
                    closing.append((w, orb, k))
            union = set()
            for w, orb, k in closing:
                union |= orb
            pr("    tail %-2s: %d orbits of parity-allowed words under Gamma_%s; %d close, kappa %s; union %d words;"
               " the enumerated C_%s(%d) %d words; equal: %s"
               % (tail, len(reps), tail, len(closing), sorted(Counter(k for _, _, k in closing).items()),
                  len(union), tail, n, len(C), union == C))
            assert union == C
            for w, orb, k in sorted(closing):
                rep = min(x for x in orb if x[0] == 1)
                pr("        orbit of %s (least with first entry 1: %s): %d words, kappa %d" % (w, rep, len(orb), k))
        pr("")
    pr("all checks passed")
    return out


if __name__ == '__main__':
    print("\n".join(main()))
