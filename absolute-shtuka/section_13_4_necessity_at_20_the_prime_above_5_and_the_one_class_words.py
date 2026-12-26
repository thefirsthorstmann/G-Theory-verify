"""section_13_4_necessity_at_20_the_prime_above_5_and_the_one_class_words.py -- Lemmas 20.1 and 20.2 of the paragraph
"Necessity at 20 is read at the prime above 5" of subsection 13.4 (24 December 2026).

Builds on: section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights.py (closed-form weights, exact kappa) and section_13_4_library_necessity_at_60_and_20_the_residual_check.py (Sym_G, orbits),
both imported, neither modified.  Level 20 means n = 5, zeta = zeta_5; tails I and Gc (Ga, Gb by the paragraph after Proposition 13.4.3).

Pinned, all exact, on all 4,096 words of each tail:
  - Lemma 20.1 (the prime above 5): the class sums W(x) = sum of the weights of the signs j with sigma_j . beta = x
    (mod 5) satisfy W(x) = W(-x) and sum_x W(x) = 8 tr G (16 for I, 0 for Gc); T = (W0 - W1) + (W1 - W2) phi;
    a word of tail I closes exactly when W1 = W2, and then T = 16 - 5 W1 = 1 (mod 5); a word of tail Gc closes
    exactly when W1 = W2 (then T = -5 W1) or W0 = 0 and W2 = -W1 (then T = W1 sqrt 5).  Compared with the exact
    kappa of section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights.py.kappa on every word.
  - Lemma 20.2 (the one-class words): for the 64 + 64 words with all six entries in one class (all +-1 or all +-2),
    with s the normalized sign vector of Lemma 2, tail I closes exactly when s has two minus signs at places of the
    same parity, and tail Gc exactly when s has two minus signs at opposite places.
  - the three-and-three words (1,280 per tail): their orbits under Gamma_G and the closing ones, counted.

READING, open (may or may not be physics in terms of our current understanding): none is offered here.
"""
import sys, os, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights import weight_table, kappa
import section_13_4_library_necessity_at_60_and_20_the_residual_check as R

N = 5


def class_sums(beta, tail):
    W = [0] * N
    for j, (a, b) in weight_table(tail).items():
        assert b == 0                       # tails I and Gc have real weights +-1
        e = sum((2 * j[t] - 1) * beta[t] for t in range(6)) % N
        W[e] += a
    return W


def normalized_signs(beta, tail):
    """Lemma 2: x_k = 1 where beta_k is -1 or -2 (mod 5); L = L_G + M x; s = (-1)^L (places 0..5)."""
    x = [1 if b in (3, 4) else 0 for b in beta]
    L = [0] * 6
    if tail in ('Ga', 'Gc'):
        L[0] ^= 1
    if tail in ('Gb', 'Gc'):
        L[5] ^= 1
    for k in range(6):
        L[k] ^= x[(k - 1) % 6] ^ x[(k + 1) % 6]
    return tuple(-1 if v else 1 for v in L)


def main():
    out = []
    ok = True
    for tail, total in (('I', 16), ('Gc', 0)):
        words = list(itertools.product(range(1, N), repeat=6))
        closing = set()
        bad = 0
        Tvals = {}
        for beta in words:
            W = class_sums(beta, tail)
            if sum(W) != total or W[1] != W[4] or W[2] != W[3]:
                bad += 1
            k = kappa(beta, N, tail)
            closes = k is not None
            if tail == 'I':
                crit = (W[1] == W[2])
                if crit:
                    T = W[0] - W[1]
                    if T != 16 - 5 * W[1] or T % 5 != 1 or T * T != k:
                        bad += 1
                    Tvals[T] = Tvals.get(T, 0) + 1
            else:
                c1 = (W[1] == W[2])
                c2 = (W[0] == 0 and W[2] == -W[1])
                crit = c1 or c2
                if c1:
                    T = W[0] - W[1]
                    if T != -5 * W[1] or T * T != k:
                        bad += 1
                    Tvals[str(T)] = Tvals.get(str(T), 0) + 1
                if c2:
                    if 5 * W[1] ** 2 != k:
                        bad += 1
                    key = '%d sqrt5' % W[1]
                    Tvals[key] = Tvals.get(key, 0) + 1
            if crit != closes:
                bad += 1
            if closes:
                closing.add(beta)
        out.append("tail %s: %d closing words; Lemma 20.1 (sum rule, reality, criterion, T) fails on %d of 4096 words"
                   % (tail, len(closing), bad))
        out.append("    values of T on the closing words, with counts: %s" % dict(sorted(Tvals.items(), key=lambda t: str(t[0]))))
        ok = ok and bad == 0
        # Lemma 20.2: one-class words
        one = [b for b in words if all(x in (1, 4) for x in b) or all(x in (2, 3) for x in b)]
        bad2 = 0
        nclose = 0
        for beta in one:
            s = normalized_signs(beta, tail)
            minus = [k for k in range(6) if s[k] == -1]
            if tail == 'I':
                pred = len(minus) == 2 and (minus[0] - minus[1]) % 2 == 0
            else:
                pred = len(minus) == 2 and (minus[1] - minus[0]) % 6 == 3
            closes = beta in closing
            nclose += closes
            if pred != closes:
                bad2 += 1
        out.append("    Lemma 20.2: %d one-class words, %d close, prediction fails on %d" % (len(one), nclose, bad2))
        ok = ok and bad2 == 0
        # three-and-three words: orbits
        three = [b for b in words if sum(1 for x in b if x in (1, 4)) == 3]
        G = R.sym_group(tail)
        reps = R.orbits(three, G, N)
        cl = [(w, len(o)) for (w, o) in reps if w in closing]
        out.append("    three-and-three words: %d, in %d orbits under Gamma_G (|Sym_G| = %d); closing orbits %d: %s"
                   % (len(three), len(reps), len(G), len(cl), cl))
        # parity: every closing word is one-class or three-and-three
        stray = [b for b in closing if b not in set(one) and b not in set(three)]
        out.append("    closing words outside the parity-allowed set: %d" % len(stray))
        ok = ok and not stray
    out.append("all checks passed" if ok else "A CHECK FAILED")
    return out


if __name__ == '__main__':
    print("\n".join(main()))
