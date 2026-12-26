#!/usr/bin/env python3
"""The sign of the Lubin-Tate twist in the letter-3 extensions, and the criterion of Pham and Yin for the letter 3
(25 December 2026).

Exact checks for the proof of Proposition 9.53 (Part A), the proof of Proposition 9.54 (Part B) and the criterion of
Pham and Yin after Proposition 9.54 (Part C).

Builds on: section_9_proposition_9_53_the_letter_three_at_level_seven_graded_extensions_the_length_identity_and_the_count_six.py and section_9_proposition_9_54_the_letter_three_integrally_the_residual_character_of_order_three_and_the_pro_two_closure_of_the_kummer_tower.py, Propositions 9.53 and 9.54, and Remark 9.45 (iii).

Pinned, all exact:
  A  The count of Proposition 9.53 needs the sign. With the jump -2 at the embeddings of K above tau_0 and 0 at the
     others, dim_Q2 H^1_f(G_K, U+) = (number of embeddings of K) x (number of negative jumps) = 12 x 2 = 24, so
     dim_E = 24/4 = 6 = [K : E] dim_E U+. With the opposite sign (jump +2) the same formula gives 0, and H^0 = 0 in both.
  B  The mod-pi computation in Proposition 9.54 (b) gives the same sign on inertia. For the Lubin-Tate series
     f(X) = pi_0 X + X^4 of E: f(zeta X) = zeta f(X) for zeta in mu_3, so [zeta](X) = zeta X; the nonzero roots of f
     satisfy X^3 = -pi_0, and -pi_0^(1/3) is one of them since (-1)^3 = -1. So the reduction of the Lubin-Tate
     character is g -> g(pi_0^(1/3))/pi_0^(1/3) = kappa(g), and T(L)/pi, which is kappa^-1 by Proposition 9.54 (b), is
     the reduction of the inverse of the Lubin-Tate character, as Pham's Lemma 4.8 with the covariant realization says.
  C  The criterion of Pham and Yin [Proposition 4.21, p. 25] for p = 2 and K = Q_2(i, zeta_9), with f = 6 residue
     embeddings j and e = 2 embeddings above each. Letter 3 (E-crystalline, weights {0, 0, 2, 2} at the three
     embeddings above tau_0, one above each j of one parity, and 0 elsewhere): the sums of (h - 1) over h >= 1 are
     [1, 0, 1, 0, 1, 0], all at most p - 1 = 1 and strict at three j. Letter 5 (F-crystalline, weights {0, 2} at the
     six embeddings above the inclusion of F): the sums are [1, 1, 1, 1, 1, 1], equality at every j, so the criterion
     does not apply there.

Section 10 flags: 24 = 12 x 2 is a dimension over Q_2; 6 is a rank; 3 is the number of embeddings of K above tau_0
and the order of the residual character. None is read.

READING, open (may or may not be physics in terms of our current understanding): none is drawn here.
"""
import time
from fractions import Fraction

import sympy as sp

T0 = time.time()
FAILS = []


def check(cond, text):
    tag = "PASS" if cond else "FAIL"
    print("  %s  %s" % (tag, text))
    if not cond:
        FAILS.append(text)


# The embeddings of K = Q_2(i, zeta_9): residue embeddings j in Z/6 (powers of the Frobenius of F_64) and, above
# each, the two embeddings of Q_2(i), k = +1 (i -> i) or k = -1 (i -> -i). E = Q_2(i)(zeta_3) has residue field F_4;
# an embedding of K lies above tau_0 when k = +1 and j is congruent to j0 = 0 modulo 2 (it restricts on F_4 to the
# embedding of tau_0).
EMB = [(j, k) for j in range(6) for k in (1, -1)]
ABOVE_TAU0 = [(j, k) for (j, k) in EMB if k == 1 and j % 2 == 0]
deg_K, deg_E = len(EMB), 4

# ---------------------------------------------------------------- A. the count needs the sign
print("== A. the count of Proposition 9.53 and the sign of the twist")


def h1f_dim_Q2(jumps_above_tau0):
    """dim_Q2 D_dR/Fil^0 for an E-crystalline U+ with the given tau_0-jumps. D_dR(U+) is free of rank 2 over
    K (x) E, the product over the 4 embeddings tau of E into K of copies of K; only the tau_0 factor has nonzero
    jumps; so dim_Q2 D_dR/Fil^0 = [K : Q_2] x (number of negative tau_0-jumps). H^0 = 0 in both cases below, so this
    is dim_Q2 H^1_f (Bloch and Kato, as read in Bellaiche, Proposition 2.8)."""
    neg = sum(1 for x in jumps_above_tau0 if x < 0)
    return deg_K * neg


right = h1f_dim_Q2([-2, -2])
wrong = h1f_dim_Q2([2, 2])
check(len(ABOVE_TAU0) == 3 and right == 24 and Fraction(right, deg_E) == 6 == len(ABOVE_TAU0) * 2 and wrong == 0,
      "jump -2: dim_Q2 H^1_f(G_K, U+) = %d, dim_E = %s = [K : E] dim U+ = %d * 2; jump +2: %d"
      % (right, Fraction(right, deg_E), len(ABOVE_TAU0), wrong))
print()

# ---------------------------------------------------------------- B. the Lubin-Tate series and the Kummer character
print("== B. the Lubin-Tate series pi_0 X + X^4 and the cubic Kummer character")
X = sp.symbols("X")
pi0 = 1 + sp.I
w = (-1 + sp.sqrt(-3)) / 2
f = lambda t: pi0 * t + t**4
ok_comm = all(sp.simplify(sp.expand(f(z * X) - z * f(X))) == 0 for z in (sp.Integer(1), w, sp.expand(w**2)))
roots_eq = sp.expand(f(X)) == sp.expand(X * (X**3 + pi0))
c3 = sp.symbols("c3")                       # c3 stands for a cube root of pi_0: c3^3 = pi_0
cube_ok = sp.expand((-c3)**3) == -c3**3
check(ok_comm and roots_eq and cube_ok,
      "f(zeta X) = zeta f(X) for zeta in mu_3, so [zeta](X) = zeta X; f(X) = X (X^3 + pi_0), so the nonzero roots are "
      "the cube roots of -pi_0, among them -pi_0^(1/3); hence g(alpha)/alpha = g(pi_0^(1/3))/pi_0^(1/3) = kappa(g)")
print()

# ---------------------------------------------------------------- C. the criterion of Pham and Yin
print("== C. the criterion of Pham and Yin, Proposition 4.21, p = 2")
p = 2


def sums(weights):
    """weights[(j, k)] = list of Hodge-Tate weights at the embedding (j, k); returns, for each j, the sum over k of
    (h - 1) over those k whose largest weight h is at least 1."""
    out = []
    for j in range(6):
        s = 0
        for k in (1, -1):
            h = max(weights[(j, k)])
            if h >= 1:
                s += h - 1
        out.append(s)
    return out


w3 = {e: ([0, 0, 2, 2] if e in ABOVE_TAU0 else [0, 0, 0, 0]) for e in EMB}
w5 = {e: ([0, 2] if e[1] == 1 else [0, 0]) for e in EMB}
s3, s5 = sums(w3), sums(w5)
check(s3 == [1, 0, 1, 0, 1, 0] and all(x <= p - 1 for x in s3) and sum(1 for x in s3 if x < p - 1) == 3,
      "letter 3: sums %s, all <= p - 1 = 1, strict at %d of the six j: the criterion applies"
      % (s3, sum(1 for x in s3 if x < p - 1)))
check(s5 == [1] * 6 and not any(x < p - 1 for x in s5),
      "letter 5: sums %s, equality at every j: the criterion does not apply" % s5)
print()
print("FAILS %d" % len(FAILS))
for f_ in FAILS:
    print("  " + f_)
print("time %.1f s" % (time.time() - T0))
