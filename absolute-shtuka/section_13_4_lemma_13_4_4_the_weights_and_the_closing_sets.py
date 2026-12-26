"""section_13_4_lemma_13_4_4_the_weights_and_the_closing_sets.py (24 December 2026).

1. The closed form of the 64 weights (Lemma 13.4.4) equals the direct
   symbolic expansion of 8 tr(X Z X Z X Z G), for each of the four tails.  Exact (sympy).
2. The floating evaluation of the closed form agrees with the 2x2 matrix product on random words.
3. Cross-check only (not part of any proof): the closing sets C_G(n) at n = 5, 9, 15, 21, computed here
   by a floating screen of every word followed by the exact decision of section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights.py.kappa on every word
   the screen keeps, equal the enumerated sets (read as data).  The screen rejects a
   word only when |T^2 - round(T^2)| > 1e-6; the floating error of a sum of 64 unit terms is below
   1e-11, so no closing word is rejected.
"""
import sys, os, itertools, random
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights import TAILS, units, weights_matrix, weight_table, T_float, T_matrix_float, kappa

OP4 = os.path.join(HERE, 'data', 'section_13_4_the_closing_two_axis_words_at_the_odd_levels')

# 1
for t in TAILS:
    wm = weights_matrix(t)
    wf = weight_table(t)
    assert wm == wf, t
    print("weights of tail %-2s: closed form equals the symbolic expansion (64 of 64)" % t)

# 2
random.seed(1)
worst = 0
for _ in range(400):
    n = random.choice([5, 7, 9, 15, 21])
    U = units(n)
    b = [random.choice(U) for _ in range(6)]
    for t in TAILS:
        worst = max(worst, abs(T_float(b, n, t) - T_matrix_float(b, n, t)))
print("closed form against the 2x2 product, 400 random words x 4 tails: max |difference| = %.1e" % worst)
assert worst < 1e-9


# 3
def screen(n, tail):
    U = np.array(units(n))
    W = weight_table(tail)
    js = list(W.keys())
    w = np.array([complex(*W[j]) for j in js])
    S = np.array([[2 * jj - 1 for jj in j] for j in js])          # 64 x 6
    rest = np.array(list(itertools.product(U, repeat=5)))         # beta2..beta6
    B = np.concatenate([np.ones((len(rest), 1), dtype=int), rest], axis=1)
    E = (B @ S.T) % n                                              # words x 64
    T = (np.exp(2j * np.pi * E / n) * w[None, :]).sum(axis=1)
    k = (T * T).real
    keep = np.abs(k - np.round(k)) < 1e-6
    keep &= np.abs((T * T).imag) < 1e-6
    out = set()
    for row in B[keep]:
        beta = tuple(int(x) for x in row)
        kk = kappa(beta, n, tail)
        if kk is not None:
            for u in units(n):
                out.add(tuple((u * x) % n for x in beta))
    return out


def load(tail, n):
    p = os.path.join(OP4, 'C_%s_%d.txt' % (tail, n))
    return {tuple(map(int, l.split())) for l in open(p) if l.strip()}


for n in (5, 9, 15, 21):
    for t in TAILS:
        mine = screen(n, t)
        theirs = load(t, n)
        print("n = %2d tail %-2s: |C| = %4d here, %4d in the enumerated sets: %s"
              % (n, t, len(mine), len(theirs), "EQUAL" if mine == theirs else "DIFFERENT"))
        assert mine == theirs
print("all checks passed")
