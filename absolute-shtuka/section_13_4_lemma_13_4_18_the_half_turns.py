"""section_13_4_lemma_13_4_18_the_half_turns.py -- a level twice an odd number reduces to its odd part (24 December 2026).

Part of the question whether the seventeen descriptions of subsection 13.4 are cases of one family.  Builds on
section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py (batch exact arithmetic, cross-checked against section_13_4_library_the_exact_decision_of_closing_in_cyclotomic_integers.py) and on the archive's closing lists
(data/closing_words/closing_words_at_NNN.txt).

Statement (Lemma 13.4.18, the half turns).  Let n be odd, N = 2n, and a, b integers with a n + 4 b = 1.  With
D = diag(-i, i) (a half turn about z in SU(2)) and E_n(y) = diag(zeta_(2n)^-y, zeta_(2n)^y):
  (1) E_(2n)(m) = D^(a m) E_n(2 b m), and D^(a m) = +-D for odd m;
  (2) for formal diagonal letters,  F0 D d(t_1) F0 D d(t_2) ... F0 D d(t_6)
          = F0 d(t_1) F0 d(t_2)^-1 F0 d(t_3) F0 d(t_4) F0 d(t_5)^-1 F0 d(t_6),   d(t) = diag(1/t, t),
      as an identity of 2 x 2 matrices over Q(i)[t_1^+-1, ..., t_6^+-1], and the sign pattern
      (+, -, +, +, -, +) is the only one of the 64 for which such an identity holds, with either sign;
  (3) hence T_(2n)(m) = +- T_n(y') with y'_j = eps_j 2 b m_j, eps = (+, -, +, +, -, +), that is
      y'_j = eps_j m_j / 2 (mod n); the map m -> y' (mod n) is a bijection from the six-tuples of units
      modulo 2n onto those modulo n, and it carries the closing tuples at 2n onto those at n, with the
      same kappa.

Pinned, all exact:
  * identity (2) by sympy expansion, and the uniqueness of the sign pattern over all 64 patterns;
  * identity (1) on exponents for n = 3, 5, ..., 21 and every odd m modulo 4n;
  * T_(2n)(m) = +-T_n(y') in Z[zeta_(8n)] on every tuple at n = 3 and 5 (64 and 4,096 tuples) and on every
    tuple at n = 7 and 9 (46,656 each);
  * the archive's closing lists at 6, 14, 18 map onto those at 3, 7, 9 (32, 48, 48 tuples).

The proof of (2): moving the frames to one side writes the word as a product of letters about the
axes F0^j(z), which cycle through the three coordinate axes.  Each letter at 2n is a half turn H_j about
its axis times a letter of odd order about the same axis.  A half turn about one coordinate axis
inverts a rotation about another, so moving every H_j to the right end inverts the letter j once for
each earlier letter about a different axis: 0, 1, 2, 2, 3, 4 times for j = 1, ..., 6.  The six half turns
multiply to (H_1 H_2 H_3)^2 = 1, since F0^3 = -I gives H_(j+3) = H_j and three half turns about the
three axes multiply to +-1.
"""
import itertools
import os
import random
import sys
import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates as X

ARCH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    'data', 'closing_words')
EPS = (1, -1, 1, 1, -1, 1)
ok_all = True


def report(name, ok):
    global ok_all
    ok_all &= bool(ok)
    print(f"{name}: {bool(ok)}")


# ---------------------------------------------------------------- (2) the matrix identity
I = sp.I
F0 = (1 + I) / 2 * sp.Matrix([[1, 1], [I, -I]])
Dm = sp.diag(-I, I)
t = sp.symbols('t1:7')


def word(letters):
    W = sp.eye(2)
    for d in letters:
        W = W * F0 * d
    return W.applyfunc(sp.expand)


left = word([Dm * sp.diag(1 / tj, tj) for tj in t])
hits = []
for eps in itertools.product([1, -1], repeat=6):
    right = word([sp.diag(tj ** (-e), tj ** e) for tj, e in zip(t, eps)])
    for sg in (1, -1):
        if (left - sg * right).applyfunc(sp.expand) == sp.zeros(2, 2):
            hits.append((eps, sg))
print("patterns (eps, sign) for which the matrix identity holds:", hits)
report("identity (2) holds for eps = (+,-,+,+,-,+), sign +, and for no other pattern", hits == [(EPS, 1)])
report("F0^3 = -I", (F0 ** 3).applyfunc(sp.simplify) == -sp.eye(2))
H = [(F0 ** j * Dm * F0 ** (-j)).applyfunc(sp.simplify) for j in range(1, 7)]
prod6 = sp.eye(2)
for h in H:
    prod6 = (prod6 * h).applyfunc(sp.simplify)
report("the six half turns F0^j D F0^-j multiply to I", prod6 == sp.eye(2))

# ---------------------------------------------------------------- (1) the factorization on exponents
ok1 = True
for n in range(3, 22, 2):
    a, b = None, None
    for aa in range(4):
        if (aa * n - 1) % 4 == 0:
            a = aa
            b = (1 - a * n) // 4
    assert a * n + 4 * b == 1
    for m in range(1, 4 * n, 2):
        # zeta_(4n)^m = i^(a m) zeta_n^(b m): exponents modulo 4n
        ok1 &= (m - (a * m * n + 4 * b * m)) % (4 * n) == 0
        ok1 &= (a * m) % 2 == 1
report("(1) zeta_(4n)^m = i^(a m) zeta_n^(b m) with a m odd, n = 3..21 odd, every odd m mod 4n", ok1)


# ---------------------------------------------------------------- (3) exact traces at 2n against n
def ab(n):
    for aa in range(4):
        if (aa * n - 1) % 4 == 0:
            return aa, (1 - aa * n) // 4


def yprime(M, n):
    a, b = ab(n)
    return (np.array(EPS)[None, :] * 2 * b * M)          # integers; E_n depends on them modulo 2n


def lift(coordsK2, n):
    """Coordinates of an element of Z[zeta_(4n)] (level n, K = 4n) as an element of Z[zeta_(8n)]."""
    K2 = 4 * n
    K = 8 * n
    R2 = X.reduction_matrix(K2)
    R = X.reduction_matrix(K)
    # basis element zeta_(4n)^c = zeta_(8n)^(2c); coordinates on the power basis of Q(zeta_(4n))
    phi2 = R2.shape[1]
    Bm = np.array([R[(2 * c) % K] for c in range(phi2)], dtype=np.int64)   # phi2 x phi(8n)
    return coordsK2 @ Bm


def compare(n, M):
    T2 = X.coords(M, 2 * n)
    Y = yprime(M, n) % (2 * n)
    Tn = lift(X.coords(Y, n), n)
    plus = np.all(T2 == Tn, axis=1)
    minus = np.all(T2 == -Tn, axis=1)
    return np.all(plus | minus), int(plus.sum()), int(minus.sum())


for n in (3, 5, 7, 9):
    U = X.units(2 * n)
    M = np.array(list(itertools.product(U, repeat=6)), dtype=np.int64)
    okc = True
    tp = tm = 0
    for k in range(0, len(M), 8192):
        o, p, q = compare(n, M[k:k + 8192])
        okc &= o
        tp += p
        tm += q
    report(f"T_{2*n}(m) = +-T_{n}(y') on all {len(M)} tuples (+: {tp}, -: {tm})", okc)

# ---------------------------------------------------------------- the closing lists
for n in (3, 7, 9):
    L2 = X.read_list(os.path.join(ARCH, f"closing_words_at_{2*n:03d}.txt"))
    Ln = X.read_list(os.path.join(ARCH, f"closing_words_at_{n:03d}.txt"))
    img = {tuple(int(v) for v in row) for row in (yprime(L2, n) % n)}
    tgt = {tuple(int(v) for v in row) for row in Ln}
    # bijection of units: m mod n is a unit for every unit m mod 2n, and distinct units mod 2n stay distinct
    U2 = X.units(2 * n)
    bij = sorted(set(u % n for u in U2)) == X.units(n) and len(U2) == len(X.units(n))
    report(f"closing list at {2*n} ({len(L2)}) maps onto the closing list at {n} ({len(Ln)}); unit map bijective",
           img == tgt and len(img) == len(L2) and bij)

print("ALL HOLD:", ok_all)
