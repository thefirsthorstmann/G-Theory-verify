"""Lemma 13.4.26 and the steps of the proof of Theorem 13.4.27, checked in the form the paper states them
(25 December 2026; a corrected version of section_13_4_lemma_13_4_26_and_theorem_13_4_27_the_steps_of_the_proof.py,
whose first check expected the sum of the class sums to be +16 at every sign datum of tail I).

Notation of Lemma 13.4.26: classes t_1, ..., t_6 in {1, ..., (p - 1)/2}, sign datum delta, c(J) = sum over k not in J
of t_k minus sum over k in J of t_k, sgn(J) = (-1)^E(J) prod_{k in J} delta_k, class sums A(r).  The tail is read from
the products of delta over the odd and over the even places: (+, +) I, (-, +) Ga, (+, -) Gb, (-, -) Gc.

Pinned, all exact (integers), each in the form of the statement it checks:
- Lemma 13.4.26, the sum rule: sum_r A(r) = +-16 for the tail I and 0 for the tails Ga, Gb and Gc, on all 64 sign
  data; it equals the trace of the product of the six matrices diag(1, delta_k) B, which is +-8 Z^a X^b with a and b
  the parities of the minus signs at the odd and at the even places;
- the paragraph after Lemma 13.4.26: the sign for the tail I is + on 10 of its 16 sign data and - on 6;
- Lemma 13.4.26, the complement rule: A(-r) = (prod delta) A(r), with prod delta = +1 for I and Gc and -1 for Ga and
  Gb, at every placement and sign datum at p = 5, 7, 11, 13 and 17;
- the paragraph after Theorem 13.4.27: on every placement at p = 5, 7, 11, 13 and 17 (64, 729, 15,625, 46,656 and
  262,144 placements, with all 64 sign data), the congruences modulo 16 hold on exactly the pairs that satisfy the
  equalities of the rational or the character branch, which are the closing pairs, 298, 288, 60, 228 and 96;
- each step of the proof holds on each of these pairs: Step 1, A(qr) = A(r) for every unit q under (R) and every
  nonzero square q under (L); Step 2, A constant off 0 under (R); Step 3, A(0) = 0 and A(r) = a (r/p) under (L);
- at p = 3 every pair satisfies the conditions;
- the paragraph "The modulus 16 cannot be lowered to 8 at 20, 28, 44 and 68": the four pairs of its table satisfy
  the congruences modulo 8, do not close, and have the class sums listed; on all placements the congruences modulo 8
  hold on 360, 540, 180, 228 and 192 pairs at 20, 28, 44, 52 and 68; every non-closing pair among them fails the
  invariance of Step 1.
The checks that the earlier program made and that are true as stated are kept unchanged.
"""
import itertools
import numpy as np
from sympy import jacobi_symbol

ok = True
SUBS = np.array(list(itertools.product([0, 1], repeat=6)), dtype=np.int64)
EDGE = np.array([sum(int(x[k]) * int(x[(k + 1) % 6]) for k in range(6)) for x in SUBS])
ALPHAS = np.array(list(itertools.product([1, -1], repeat=6)), dtype=np.int64)
BITS = (ALPHAS < 0).astype(np.int64)
SG = 1 - 2 * ((BITS @ SUBS.T + EDGE[None, :]) % 2)
TAIL = {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}
TA = [TAIL[(int(a[0] * a[2] * a[4]), int(a[1] * a[3] * a[5]))] for a in ALPHAS]
PIDELTA = np.array([int(np.prod(a)) for a in ALPHAS])

# Lemma 13.4.26: the sum rule, and the signs for the tail I
Bm = np.array([[1, 1], [1, -1]], dtype=np.int64)
X = np.array([[0, 1], [1, 0]], dtype=np.int64)
Z = np.array([[1, 0], [0, -1]], dtype=np.int64)
I2 = np.eye(2, dtype=np.int64)
rule_ok = True
plus = minus = 0
for ai, a in enumerate(ALPHAS):
    total = int(SG[ai].sum())
    P = I2.copy()
    for k in range(6):
        P = P @ np.diag([1, int(a[k])]) @ Bm
    pa = int(BITS[ai][0] + BITS[ai][2] + BITS[ai][4]) % 2
    pb = int(BITS[ai][1] + BITS[ai][3] + BITS[ai][5]) % 2
    pauli = 8 * np.linalg.matrix_power(Z, pa) @ np.linalg.matrix_power(X, pb)
    same_up_to_sign = np.array_equal(P, pauli) or np.array_equal(P, -pauli)
    if TA[ai] == 'I':
        rule_ok &= total in (16, -16)
        plus += total == 16
        minus += total == -16
    else:
        rule_ok &= total == 0
    rule_ok &= (int(np.trace(P)) == total) and same_up_to_sign
    rule_ok &= PIDELTA[ai] == (1 if TA[ai] in ('I', 'Gc') else -1)
ok &= rule_ok
signs_ok = (plus, minus) == (10, 6)
ok &= signs_ok
print("Lemma 13.4.26, the sum rule (+-16 for tail I, 0 for Ga, Gb, Gc), the trace of the transfer product and the form +-8 Z^a X^b, "
      "and prod delta = +1 exactly for I and Gc, on all 64 sign data:", rule_ok)
print(f"the sign for tail I: + on {plus} and - on {minus} of its 16 sign data (10 and 6 stated): {signs_ok}")

STATED16 = {5: 298, 7: 288, 11: 60, 13: 228, 17: 96}
STATED8 = {5: 360, 7: 540, 11: 180, 13: 228, 17: 192}
NPLACE = {5: 64, 7: 729, 11: 15625, 13: 46656, 17: 262144}


def class_sums_all(t, p):
    t = np.array(t, dtype=np.int64)
    c = (int(t.sum()) - 2 * (SUBS @ t)) % p
    oh = np.zeros((64, p), dtype=np.int64)
    oh[np.arange(64), c] = 1
    return SG @ oh


def analyse(p):
    h = (p - 1) // 2
    chi = np.array([0] + [int(jacobi_symbol(c, p)) for c in range(1, p)])
    sq = [c for c in range(1, p) if chi[c] == 1]
    units = list(range(1, p))
    neg = [(-r) % p for r in range(p)]
    rat_tail = np.array([g in ('I', 'Gc') for g in TA])
    leg_tail = np.array([(g == 'Gc' and p % 4 == 1) or (g in ('Ga', 'Gb') and p % 4 == 3) for g in TA])
    comp_ok = stepA_ok = step23_ok = True
    n16 = nex = n8 = 0
    same_sets = True
    fail8 = {'step 1': 0, 'not step 1': 0}
    nplace = 0
    for t in itertools.product(range(1, h + 1), repeat=6):
        nplace += 1
        M = class_sums_all(t, p)
        comp_ok &= bool(np.all(M[:, neg] == PIDELTA[:, None] * M))
        D = M[:, 1:] - M[:, [1]]
        L = (M[:, 1:] - M[:, [0]]) - chi[None, 1:] * (M[:, [1]] - M[:, [0]])
        r16 = np.all(D % 16 == 0, axis=1) & rat_tail
        l16 = np.all(L % 16 == 0, axis=1) & leg_tail
        r8 = np.all(D % 8 == 0, axis=1) & rat_tail
        l8 = np.all(L % 8 == 0, axis=1) & leg_tail
        rex = np.all(D == 0, axis=1) & rat_tail
        lex = np.all(L == 0, axis=1) & leg_tail
        m16 = r16 | l16
        mex = rex | lex
        same_sets &= bool(np.array_equal(m16, mex))
        n16 += int(m16.sum())
        nex += int(mex.sum())
        n8 += int((r8 | l8).sum())
        for ai in np.nonzero(r8 | l8)[0]:
            Mi = M[ai]
            inv_units = all(Mi[(q * x) % p] == Mi[x] for q in units for x in range(1, p))
            inv_sq = all(Mi[(q * x) % p] == Mi[x] for q in sq for x in range(1, p))
            if r16[ai]:
                stepA_ok &= inv_units
                step23_ok &= bool(np.all(Mi[1:] == Mi[1]))
            if l16[ai] and not r16[ai]:
                stepA_ok &= inv_sq
                step23_ok &= bool(Mi[0] == 0 and np.all(Mi[1:] == Mi[1] * chi[1:]))
            if not mex[ai]:
                inv = (r8[ai] and inv_units) or (l8[ai] and inv_sq)
                fail8['not step 1' if inv else 'step 1'] += 1
    return nplace, comp_ok, same_sets, n16, nex, n8, stepA_ok, step23_ok, fail8


for p in (5, 7, 11, 13, 17):
    nplace, comp_ok, same_sets, n16, nex, n8, a_ok, s23_ok, f8 = analyse(p)
    good = (nplace == NPLACE[p] and comp_ok and same_sets and n16 == nex == STATED16[p] and n8 == STATED8[p]
            and a_ok and s23_ok and f8['not step 1'] == 0)
    ok &= good
    print(f"p = {p:2d}: placements {nplace}; complement rule: {comp_ok}; the congruences modulo 16 hold exactly on the pairs "
          f"with the equalities: {same_sets}, {n16} pairs (stated {STATED16[p]}); Step 1 on each: {a_ok}; Steps 2 and 3 on each: {s23_ok}; "
          f"pairs modulo 8: {n8} (stated {STATED8[p]}), of which {f8['step 1']} non-closing fail Step 1 and {f8['not step 1']} do not: {good}")

# p = 3
t = np.ones(6, dtype=np.int64)
c = (int(t.sum()) - 2 * (SUBS @ t)) % 3
all_ok = True
for ai in range(64):
    M = np.bincount(c, weights=SG[ai], minlength=3).astype(np.int64)
    if TA[ai] in ('I', 'Gc'):
        all_ok &= bool(M[1] == M[2])
    else:
        all_ok &= bool(M[0] == 0 and M[2] == -M[1])
ok &= all_ok
print("p = 3: all 64 sign data satisfy the exact conditions on the one placement:", all_ok)

# the table of the paragraph "The modulus 16 cannot be lowered to 8 at 20, 28, 44 and 68"
TABLE = [
    (5, (1, 1, 1, 1, 1, 1), '++++--', 'Gc', [4, 3, -5, -5, 3]),
    (7, (1, 1, 1, 1, 1, 2), '+---++', 'Ga', [0, -7, 1, -1, 1, -1, 7]),
    (11, (1, 1, 3, 1, 4, 5), '+-+++-', 'I', [2, 3, 3, 3, 3, -5, -5, 3, 3, 3, 3]),
    (17, (1, 1, 4, 1, 4, 4), '+-++-+', 'Gc', [0] + [(-7 if r in (3, 14) else 1) for r in range(1, 17)]),
]
for p, t, signs, tail, expect in TABLE:
    alpha = np.array([1 if s == '+' else -1 for s in signs], dtype=np.int64)
    ai = int(np.nonzero(np.all(ALPHAS == alpha[None, :], axis=1))[0][0])
    M = class_sums_all(t, p)[ai]
    chi = np.array([0] + [int(jacobi_symbol(x, p)) for x in range(1, p)])
    D = M[1:] - M[1]
    L = (M[1:] - M[0]) - chi[1:] * (M[1] - M[0])
    rat = TA[ai] in ('I', 'Gc')
    leg = (TA[ai] == 'Gc' and p % 4 == 1) or (TA[ai] in ('Ga', 'Gb') and p % 4 == 3)
    mod8 = (rat and bool(np.all(D % 8 == 0))) or (leg and bool(np.all(L % 8 == 0)))
    closes = (rat and bool(np.all(D == 0))) or (leg and bool(np.all(L == 0)))
    good = TA[ai] == tail and list(int(x) for x in M) == expect and mod8 and not closes
    ok &= good
    print(f"level {4 * p}: classes {t}, sign datum {signs}, tail {TA[ai]}: class sums as in the table, the congruences modulo 8 hold "
          f"and the pair does not close: {good}")
print("ALL HOLD:", ok)
