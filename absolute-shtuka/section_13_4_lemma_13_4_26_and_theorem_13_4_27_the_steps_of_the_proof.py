"""The ingredients of the theorem that the class conditions modulo 16 decide closing at the levels 4p
(25 December 2026; Lemma 13.4.26 and Theorem 13.4.27).

Notation of the paragraph "Necessity at 28, 44, 52 and 68 is read from class sums at a prime" of subsection 13.4,
and of section_13_4_theorem_13_4_27_the_class_conditions_modulo_16.py.  The proof of Theorem 13.4.27 has three steps: (A) for every unit q that
keeps the congruence class of the condition (every unit in the rational branch, every square in the character
branch), M(q c) = M(c); (B) in the character branch of tail Gc at p = 1 (mod 4), the sum rule
sum_c M(c) = 0 and the bound |M on the squares + M on the non-squares - 2 M(0)| <= 32 give equality; (C) the
character branch of Ga, Gb at p = 3 (mod 4) follows from (A) and M(-c) = -M(c).

Pinned, all exact (integers):
- the sum rule: sum_c M(c) = 16 for the 16 sign data of tail I and 0 for the 48 of the tails Ga, Gb and Gc, both
  from the class sums and from the product of the six transfer matrices diag(1, alpha_k)[[1, 1], [1, -1]], which is
  8 Z^a X^b with a, b the parities of the minus signs at the two sets of alternate places;
- step A: at p = 5, 7, 11, 13 and 17, on every placement, every pair satisfying the conditions modulo 16 has M
  invariant under every unit (rational branch) or every square (character branch);
- step B: every such pair of the character branch with tail Gc has M(0) = 0 and M constant on the squares and on
  the non-squares with opposite values;
- modulo 8: each non-closing pair satisfying the conditions modulo 8 fails step A (M not invariant as above) or
  only the last step (invariant, but the branch relation fails); the numbers are printed by prime;
- p = 3: on the one placement (1, ..., 1) all 64 sign data satisfy the exact conditions, as every six-tuple
  closes at 12.
(Corrected 25 December 2026, in the archive: the total is +16 on 10 of the 16 sign data of tail I and -16 on the
other 6, so the first check prints False and the program ends with ALL HOLD: False; the output is kept as printed.
The proof uses only +-16 for tail I (Lemma 13.4.26); section_13_4_lemma_13_4_26_second_program_the_sum_rule.py states and checks the sum
rule in that form.)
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

# the sum rule
Bm = np.array([[1, 1], [1, -1]], dtype=np.int64)
X = np.array([[0, 1], [1, 0]], dtype=np.int64)
Z = np.array([[1, 0], [0, -1]], dtype=np.int64)
I2 = np.eye(2, dtype=np.int64)
rule_ok = True
for ai, a in enumerate(ALPHAS):
    total = int(SG[ai].sum())
    P = I2.copy()
    for k in range(6):
        P = P @ np.diag([1, int(a[k])]) @ Bm
    pa = int(BITS[ai][0] + BITS[ai][2] + BITS[ai][4]) % 2
    pb = int(BITS[ai][1] + BITS[ai][3] + BITS[ai][5]) % 2
    pauli = 8 * np.linalg.matrix_power(Z, pa) @ np.linalg.matrix_power(X, pb)
    same_up_to_sign = np.array_equal(P, pauli) or np.array_equal(P, -pauli)
    expect = 16 if TA[ai] == 'I' else 0
    rule_ok &= (total == expect) and (int(np.trace(P)) == total) and same_up_to_sign
ok &= rule_ok
print("the sum rule (16 for tail I, 0 for Ga, Gb, Gc) and the transfer product +-8 Z^a X^b, on all 64 sign data:", rule_ok)


def analyse(p, placements):
    chi = np.array([0] + [int(jacobi_symbol(c, p)) for c in range(1, p)])
    sq = [c for c in range(1, p) if chi[c] == 1]
    units = list(range(1, p))
    rat_tail = np.array([g in ('I', 'Gc') for g in TA])
    leg_tail = np.array([(g == 'Gc' and p % 4 == 1) or (g in ('Ga', 'Gb') and p % 4 == 3) for g in TA])
    stepA_ok = True
    stepB_ok = True
    n16 = 0
    fail8 = {'step A': 0, 'last step': 0}
    for t in placements:
        t = np.array(t, dtype=np.int64)
        c = (int(t.sum()) - 2 * (SUBS @ t)) % p
        oh = np.zeros((64, p), dtype=np.int64)
        oh[np.arange(64), c] = 1
        M = SG @ oh
        D = M[:, 1:] - M[:, [1]]
        L = (M[:, 1:] - M[:, [0]]) - chi[None, 1:] * (M[:, [1]] - M[:, [0]])
        r16 = np.all(D % 16 == 0, axis=1) & rat_tail
        l16 = np.all(L % 16 == 0, axis=1) & leg_tail
        r8 = np.all(D % 8 == 0, axis=1) & rat_tail
        l8 = np.all(L % 8 == 0, axis=1) & leg_tail
        rex = np.all(D == 0, axis=1) & rat_tail
        lex = np.all(L == 0, axis=1) & leg_tail
        for ai in np.nonzero(r8 | l8)[0]:          # the conditions modulo 16 imply those modulo 8
            Mi = M[ai]
            inv_units = all(Mi[(q * x) % p] == Mi[x] for q in units for x in range(1, p))
            inv_sq = all(Mi[(q * x) % p] == Mi[x] for q in sq for x in range(1, p))
            if r16[ai]:
                n16 += 1
                stepA_ok &= inv_units
            if l16[ai] and not r16[ai]:
                n16 += 1
                stepA_ok &= inv_sq
                if TA[ai] == 'Gc':
                    a_ = Mi[sq[0]] - Mi[0]
                    b_ = Mi[[x for x in range(1, p) if chi[x] == -1][0]] - Mi[0]
                    stepB_ok &= (Mi[0] == 0 and a_ == -b_)
            closes = rex[ai] or lex[ai]
            if (r8[ai] or l8[ai]) and not closes:
                inv = (r8[ai] and inv_units) or (l8[ai] and inv_sq)
                fail8['last step' if inv else 'step A'] += 1
    return n16, stepA_ok, stepB_ok, fail8


for p in (5, 7, 11, 13, 17):
    h = (p - 1) // 2
    n16, a_ok, b_ok, f8 = analyse(p, itertools.product(range(1, h + 1), repeat=6))
    ok &= a_ok and b_ok
    print(f"p = {p:2d}: pairs satisfying the conditions modulo 16: {n16}; step A holds on each: {a_ok}; step B (Gc, character) on each: {b_ok}; "
          f"non-closing pairs satisfying them modulo 8: {f8['step A']} fail step A, {f8['last step']} fail only the last step")

# p = 3
chi3 = [0, 1, -1]
t = np.ones(6, dtype=np.int64)
c = (int(t.sum()) - 2 * (SUBS @ t)) % 3
all_ok = True
for ai in range(64):
    M = np.bincount(c, weights=SG[ai], minlength=3).astype(np.int64)
    if TA[ai] in ('I', 'Gc'):
        all_ok &= (M[1] == M[2])
    else:
        all_ok &= (M[0] == 0 and M[2] == -M[1])
ok &= all_ok
print("p = 3: all 64 sign data satisfy the exact conditions on the one placement:", all_ok)
print("ALL HOLD:", ok)
