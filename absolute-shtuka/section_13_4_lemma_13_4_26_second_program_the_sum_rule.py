"""The sum rule for the class sums at a prime, second program (25 December 2026; Lemma 13.4.26).

The first check of section_13_4_lemma_13_4_26_and_theorem_13_4_27_the_steps_of_the_proof.py (run at 00:40 UTC, output kept unchanged)
expected sum_c M(c) = +16 for every sign datum of tail I, and printed False.  The total is +16 on 10 of the 16 sign
data of tail I and -16 on the other 6 (a diagnosis, then this program); the transfer product and the zero total
of the tails Ga, Gb and Gc held.  The statement is +-16 for tail I, which is all that the proof of the theorem uses
(the character branch of tail I is excluded because p does not divide 16, and the step for tail Gc uses the 0).

Notation of the paragraph "Necessity at 28, 44, 52 and 68 is read from class sums at a prime" of subsection 13.4:
sgn(S) = prod_{k in S} alpha_k (-1)^E(S), and the class sums
add up to sum_S sgn(S), the trace of the product of the six transfer matrices diag(1, alpha_k) [[1, 1], [1, -1]].
Grouping the product as D_1 (B D_2 B) D_3 (B D_4 B) D_5 (B D_6 B) with B Z^b B = 2 X^b gives
8 Z^b1 X^b2 Z^b3 X^b4 Z^b5 X^b6 = 8 (-1)^(b2 b3 + b2 b5 + b4 b5) Z^(b1 + b3 + b5) X^(b2 + b4 + b6), places numbered
1 to 6 (alpha_k = (-1)^bk).

Pinned, all exact (integer matrices):
- the transfer product equals 8 (-1)^(b2 b3 + b2 b5 + b4 b5) Z^(b1 + b3 + b5) X^(b2 + b4 + b6) for all 64 sign data;
- its trace equals sum_S sgn(S) for all 64;
- sum_S sgn(S) = 16 (-1)^(b2 b3 + b2 b5 + b4 b5) for the 16 sign data of tail I (+16 on 10, -16 on 6) and 0 for the
  48 of the tails Ga, Gb and Gc.
"""
import itertools
import numpy as np

SUBS = np.array(list(itertools.product([0, 1], repeat=6)), dtype=np.int64)
EDGE = np.array([sum(int(x[k]) * int(x[(k + 1) % 6]) for k in range(6)) for x in SUBS])
ALPHAS = np.array(list(itertools.product([1, -1], repeat=6)), dtype=np.int64)
BITS = (ALPHAS < 0).astype(np.int64)
SG = 1 - 2 * ((BITS @ SUBS.T + EDGE[None, :]) % 2)
TAIL = {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}
TA = [TAIL[(int(a[0] * a[2] * a[4]), int(a[1] * a[3] * a[5]))] for a in ALPHAS]
Bm = np.array([[1, 1], [1, -1]], dtype=np.int64)
X = np.array([[0, 1], [1, 0]], dtype=np.int64)
Z = np.array([[1, 0], [0, -1]], dtype=np.int64)

ok = True
signs_I = {16: 0, -16: 0}
for ai, a in enumerate(ALPHAS):
    b = [int(x) for x in BITS[ai]]                       # b[0..5] = b1..b6
    P = np.eye(2, dtype=np.int64)
    for k in range(6):
        P = P @ np.diag([1, int(a[k])]) @ Bm
    sign = (-1) ** (b[1] * b[2] + b[1] * b[4] + b[3] * b[4])
    form = 8 * sign * np.linalg.matrix_power(Z, (b[0] + b[2] + b[4]) % 2) @ np.linalg.matrix_power(X, (b[1] + b[3] + b[5]) % 2)
    total = int(SG[ai].sum())
    ok &= bool(np.array_equal(P, form)) and int(np.trace(P)) == total
    if TA[ai] == 'I':
        ok &= total == 16 * sign
        signs_I[total] = signs_I.get(total, 0) + 1
    else:
        ok &= total == 0
print("the transfer product in closed form, its trace equal to the total, and the totals by tail, on all 64 sign data:", ok)
print(f"tail I: total +16 on {signs_I[16]} sign data, -16 on {signs_I[-16]}; tails Ga, Gb, Gc: total 0 on all 48")
ok &= signs_I == {16: 10, -16: 6}
print("ALL HOLD:", ok)
