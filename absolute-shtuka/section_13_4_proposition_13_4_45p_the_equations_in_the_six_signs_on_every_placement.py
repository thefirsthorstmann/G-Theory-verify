"""Corollary 13.4.45o in its explicit form, on every placement at p = 5, 7, 11, 13, 17.

For a placement t, an independent set K of the hexagon and a residue r,
    w_K(r) = sum over the sets C of places outside K with 2 (sum_(k not in K, not in C) t_k - sum_(k in C) t_k) = r
             (mod p) of (-1)^(sum_(k in C) n_K(k)),      n_K(k) = number of neighbours of k in K,
    Q_r(delta) = 64 prod(delta) [r = 0] + sum_K 2^|K| w_K(r) delta_K.
Checked:
(1) on 100 random placements at each p and all 64 sign data, Q_r(delta) equals the class sum of F^2 at r, that is
    sum_s A(s) A(r - s) with the class sums A of Lemma 13.4.26 computed from the definition;
(2) on every placement, the sign data with Q_r = Q_1 for 2 <= r <= (p-1)/2 are exactly the closing sign data
    (read from data/section_13_4_the_closing_pairs_at_the_levels_20_28_44_52_and_68.txt, written by
    section_13_4_propositions_13_4_45h_and_13_4_45p_the_five_levels_which_moduli_decide_closing), and Q_(-r) = Q_r;
(3) the sizes of the sets S(t) of closing sign data of a placement, the number of placements that carry one,
    and the largest number of closing sign data of one placement on one tail.
"""
import itertools, os, random, sys
import numpy as np
EDGE = [(k, (k + 1) % 6) for k in range(6)]
POP = [bin(x).count("1") for x in range(64)]
EPAR = [sum(1 for a, c in EDGE if (J >> a) & 1 and (J >> c) & 1) & 1 for J in range(64)]
def sgn(b, J): return -1 if (EPAR[J] + POP[J & b]) & 1 else 1
def tail(b): return (POP[b & 0b010101] & 1, POP[b & 0b101010] & 1)
INDEP = [K for K in range(64) if not any((K >> a) & 1 and (K >> c) & 1 for a, c in EDGE)]
def nK(K, k): return ((K >> ((k - 1) % 6)) & 1) + ((K >> ((k + 1) % 6)) & 1)
TERMS = []
for i, K in enumerate(INDEP):
    outside = [k for k in range(6) if not (K >> k) & 1]
    for m in range(1 << len(outside)):
        C = [outside[j] for j in range(len(outside)) if (m >> j) & 1]
        coef = np.array([0 if (K >> k) & 1 else (-2 if k in C else 2) for k in range(6)], dtype=np.int64)
        TERMS.append((i, coef, (-1) ** sum(nK(K, k) for k in C)))
D = np.array([[2 ** POP[K] * (-1) ** POP[K & b] for b in range(64)] for K in INDEP], dtype=np.int64)
PROD = np.array([64 * (-1) ** POP[b] for b in range(64)], dtype=np.int64)
def Q_of(p, T):
    W = np.zeros((len(T), p, len(INDEP)), dtype=np.int64); ar = np.arange(len(T))
    for i, coef, s in TERMS:
        W[ar, (T @ coef) % p, i] += s
    Q = W @ D
    Q[:, 0, :] += PROD[None, :]
    return Q
def class_sums(p, t, b):
    A = [0] * p; T = sum(t)
    for J in range(64):
        A[(T - 2 * sum(t[k] for k in range(6) if (J >> k) & 1)) % p] += sgn(b, J)
    return A
here = os.path.dirname(os.path.abspath(sys.argv[0]))
closing = {}
for line in open(os.path.join(here, "data", "section_13_4_the_closing_pairs_at_the_levels_20_28_44_52_and_68.txt")):
    f = line.split()
    closing.setdefault(int(f[0]), set()).add((tuple(int(v) for v in f[1:7]), sum(1 << k for k in range(6) if f[7][k] == "-")))
print("independent sets: %d; terms (K, C): %d" % (len(INDEP), len(TERMS)))
rng = random.Random(3104); ok = True
for p in (5, 7, 11, 13, 17):
    n = (p - 1) // 2
    sample = np.array([[rng.randint(1, n) for _ in range(6)] for _ in range(100)], dtype=np.int64)
    Qs = Q_of(p, sample); same = True
    for i in range(len(sample)):
        t = [int(v) for v in sample[i]]
        for b in range(64):
            A = class_sums(p, t, b)
            same &= all(sum(A[s] * A[(r - s) % p] for s in range(p)) == Qs[i, r, b] for r in range(p))
    allT = np.array(list(itertools.product(range(1, n + 1), repeat=6)), dtype=np.int64)
    found = 0; wrong = 0; sym = True
    for start in range(0, len(allT), 8192):
        T = allT[start:start + 8192]; Q = Q_of(p, T)
        sym &= bool(np.all(Q[:, 1:, :] == Q[:, :0:-1, :]))
        cond = np.all(Q[:, 2:n + 1, :] == Q[:, 1:2, :], axis=1)
        for i, b in zip(*np.nonzero(cond)):
            found += 1; wrong += (tuple(int(v) for v in T[i]), int(b)) not in closing[p]
    sizes = {}; pertail = {}
    for t, b in closing[p]:
        sizes[t] = sizes.get(t, 0) + 1; pertail[(t, tail(b))] = pertail.get((t, tail(b)), 0) + 1
    hist = {}
    for v in sizes.values(): hist[v] = hist.get(v, 0) + 1
    good = same and sym and wrong == 0 and found == len(closing[p])
    ok &= good
    print("p = %d: (1) Q_r equals the class sums of F^2 on 100 random placements: %s; Q_(-r) = Q_r on all placements: %s"
          % (p, same, sym))
    print("   (2) placements %d, equations %d; sign data with Q_r = Q_1: %d; closing pairs: %d; not closing among them: %d; the same sets: %s"
          % (len(allT), n - 1, found, len(closing[p]), wrong, wrong == 0 and found == len(closing[p])))
    print("   (3) placements with closing sign data: %d; sizes of S(t) {size: placements}: %s; largest number on one tail: %d"
          % (len(sizes), dict(sorted(hist.items())), max(pertail.values())))
print("CONTROLS:", "PASS" if ok else "FAIL")
