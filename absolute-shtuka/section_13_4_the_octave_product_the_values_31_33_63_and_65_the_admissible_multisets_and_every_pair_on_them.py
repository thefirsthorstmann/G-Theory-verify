"""27 December 2026. The odd levels n = 31, 33, 63, 65 (the levels 124, 132, 252, 260).
For each n:
 (1) the unit classes (units modulo n up to sign) and their orbits under doubling;
 (2) every multiset of six unit classes is tested for the parity condition: prod_k (z^t_k + z^-t_k) = 1 in
     F_2[z]/(Phi_n). A closing word satisfies it (F = that product modulo 2, F^2 an odd whole number or its
     negative, and Z[zeta_n]/2 has no nilpotent element). The admissible multisets are listed with their block
     sizes, and whether they are the multiples u * (one orbit of doubling, with equal classes merged);
 (3) on every admissible multiset, every placement and every sign datum is tested for closing, exactly:
     F = sum_r A(r) zeta^r is reduced modulo Phi_n(x) over the integers, and F^2 is rational exactly when
     sigma_u(F) = F or -F for every unit u;
 (4) as a control of the filter, 200,000 seeded random pairs (any unit classes, any signs) are tested the same way;
 (5) on the admissible multisets: the values d(r), and the numbers of residues with |A(r)| = 1, 3 (reported).
Integer arithmetic (Python integers and numpy int64). The argument is the list of levels, default 31 33 63 65."""
import sys, random
from itertools import product, combinations_with_replacement, permutations
from collections import Counter
from math import gcd
import numpy as np
EDGES = [(k, (k + 1) % 6) for k in range(6)]
SUB = [tuple(k for k in range(6) if (m >> k) & 1) for m in range(64)]
DATA = list(product((1, -1), repeat=6))
def sgn(J, d):
    s = 1
    for k in J: s *= d[k]
    for a, b in EDGES:
        if a in J and b in J: s = -s
    return s
S = np.array([[sgn(J, d) for J in SUB] for d in DATA], dtype=np.int64)
SJ = np.array([[-1 if k in J else 1 for k in range(6)] for J in SUB], dtype=np.int64)
def tail(d): return {(1, 1): "I", (-1, 1): "Ga", (1, -1): "Gb", (-1, -1): "Gc"}[(d[0] * d[2] * d[4], d[1] * d[3] * d[5])]
def polydiv_exact(a, b):                    # integer polynomials, low degree first, b monic
    a = a[:]; q = [0] * (len(a) - len(b) + 1)
    for i in range(len(a) - len(b), -1, -1):
        q[i] = a[i + len(b) - 1]
        for j, c in enumerate(b): a[i + j] -= q[i] * c
    assert not any(a)
    return q
def cyclotomic(n, memo={}):
    if n not in memo:
        p = [-1] + [0] * (n - 1) + [1]
        for dv in range(1, n):
            if n % dv == 0: p = polydiv_exact(p, cyclotomic(dv))
        memo[n] = p
    return memo[n]
def reduction_matrix(n):                    # row r = coordinates of x^r modulo Phi_n
    phi = cyclotomic(n); deg = len(phi) - 1; rows = []; cur = [1] + [0] * (deg - 1)
    for r in range(n):
        rows.append(cur[:]); top = cur[-1]; cur = [0] + cur[:-1]
        for j in range(deg): cur[j] -= top * phi[j]
    return np.array(rows, dtype=np.int64)
def f2_mod(a, m):
    dm = m.bit_length() - 1
    while a.bit_length() - 1 >= dm: a ^= m << (a.bit_length() - 1 - dm)
    return a
def closing_mask(T, n, RED, units):         # T: placements x 6; returns placements x 64 booleans, and A
    C = (T @ SJ.T) % n
    onehot = (C[:, :, None] == np.arange(n)[None, None, :]).astype(np.int64)
    A = np.matmul(S[None, :, :], onehot); X = A @ RED
    ok = np.ones(A.shape[:2], dtype=bool)
    for u in units:
        perm = np.array([(pow(u, -1, n) * r) % n for r in range(n)]); Xu = A[:, :, perm] @ RED
        ok &= (Xu == X).all(axis=2) | (Xu == -X).all(axis=2)
    return ok, A
levels = [int(a) for a in sys.argv[1:]] or [31, 33, 63, 65]
for n in levels:
    units = [u for u in range(1, n) if gcd(u, n) == 1]; classes = [u for u in units if u <= n // 2]
    cls = lambda x: min(x % n, (-x) % n)
    orbits = []; seen = set()
    for c in classes:
        if c not in seen:
            o = []; x = c
            while x not in o: o.append(x); x = cls(2 * x)
            orbits.append(o); seen |= set(o)
    print("n = %d (level %d): %d unit classes in %d orbits of doubling of length %d: %s" % (n, 4 * n, len(classes), len(orbits), len(orbits[0]), orbits))
    full = (1 << n) - 1; rot = lambda m, t: ((m << (t % n)) | (m >> (n - t % n))) & full if t % n else m
    phi2 = sum(1 << i for i, c in enumerate(cyclotomic(n)) if c % 2)
    adm = []; ntried = 0
    for ms in combinations_with_replacement(classes, 6):
        ntried += 1; m = 1
        for t in ms: m = rot(m, t) ^ rot(m, -t)
        if f2_mod(m, phi2) == 1: adm.append(ms)
    def merged(ms):
        c = Counter(ms)
        while any(v > 1 for v in c.values()):
            x = next(k for k, v in c.items() if v > 1); c[x] -= 2; c[cls(2 * x)] += 1; c = +c
        return sorted(c)
    one_orbit = [ms for ms in adm if any(merged(ms) == sorted(o) for o in orbits)]
    print("  (2) multisets tried: %d; admissible: %d; of these, merging to exactly one orbit of doubling: %d" % (ntried, len(adm), len(one_orbit)))
    print("      block sizes of the admissible multisets:", dict(Counter(tuple(sorted(Counter(ms).values(), reverse=True)) for ms in adm)))
    print("      the admissible multisets:", adm if len(adm) <= 30 else adm[:30])
    RED = reduction_matrix(n); nclose = 0; pairs = 0; shape = Counter(); dvals = Counter()
    for ms in adm:
        T = np.array(sorted(set(permutations(ms))), dtype=np.int64)
        for lo in range(0, len(T), 240):
            ok, A = closing_mask(T[lo:lo + 240], n, RED, units); nclose += int(ok.sum()); pairs += ok.size
            absA = np.abs(A); shape.update(zip((absA[:, :, 1:] == 1).sum(axis=2).ravel().tolist(), (absA[:, :, 1:] == 3).sum(axis=2).ravel().tolist(), absA[:, :, 0].ravel().tolist()))
        d = [0] * n
        for J in SUB: d[sum(-ms[k] if k in J else ms[k] for k in range(6)) % n] += 1
        dvals[(d[0], tuple(sorted(Counter(d[1:]).items())))] += 1
    print("  (3) pairs on the admissible multisets: %d; closing: %d" % (pairs, nclose))
    print("  (5) d(0) and the values of d off 0 (value, number of residues), by number of multisets:", dict(dvals))
    print("      (residues off 0 with |A| = 1, with |A| = 3, |A(0)|): number of pairs:", dict(sorted(shape.items())))
    rng = random.Random(20261227 + n); T = np.array([[rng.choice(classes) for _ in range(6)] for _ in range(3125)], dtype=np.int64)
    nr = 0
    for lo in range(0, len(T), 125):
        ok, A = closing_mask(T[lo:lo + 125], n, RED, units); nr += int(ok.sum())
    print("  (4) control: 3,125 seeded random placements x 64 sign data = 200,000 pairs; closing: %d" % nr)
