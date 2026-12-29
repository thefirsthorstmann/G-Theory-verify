"""28 December 2026 (UTC). The test at the level of pairs, written and run after the
predictions were registered. For n = 9, 15, 21 (the levels 36, 60, 84):
 (P1) every multiset of six unit classes is tested for the parity condition in F_2[z]/(Phi_n);
 (all) EVERY pair on unit classes (every six-tuple of classes, every sign datum) is tested for closing, exactly:
      F = sum_r A(r) zeta^r is reduced modulo Phi_n over the integers, and F^2 is rational exactly when
      sigma_u(F) = F or -F for every unit u. For a closing pair F^2 is computed exactly and must be a whole number;
 (P2) the free trace of every division of the six places (203) and every sign datum (64) is compared with plus
      and minus the octave product, free of the level; the pairs at n with such a division are counted;
 (P3) d(r) on every placement of the admissible multiset at 21;
 (P4, P5) the closing pairs by multiset, block sizes, arrangement, tail, F^2 and octave product, the number of
      closing sign data per placement, and the sign data on the two placements named in the registration.
The closing pairs are written to the file given as the first argument. Integer arithmetic throughout."""
import sys
from itertools import product, combinations_with_replacement
from collections import Counter, defaultdict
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
def show(d): return "".join("+" if x == 1 else "-" for x in d)
def polydiv_exact(a, b):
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
def reduction_matrix(n):
    phi = cyclotomic(n); deg = len(phi) - 1; rows = []; cur = [1] + [0] * (deg - 1)
    for r in range(n):
        rows.append(cur[:]); top = cur[-1]; cur = [0] + cur[:-1]
        for j in range(deg): cur[j] -= top * phi[j]
    return np.array(rows, dtype=np.int64)
def f2_mod(a, m):
    dm = m.bit_length() - 1
    while a.bit_length() - 1 >= dm: a ^= m << (a.bit_length() - 1 - dm)
    return a
def closing_mask(T, n, RED, units):
    C = (T @ SJ.T) % n
    onehot = (C[:, :, None] == np.arange(n)[None, None, :]).astype(np.int64)
    A = np.matmul(S[None, :, :], onehot); X = A @ RED
    ok = np.ones(A.shape[:2], dtype=bool)
    for u in units:
        perm = np.array([(pow(u, -1, n) * r) % n for r in range(n)]); Xu = A[:, :, perm] @ RED
        ok &= (Xu == X).all(axis=2) | (Xu == -X).all(axis=2)
    return ok, A, X
def division(t):
    lab = {}
    return tuple(lab.setdefault(x, len(lab) + 1) for x in t)
def octave_table():
    table = {}; divs = sorted(set(division(t) for t in product(range(6), repeat=6)))
    for dv in divs:
        nb = max(dv); size = [dv.count(b + 1) for b in range(nb)]; mons = [()]
        for b in range(nb):
            exps = [0]
            for j in range(3):
                if (size[b] >> j) & 1: exps = [e + s * (1 << j) for e in exps for s in (1, -1)]
            mons = [m + (e,) for m in mons for e in exps]
        O = {m: 1 for m in mons}; assert len(O) == len(mons); minusO = {m: -1 for m in mons}; expo = []
        for J in SUB:
            e = [0] * nb
            for k in range(6): e[dv[k] - 1] += -1 if k in J else 1
            expo.append(tuple(e))
        for di in range(64):
            Fq = Counter()
            for ji in range(64): Fq[expo[ji]] += int(S[di, ji])
            Fq = {m: c for m, c in Fq.items() if c}
            table[(dv, di)] = 1 if Fq == O else (-1 if Fq == minusO else 0)
    return table, len(divs)
def rtype(dv):                               # for two blocks of three: the arrangement of the places of a class
    R = [k for k in range(6) if dv[k] == 1]; e = sum(1 for a, b in EDGES if a in R and b in R)
    return {0: "odd/even places", 1: "edge and one apart", 2: "three consecutive"}[e]
TABLE, NDIV = octave_table()
print("free of the level: %d divisions x 64 sign data = %d cases; free trace = +O in %d, = -O in %d" % (NDIV, len(TABLE), sum(v == 1 for v in TABLE.values()), sum(v == -1 for v in TABLE.values())))
out = open(sys.argv[1], "w"); out.write("# n  t1..t6  signs  tail  F^2  free trace against the octave product (O, -O or .)\n")
for n in (9, 15, 21):
    units = [u for u in range(1, n) if gcd(u, n) == 1]; classes = [u for u in units if u <= n // 2]
    full = (1 << n) - 1; rot = lambda m, t: ((m << (t % n)) | (m >> (n - t % n))) & full if t % n else m
    phi2 = sum(1 << i for i, c in enumerate(cyclotomic(n)) if c % 2); adm = []
    for ms in combinations_with_replacement(classes, 6):
        m = 1
        for t in ms: m = rot(m, t) ^ rot(m, -t)
        if f2_mod(m, phi2) == 1: adm.append(ms)
    print("\nn = %d (level %d): unit classes %s" % (n, 4 * n, classes))
    print("  P1  admissible multisets (parity): %d: %s" % (len(adm), adm))
    RED = reduction_matrix(n); deg = RED.shape[1]; T = np.array(list(product(classes, repeat=6)), dtype=np.int64)
    closing = []; octs = Counter()
    for lo in range(0, len(T), 240):
        ok, A, X = closing_mask(T[lo:lo + 240], n, RED, units)
        for pi in range(ok.shape[0]):
            t = tuple(int(v) for v in T[lo + pi]); dv = division(t)
            for di in range(64):
                o = TABLE[(dv, di)]
                if o: octs[(o, bool(ok[pi, di]))] += 1
                if ok[pi, di]:
                    x = [int(v) for v in X[pi, di]]; sq = [0] * n
                    for i in range(deg):
                        for j in range(deg): sq[(i + j) % n] += x[i] * x[j]
                    f2 = [sum(sq[r] * int(RED[r, c]) for r in range(n)) for c in range(deg)]
                    assert not any(f2[1:]), (t, di, f2)
                    closing.append((t, di, f2[0], o, x[0] if not any(x[1:]) else None))
    print("  all pairs on unit classes: %d; closing: %d (six-tuples: %d)" % (len(T) * 64, len(closing), 64 * len(closing)))
    print("  closing pairs by multiset:", dict(sorted(Counter(tuple(sorted(t)) for t, *_ in closing).items())))
    print("  all closing pairs lie on admissible multisets:", all(tuple(sorted(t)) in adm for t, *_ in closing))
    print("  P2  pairs with free trace = +O: %d (closing %d); = -O: %d (closing %d)" % (octs[(1, True)] + octs[(1, False)], octs[(1, True)], octs[(-1, True)] + octs[(-1, False)], octs[(-1, True)]))
    print("      the closing ones: (multiset, F, tail): number:", dict(Counter((tuple(sorted(t)), F, tail(DATA[di])) for t, di, f2, o, F in closing if o)))
    groups = Counter(); perpl = defaultdict(Counter)
    for t, di, f2, o, F in closing:
        dv = division(t); sizes = tuple(sorted(Counter(t).values(), reverse=True)); arr = rtype(dv) if sizes == (3, 3) else ""
        groups[(sizes, arr, f2, tail(DATA[di]), {1: "O", -1: "-O", 0: "."}[o])] += 1; perpl[(sizes, arr)][t] += 1
        out.write("%d  %s  %s  %s  %d  %s\n" % (n, " ".join(map(str, t)), show(DATA[di]), tail(DATA[di]), f2, {1: "O", -1: "-O", 0: "."}[o]))
    print("  closing pairs by (block sizes, arrangement, F^2, tail, octave product): number")
    for key in sorted(groups, key=str): print("     ", key, groups[key])
    print("  number of closing sign data per placement, by (block sizes, arrangement): {number of sign data: placements}")
    for key in sorted(perpl, key=str): print("     ", key, dict(Counter(perpl[key].values())), "placements with a closing pair:", len(perpl[key]))
    print("  kappa = |F^2|: number of pairs:", dict(sorted(Counter(abs(f2) for _, _, f2, _, _ in closing).items())))
    print("  tails: number of pairs:", dict(Counter(tail(DATA[di]) for _, di, *_ in closing)))
    named = {9: (1, 1, 1, 1, 1, 2), 15: (1, 1, 4, 1, 4, 4)}.get(n)
    if named: print("  the placement %s: closing (signs, F^2, F if rational, tail):" % (named,), [(show(DATA[di]), f2, F, tail(DATA[di])) for t, di, f2, o, F in closing if t == named])
    if n == 21:
        dv = Counter()
        for t in product(classes, repeat=6):
            if len(set(t)) == 6:
                d = [0] * n
                for J in SUB: d[sum(-t[k] if k in J else t[k] for k in range(6)) % n] += 1
                dv[(d[0], tuple(sorted(Counter(d[1:]).items())))] += 1
        print("  P3  placements of the six distinct classes: (d(0), values of d off 0 with the number of residues): placements:", dict(dv))
out.close()
