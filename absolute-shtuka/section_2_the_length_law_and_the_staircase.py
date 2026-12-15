"""Checks Proposition 2.10, Theorem 2.11, Corollary 2.12, Proposition 2.13 and Remark 2.14 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

Setting: p prime, p >= 5, h = (p - 1)/2; the p remainders 0, ..., p - 1 on a circle in their order, 0 a point that carries
no chord; the chords C_y = {y, -2y mod p}, y = 1, ..., p - 1, which are the chords {x, bx} of any base b = -1/2 mod p; the
length l of a chord is its number of steps along the shorter arc, l = ||3y||_p, from 1 to h. Two chords cross when they
share no end and exactly one end of one lies strictly between the ends of the other.

Computed, all in exact integer arithmetic:
- R0 (Proposition 2.10): for every prime 5 <= p < 2000 and the three bases (3p - 1)/2, (3p - 1)/2 + p and (3p - 1)/2 + 2p
  in the class of -1/2, the digit map floor(br/p) is strictly increasing, so division's line crosses on the marks exactly
  as the chords of its remainders cross, chord by chord.
- L1 to L6: each step of the proof of Theorem 2.11, at every prime 5 <= p < 2000.
- T1 (Theorem 2.11): every chord is crossed by exactly l - 1 chords, at every prime 5 <= p < 2000, by a pairwise count, by
  an independent Fenwick-tree count and by the assembly of the proof; at the primes 2*3^n + 1 with n <= 9 (7, 19, 163,
  487, 1459 and 39367) by the Fenwick count.
- C1 and C2 (Corollary 2.12): the counts are 0, 0, 1, 1, ..., h - 1, h - 1, a mirror pair at each value, with total
  h(h - 1)/2, at the 122 primes below 2000 where -1/2 has full order and at the 179 where it does not.
- D729 (Corollary 2.12): division's line built by long division, chord by chord, at nine marks (142857) and at 729 marks
  (1/487 in base 730).
- C3 (Corollary 2.12): b = 3^66 + 1 and p = 2*3^65 + 1 satisfy 2b + 1 = 3p; Lucas's test with witness b shows p prime and
  b a primitive root; the line at 3^66 marks crosses itself 3^65(3^65 - 1)/2 times.
- C4 (Proposition 2.13): every prime 5 <= p < 2000 and every step g other than 0, 1 and -1.
- C5 and C6 (Remark 2.14): every prime 5 <= p < 400, the steps whose chords form the staircase and the least total.
- C7 (Theorem 2.11): the chords {y, -2y mod n} for every odd n prime to 3 with 5 <= n < 1000.

The lines printed after the summary are not counted toward the exit status; one of them gives the least and next totals
over all 484 steps at p = 487 (Remark 2.14). Exit status 0 when every counted check holds. Runtime about 80 seconds.
"""
import sys, time
import numpy as np

T0 = time.time()
OUT = []
def claim(tag, text, ok):
    OUT.append((tag, bool(ok)))
    print(("HOLDS  " if ok else "FAILS  ") + f"{tag}. {text}", flush=True)
def note(text):
    print("       " + text, flush=True)

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]

def is_prime_small(q):
    if q < 2: return False
    i = 2
    while i * i <= q:
        if q % i == 0: return False
        i += 1
    return True

def mult_order(g, p):
    k, x = 1, g % p
    while x != 1: x = x * g % p; k += 1
    return k

# ------------------------------------------------------------------ two independent crossing counts
def pairwise_counts(u, v):
    """The crossing rule: chords cross when they share no end and exactly one end of one lies strictly between the other's."""
    a0, a1 = np.minimum(u, v), np.maximum(u, v)
    A0, A1, B0, B1 = a0[:, None], a1[:, None], a0[None, :], a1[None, :]
    shared = (A0 == B0) | (A0 == B1) | (A1 == B0) | (A1 == B1)
    X = (((A0 < B0) & (B0 < A1)) ^ ((A0 < B1) & (B1 < A1))) & ~shared
    return X.sum(axis=1).astype(np.int64)

class Fenwick:
    def __init__(self, n): self.n, self.t = n, [0] * (n + 1)
    def add(self, x):
        t, n = self.t, self.n
        while x <= n: t[x] += 1; x += x & -x
    def pref(self, x):                      # number of inserted values <= x
        t, s = self.t, 0
        while x > 0: s += t[x]; x -= x & -x
        return s

def fenwick_counts(u, v):
    """cr(i) = #{a_i < a_j < b_i < b_j} + #{a_j < a_i < b_j < b_i}, by two dominance sweeps (groups of equal a_j
    are queried before they are inserted) and two one-dimensional corrections."""
    a = [min(int(x), int(y)) for x, y in zip(u, v)]; b = [max(int(x), int(y)) for x, y in zip(u, v)]
    m, N = len(a), max(b) + 1
    cntA, cntB = [0] * (N + 2), [0] * (N + 2)
    for x in a: cntA[x] += 1
    for x in b: cntB[x] += 1
    geA = [0] * (N + 3)                      # geA[x] = #{j : a_j >= x}
    for x in range(N + 1, -1, -1): geA[x] = geA[x + 1] + cntA[x]
    leB, run = [0] * (N + 2), 0              # leB[x] = #{j : b_j <= x}
    for x in range(N + 2): run += cntB[x]; leB[x] = run
    D1, D2 = [0] * m, [0] * m
    order = sorted(range(m), key=lambda i: -a[i]); F = Fenwick(N + 1); ins = 0; k = 0
    while k < m:                             # D1(i) = #{j : a_j > a_i, b_j > b_i}
        k2 = k
        while k2 < m and a[order[k2]] == a[order[k]]: k2 += 1
        for i in order[k:k2]: D1[i] = ins - F.pref(b[i])
        for i in order[k:k2]: F.add(b[i]); ins += 1
        k = k2
    order = sorted(range(m), key=lambda i: a[i]); F = Fenwick(N + 1); k = 0
    while k < m:                             # D2(i) = #{j : a_j < a_i, b_j < b_i}
        k2 = k
        while k2 < m and a[order[k2]] == a[order[k]]: k2 += 1
        for i in order[k:k2]: D2[i] = F.pref(b[i] - 1)
        for i in order[k:k2]: F.add(b[i])
        k = k2
    return np.array([D1[i] - geA[b[i]] + D2[i] - leB[a[i]] for i in range(m)], dtype=np.int64)

def staircase(h): return [k for k in range(h) for _ in (0, 1)]

# ------------------------------------------------------------------ the chord set K_n of the step -1/2, by its end y
def geometry(n):
    y = np.arange(1, n, dtype=np.int64)
    e = (-2 * y) % n
    fwd = (e - y) % n
    ell = np.minimum(fwd, n - fwd)
    s = np.where(fwd == ell, 1, -1).astype(np.int64)
    return y, e, ell, s

def lemma_checks(p):
    """L1 to L6 and the proof's assembly at one modulus p, in exact integers; returns a dict of booleans and arrays."""
    h = (p - 1) // 2
    y, e, ell, s = geometry(p)
    r = {}
    # L1: distinct chords, every remainder an end of exactly two, the mirror maps K_p onto itself and moves every chord
    ch = set(zip(np.minimum(y, e).tolist(), np.maximum(y, e).tolist()))
    ends = np.bincount(np.concatenate([y, e]), minlength=p)
    mir = set((min(p - a, p - c), max(p - a, p - c)) for a, c in ch)
    own_mirror = [(min(int(a), int(c)), max(int(a), int(c))) == (min(p - int(c), p - int(a)), max(p - int(c), p - int(a)))
                  for a, c in zip(y, e)]
    r["L1"] = len(ch) == p - 1 and ends[0] == 0 and bool(np.all(ends[1:] == 2)) and mir == ch and not any(own_mirror)
    # L2: the length is ||3y||_p, each value 1..h twice, at y and p - y
    t3 = (3 * y) % p
    r["L2"] = (np.array_equal(ell, np.minimum(t3, p - t3)) and sorted(ell.tolist()) == [k for k in range(1, h + 1) for _ in (0, 1)]
               and np.array_equal(ell, ell[::-1]))
    # L6: y + s ell/3 is a real fixed point of Y -> -2Y, that is 3y + s ell = 0 mod p
    r["L6"] = bool(np.all((3 * y + s * ell) % p == 0))
    r["fixed_index"] = ((3 * y + s * ell) // p) % 3          # which of 0, p/3, 2p/3 (as j p/3)
    # L3: for u = y + s t, 0 < t < ell: -2u = y + s(ell - 2t); in A for t < ell/2, = y at ell/2, in B beyond; 4y in B
    Y, S, E = y[:, None], s[:, None], ell[:, None]
    t = np.arange(1, max(h, 2), dtype=np.int64)[None, :]
    mask = t < E
    U = (Y + S * t) % p
    W = (-2 * U) % p
    formula = bool(np.all((W == (Y + S * (E - 2 * t)) % p) | ~mask))
    off = (S * (W - Y)) % p
    cls = bool(np.all((((off >= 1) & (off <= E - 1)) == (2 * t < E)) | ~mask)
               and np.all(((off == 0) == (2 * t == E)) | ~mask)
               and np.all(((off >= E + 1) == (2 * t > E)) | ~mask))
    off4 = (s * ((4 * y) % p - y)) % p
    r["L3"] = formula and cls and bool(np.all(off4 >= ell + 1))
    # L4: the open halves of A hold ceil(ell/2) - 1 points each
    near = ((2 * t < E) & mask).sum(axis=1); far = ((2 * t > E) & mask).sum(axis=1)
    r["L4"] = np.array_equal(near, (ell + 1) // 2 - 1) and np.array_equal(far, (ell + 1) // 2 - 1)
    # L5 and the assembly, by brute force over every u in Z/p (0 included)
    u = np.arange(0, p, dtype=np.int64)[None, :]
    ou = (S * (u - Y)) % p
    uA, uB = (ou >= 1) & (ou <= E - 1), ou >= E + 1
    ow = (S * ((-2 * u) % p - Y)) % p
    wA, wB = (ow >= 1) & (ow <= E - 1), ow >= E + 1
    BtoA, AtoA, AtoB = (uB & wA).sum(axis=1), (uA & wA).sum(axis=1), (uA & wB).sum(axis=1)
    r["L5"] = np.array_equal(BtoA, (ell - 1) - AtoA)
    r["assembly"] = AtoB + BtoA
    r["y"], r["e"], r["ell"], r["s"] = y, e, ell, s
    return r

# ================================================================== R0: the reduction from the marks to the remainders
print("R0, L1-L6, T1, C1, C2 at every prime 5 <= p < 2000", flush=True)
P2000 = [p for p in primes_upto(1999) if p >= 5]
ok_R0_mono, ok_R0_form, ok_R0_marks = True, True, True
for p in P2000:
    h = (p - 1) // 2; b0 = (3 * p - 1) // 2
    r_ = np.arange(1, p, dtype=np.int64)
    ok_R0_mono &= (2 * b0 + 1) % p == 0 and b0 > p
    for b in (b0, b0 + p, b0 + 2 * p):
        d = (b * r_) // p
        ok_R0_mono &= bool(np.all(np.diff(d) > 0)) and (2 * b + 1) % p == 0
    d0 = (b0 * r_) // p
    ok_R0_form &= np.array_equal(d0, (3 * r_ - 1) // 2) and set(d0.tolist()) == {m for m in range(1, 3 * h) if m % 3}
    x = r_; gx = (h * x) % p                                        # the chords {x, g x}, g = -1/2
    ok_R0_marks &= np.array_equal(pairwise_counts((b0 * x) // p, (b0 * gx) // p), pairwise_counts(x, gx))
claim("R0", "for every prime 5 <= p < 2000 and the bases b = (3p-1)/2, (3p-1)/2 + p, (3p-1)/2 + 2p (each -1/2 mod p, each > p) "
      "the digit map floor(b r/p) is strictly increasing", ok_R0_mono)
claim("R0", "for b = (3p-1)/2 the digit map is floor((3r-1)/2), the same for every p, onto the marks 1..3h-1 prime to 3", ok_R0_form)
claim("R0", "on the marks of b = (3p-1)/2 every chord of the line is crossed exactly as its remainders' chord is, chord by chord",
      ok_R0_marks)

# ================================================================== L1-L6, T1, C1, C2 at every prime below 2000
agg = {k: True for k in ("L1", "L2", "L3", "L4", "L5", "L6", "T1pair", "T1fen", "T1asm", "C1", "C1mirror", "C1line", "C2")}
nonprim = []
fixed_tally = {}
for p in P2000:
    h = (p - 1) // 2
    R = lemma_checks(p)
    for k in ("L1", "L2", "L3", "L4", "L5", "L6"): agg[k] &= bool(R[k])
    y, e, ell = R["y"], R["e"], R["ell"]
    cp = pairwise_counts(y, e); cf = fenwick_counts(y, e)
    agg["T1pair"] &= np.array_equal(cp, ell - 1)
    agg["T1fen"] &= np.array_equal(cf, ell - 1)
    agg["T1asm"] &= np.array_equal(R["assembly"], ell - 1)
    agg["C1"] &= sorted(cp.tolist()) == staircase(h) and int(cp.sum()) == h * (h - 1)
    t3 = (3 * y) % p                                              # the chords with count k are y = +-(k+1)/3
    agg["C1mirror"] &= bool(np.all((t3 == cp + 1) | (t3 == p - cp - 1))) and np.array_equal(cp, cp[::-1])
    g = h; o = mult_order(g, p)
    if o == p - 1:                                                # along the line of full order: chord k and k + h
        rk = [1]
        for _ in range(p - 2): rk.append(rk[-1] * g % p)
        idx = {int(v): i for i, v in enumerate(y)}
        cnt_line = [int(cp[idx[(g * rk[k]) % p]]) for k in range(p - 1)]   # chord {r_k, g r_k}, indexed by its end g r_k
        agg["C1line"] &= all(cnt_line[k] == cnt_line[k + h] for k in range(h)) and all(rk[k + h] == p - rk[k] for k in range(h))
    else:
        nonprim.append((p, o))
        cyc, seen = [], set()                                     # cycles of x -> g x are the cosets of <g>
        for x0 in range(1, p):
            if x0 in seen: continue
            c, x1 = [], x0
            while x1 not in seen: seen.add(x1); c.append(x1); x1 = x1 * g % p
            cyc.append(c)
        agg["C2"] &= len(cyc) == (p - 1) // o and all(len(c) == o for c in cyc)
    for j in R["fixed_index"].tolist(): fixed_tally[j] = fixed_tally.get(j, 0) + 1
for k, text in (("L1", "the p - 1 chords {y, -2y} are distinct, every remainder an end of two, the mirror maps the set onto itself and moves every chord"),
                ("L2", "the chord of y has length ||3y||_p, and each length 1..h occurs exactly twice, at y and p - y"),
                ("L3", "u = y + s t (0 < t < l) goes to -2u = y + s(l - 2t): into A for t < l/2, onto y at l/2, into B beyond; 4y lies in B"),
                ("L4", "the two open halves of the shorter arc hold ceil(l/2) - 1 points each"),
                ("L5", "the chords from B into A number (l - 1) minus the points of A that -2 keeps in A"),
                ("L6", "y + s l/3 is one of 0, p/3, 2p/3, the fixed points of Y -> -2Y on the real circle")):
    claim(k, text + " (every prime 5 <= p < 2000)", agg[k])
claim("T1", "every chord is crossed by exactly l - 1 chords: pairwise count (every prime 5 <= p < 2000)", agg["T1pair"])
claim("T1", "the same by the independent Fenwick count (every prime 5 <= p < 2000)", agg["T1fen"])
claim("T1", "the same by the proof's assembly, far half of A to B plus B into A (every prime 5 <= p < 2000)", agg["T1asm"])
claim("C1", "the counts are 0, 0, 1, 1, ..., h-1, h-1 and the total h(h-1)/2 (every prime 5 <= p < 2000)", agg["C1"])
claim("C1", "the chords with count k are y = +-(k+1)/3 mod p, a mirror pair (every prime 5 <= p < 2000)", agg["C1mirror"])
claim("C1", "on every line of full order the k-th chord and the chord half a turn later are mirror images with equal counts",
      agg["C1line"])
claim("C2", f"T1 and C1 hold at the {len(nonprim)} primes below 2000 where -1/2 has less than full order, and there the "
      "chords form (p-1)/ord cycles of length ord, the cosets", agg["C2"] and len(nonprim) > 0)
note(f"primes 5 <= p < 2000: {len(P2000)}; -1/2 of full order at {len(P2000) - len(nonprim)}, of lower order at {len(nonprim)}"
     f" (first: {nonprim[:6]})")
note(f"elapsed {time.time() - T0:.1f} s")

# ================================================================== T1 at the primes 2*3^n + 1, n <= 9, by the Fenwick count
ser = [(n, 2 * 3 ** n + 1) for n in range(1, 10) if is_prime_small(2 * 3 ** n + 1)]
ok_ser = True
for n, q in ser:
    y, e, ell, s = geometry(q)
    cf = fenwick_counts(y, e)
    h = (q - 1) // 2
    ok_ser &= np.array_equal(cf, ell - 1) and sorted(cf.tolist()) == staircase(h) and int(cf.sum()) // 2 == h * (h - 1) // 2
claim("T1", f"at the primes 2*3^n + 1 with n <= 9, {[q for _, q in ser]}, every chord is crossed l - 1 times (Fenwick count), "
      "and the staircase and total follow", ok_ser)
note(f"elapsed {time.time() - T0:.1f} s")

# ================================================================== D729: the figures, built by long division on the marks
def division_line(p, b):
    r, dig, rem = 1, [], [1]
    for _ in range(p - 1):
        r *= b; dig.append(r // p); r %= p; rem.append(r)
    return dig, rem                                              # digit k = d(rem[k]); the line runs dig[0], dig[1], ...

ok_D = True
for p, b, M, total in ((7, 10, 9, 3), (487, 730, 729, 29403)):
    dig, rem = division_line(p, b)
    full = rem[p - 1] == 1 and len(set(rem[:p - 1])) == p - 1
    u = np.array(dig, dtype=np.int64) % M; v = np.roll(u, -1)       # chord k: dig[k] -> dig[k+1], cyclically
    c_marks = pairwise_counts(u, v)
    r0 = np.array(rem[:p - 1], dtype=np.int64); r1 = np.roll(r0, -1)  # its remainders: rem[k] -> rem[k+1] = b rem[k]
    lam = np.minimum((r1 - r0) % p, (r0 - r1) % p)
    h = (p - 1) // 2
    ok = full and np.array_equal(c_marks, lam - 1) and sorted(c_marks.tolist()) == staircase(h) and int(c_marks.sum()) // 2 == total
    ok_D &= ok
    shown = "".join(str(dd) for dd in dig) if p == 7 else f"{len(dig)} digits"
    note(f"1/{p} in base {b} on {M} marks: line {shown}; per-chord counts equal l - 1 chord by chord: "
         f"{np.array_equal(c_marks, lam - 1)}; total {int(c_marks.sum()) // 2}")
claim("D729", "division's line at nine (142857) and at 729 marks (1/487 in base 730), built by long division, has each chord "
      "crossed l - 1 times, l from its two remainders: 0,0,1,1,2,2 with 3, and 0..242 twice with 29,403", ok_D)

# ================================================================== C3: 3^66 marks
p66, b66 = 2 * 3 ** 65 + 1, 3 ** 66 + 1
lucas = pow(b66, p66 - 1, p66) == 1 and pow(b66, (p66 - 1) // 2, p66) != 1 and pow(b66, (p66 - 1) // 3, p66) != 1
h66 = 3 ** 65; T66 = h66 * (h66 - 1) // 2
N66 = 2 * 3 ** 66 + 1
fermat_composite = pow(2, N66 - 1, N66) != 1
small_factor = next((q for q in range(3, 10 ** 6, 2) if N66 % q == 0), None)
claim("C3", "2b + 1 = 3p for b = 3^66 + 1, p = 2*3^65 + 1; Lucas with witness b (p - 1 = 2 * 3^65): p prime, b a primitive root",
      2 * b66 + 1 == 3 * p66 and lucas)
claim("C3", "2*3^66 + 1 is composite (Fermat witness 2)", fermat_composite)
note(f"p = 2*3^65 + 1 = {p66}")
note(f"h = 3^65 = {h66}")
note(f"predicted self-crossings of division's line at 3^66 marks: h(h-1)/2 = {T66}")
note(f"2*3^66 + 1 = {N66}: least prime factor below 10^6: {small_factor}")

# ================================================================== C4: the length law selects the step (every step, p < 2000)
ok_C4 = True
for p in P2000:
    h = (p - 1) // 2
    G = np.arange(2, p - 1, dtype=np.int64)                      # every g not in {0, 1, -1}
    x = np.arange(1, p, dtype=np.int64)[None, :]
    gx = (G[:, None] * x) % p
    a0, a1 = np.minimum(x, gx), np.maximum(x, gx)
    inv = np.array([pow(int(g) - 1, -1, p) for g in G], dtype=np.int64)
    expect = np.where((G == h) | (G == p - 2), 1, 2)
    for sign in (1, -1):
        x2 = (sign * 2 * inv) % p
        gx2 = (G * x2) % p
        ell2 = np.minimum((gx2 - x2) % p, (x2 - gx2) % p)
        lo, hi = np.minimum(x2, gx2)[:, None], np.maximum(x2, gx2)[:, None]
        shared = (a0 == lo) | (a0 == hi) | (a1 == lo) | (a1 == hi)
        X = (((lo < a0) & (a0 < hi)) ^ ((lo < a1) & (a1 < hi))) & ~shared
        ok_C4 &= bool(np.all(ell2 == 2)) and np.array_equal(X.sum(axis=1), expect)
claim("C4", "for every prime 5 <= p < 2000 and every step g not in {0, 1, -1}: each chord of length 2 is crossed once when g is "
      "-1/2 or -2 and twice otherwise", ok_C4)
note(f"elapsed {time.time() - T0:.1f} s")

# ================================================================== C5, C6: every step at every prime below 400
ok_C5, ok_C6 = True, True
runner = []
for p in [q for q in primes_upto(399) if q >= 5]:
    h = (p - 1) // 2; st = staircase(h)
    x = np.arange(1, p, dtype=np.int64)
    S, tots = [], {}
    for g in range(2, p - 1):
        c = pairwise_counts(x, (g * x) % p)
        tots[g] = int(c.sum()) // 2
        if sorted(c.tolist()) == st: S.append(g)
    ok_C5 &= set(S) == {h, p - 2}
    m = min(tots.values())
    ok_C6 &= {g for g, t in tots.items() if t == m} == {h, p - 2} and m == h * (h - 1) // 2
    rest = sorted((t, g) for g, t in tots.items() if g not in (h, p - 2))
    if rest: runner.append((p, m, rest[0][0], {g for t, g in rest if t == rest[0][0]}))   # bookkeeping for the block below
claim("C5", "for every prime 5 <= p < 400 the steps g in 2..p-2 whose chords form the staircase are exactly -1/2 and -2", ok_C5)
claim("C6", "for every prime 5 <= p < 400 the least total crossing count over the steps g in 2..p-2 is h(h-1)/2, reached exactly "
      "at -1/2 and -2", ok_C6)
note(f"elapsed {time.time() - T0:.1f} s")

# ================================================================== C7: odd moduli prime to 3
ok_C7, comp = True, 0
for n in range(5, 1000, 2):
    if n % 3 == 0: continue
    y, e, ell, s = geometry(n)
    c = pairwise_counts(y, e); h = (n - 1) // 2
    ok_C7 &= np.array_equal(c, ell - 1) and sorted(c.tolist()) == staircase(h)
    comp += not is_prime_small(n)
claim("C7", f"for every odd n prime to 3 with 5 <= n < 1000 ({comp} of them composite) every chord {{y, -2y mod n}} is crossed "
      "l - 1 times and the counts form the staircase", ok_C7)

# ================================================================== summary of the registered checks
print(f"\n{sum(ok for _, ok in OUT)} of {len(OUT)} registered checks hold; runtime {time.time() - T0:.1f} s", flush=True)

# ================================================================== FOUND AFTER THE RUN, NOT REGISTERED, printed and not counted
print("\nFOUND AFTER THE RUN, NOT REGISTERED (printed only; not counted above):", flush=True)
def pairwise_matrix(u, v):
    a0, a1 = np.minimum(u, v), np.maximum(u, v)
    A0, A1, B0, B1 = a0[:, None], a1[:, None], a0[None, :], a1[None, :]
    shared = (A0 == B0) | (A0 == B1) | (A1 == B0) | (A1 == B1)
    return (((A0 < B0) & (B0 < A1)) ^ ((A0 < B1) & (B1 < A1))) & ~shared
fan0, fan_eq, nested = True, True, True
for p in P2000:
    y, e, ell, s = geometry(p); h = (p - 1) // 2
    j = ((3 * y + s * ell) // p) % 3                              # the fixed point j p/3 inside the shorter arc
    fan0 &= np.array_equal(j == 0, ell % 3 == 0) and int((j == 0).sum()) == 2 * (h // 3)
    fan_eq &= int((j == 1).sum()) == int((j == 2).sum())
    if p < 1000:
        X = pairwise_matrix(y, e)
        nested &= not bool(np.any(X & (j[:, None] == j[None, :]) & (s[:, None] == s[None, :])))
y, e, ell, s = geometry(487); j = ((3 * y + s * ell) // 487) % 3
note(f"the three fans, every prime 5 <= p < 2000: the shorter arc holds 0 exactly when 3 divides l, for 2*floor(h/3) chords: {fan0}; "
     f"the rest divide equally between p/3 and 2p/3: {fan_eq}")
note(f"within one fan the chords running in one direction never cross one another (every prime 5 <= p < 1000): {nested}")
note(f"at 729 marks (p = 487) the chords around 0, 487/3 and 2*487/3: {[int((j == k).sum()) for k in range(3)]}")
exc = [(p, sorted(R2)) for p, m, t2, R2 in runner if R2 != {(-3) % p, (-pow(3, -1, p)) % p}]
rat = [t2 / m for p, m, t2, R2 in runner if p >= 100]
last = runner[-1]
note(f"second fewest crossings, primes 7 <= p < 400: the chord set of -3 and -1/3 at every prime except {exc}")
note(f"its total over the least, h(h-1)/2, for 100 <= p < 400: from {min(rat):.4f} to {max(rat):.4f}; "
     f"at p = {last[0]}: {last[2]} against {last[1]}")
x487 = np.arange(1, 487, dtype=np.int64)
tots487 = {g: int(pairwise_counts(x487, (g * x487) % 487).sum()) // 2 for g in range(2, 486)}
m487 = min(tots487.values()); vals487 = sorted(set(tots487.values()))
full487 = [g for g in range(2, 486) if mult_order(g, 487) == 486]
note(f"at 729 marks (p = 487), over all 484 steps g = 2..485: least total {m487} at g = "
     f"{sorted(g for g, t in tots487.items() if t == m487)}; the next {vals487[1]} at g = "
     f"{sorted(g for g, t in tots487.items() if t == vals487[1])}; among the {len(full487)} steps of full order the least "
     f"is {min(tots487[g] for g in full487)}")
even = [(n, 2 * 3 ** n + 1, mult_order(3 ** (n + 1) + 1, 2 * 3 ** n + 1), 3 ** n, (2 * 3 ** n + 1) % 4) for n in (2, 4, 6)]
note(f"the 3-series at even n, (n, p, order of the base, h, p mod 4): {even}")
sys.exit(0 if all(ok for _, ok in OUT) else 1)
