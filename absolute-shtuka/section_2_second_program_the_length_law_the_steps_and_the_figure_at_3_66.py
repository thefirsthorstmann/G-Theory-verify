"""Checks Theorem 2.11, Corollary 2.12, Proposition 2.13 and Remark 2.14 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program: direct crossing counts (numpy broadcasting over all pairs of chords; strict inequalities exclude chords
that share an end), and the numbers and the Lucas certificate at 3^66 marks in exact integers. It shares no code with the
first programs.
- T211: Theorem 2.11 at the 123 primes 5 <= p < 700, and at the 166 odd moduli 5 <= n < 500 prime to 3.
- P213 and R214: every step at every prime 5 <= p < 400 and at 487 (Proposition 2.13, Remark 2.14).
- C212: the figures at 9 and 729 marks; p = 2*3^65 + 1 and Lucas's test with witness b; the direct totals h(h - 1)/2 at
  p = 7, 19, 163, 487 and 1459 (Corollary 2.12).

Exit status 0 when every check holds. Runtime about 7 seconds.
"""
import sys
import numpy as np

OUT = []
def claim(tag, text, ok):
    OUT.append(bool(ok)); print(("HOLDS  " if ok else "FAILS  ") + tag + "  " + text)

def per_chord(ends):
    """ends: array (m, 2) of chord ends on a circle (positions 0..M-1). Returns crossings per chord."""
    lo = np.minimum(ends[:, 0], ends[:, 1]); hi = np.maximum(ends[:, 0], ends[:, 1])
    a = (lo[:, None] < lo[None, :]) & (lo[None, :] < hi[:, None]) & (hi[:, None] < hi[None, :])
    return a.sum(axis=1) + a.sum(axis=0)

def step_chords(n, g):
    x = np.arange(1, n); return np.stack([x, (g * x) % n], axis=1)

def primes(lo, hi):
    return [p for p in range(lo, hi) if p > 1 and all(p % d for d in range(2, int(p ** 0.5) + 1))]

def norm3(y, n): r = (3 * y) % n; return min(r, n - r)

# ---------------------------------------------------------------- T211: the length law, by brute force
ok = True; cnt = 0
for p in primes(5, 700):
    y = np.arange(1, p); c = per_chord(np.stack([y, (-2 * y) % p], axis=1))
    ok &= bool(np.all(c == np.array([norm3(v, p) - 1 for v in range(1, p)]))); cnt += 1
claim("T211", f"every chord {{y, -2y}} is crossed by ||3y|| - 1 others, at all {cnt} primes 5 <= p < 700", ok)
ok = True; cnt = 0
for n in range(5, 500, 2):
    if n % 3 == 0: continue
    y = np.arange(1, n); c = per_chord(np.stack([y, (-2 * y) % n], axis=1))
    ok &= bool(np.all(c == np.array([norm3(v, n) - 1 for v in range(1, n)]))); cnt += 1
claim("T211-n", f"the same at all {cnt} odd moduli 5 <= n < 500 prime to 3", ok)

# ---------------------------------------------------------------- P213 and R214: every step at every prime below 400, and 487
ok213 = True; ok_stair = True; ok_least = True; second = {}
for p in primes(5, 400) + [487]:
    h = (p - 1) // 2; stair = sorted(list(range(h)) * 2)
    m12, m2 = (p - 1) // 2, p - 2          # -1/2 and -2 mod p
    totals = {}
    for g in range(2, p - 1):
        ch = step_chords(p, g); c = per_chord(ch)
        totals[g] = int(c.sum()) // 2
        d = np.abs(ch[:, 0] - ch[:, 1]); length = np.minimum(d, p - d)
        two = c[length == 2]
        ok213 &= bool(np.all(two == (1 if g in (m12, m2) else 2))) and len(two) == 2
        if p < 400: ok_stair &= (sorted(c.tolist()) == stair) == (g in (m12, m2))
    least = min(totals.values()); arg = sorted(g for g in totals if totals[g] == least)
    ok_least &= arg == sorted({m12, m2}) and least == h * (h - 1) // 2
    nxt = min((v for v in totals.values() if v > least), default=None); second[p] = (nxt, sorted(g for g in totals if totals[g] == nxt))
claim("P213", "at every prime 5 <= p < 400 and at 487, each step g != 0, +-1 has two chords of length 2, crossed once each "
      "for -1/2 and -2 and twice for every other step", ok213)
claim("R214-a", "below 400 the steps whose counts form the staircase are exactly -1/2 and -2", ok_stair)
claim("R214-b", "below 400 and at 487, -1/2 and -2 alone reach the least total h(h-1)/2", ok_least)
n487 = second[487]
claim("R214-c", f"at 487 the next total is {n487[0]} at steps {n487[1]} (-1/3 = 162 and -3 = 484)", n487 == (32724, [162, 484]))

# ---------------------------------------------------------------- C212: the figures at nine and 729 marks, on the marks
def figure(p, b):
    n = b - 1; r, digs = 1, []
    while True:
        digs.append(b * r // p); r = b * r % p
        if r == 1: break
    ch = np.array([[digs[i], digs[(i + 1) % len(digs)]] for i in range(len(digs))]); return n, ch
for p, b, tot in ((7, 10, 3), (487, 730, 29403)):
    n, ch = figure(p, b); c = per_chord(ch); h = (p - 1) // 2
    gaps = np.arange(3, n + 1, 3); gp = np.stack([gaps, np.roll(gaps, -1)], axis=1); gp[gp == n] = 0
    both = per_chord(np.concatenate([ch % n, gp]))
    line_gap = int(both[:len(ch)].sum() - c.sum())
    claim(f"C212-{n}", f"{n} marks: line chord counts form the staircase 0..{h - 1} twice, self-crossings {int(c.sum()) // 2}, "
          f"with the gap polygon {line_gap}, figure total {int(c.sum()) // 2 + line_gap}",
          sorted(c.tolist()) == sorted(list(range(h)) * 2) and int(c.sum()) // 2 == tot
          and (n != 729 or (line_gap == 972 and tot + line_gap == 30375)) and (n != 9 or line_gap == 12))

# ---------------------------------------------------------------- C212 at 3^66: exact integers and Lucas's test
k = 65; p = 2 * 3 ** k + 1; b = 3 ** (k + 1) + 1; h = 3 ** k
claim("C212-p", f"p = 2*3^65 + 1 = {p}", p == 20602102921755074907947094535687)
claim("C212-tot", "3^65(3^65 - 1)/2 = 53055830599823624271843927876351183469821513396514298217302403",
      h * (h - 1) // 2 == 53055830599823624271843927876351183469821513396514298217302403)
claim("C212-b", "2b + 1 = 3p, so b = -1/2 mod p", 2 * b + 1 == 3 * p)
claim("C212-lucas", "Lucas with witness b: b^(p-1) = 1, b^((p-1)/2) != 1, b^((p-1)/3) != 1, p - 1 = 2*3^65",
      pow(b, p - 1, p) == 1 and pow(b, (p - 1) // 2, p) != 1 and pow(b, (p - 1) // 3, p) != 1 and p - 1 == 2 * 3 ** 65)
# the series at k <= 9 with p prime, by direct count where the matrix fits
for kk in (1, 2, 4, 5, 6):
    pp = 2 * 3 ** kk + 1; hh = (pp - 1) // 2
    y = np.arange(1, pp); c = per_chord(np.stack([y, (-2 * y) % pp], axis=1))
    OUT.append(int(c.sum()) // 2 == hh * (hh - 1) // 2)
claim("C212-series", "direct totals h(h-1)/2 at p = 7, 19, 163, 487, 1459", all(OUT[-5:]))
print(f"\n{sum(OUT)} of {len(OUT)} hold")
sys.exit(0 if all(OUT) else 1)
