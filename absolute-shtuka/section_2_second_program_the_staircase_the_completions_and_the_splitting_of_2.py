"""Checks Theorem 2.11, Corollary 2.12, Remark 2.14 and Propositions 2.9 and 2.17 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program, in exact arithmetic; it shares no code with the first programs.
- The staircase: on the circle of the p - 1 remainders in their natural order, the chords {r, g r mod p} of a step g. At
  729 marks the step 730 = 243 = -1/2 mod 487 gives the crossing counts 0, 1, ..., 242, each twice; at every prime
  5 <= p < 300 the steps with the staircase are exactly -1/2 and -2; at every prime 5 <= p < 2000 the step -1/2 gives it
  (Theorem 2.11, Corollary 2.12, Remark 2.14). The digit map is increasing, so it keeps every crossing.
- The 20 whole completions of 2.999997 that reach 3: none mirror-symmetric, 8 mirror-odd, 12 neither (Proposition 2.17).
- At level nine every order with each complement half a turn later reaches 1 only on closing, because no choice of one
  member from each complement pair sums to 0 mod 9; at level seven 1 + 2 + 4 = 7 (Proposition 2.9).
- For the full-reptend primes of base ten below 200 with p = 3 mod 4, the product of the two quadratic periods is
  (1 + p)/4 in Z[x]/Phi_p, and 2 splits in Q(sqrt(-p)) exactly when that product is even (Proposition 2.17).
- 48,620, the count of improving single reversals at 729 marks, equals C(18, 9): a coincidence of an exact count, noted
  so that it is not read as structure.

Exit status 0 when every check holds. Runtime about 7 seconds.
"""
import math, itertools
import numpy as np

OUT = []
def check(text, ok):
    OUT.append(bool(ok)); print(("OK    " if ok else "FAIL  ") + text, flush=True)

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]

def per_chord(p, g):
    """Crossings of each chord {r, g r mod p}, r = 1..p-1, with the other chords, on the circle of 1..p-1 in order."""
    r = np.arange(1, p); s = (g * r) % p
    a0, a1 = np.minimum(r, s), np.maximum(r, s)
    A0, A1, B0, B1 = a0[:, None], a1[:, None], a0[None, :], a1[None, :]
    shared = (A0 == B0) | (A0 == B1) | (A1 == B0) | (A1 == B1)
    X = (((A0 < B0) & (B0 < A1)) ^ ((A0 < B1) & (B1 < A1))) & ~shared
    return np.sort(X.sum(axis=1))

def is_staircase(c, p):
    h = (p - 1) // 2
    return c.tolist() == [k for k in range(h) for _ in (0, 1)]

# ---------------------------------------------------------------- the staircase
check("729 marks: the step 243 = -1/2 mod 487 gives the staircase 0, 0, 1, 1, ..., 242, 242 (Corollary 2.12's 29,403 = 242*243/2)",
      (2 * 243) % 487 == 486 and is_staircase(per_chord(487, 243), 487))
check("nine marks: the step 3 = -1/2 mod 7 gives 0, 0, 1, 1, 2, 2 (142857's three self-crossings)",
      is_staircase(per_chord(7, 3), 7))
small, bad = {}, []
for p in primes_upto(300):
    if p < 5: continue
    S = [g for g in range(2, p - 1) if is_staircase(per_chord(p, g), p)]
    small[p] = S
    if set(S) != {(p - 1) // 2, p - 2}: bad.append((p, S))
print(f"      steps g with the staircase, 5 <= p < 300: exactly {{-1/2, -2}} except {bad[:6]}{' ...' if len(bad) > 6 else ''}")
check("for every prime 5 <= p < 300 the steps whose chords form the staircase are exactly -1/2 and its inverse -2 mod p (one chord set)",
      not bad)
big = [p for p in primes_upto(2000) if p >= 5 and not is_staircase(per_chord(p, (p - 1) // 2), p)]
check("for every prime 5 <= p < 2000 the step -1/2 mod p gives the staircase, whether or not it has full order", not big)
check("the 3-series base is -1/2 mod p for every n (2b = 3p - 1), so every complete figure of the series has the staircase",
      all((2 * (3 ** (n + 1) + 1)) % (2 * 3 ** n + 1) == (2 * 3 ** n + 1) - 1 for n in range(1, 400)))
check("in base ten the step 10 is -1/2 mod p only for p = 7 (p divides 21, p != 3), so among base ten's reptends only 1/7 has it",
      [p for p in primes_upto(2000) if p > 5 and ((2 * 10 + 1) % p == 0 or (10 + 2) % p == 0)] == [7])

# ---------------------------------------------------------------- the completions
pairs = [(1, 6), (2, 5), (3, 4)]
reach = [u for u in itertools.product((0, 1), repeat=6) if sum(u) == 3]
def val(u, r): return u[r - 1]
even = [u for u in reach if all(val(u, a) == val(u, b) for a, b in pairs)]
odd = [u for u in reach if all(val(u, a) + val(u, b) == 1 for a, b in pairs)]
print(f"      completions reaching 3: {len(reach)}; mirror-symmetric {len(even)}; mirror-odd (each pair completing to 1) {len(odd)}; neither {len(reach) - len(even) - len(odd)}")
check("of the 20 whole completions reaching 3, none is mirror-symmetric, 8 are mirror-odd and 12 are neither: completing needs a "
      "completion that is not mirror-symmetric, and a mirror-odd one suffices without being necessary",
      len(reach) == 20 and not even and len(odd) == 8)
rounding = tuple(1 if 2 * r > 7 else 0 for r in range(1, 7))
check("rounding at the seventh place is one of the 8 mirror-odd completions (units on 4/7, 5/7, 6/7)", rounding in odd)

# ---------------------------------------------------------------- the note's step 3
sums9 = sorted(a + b + c for a, b, c in itertools.product((1, 8), (2, 7), (4, 5)))
sums7 = sorted(a + b + c for a, b, c in itertools.product((1, 6), (2, 5), (3, 4)))
print(f"      one member of each complement pair: sums at nine {sums9}; at seven {sums7}")
check("at nine no choice of one member from each complement pair sums to 0 mod 9, so every order with each complement half a "
      "turn later has partial sums d0, d0 + d1, d0 + d1 + d2, d1 + d2, d2 (mod 9) all nonzero and reaches 1 only on closing",
      all(s % 9 for s in sums9) and all((a + b) % 9 for a, b in itertools.combinations([1, 2, 4, 5, 7, 8], 2) if a + b != 9))
check("at seven the choice 1 + 2 + 4 = 7 sums to 0 mod 7, so pairing into complements half a turn along does not force it there",
      7 in sums7)

# ---------------------------------------------------------------- the quadratic periods and the splitting of 2
def periods_product(p):
    """eta0 * eta1 in Z[x]/Phi_p, exactly; returns the integer if the product is rational."""
    sq = {(k * k) % p for k in range(1, p)}
    e0 = np.zeros(p, dtype=object); e1 = np.zeros(p, dtype=object)
    for k in range(1, p):
        (e0 if k in sq else e1)[k] += 1
    prod = np.zeros(p, dtype=object)
    for i in range(p):
        if e0[i]:
            for j in range(p):
                if e1[j]: prod[(i + j) % p] += e0[i] * e1[j]
    prod = prod - prod[p - 1]          # subtract a multiple of Phi_p = 1 + x + ... + x^(p-1) to clear x^(p-1)
    return int(prod[0]) if all(c == 0 for c in prod[1:]) else None
full = [p for p in primes_upto(200) if p not in (2, 5) and all(pow(10, (p - 1) // q, p) != 1 for q in {q for q in primes_upto(p) if (p - 1) % q == 0})]
three = [p for p in full if p % 4 == 3]
rows = [(p, periods_product(p), (1 + p) // 4, "splits" if ((1 + p) // 4) % 2 == 0 else "inert") for p in three]
print(f"      full-reptend primes of base ten below 200: {len(full)}; p = 3 mod 4: {three}")
print(f"      (p, eta0*eta1, (1 + p)/4, 2 in Q(sqrt(-p))): {rows}")
check("for each full-reptend prime p = 3 mod 4 below 200, eta0*eta1 = (1 + p)/4 exactly in Z[x]/Phi_p", all(a == b for _, a, b, _ in rows))
check("2 splits in Q(sqrt(-p)) at 7, 23, 47 and 167 and is inert at 19, 59, 131 and 179 (x^2 + x + (1 + p)/4 mod 2): "
      "two primes over 2 exist only at p = 7 mod 8, and the periods generate them only at 7, where (1 + p)/4 = 2",
      [p for p, _, _, s in rows if s == "splits"] == [7, 23, 47, 167] and [p for p, _, c, _ in rows if c == 2] == [7])

# ---------------------------------------------------------------- Section 10
check("48,620 = C(18, 9), a coincidence of an exact count (noted, not read)", math.comb(18, 9) == 48620)

print(f"\n{sum(OUT)} of {len(OUT)} checks hold")
sys_exit = 0 if all(OUT) else 1
raise SystemExit(sys_exit)
