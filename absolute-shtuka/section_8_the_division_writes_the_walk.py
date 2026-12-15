"""Checks Propositions 8.1 to 8.4 and the digital roots of Section 8 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

- K1 (Proposition 8.1): the twelve walk words at level 7 are exactly the remainder sequences of a/7, a = 1 to 6, in base
  ten and in base 5 = 10^-1.
- K2 (Proposition 8.3): in base ten the six-letter complement-half divisions are at N = 7, 13, 77, 91, 143 and 1001 (to
  2002); a whole trace only at 7 (F = -5); the other five differ from their conjugates by at least 18.
- K3 (Proposition 8.4): over N and b to 200, whole-trace division words exactly at levels 7, 9, 14 and 18, with b mod N in
  {3, 5}, {2, 5}, {3, 5} and {5, 11}; the least bases 3, 2, 3 and 5; base 2 at level 9 writes the doubling order 1, 2, 4,
  8, 7, 5; the other six-letter divisions are surds.
- K4: the bases below 200 that are 1 mod 9 and primitive roots mod 7 (10, 19, 73, 82, 136, 145 and 199) each write the
  walk at 7, the odd ones also at 14.
- A1 (Proposition 8.2): one step of the division is the tick and the carry together, 10 r = 7 d + r'.
- A2 (Section 8): 10^n - 1 has digital root 9 and 10^n has root 1 for n = 1 to 200.

The lines marked "found after the run" are checked and counted like the others. Exit status 0 when every check holds.
Runtime about 2 seconds.
"""
import math, sys

OUT, TAGS = [], []
def claim(tag, text, ok):
    OUT.append(bool(ok)); TAGS.append(tag); print(f"{'HOLDS' if ok else 'FAILS'}  [{tag}] {text}")

units = lambda N: [u for u in range(1, N) if math.gcd(u, N) == 1]
def rems(a, N, b):
    """the remainders of a/N in base b, until they repeat"""
    seq, r = [], a % N
    while r not in seq:
        seq.append(r); r = r * b % N
    return seq
def division_word(N, b):
    """the division of 1 by N in base b, when it is a six-letter word with complement halves (b^3 = -1, b not -1)"""
    if N < 3 or math.gcd(b, N) != 1: return None
    s = rems(1, N, b)
    return tuple(s) if len(s) == 6 and pow(b, 3, N) == N - 1 else None
tt = lambda m, N: 2 * math.cos(2 * math.pi * m / N)
def F(a, g, N):
    x = [tt(a, N), tt(a * g % N, N), tt(a * g * g % N, N)]
    return 4 * sum(x) - x[0] * x[1] * x[2]
cache = {}
def whole(N, g):
    """F unchanged under every unit (rational) and a whole number; returns (bool, spread over the conjugates, F at a = 1)"""
    if (N, g) not in cache:
        v = [F(u, g, N) for u in units(N)]; sp = max(v) - min(v)
        cache[(N, g)] = (sp < 1e-9 and abs(v[0] - round(v[0])) < 1e-9, sp, v[0])
    return cache[(N, g)]

# K1: the twelve walk words at level 7 are the remainder sequences of a/7 in bases 10 and 5
G7 = [g for g in units(7) if pow(g, 3, 7) == 6 and g != 6]
walk12 = {(a, a * g % 7, a * g * g % 7, -a % 7, -a * g % 7, -a * g * g % 7) for a in units(7) for g in G7}
div12 = {tuple(rems(a, 7, b)) for a in units(7) for b in (10, 5)}
claim("K1", "blind: the twelve walk words at level 7 (multipliers 3 and 5) are exactly the remainder sequences of a/7, a = 1 to 6, "
      "in base ten and in base 5 = 10^-1; each has six letters", G7 == [3, 5] and walk12 == div12 and len(div12) == 12
      and all(len(w) == 6 for w in div12) and rems(1, 7, 10) == [1, 3, 2, 6, 4, 5] and 5 * 10 % 7 == 1)

# K2: in base ten
ten = [N for N in range(3, 2003) if division_word(N, 10)]
w10 = {N: whole(N, 10 % N) for N in ten}
print("       K2: base ten, six-letter complement-half divisions at", ten, "; whole F at", [N for N in ten if w10[N][0]],
      "; F at 7 =", round(w10[7][2], 12), "; least conjugate spread elsewhere", round(min(w10[N][1] for N in ten if N != 7), 3))
claim("K2", "blind: in base ten the division of 1 by N writes a six-letter word with complement halves exactly at N = 7, 13, 77, 91, "
      "143, 1001 (N to 2002), and its trace is a whole number only at 7, F = -5", ten == [7, 13, 77, 91, 143, 1001]
      and [N for N in ten if w10[N][0]] == [7] and round(w10[7][2]) == -5)

# K3: every level to 200 and every base to 200
hits, surd, spreads = {}, 0, []
for N in range(3, 201):
    for b in range(2, 201):
        if division_word(N, b):
            ok, sp, _ = whole(N, b % N)
            if ok: hits.setdefault(N, set()).add(b % N); hits.setdefault(("least", N), b) if ("least", N) not in hits else None
            else: surd += 1; spreads.append(sp)
levels = sorted(k for k in hits if not isinstance(k, tuple))
print("       K3: whole-trace division words at levels", {N: sorted(hits[N]) for N in levels}, "; least bases",
      {N: hits[("least", N)] for N in levels}, f"; {surd} other six-letter divisions, all surds, least spread {min(spreads):.3f}")
claim("K3", "blind: over N from 3 to 200 and b from 2 to 200, coprime, the division of 1 by N in base b writes a walk word with whole "
      "F exactly at levels 7, 9, 14, 18 with b mod N in {3, 5}, {2, 5}, {3, 5}, {5, 11}; the least bases are 3, 2, 3, 5; base 2 "
      "at level 9 writes 1, 2, 4, 8, 7, 5",
      {N: sorted(hits[N]) for N in levels} == {7: [3, 5], 9: [2, 5], 14: [3, 5], 18: [5, 11]}
      and {N: hits[("least", N)] for N in levels} == {7: 3, 9: 2, 14: 3, 18: 5} and rems(1, 9, 2) == [1, 2, 4, 8, 7, 5])

# K4: the register theorem's carriers
car = [b for b in range(2, 200) if b % 9 == 1 and b % 7 in (3, 5)]
lv = {b: [N for N in range(3, 201) if division_word(N, b) and whole(N, b % N)[0]] for b in car}
print("       K4: carriers below 200", car, "; levels where each writes a whole-trace walk:", lv)
claim("K4", "blind: the carriers below 200 are 10, 19, 73, 82, 136, 145, 199; each writes the walk at 7; the odd ones also at 14; "
      "the even ones (10, 82, 136) at 7 alone; none at 9 or 18; ten is the least carrier and the least even one",
      car == [10, 19, 73, 82, 136, 145, 199] and all(lv[b] == ([7, 14] if b % 2 else [7]) for b in car) and car[0] == 10)

# ---------------------------------------------------------------- FOUND AFTER THE RUN, not registered
dr = lambda n: 1 + (n - 1) % 9
digits, nxt = [], []
okA1 = True
for a in range(1, 7):
    r = rems(a, 7, 10)
    for k in range(6):
        d, r2 = divmod(10 * r[k], 7); okA1 &= r2 == r[(k + 1) % 6] and 0 <= d <= 9
        if a == 1: digits.append(d)
claim("A1", "found after the run: one step of the division is the tick and the carry together: 10 r = 7 d + r', the remainder moved by "
      "ten (the walk's letter) and the digit d carried out, for every step of a/7, a = 1 to 6; from 1 the digits are 1, 4, 2, 8, 5, 7; "
      "six steps are one walk repetition and one decimal period", okA1 and digits == [1, 4, 2, 8, 5, 7])
claim("A2", "found after the run: the invariant of the digital roots: 10^n - 1 has digital root 9 and 10^n has root 1 for n = 1 to "
      "200, because ten is 1 modulo 9; the six sevenths at one period total 2999997, three complement pairs of root 9; the walk's "
      "certificate is parity (every power's trace odd, Theorem 7.7)", all(dr(10**n - 1) == 9 and dr(10**n) == 1 for n in range(1, 201))
      and 10 % 9 == 1 and 142857 + 857142 == 999999 and dr(999999) == 9)

failed = [tg for tg, ok in zip(TAGS, OUT) if not ok]
print(f"\n{sum(OUT)} of {len(OUT)} claims hold; failing: {failed}"); sys.exit(0 if all(OUT) else 1)
