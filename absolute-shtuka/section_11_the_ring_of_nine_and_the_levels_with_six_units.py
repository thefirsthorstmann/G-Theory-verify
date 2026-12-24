"""Checks Proposition 11.3, Remark 11.4, Corollary 7.2 and Proposition 6.3 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

All exact:
- N1 (Proposition 11.3(a)): Z/9 is the disjoint union of its six units {1, 2, 4, 5, 7, 8} and its maximal ideal
  3Z/9Z = {0, 3, 6} = {0, +3, -3}.
- N2 (Proposition 11.3(b)): the mirror x -> -x and one doubling step x -> 2x each exchange +3 and -3 and fix 0; doubling
  permutes the units in one cycle 1, 2, 4, 8, 7, 5.
- N3 (Proposition 6.3): phi(N) = 6 exactly at N = 7, 9, 14 and 18, searched to 2000.
- N4 (Corollary 7.2, Remark 11.4): at each of these N, 2 cos(2 pi/N) has a cubic minimal polynomial: t^3 + t^2 - 2t - 1,
  t^3 - 3t + 1, t^3 - t^2 - 2t + 1 and t^3 - 3t - 1.
- N5 (Proposition 11.3(a)): N - phi(N) = 3 holds for N = 9 alone among 2 <= N <= 2000.
- N6 (Proposition 11.3(c)): the period of 1/7 in base ten read modulo 9 visits each unit once and never 0, 3 or 6, and its
  halves sum to 142 + 857 = 999.

Exit status 0 when every claim holds and 1 otherwise; the six claims are printed HOLDS or FAILS. Runtime under one second.
"""
from math import gcd

import sympy as sp

results = []


def claim(tag, text, ok):
    results.append(bool(ok))
    print(("HOLDS " if ok else "FAILS ") + f" {tag}  {text}")


# N1
units9 = sorted(x for x in range(9) if gcd(x, 9) == 1)
nonunits9 = sorted(x for x in range(9) if gcd(x, 9) != 1)
ideal = sorted({(3 * k) % 9 for k in range(9)})
claim("N1", f"units of Z/9 {units9}; non-units {nonunits9} = 3Z/9Z {ideal} = {{0, +3, -3}}",
      units9 == [1, 2, 4, 5, 7, 8] and nonunits9 == ideal == [0, 3, 6] and (-3) % 9 == 6)

# N2
mirror = {x: (-x) % 9 for x in range(9)}
double = {x: (2 * x) % 9 for x in range(9)}
quad = {x: (4 * x) % 9 for x in range(9)}
cycle, x = [], 1
for _ in range(6):
    cycle.append(x)
    x = (2 * x) % 9
ok2 = (mirror[3] == 6 and mirror[6] == 3 and mirror[0] == 0 and double[3] == 6 and double[6] == 3 and double[0] == 0
       and quad[3] == 3 and quad[6] == 6 and cycle == [1, 2, 4, 8, 7, 5] and x == 1)
claim("N2", f"mirror and one doubling exchange 3 and 6 and fix 0; doubling cycle on the units {cycle}; x -> 4x fixes 3 and 6", ok2)

# N3
levels = [n for n in range(1, 2001) if sp.totient(n) == 6]
claim("N3", f"phi(N) = 6 for N <= 2000 exactly at {levels}", levels == [7, 9, 14, 18])

# N4
t = sp.symbols("t")
expected = {7: t**3 + t**2 - 2*t - 1, 9: t**3 - 3*t + 1, 14: t**3 - t**2 - 2*t + 1, 18: t**3 - 3*t - 1}
ok4 = True
for n, poly in expected.items():
    mp = sp.minimal_polynomial(2 * sp.cos(2 * sp.pi / n), t)
    ok4 &= sp.expand(mp - poly) == 0 and sp.degree(mp, t) == 3
    print(f"      minimal polynomial of 2cos(2pi/{n}): {mp}")
claim("N4", "each level's 2cos(2pi/N) has the stated cubic minimal polynomial, of degree 3", ok4)

# N5
three = [n for n in range(2, 2001) if n - sp.totient(n) == 3]
claim("N5", f"N - phi(N) = 3 for 2 <= N <= 2000 exactly at {three}", three == [9])

# N6
digits = [1, 4, 2, 8, 5, 7]
rem = []
r = 1
for _ in range(6):
    rem.append(r)
    r = (10 * r) % 7
digs, r = [], 1
for _ in range(6):
    digs.append((10 * r) // 7)
    r = (10 * r) % 7
claim("N6", f"1/7 = 0.{''.join(map(str, digs))}...; digits mod 9 {sorted(d % 9 for d in digits)} are the units; 142 + 857 = {142 + 857}",
      digs == digits and sorted(d % 9 for d in digits) == units9 and not ({0, 3, 6} & {d % 9 for d in digits}) and 142 + 857 == 999)

print()
print(f"{sum(results)} of {len(results)} claims hold")
raise SystemExit(0 if all(results) else 1)
