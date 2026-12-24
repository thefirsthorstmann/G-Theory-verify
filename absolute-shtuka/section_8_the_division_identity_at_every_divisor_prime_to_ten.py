"""Checks Proposition 8.5 and its identity at every divisor prime to ten (Section 8) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

All exact (fractions):
- D1: for every divisor d from 3 to 199 prime to ten and every n from 1 to 60, 10^n = d*S_n + r_n with 0 < r_n < d, and the
  deficit 1 - d*S_n/10^n equals the residue r_n/10^n; at d = 7 this is Proposition 8.5.
- D2: at (13, 10) the residues of 10^n modulo 13 run 1, 10, 9, 12, 3, 4 with period six and never vanish; thirteen has
  twelve units, so it is not an admitted level.
- D3: at (7, 10) the residues run 1, 3, 2, 6, 4, 5, and the first full period gives 7 S_6 = 999999 and r_6 = 1.

Exit status 0 when every claim holds and 1 otherwise; the three claims are printed HOLDS or FAILS. Runtime under one second.
"""
from fractions import Fraction
from math import gcd

results = []
def claim(tag, text, ok):
    results.append(bool(ok)); print(("HOLDS " if ok else "FAILS ") + f" {tag}  {text}")

divs = [d for d in range(2, 201) if gcd(d, 10) == 1]
ok1 = True
for d in divs:
    for n in range(1, 61):
        S, r = divmod(10 ** n, d)
        if not (0 < r < d and 1 - Fraction(d * S, 10 ** n) == Fraction(r, 10 ** n)):
            ok1 = False
claim("D1", f"10^n = d*S_n + r_n with 0 < r_n < d and deficit = residue, for the {len(divs)} divisors 3..199 prime to ten, n = 1..60", ok1)

r13 = [pow(10, n, 13) for n in range(0, 60)]
phi13 = sum(1 for k in range(1, 13) if gcd(k, 13) == 1)
claim("D2", f"at (13, 10) residues {r13[:6]}, period 6, never 0; phi(13) = {phi13}",
      r13[:6] == [1, 10, 9, 12, 3, 4] and all(r13[i] == r13[i % 6] for i in range(60)) and 0 not in r13 and phi13 == 12)

r7 = [pow(10, n, 7) for n in range(0, 6)]
S6, rr6 = divmod(10 ** 6, 7)
claim("D3", f"at (7, 10) residues {r7}; 7*S_6 = {7 * S6}, r_6 = {rr6}", r7 == [1, 3, 2, 6, 4, 5] and 7 * S6 == 999999 and rr6 == 1)

print(f"{sum(results)} of {len(results)} claims hold")
raise SystemExit(0 if all(results) else 1)
