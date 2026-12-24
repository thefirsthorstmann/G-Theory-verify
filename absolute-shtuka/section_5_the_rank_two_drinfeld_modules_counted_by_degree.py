"""Checks Proposition 5.2 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

All exact:
- C1: over F_2 the irreducible polynomials of degree 1 to 6 number 2, 1, 2, 3, 6 and 9, in all 23, by trial division and by
  the necklace formula (1/d) * sum over e dividing d of mu(e) * 2^(d/e).
- C2: the rank-two modules phi_t = theta + g tau + Delta tau^2 over L = A/P, with g in L and Delta in L nonzero, number
  2^d (2^d - 1) for each P of degree d: 12, 112, 720 and 5952 at degrees 2 to 5 over 1, 2, 3 and 6 polynomials, in all
  6796; at degrees 2 to 4, 844.

Exit status 0 when every claim holds and 1 otherwise; the two claims are printed HOLDS or FAILS. Runtime under one second.
"""
results = []
def claim(tag, text, ok):
    results.append(bool(ok)); print(("HOLDS " if ok else "FAILS ") + f" {tag}  {text}")

def pmod(a, b):
    while a and a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a

def irreducible(p):
    d = p.bit_length() - 1
    return all(pmod(p, q) for q in range(2, 1 << (d // 2 + 1)) if 1 <= q.bit_length() - 1 <= d // 2)

def mu(n):
    k, m, p = 0, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            k += 1
        p += 1
    return (-1) ** (k + (m > 1))

by_trial = {d: sum(1 for p in range(1 << d, 1 << (d + 1)) if irreducible(p)) for d in range(1, 7)}
by_formula = {d: sum(mu(e) * 2 ** (d // e) for e in range(1, d + 1) if d % e == 0) // d for d in range(1, 7)}
claim("C1", f"irreducible over F_2 by degree 1..6: {list(by_trial.values())}, total {sum(by_trial.values())}; formula agrees: {by_trial == by_formula}",
      list(by_trial.values()) == [2, 1, 2, 3, 6, 9] and sum(by_trial.values()) == 23 and by_trial == by_formula)

mods = {d: by_trial[d] * 2 ** d * (2 ** d - 1) for d in range(2, 6)}
claim("C2", f"rank-two modules by degree 2..5: {list(mods.values())}, total {sum(mods.values())}; degrees 2..4: {mods[2] + mods[3] + mods[4]}",
      list(mods.values()) == [12, 112, 720, 5952] and sum(mods.values()) == 6796 and mods[2] + mods[3] + mods[4] == 844)

print(f"{sum(results)} of {len(results)} claims hold")
raise SystemExit(0 if all(results) else 1)
