"""28 December 2026. Exact check of Corollary 14.4e with the weights at most 20 (the enumeration with the weights at most 40 was stopped after 180 s).

For every system of distinct weights w_0 < ... < w_(n-1) (n = 1..4, weights <= 20) and bounds d_i in 1..3,
decide whether it writes the count (every whole number 1..sum d_i w_i is the value of exactly one numeral).
Among those that do:
  (A) if every bound is 1, the weights are 1, 2, 4, ..., 2^(n-1);
  (B) if some bound is >= 2, some value has as its one numeral a numeral that takes a weight at least twice.
Also lists systems that do not write the count and have no value written only by a repeated weight (to show the
second clause needs the hypothesis "writes the count").

Statement of the paper: Corollary 14.4e, on the 424,995 systems of one to four weights at most 20.
"""
from itertools import combinations, product

def numerals(ws, ds):
    for cs in product(*[range(d + 1) for d in ds]):
        yield cs, sum(c * w for c, w in zip(cs, ws))

checked = 0; writes = 0; failA = []; failB = []; outside = 0
for n in range(1, 5):
    for ws in combinations(range(1, 21), n):
        for ds in product(range(1, 4), repeat=n):
            checked += 1
            total = sum(d * w for d, w in zip(ds, ws))
            seen = {}
            for cs, v in numerals(ws, ds):
                seen.setdefault(v, []).append(cs)
            ok = all(len(seen.get(v, [])) == 1 for v in range(1, total + 1))
            if not ok:
                rep = any(len(seen.get(v, [])) == 1 and max(seen[v][0]) >= 2 for v in range(1, total + 1))
                if not rep:
                    outside += 1
                continue
            writes += 1
            if all(d == 1 for d in ds):
                if list(ws) != [2 ** j for j in range(n)]:
                    failA.append((ws, ds))
            else:
                if not any(max(seen[v][0]) >= 2 for v in range(1, total + 1)):
                    failB.append((ws, ds))
print("systems checked:", checked)
print("systems that write the count:", writes)
print("failures of (A):", failA)
print("failures of (B):", failB)
print("systems that do not write the count and write no value only by a repeated weight:", outside)
