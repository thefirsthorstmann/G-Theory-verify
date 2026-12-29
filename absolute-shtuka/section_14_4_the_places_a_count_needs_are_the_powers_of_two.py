"""28 December 2026. The places of a count in which each place contains the whole of what precedes it: the count
starts at 1, the next place is 1 + 1 = 2 and contains the first, and the next is 2 + 2 = 4 and contains a full copy
of 2.

Checked here, all exact:
- A sequence that starts at the unit, each term being the unit and the total of every earlier term, is the powers
  of two; so is the sequence in which each term is the one before it taken twice.
- In base b the place b^n is the unit and (b - 1) times the total of the lower places; the factor is 1 only for b = 2.
- Among all sets of whole numbers up to 32, the sets for which every whole number from 1 to the set's total is a sum
  of distinct members in exactly one way are the six sets {1}, {1, 2}, ..., {1, 2, 4, 8, 16, 32}.
- Comparison objects that fail: the places of base three with presence or absence leave gaps; the Fibonacci places
  reach every number and reach some of them in more than one way.
- 7 = 1 + 2 + 4, 9 = 8 + 1, 63 = 7 x 9 = 1 + 2 + ... + 32, and the repeating blocks of 1/3, 1/7, 1/9, 1/63 in base two.
- Modulo 2 the square of a sum is the sum of the squares.

Reading, open: doubling is the basis on
which a count retains what preceded it, ahead of any choice of base.

Statement of the paper: Theorem 14.4b and Corollary 14.4c, with every bound 1.
"""
from collections import Counter
from sympy import symbols, Poly

a = [1]
for n in range(1, 201): a.append(1 + sum(a))
c = [1]
for n in range(1, 201): c.append(c[-1] + c[-1])
print("unit and the total before it, 201 terms, are the powers of two:", a == [2 ** n for n in range(201)], "| the one before taken twice gives the same:", c == a)

ident = all(b ** n == 1 + (b - 1) * sum(b ** i for i in range(n)) for b in range(2, 13) for n in range(1, 13))
print("b^n = 1 + (b - 1) x (total of the lower places), b = 2..12, n = 1..12:", ident, "| bases with factor 1:", [b for b in range(2, 13) if b - 1 == 1])

N = 32; found = []; distinct = [0]
def dfs(start, mask, total, members):
    for x in range(start, N + 1):
        if mask & (mask << x): continue            # two selections would share one total
        m2 = mask | (mask << x); t2 = total + x
        distinct[0] += 1
        if m2 == (1 << (t2 + 1)) - 1: found.append(members + [x])
        dfs(x + 1, m2, t2, members + [x])
dfs(1, 1, 0, [])
print("sets within 1..32 whose selections all have different totals:", distinct[0], "| of these, reaching every number up to their total:", len(found))
for f in found: print("   ", f)

def ways(places):
    cnt = Counter({0: 1})
    for p in places:
        new = Counter(cnt)
        for s, k in cnt.items(): new[s + p] += k
        cnt = new
    return cnt
t = ways([1, 3, 9, 27])
print("places of base three, presence or absence: reached", sum(1 for s in range(1, 41) if t[s]), "of 1..40; first missed:", min(s for s in range(1, 41) if not t[s]))
f = ways([1, 2, 3, 5, 8, 13])
print("Fibonacci places 1, 2, 3, 5, 8, 13: reached", sum(1 for s in range(1, 33) if f[s]), "of 1..32; reached in more than one way:", sum(1 for s in range(1, 33) if f[s] > 1))

def block(q):
    r = 1; out = ""; seen = set()
    while r not in seen:
        seen.add(r); r *= 2; out += str(r // q); r %= q
    return out
print("repeating blocks in base two:", {q: block(q) for q in (3, 7, 9, 63)})
print("7 = 1+2+4:", 7 == 1 + 2 + 4, "| 9 = 8+1:", 9 == 8 + 1, "| 63 = 7 x 9 = 1+2+...+32:", 63 == 7 * 9 == sum(2 ** i for i in range(6)), "| block of 1/7 over six places as a number:", int(block(7) * 2, 2), "| block of 1/9 as a number:", int(block(9), 2))
x, y = symbols("x y")
print("modulo 2, (x + y)^2 - x^2 - y^2 is zero:", Poly((x + y) ** 2 - x ** 2 - y ** 2, x, y, modulus=2).is_zero)
