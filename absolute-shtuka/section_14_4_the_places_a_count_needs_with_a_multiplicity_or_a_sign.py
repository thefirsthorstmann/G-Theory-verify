"""28 December 2026. In every other base a place is taken more than once, so that its numerals presuppose a count of
the times it is taken.

Checked here, all exact, as the comparison objects for the theorem on the places of a count:
- With a place taken up to d times, the sets of places within 1..40 that write every whole number from 0 to d times
  their total exactly once are the powers of d + 1 (d = 1, 2, 3, 9), and each place is the unit and d times the total
  of the places before it.
- With a place added, left out or subtracted, the sets within 1..30 whose values are all different and fill the
  interval from minus their total to their total are the powers of three (a second engine, explicit sets of values);
  each place is the unit and twice the total before it.
- Without the interval condition the powers of three are not forced: the places 2, 3, 9, 27, ..., 6561, added, left
  out or subtracted, write every whole number from -1000 to 1000 exactly once.

Statement of the paper: Theorem 14.4b with one bound d, and Remark 14.4d.
"""
from collections import Counter

def complete_sets(d, N):
    found = []; nodes = [0]
    def dfs(start, mask, total, members):
        for x in range(start, N + 1):
            if any(mask & (mask << (x * t)) for t in range(1, d + 1)): continue
            m2 = mask
            for t in range(1, d + 1): m2 |= mask << (x * t)
            t2 = total + x; nodes[0] += 1
            if m2 == (1 << (d * t2 + 1)) - 1: found.append(members + [x])
            dfs(x + 1, m2, t2, members + [x])
    dfs(1, 1, 0, [])
    return found, nodes[0]
for d in (1, 2, 3, 9):
    found, nodes = complete_sets(d, 40)
    rule = all(f[j] == 1 + d * sum(f[:j]) for f in found for j in range(len(f)))
    powers = all(f == [(d + 1) ** j for j in range(len(f))] for f in found)
    print("up to", d, "of a place, within 1..40:", nodes, "sets with all values different;", len(found), "fill the interval:", found[-1], "| all powers of", d + 1, ":", powers, "| place = unit +", d, "x total before:", rule)

def signed_sets(N):
    found = []; nodes = [0]
    def dfs(start, vals, total, members):
        for x in range(start, N + 1):
            up = {v + x for v in vals}; down = {v - x for v in vals}
            if (vals & up) or (vals & down) or (up & down): continue
            v2 = vals | up | down; t2 = total + x; nodes[0] += 1
            if len(v2) == 2 * t2 + 1: found.append(members + [x])
            dfs(x + 1, v2, t2, members + [x])
    dfs(1, {0}, 0, [])
    return found, nodes[0]
found, nodes = signed_sets(30)
print("added, left out or subtracted, within 1..30:", nodes, "sets with all values different;", len(found), "fill the interval:", found, "| place = unit + 2 x total before:", all(f[j] == 1 + 2 * sum(f[:j]) for f in found for j in range(len(f))))

def signed_ways(places):
    cnt = Counter({0: 1})
    for p in places:
        new = Counter()
        for s, k in cnt.items():
            new[s] += k; new[s + p] += k; new[s - p] += k
        cnt = new
    return cnt
w = signed_ways([1, 3, 9, 27])
print("1, 3, 9, 27 with a sign: every whole number from -40 to 40 exactly once:", all(w[s] == 1 for s in range(-40, 41)) and len(w) == 81)
v = signed_ways([2, 3, 9, 27])
print("2, 3, 9, 27 with a sign: all", len(v), "values different:", max(v.values()) == 1, "| missed within -41..41:", [s for s in range(-41, 42) if not v[s]])
u = signed_ways([2] + [3 ** j for j in range(1, 9)])
print("2, 3, 9, ..., 6561 with a sign: every whole number from -1000 to 1000 exactly once:", all(u[s] == 1 for s in range(-1000, 1001)), "| all values different:", max(u.values()) == 1)
