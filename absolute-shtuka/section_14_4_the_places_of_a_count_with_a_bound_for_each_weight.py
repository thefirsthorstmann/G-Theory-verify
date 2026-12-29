"""Counterexamples to the first form of the theorem on the places of a count, and the rule with a bound for each weight
(28 December 2026).

A system is a list of weights w_0 < w_1 < ... with a bound d_i for each; a numeral takes the weight w_i from 0 to d_i times;
the system writes the count when every whole number from 0 to the sum of d_i * w_i is the value of exactly one numeral.

Pinned, all exact:
- 1, 2 by presence or absence write 0, 1, 2, 3 and not 4: the rule "each weight is the unit and the total before it" holds
  while "every positive whole number is written" fails, so the range belongs in the condition.
- 1, 2, 6 with the bounds 1, 2, 3 write 0 to 23 once each, and the number two is the weight 2 taken once: "every base other
  than two writes the number two by a multiplicity" needs one bound for all weights.
- With a sign, 1, 2 and 1, 2, 4 and 1, 2, 4, 8 fill their intervals with repetitions; 1, 3 and 1, 3, 9 fill theirs once each.
- For every list of one to five bounds from 1 to 4 (1,364 lists), the weights w_j = product of (d_i + 1) over i < j write the
  count. Every bound is 1 for 5 of the lists, and then the weights are powers of two. The weights are powers of two for 20
  lists, exactly those in which every bound but the last is 1: in a finite system the bound of the last weight is free
  (1, 2 with the bounds 1, 3 write 0 to 7 once each). Wherever a bound d_i is at least 2, each number c * w_i with
  2 <= c <= d_i has one numeral, which takes w_i exactly c times and no other weight (all numerals enumerated, lists of up
  to four bounds, 1,878 numbers).
- Among all 46,665 systems of one to four weights within 1 to 12 with bounds from 1 to 3, a system writes the count exactly
  when its weights are given by that product; 48 do (3 + 9 + 24 + 12 by the number of weights).

Corrected 28 December 2026: an earlier form of this docstring said the numerals
are sets "exactly when the weights are powers of two", which fails for a finite system whose last bound exceeds 1, and it
said 39 systems write the count, a figure written before the run; the run gave 20 lists against 5, and 48.

Statement of the paper: Definition 14.4a, Theorem 14.4b and Corollary 14.4c, with a bound for each weight.
"""
from itertools import product, combinations
from collections import Counter
import sys

def values(weights, bounds):
    vals = Counter({0: 1})
    for w, d in zip(weights, bounds):
        new = Counter()
        for v, c in vals.items():
            for k in range(d + 1):
                new[v + k * w] += c
        vals = new
    return vals

def writes_the_count(weights, bounds):
    top = sum(d * w for w, d in zip(weights, bounds))
    vals = values(weights, bounds)
    return all(vals.get(n, 0) == 1 for n in range(top + 1))

def rule(bounds):
    w, out = 1, []
    for d in bounds:
        out.append(w); w *= d + 1
    return out

def signed(weights):
    vals = Counter({0: 1})
    for w in weights:
        new = Counter()
        for v, c in vals.items():
            for e in (-1, 0, 1):
                new[v + e * w] += c
        vals = new
    return vals

ok = []
v = values([1, 2], [1, 1])
ok.append(sorted(v) == [0, 1, 2, 3] and 4 not in v and [1, 2] == [1, 1 + 1])
print("1, 2 write 0 to 3 and not 4, with the rule holding:", ok[-1])

ok.append(writes_the_count([1, 2, 6], [1, 2, 3]) and [c for c in product(range(2), range(3), range(4)) if c[0] + 2 * c[1] + 6 * c[2] == 2] == [(0, 1, 0)])
print("1, 2, 6 with bounds 1, 2, 3 write 0 to 23 once each, and two is the weight 2 taken once:", ok[-1])

rep = []
for ws in ([1, 2], [1, 2, 4], [1, 2, 4, 8], [1, 3], [1, 3, 9]):
    s, T = signed(ws), sum(ws)
    rep.append((ws, sorted(s) == list(range(-T, T + 1)), set(s.values()) == {1}))
ok.append([r[1:] for r in rep] == [(True, False)] * 3 + [(True, True)] * 2)
print("signed: fills its interval, each once:", rep, "|", ok[-1])

n_lists = n_sets = n_pow2 = n_mult = 0; writes = sets_give_pow2 = pow2_shape = mult = True
for k in range(1, 6):
    for bounds in product(range(1, 5), repeat=k):
        n_lists += 1
        ws = rule(bounds)
        writes &= writes_the_count(ws, bounds)
        all_one = all(d == 1 for d in bounds)
        pow2 = (ws == [2 ** j for j in range(k)])
        if all_one: sets_give_pow2 &= pow2
        pow2_shape &= (pow2 == all(d == 1 for d in bounds[:-1]))
        n_sets += all_one; n_pow2 += pow2
        if k <= 4:
            numerals = {}
            for c in product(*[range(d + 1) for d in bounds]):
                numerals.setdefault(sum(ci * w for ci, w in zip(c, ws)), []).append(c)
            for i, d in enumerate(bounds):
                for c in range(2, d + 1):
                    want = tuple(c if j == i else 0 for j in range(k))
                    mult &= (numerals[c * ws[i]] == [want]); n_mult += 1
ok.append(writes and sets_give_pow2 and pow2_shape and mult and (n_lists, n_sets, n_pow2, n_mult) == (1364, 5, 20, 1878))
print("product rule: %d lists of bounds, all write the count: %s; every bound 1 for %d, and then powers of two: %s; powers of two for %d, exactly when every bound but the last is 1: %s; %d numbers c * w_i each written by w_i taken c times alone: %s" % (n_lists, writes, n_sets, sets_give_pow2, n_pow2, pow2_shape, n_mult, mult))
ok.append(writes_the_count([1, 2], [1, 3]) and sorted(values([1, 2], [1, 3])) == list(range(8)))
print("1, 2 with the bounds 1, 3 write 0 to 7 once each:", ok[-1])

n_sys = n_yes = 0; agree = True
for k in range(1, 5):
    for ws in combinations(range(1, 13), k):
        for bounds in product(range(1, 4), repeat=k):
            n_sys += 1
            a = writes_the_count(ws, bounds); b = (list(ws) == rule(bounds))
            agree &= (a == b); n_yes += a
ok.append(agree and n_sys == 46665 and n_yes == 48)
print("all systems of one to four weights within 1 to 12, bounds 1 to 3: %d systems, %d write the count, and exactly those of the product rule: %s" % (n_sys, n_yes, ok[-1]))
print("all checks hold:", all(ok))
sys.exit(0 if all(ok) else 1)
