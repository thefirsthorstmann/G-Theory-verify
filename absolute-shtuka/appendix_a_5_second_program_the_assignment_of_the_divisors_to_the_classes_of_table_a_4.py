#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Theorem A.5.7 and Table A.4 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Theorem A.5.7: each of the 1,851 divisors of 9,081,072,000 above 120 is excluded, and the numbers assigned
to the classes of Table A.4, in order, are 639, 902, 226, 29, 27, 1, 6, 20 and 1; the numbers excluded by each class in
all are 639, 1,398, 1,253, 1,158, 247, 128, 25, 54 and 4.

The method. The program is written from the statements of Section A.5 and recomputes the assignment from the same outputs
as appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py, in exact integer arithmetic (sympy for
divisors and multiplicities). The rules are those of the statements, in the order of Table A.4: 1, 7 and 13, or 11 and
13, each dividing exactly once; 2, the 22 pairs of components of Proposition A.5.5(ii), both dividing exactly; 3, 2^7
exactly with an odd prime (Lemma A.5.4), 5^3 exactly (Proposition A.5.5(iii)), and the 24 cells of the coarse binary
table; 4, the 37 cells of Proposition A.5.5(iv); 5, the twelve of Proposition A.5.5(v); 6, 49 and 81 (Proposition
A.5.5(vi)); 7, the five odd triples at v2(N) = 2 (Proposition A.5.5(vii)); 8, the levels above 120 enumerated with closing
0 (Proposition A.5.6(i)); 9, the levels enumerated with m2 < N/2 (Proposition A.5.6(ii)). It checks that the 22 pairs,
the 24 coarse and 37 full cells, the empty pairs of the triple join, the pair (49, 81) and the five triples are the empty
lines of the recorded outputs in data/; that the counts per class equal those printed by the first program in
data/appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.out.txt; which levels fall to classes 6 to 9;
and that the rules reproduce the level lists data/excluded_by_binary_and_125_L.txt, data/excluded_by_full_binary_L.txt and
data/excluded_by_triple_join_L.txt and leave data/remaining_after_every_exclusion_U.txt empty. It prints one PASS or FAIL
line per check, the counts per class (first class and excluded in all) and a last line ALL True or False.
    python3 -B appendix_a_5_second_program_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py

The program exits with status 1 when any check fails. The numbers excluded by each class in all are printed and not
checked. Runtime about 1 second.
"""
import os, re, sys
from collections import Counter, OrderedDict
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
NOTES = HERE
MP = os.path.join(NOTES, "data")
O = lambda f: os.path.join(MP, f); W = lambda f: os.path.join(MP, f)
res = []


def say(ok, text):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + text, flush=True)


def comp(N, p):
    e = 0
    while N % p == 0: N //= p; e += 1
    return p ** e if e else 1


def has(N, X):                          # the component X = p^e divides N exactly
    p = min(sp.factorint(X))
    return comp(N, p) == X


def a2(N): return sp.multiplicity(2, N)


def odd(N): return N >> a2(N) > 1


BASE = 9081072000
base = [d for d in sp.divisors(BASE) if d > 120]
say(len(base) == 1851, "base: %d divisors above 120" % len(base))

# the statements
PAIRS22 = [(5, 81), (3, 49), (7, 81), (5, 49), (11, 81), (13, 81), (9, 11), (9, 49), (9, 13), (7, 27), (7, 25), (9, 25),
           (25, 81), (11, 49), (13, 49), (11, 27), (11, 25), (13, 27), (13, 25), (27, 49), (25, 49), (25, 27)]
COARSE = {3: [27, 49, 81], 4: [25, 27, 49, 81], 5: [7, 9, 11, 13, 25, 27, 49, 81], 6: [5, 7, 9, 11, 13, 25, 27, 49, 81]}
FULL = {0: [27, 49, 81], 1: [27, 49, 81], 3: [25, 27, 49, 81], 4: [7, 9, 11, 13, 25, 27, 49, 81],
        5: [5, 7, 9, 11, 13, 25, 27, 49, 81], 6: [3, 5, 7, 9, 11, 13, 25, 27, 49, 81]}
TJ01 = [(5, 11), (7, 11), (5, 9), (7, 9)]
TJ3 = [(3, 11), (3, 13), (5, 7), (5, 9), (5, 11), (5, 13), (7, 9), (7, 11)]
TRIPLES = [(3, 7, 11), (5, 7, 11), (5, 7, 9), (3, 5, 11), (3, 5, 13)]
say(sum(len(v) for v in COARSE.values()) == 24 and sum(len(v) for v in FULL.values()) == 37, "24 coarse cells and 37 full cells")
say(all(Y in FULL[a] for a, v in COARSE.items() for Y in v), "every coarse empty cell is a full empty cell")

# the statements against the outputs they come from
s4 = open(O("appendix_a_5_the_component_pair_sieve.out.txt")).read()
e4 = sorted(tuple(sorted((int(x), int(y)))) for x, y, rest, t in
            re.findall(r"pair \(\s*(\d+),\s*(\d+)\) setting U levels\s+\d+: (.*?)TOTAL SURVIVING (\d+)", s4) if int(t) == 0
            and all(int(c) == 0 for c in re.findall(r"chi\([01],[01]\) (\d+) of", rest)))
say(e4 == sorted(tuple(sorted(p)) for p in PAIRS22), "Proposition A.5.5(ii): the setting-U pairs with 0 in all four characters are the 22")
s6 = open(O("the_coarse_binary_condition_table.out.txt")).read()
c6 = re.search(r"setting U, components with no survivor: (.*)", s6).group(1)
c6 = sorted((int(a), int(y)) for a, y in re.findall(r"\(a(\d),(\d+)\)", c6))
say(c6 == sorted((a, y) for a, v in COARSE.items() for y in v), "the coarse binary table: the setting-U empty cells are the 24")
s7 = open(O("appendix_a_5_the_full_binary_condition_table.out.txt")).read()
c7 = re.findall(r"setting U, components with no survivor: (.*)", s7)[-1]
c7 = sorted((int(a), int(y)) for a, y in re.findall(r"\(a(\d),(\d+)\)", c7))
say(c7 == sorted((a, y) for a, v in FULL.items() for y in v), "Proposition A.5.5(iv): the setting-U empty cells are the 37")
s8 = open(O("appendix_a_5_the_triple_join.out.txt")).read()
z8 = sorted((int(a), int(x), int(y)) for a, x, y, t in re.findall(r"a (\d) pair \(\s*(\d+),\s*(\d+)\).*\| TOTAL U (\d+) L \d+", s8) if int(t) == 0)
s8b = open(O("appendix_a_5_the_pairs_5_9_and_7_9_at_a_at_most_1.out.txt")).read()
z8b = sorted((0, int(x), int(y)) for x, y in re.findall(r"\((\d+),(\d+)\) TOTAL U 0 method agreement True", s8b))
say(z8 + z8b == sorted([(0, x, y) for x, y in TJ01[:2]] + [(3, x, y) for x, y in TJ3]) + sorted((0, x, y) for x, y in TJ01[2:])
    or sorted(z8 + z8b) == sorted([(0, x, y) for x, y in TJ01] + [(3, x, y) for x, y in TJ3]),
    "Proposition A.5.5(v): the empty pairs of the triple join are the ten at a = 0 or 3 and (5, 9), (7, 9) at a <= 1: %s" % (z8 + z8b))
s9 = open(O("appendix_a_5_the_pair_49_81.out.txt")).read()
say("pair (49,81) TOTAL SURVIVING 0" in s9, "Proposition A.5.5(vi): the pair (49, 81) is empty")
s10 = open(O("appendix_a_5_three_odd_components_at_a_2.out.txt")).read()
s11 = open(O("appendix_a_5_the_odd_triple_5_7_9.out.txt")).read()
s12 = open(O("appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.out.txt")).read()
say(all(re.search(r"triple \(%d,7,11\) at a = 2: TOTAL U 0" % z, s10) for z in (3, 5))
    and "triple (5,7,9) at a = 2: TOTAL U 0 (exact survivors 0)" in s11
    and "(3,5,11) TOTAL U 0" in s12 and "(3,5,13) TOTAL U 0" in s12, "Proposition A.5.5(vii): the five odd triples are empty")

# the enumerated levels
enum = OrderedDict()
for fn in ("appendix_a_5_every_word_at_the_54_levels.out.txt", "appendix_a_5_every_word_at_listed_levels.out.txt"):
    for l in open(O(fn)):
        m = re.match(r"N (\d+) units (\d+) words (\d+) survivors \d+; closing 0 as expected", l)
        if m and int(m.group(1)) > 120:
            N = int(m.group(1)); enum[N] = (int(m.group(2)), int(m.group(3)))
say(all(u == sp.totient(N) and w == u ** 5 for N, (u, w) in enum.items()),
    "Proposition A.5.6(i): %d levels above 120, each with phi(N) units and phi(N)^5 words, closing 0" % len(enum))
enum_halved = {}
for l in open(O("appendix_a_5_every_word_at_540_660_780_and_1260.out.txt")):
    m = re.match(r"TARGET N (\d+) units (\d+) words (\d+) survivors (\d+) chunks \d+ resumed \d+; survivors (\d+); closing 0;", l)
    if m and int(m.group(3)) == (int(m.group(2)) // 2) * int(m.group(2)) ** 4 and m.group(4) == m.group(5) == "0":
        enum_halved[int(m.group(1))] = int(m.group(3))
say(sorted(enum_halved) == [540, 660, 780, 1260], "Proposition A.5.6(ii): 540, 660, 780, 1260 with (phi/2) phi^4 words and 0 in both counts of survivors")
say(all(N in base for N in list(enum) + list(enum_halved)), "every enumerated level above 120 is a divisor of the base")

# the rules
def rules(N):
    a = a2(N); out = []
    if (has(N, 7) and has(N, 13)) or (has(N, 11) and has(N, 13)): out.append("1 pair form")
    if any(has(N, X) and has(N, Y) for X, Y in PAIRS22): out.append("2 component pairs")
    if (a == 7 and odd(N)) or has(N, 125) or any(a == aa and has(N, Y) for aa, v in COARSE.items() for Y in v): out.append("3 binary coarse, 2^7, 125")
    if any(a == aa and has(N, Y) for aa, v in FULL.items() for Y in v): out.append("4 binary full")
    if any(a <= 1 and has(N, X) and has(N, Y) for X, Y in TJ01) or any(a == 3 and has(N, X) and has(N, Y) for X, Y in TJ3): out.append("5 triple join")
    if has(N, 49) and has(N, 81): out.append("6 pair (49, 81)")
    if a == 2 and any(all(has(N, c) for c in t) for t in TRIPLES): out.append("7 odd triples")
    if N in enum: out.append("8 enumerated")
    if N in enum_halved: out.append("9 enumerated, halved")
    return out

R = {N: rules(N) for N in base}
assign = {N: R[N][0] for N in base if R[N]}
cnt = Counter(assign.values())
order = ["1 pair form", "2 component pairs", "3 binary coarse, 2^7, 125", "4 binary full", "5 triple join", "6 pair (49, 81)",
         "7 odd triples", "8 enumerated", "9 enumerated, halved"]
want = [639, 902, 226, 29, 27, 1, 6, 20, 1]
for k, w in zip(order, want):
    print("   %-28s first %4d   excluded in all %4d" % (k, cnt[k], sum(1 for N in base if k in R[N])))
say([cnt[k] for k in order] == want and sum(want) == 1851 and len(assign) == 1851,
    "class counts %s, sum %d, every one of the 1,851 levels assigned" % ([cnt[k] for k in order], sum(cnt.values())))
cmb = open(O("appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.out.txt")).read()
cm = dict((k.strip(), int(v)) for k, v in re.findall(r"^\s+(R\S*[^\n]*?)\s+(\d+)\s*$", cmb, re.M))
say(sorted(cm.values()) == sorted(want) and "base 1851; excluded 1851; remaining 0" in cmb,
    "the combination's printed counts %s are these, with 0 remaining" % cm)
e8 = sorted(N for N in base if assign[N] == "8 enumerated")
say(e8 == [128, 130, 132, 140, 150, 156, 168, 180, 195, 196, 210, 220, 240, 252, 260, 300, 308, 324, 390, 420],
    "the twenty levels assigned to the enumeration: %s" % e8)
say([N for N in base if assign[N] == "9 enumerated, halved"] == [540], "the one level assigned to the halved enumeration: 540")
say(sorted(N for N in base if assign[N] == "6 pair (49, 81)") == [15876], "the level assigned to the pair (49, 81): %s"
    % sorted(N for N in base if assign[N] == "6 pair (49, 81)"))
say(sorted(N for N in base if assign[N] == "7 odd triples") == [660, 780, 924, 1260, 1540, 4620],
    "the six levels assigned to the odd triples: %s" % sorted(N for N in base if assign[N] == "7 odd triples"))
only = Counter(len(R[N]) for N in base)
print("   number of rules excluding a level: %s" % dict(sorted(only.items())))
say(all(R[N] for N in base), "every level is excluded by at least one rule")
say(sorted(N for N in base if R[N] in (["8 enumerated"], ["9 enumerated, halved"])) ==
    [128, 130, 132, 140, 150, 156, 168, 180, 195, 196, 210, 220, 240, 252, 260, 300, 308, 324, 390, 420, 540],
    "the levels excluded by an enumeration alone are the twenty and 540")

# the level lists written by the programs, read only, against the rules
after1 = [N for N in base if not (has(N, 7) and has(N, 13)) and not (has(N, 11) and has(N, 13))]
say(len(after1) == 1212, "after the pair form: %d levels" % len(after1))
f5 = sorted(int(l.split()[0]) for l in open(W("excluded_by_binary_and_125_L.txt")) if l.strip())
r5 = sorted(N for N in after1 if "3 binary coarse, 2^7, 125" in R[N])
say(f5 == r5 and len(f5) == 838, "data/excluded_by_binary_and_125_L.txt (%d levels) equals rule 3 on the 1,212" % len(f5))
f6 = sorted(int(l.split()[0]) for l in open(W("excluded_by_full_binary_L.txt")) if l.strip())
r6 = sorted(N for N in after1 if "4 binary full" in R[N])
say(f6 == r6 and len(f6) == 777, "data/excluded_by_full_binary_L.txt (%d levels) equals rule 4 on the 1,212" % len(f6))
f7 = sorted(int(l.split()[0]) for l in open(W("excluded_by_triple_join_L.txt")) if l.strip())
say(all("5 triple join" in R[N] for N in f7), "the eleven levels of data/excluded_by_triple_join_L.txt are excluded by rule 5: %s" % f7)
say(os.path.getsize(W("remaining_after_every_exclusion_U.txt")) == 0, "data/remaining_after_every_exclusion_U.txt is empty")

print("ALL %s %d of %d" % (all(res), sum(res), len(res)))
sys.exit(0 if all(res) else 1)
