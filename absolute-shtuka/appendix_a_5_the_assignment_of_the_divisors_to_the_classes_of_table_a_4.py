#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Theorem A.5.7 and Table A.4 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Theorem A.5.7: no divisor of 9,081,072,000 = 2^7 3^4 5^3 7^2 11 13 above 120 carries a closing six-tuple of
unit momenta. Each of the 1,851 divisors above 120 is assigned to the first class of Table A.4 that excludes it: 639 to
class 1, 902 to class 2, 226 to class 3, 29 to class 4, 27 to class 5, 1 to class 6, 6 to class 7, 20 to class 8 and 1 to
class 9, and none remains.

The method. The program reads the outputs of the programs of Lemma A.5.4 and Propositions A.5.5 and A.5.6, from data/,
and derives nothing itself; each class uses only exclusions that hold in setting U (every closing level, every character).
In the order of assignment: class 1, the levels with 7.13 or 11.13 exactly; class 2, every pair of components whose
setting-U line in data/appendix_a_5_the_component_pair_sieve.out.txt has 0 survivors for all four characters, applied to
every divisor with both components exactly; class 3, the levels of data/excluded_by_binary_and_125_L.txt (2^7 with an odd
prime, the component 125, and the coarse binary table); class 4, the levels of data/excluded_by_full_binary_L.txt (the 37
binary cells); class 5, the levels of data/excluded_by_triple_join_L.txt, each checked against the setting-U verdict of
data/appendix_a_5_the_triple_join.out.txt, and every (a, X, Y) with TOTAL U 0 there or in
data/appendix_a_5_the_pairs_5_9_and_7_9_at_a_at_most_1.out.txt; class 6, the pair (49, 81) when
data/appendix_a_5_the_pair_49_81.out.txt reports its control, the agreement of the methods and TOTAL SURVIVING 0;
class 7, the odd triples at v2(N) = 2 whose outputs report TOTAL U 0 with their controls; class 8, the levels above 120
with closing 0 in the outputs of Proposition A.5.6(i); class 9, the TARGET lines of
data/appendix_a_5_every_word_at_540_660_780_and_1260.out.txt with closing 0 and (phi(N)/2) phi(N)^4 six-tuples. The
patterns that read the outputs match their lines as recorded, labels included. The program prints the empty triples and
pairs, the counts per class, the levels left (none), with their factorization and the cost of a direct enumeration, and
writes the levels left to work/remaining_after_every_exclusion_U.txt. The output recorded in
data/appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.out.txt was made when 540 was the only level
of Proposition A.5.6(ii) recorded; with all four recorded the count of levels enumerated above 120 is 58 in place of 55,
and the class counts are the same.
    python3 -B appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py

The program asserts that the base has 1,851 divisors above 120 and that every level of class 5 is excluded in setting U;
the class counts are printed, not asserted. Runtime under a second.
"""
import os, re
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__)); W = lambda f: os.path.join(HERE, "work", f); O = lambda f: os.path.join(HERE, "data", f)
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
PR = (2, 3, 5, 7, 11, 13)


def phi(n):
    r = n
    for p in PR:
        if n % p == 0: r -= r // p
    return r


def comp(N, p):
    e = 0
    while N % p == 0: N //= p; e += 1
    return p ** e if e else 1


def fac(n):
    out = []
    for p in PR:
        e = 0
        while n % p == 0: n //= p; e += 1
        if e: out.append("%d^%d" % (p, e) if e > 1 else str(p))
    return ".".join(out)


def has(N, X):                      # the component X = p^e divides N exactly
    for p in PR:
        if X % p == 0: return comp(N, p) == X
    return False


B = 9081072000
base = sorted(d for d in (2**a * 3**b * 5**c * 7**e * 11**f * 13**g for a in range(8) for b in range(5) for c in range(4)
                          for e in range(3) for f in range(2) for g in range(2)) if d > 120)
assert len(base) == 1851, len(base)
ex = {}
for N in base:
    if (has(N, 7) and has(N, 13)) or (has(N, 11) and has(N, 13)): ex.setdefault(N, "class 1: 7.13 or 11.13, Proposition A.5.5(i)")
empty_pairs = []
for l in open(O("appendix_a_5_the_component_pair_sieve.out.txt")):
    m = re.match(r"pair \(\s*(\d+),\s*(\d+)\) setting U levels\s+\d+: (.*)TOTAL SURVIVING (\d+)", l)
    if not m: continue
    counts = [int(c) for c in re.findall(r"chi\([01],[01]\) (\d+) of", m.group(3))]
    if len(counts) == 4 and sum(counts) == 0 and int(m.group(4)) == 0: empty_pairs.append((int(m.group(1)), int(m.group(2))))
for N in base:
    for X, Y in empty_pairs:
        if has(N, X) and has(N, Y): ex.setdefault(N, "class 2: two components, Proposition A.5.5(ii) pair (%d,%d)" % (X, Y)); break
for fn, why in (("excluded_by_binary_and_125_L.txt", "class 3: 2^7 with an odd prime, Lemma A.5.4; 125, Proposition A.5.5(iii); the coarse binary table"), ("excluded_by_full_binary_L.txt", "class 4: 37 binary cells, Proposition A.5.5(iv)"),
                ("excluded_by_triple_join_L.txt", "class 5: 12 binary cells with two components, Proposition A.5.5(v)")):
    for l in open(O(fn)):
        if l.strip(): ex.setdefault(int(l.split()[0]), why)
s8 = open(O("appendix_a_5_the_triple_join.out.txt")).read()
for N in [int(l.split()[0]) for l in open(O("excluded_by_triple_join_L.txt")) if l.strip()]:
    assert re.search(r"level\s+%d \(a \d, [0-9.]+\): U: EXCLUDED" % N, s8), "Proposition A.5.5(v): level %d not excluded in setting U" % N
# The general results of the triple join: every (a-class, X, Y) whose line in the output of
# appendix_a_5_the_triple_join.py has TOTAL U 0 excludes every divisor with v2 in that class and both components exactly
# (a <= 1 is one class, run as a = 0; Proposition A.5.5(v) absorbs the rest of N).
r7g = []
for l in s8.splitlines():
    m = re.match(r"a (\d) pair \(\s*(\d+),\s*(\d+)\).*\| TOTAL U (\d+) L \d+", l)
    if m and int(m.group(4)) == 0: r7g.append((int(m.group(1)), int(m.group(2)), int(m.group(3))))
for N in base:
    a = comp(N, 2).bit_length() - 1
    for ac, X, Y in r7g:
        if (a <= 1 if ac == 0 else a == ac) and has(N, X) and has(N, Y): ex.setdefault(N, "class 5: 12 binary cells with two components, Proposition A.5.5(v) (a %d, %d, %d)" % (ac, X, Y)); break
print("Proposition A.5.5(v), empty (a-class, X, Y) in setting U: %s" % r7g)
# The pairs (5,9) and (7,9) at a <= 1, from the output of appendix_a_5_the_pairs_5_9_and_7_9_at_a_at_most_1.py; a pair
# counts only with its method agreement True on the summary line.
f8b = O("appendix_a_5_the_pairs_5_9_and_7_9_at_a_at_most_1.out.txt")
if os.path.exists(f8b):
    p8b = re.findall(r"\((\d+),(\d+)\) TOTAL U 0 method agreement True", open(f8b).read())
    for A, B in p8b:
        for N in base:
            if comp(N, 2).bit_length() - 1 <= 1 and has(N, int(A)) and has(N, int(B)): ex.setdefault(N, "class 5: 12 binary cells with two components, Proposition A.5.5(v) (a 0, %s, %s)" % (A, B))
    print("Proposition A.5.5(v) at a <= 1, empty: %s" % p8b)
s9 = open(O("appendix_a_5_the_pair_49_81.out.txt")).read()
r8 = "CONTROL HOLDS | METHOD AGREEMENT: True | pair (49,81) TOTAL SURVIVING 0" in s9
for N in base:
    if r8 and has(N, 49) and has(N, 81): ex.setdefault(N, "class 6: 49 and 81, Proposition A.5.5(vi)")
r9 = []; r9b = []
s10p = O("appendix_a_5_three_odd_components_at_a_2.out.txt")
if os.path.exists(s10p):
    s10 = open(s10p).read()
    if "ALL METHOD AGREEMENTS: True" in s10 and "plumbing: (7,11) survivors of output_S4, setting U: 150; pass the pair test again: True" in s10:
        for Z in (3, 5):
            if re.search(r"triple \(%d,7,11\) at a = 2: TOTAL U 0," % Z, s10): r9.append(Z)
for N in base:
    for Z in r9:
        if comp(N, 2) == 4 and has(N, Z) and has(N, 7) and has(N, 11): ex.setdefault(N, "class 7: 5 triples at v2(N) = 2, Proposition A.5.5(vii) (%d,7,11)" % Z); break
# The odd triples (5,7,9), (3,5,11) and (3,5,13), each read from the last line of its output; an empty triple excludes
# every divisor with v2(N) = 2 and its three components exactly.
for fn, pat, comps in (("appendix_a_5_the_odd_triple_5_7_9.out.txt",
                        r"triple \(5,7,9\) at a = 2: TOTAL U 0 \(exact survivors 0\) \| controls A3 True B True A2 True \(\d+ lines\) A1 True \| method agreement True", (5, 7, 9)),
                       ("appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.out.txt", r"STAGE 3: control True \| \(3,5,11\) TOTAL U 0 agree True", (3, 5, 11)),
                       ("appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.out.txt", r"\(3,5,13\) TOTAL U 0 agree True", (3, 5, 13))):
    if os.path.exists(O(fn)) and re.search(pat, open(O(fn)).read()):
        r9b.append(comps)
        for N in base:
            if comp(N, 2) == 4 and all(has(N, c) for c in comps): ex.setdefault(N, "class 7: 5 triples at v2(N) = 2, Proposition A.5.5(vii) %s" % (comps,))
enum = 0
for fn in ("appendix_a_5_every_word_at_the_54_levels.out.txt", "appendix_a_5_every_word_at_listed_levels.out.txt", "appendix_a_5_every_word_at_listed_levels_controls_of_an_interrupted_run_at_540.out.txt"):
    if os.path.exists(O(fn)):
        for l in open(O(fn)):
            m = re.match(r"N (\d+) units \d+ words \d+ survivors \d+; closing 0 as expected", l)
            if m and int(m.group(1)) > 120: ex.setdefault(int(m.group(1)), "class 8: enumeration, Proposition A.5.6(i)"); enum += 1
FOUR_LEVELS_OUTPUT = "appendix_a_5_every_word_at_540_660_780_and_1260.out.txt"   # Proposition A.5.6(ii): the four levels with m2 < N/2
if os.path.exists(O(FOUR_LEVELS_OUTPUT)):
    for l in open(O(FOUR_LEVELS_OUTPUT)):
        m = re.match(r"TARGET N (\d+) units (\d+) words (\d+) survivors \d+ chunks \d+ resumed \d+; survivors \d+; closing 0;", l)
        if m and int(m.group(1)) > 120 and int(m.group(3)) == (int(m.group(2)) // 2) * int(m.group(2)) ** 4:
            ex.setdefault(int(m.group(1)), "class 9: enumeration with m2 < N/2, Proposition A.5.6(ii)"); enum += 1
left = [N for N in base if N not in ex]
print("Proposition A.5.5(ii), empty pairs of components in setting U: %d: %s" % (len(empty_pairs), empty_pairs))
print("Proposition A.5.5(vi), (49,81) empty: %s; Proposition A.5.5(vii), odd triples empty: %s; levels enumerated above 120: %d" % (r8, ["(%d,7,11)" % Z for Z in r9] + ["(%d,%d,%d)" % c for c in r9b], enum))
print("base %d; excluded %d; remaining %d" % (len(base), len(ex), len(left)))
for k, v in sorted(Counter(v.split(" (")[0].split(" pair")[0] if v.startswith("class 2") else v.split(" (")[0] for v in ex.values()).items()):
    print("   %-40s %d" % (k, v))
cum = 0.0
for N in left:
    mins = phi(N) ** 5 / 5.2e7 / 60; cum += mins
    print("%7d = %-20s a %d  phi %6d  enumeration %12.1f core-min  cumulative %12.1f" % (N, fac(N), comp(N, 2).bit_length() - 1, phi(N), mins, cum))
with open(W("remaining_after_every_exclusion_U.txt"), "w") as fh:
    for N in left: fh.write("%d %s\n" % (N, fac(N)))
