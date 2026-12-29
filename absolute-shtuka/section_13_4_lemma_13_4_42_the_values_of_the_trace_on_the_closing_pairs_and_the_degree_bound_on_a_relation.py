"""The values of the trace on the closing pairs at the levels 4p, and the degree bound on a
relation among the elements gamma_t.

Pinned, all exact:
 (1) On the closing pairs at p = 5, 7, 11, 13, 17 (levels 20, 28, 44, 52, 68) the element
     F = sum_r A(r) zeta^r of Lemma 13.4.26 is A(0) - A(1) in the rational branch and
     mu.sqrt(p*) in the character branch (p* = p or -p).  Its values are:
       p = 5:  F in {+-1, +-5, +-9, +-11, -15};  mu in {+-1, +-3, +-5, 7}
       p = 7:  F in {5, +-7, 9};                 mu in {+-1, +-3, -5}
       p = 11: mu in {+-1}
       p = 13: F in {+-3};                       mu in {+-1, -3}
       p = 17: F = -1
     with the numbers of pairs printed.
 (2) The degree bound: if prod gamma_(t_k) = 1 in A_p then, for every unit u, the least positive
     representatives of the classes of u t_k add up to at least (p - 1)/2.  It is checked on
     every multiset of six classes with product 1 at p = 5, 7, 11, 13, 17.
 (3) The bound alone does not give the weight condition at 19, 23 and 29: the number of sets of
     one to six distinct classes that it leaves is printed, and it is not zero.

Exact arithmetic.  Run time about half a minute.
"""
import sys
import time
from itertools import product, combinations, combinations_with_replacement
from collections import Counter

import section_13_4_library_the_class_sums_and_the_exact_test_of_closing_at_an_odd_prime as C

t0 = time.time()
ok = True


def check(name, cond):
    global ok
    ok &= bool(cond)
    print(f"   {name}: {bool(cond)}")


print("(1) the values on the closing pairs")
expected = {
    5: ({1, -1, 5, -5, 9, -9, 11, -11, -15}, {1, -1, 3, -3, 5, -5, 7}),
    7: ({5, 7, -7, 9}, {1, -1, 3, -3, -5}),
    11: (set(), {1, -1}),
    13: ({3, -3}, {1, -1, -3}),
    17: ({-1}, set()),
}
for p in (5, 7, 11, 13, 17):
    h = (p - 1) // 2
    cnt = Counter()
    for t in product(range(1, h + 1), repeat=6):
        if not C.is_one_in_A(C.product_of_gammas(t, p), p):
            continue
        for delta in C.ALL_DELTAS:
            br = C.branch(p, t, delta)
            if br is None:
                continue
            A = C.class_sums(p, t, delta)
            if br == "rational":
                cnt[("rational", C.tail(delta), A[0] - A[1])] += 1
            else:
                cnt[("character", C.tail(delta), A[1])] += 1
    print(f"      p = {p}: {sum(cnt.values())} closing pairs")
    for key in sorted(cnt):
        what = "F = A(0) - A(1)" if key[0] == "rational" else "mu"
        print(f"         {key[0]} branch, tail {key[1]}, {what} = {key[2]}: {cnt[key]} pairs")
    Fs = {k[2] for k in cnt if k[0] == "rational"}
    mus = {k[2] for k in cnt if k[0] == "character"}
    check(f"p = {p}: the values of F are {sorted(Fs)} and of mu are {sorted(mus)}", (Fs, mus) == expected[p])


def norm_sum(u, ts, p):
    return sum(C.cls(u * t, p) for t in ts)


print()
print("(2) the degree bound on the multisets of six classes with product 1")
for p in (5, 7, 11, 13, 17):
    h = (p - 1) // 2
    n = 0
    least = None
    good = True
    for ms in combinations_with_replacement(range(1, h + 1), 6):
        if not C.is_one_in_A(C.product_of_gammas(ms, p), p):
            continue
        n += 1
        m = min(norm_sum(u, ms, p) for u in range(1, h + 1))
        least = m if least is None else min(least, m)
        good &= m >= h
    check(f"p = {p}: {n} multisets; the least sum over the units is {least}, at least (p - 1)/2 = {h}", good and n > 0)

print()
print("(3) the sets of one to six distinct classes that the degree bound leaves at 19, 23, 29")
for p in (19, 23, 29):
    h = (p - 1) // 2
    total = left = 0
    for k in range(1, 7):
        for S in combinations(range(1, h + 1), k):
            total += 1
            if min(norm_sum(u, S, p) for u in range(1, h + 1)) >= h:
                left += 1
    print(f"      p = {p}: {total} sets of one to six distinct classes; the degree bound leaves {left}")
    check(f"p = {p}: the bound leaves some sets, so it does not give the weight condition alone", left > 0)

print()
print("ALL HOLD:", ok)
print(f"({time.time() - t0:.1f} s)")
sys.exit(0 if ok else 1)
