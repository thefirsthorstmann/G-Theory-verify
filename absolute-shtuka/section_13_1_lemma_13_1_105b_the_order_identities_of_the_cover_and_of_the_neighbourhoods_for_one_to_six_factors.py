"""27 December 2026. The order identities used in the contraction for n factors.

At a point x of a perfectoid space over the product of n copies of Spd O_E-breve times S, the proof
uses only the values rho_1, ..., rho_n (the absolute values of pi in the n untilts, in the totally
ordered value group at x, or zero) and the positive thresholds |u|^c. Every set of the proof is cut
out by order relations among these values. Each identity below is a statement about a total order,
so it holds at every point if it holds for every relative position of the values; a chain with
n + 3 elements realizes every relative position of n values, zero and two thresholds.

Pinned, all exact, for n = 1, ..., 6:
- I1: the complement U of the closed point (some rho_k non-zero) is the union of the parts
  U_j = {rho_k <= rho_j for all k, rho_j non-zero};
- I2: on U_j the maximum m of the rho_k is rho_j;
- I3: the part of U_j that lies in U_k is {rho_k = rho_j};
- I4: N_c = {all rho_k <= t} and W_c = {some rho_k >= t} cover everything, and W_c lies in U;
- I5: for a smaller threshold t' < t (that is c' > c), N_c' does not meet W_c;
- I6: N_c meets W_c in {m = t}, the union over k of the parts of N_c with rho_k = t;
- I7: the union over j of {x in U_j, rho_j >= t} is W_c (the sets of [20, IV.5] are the W_c);
- I8: W_c grows when the threshold falls;
- I9: the closed point (all rho_k zero) lies in every N_c.
A second part checks, with exact rational exponents, that {|u| <= |t|^a} = {|t| >= |u|^(1/a)} and
that these sets grow as a falls, for |t| = 2^(-p) and |u| = 2^(-q).
"""
import itertools
import sys
from fractions import Fraction


def identities(n, rho, t, t2):
    """Return the list of failed identity names at one point; t2 < t are two positive thresholds."""
    failed = []
    idx = range(n)
    m = max(rho)
    in_U = any(r != 0 for r in rho)
    U = [rho[j] != 0 and all(rho[k] <= rho[j] for k in idx) for j in idx]
    N = all(r <= t for r in rho)
    W = any(r >= t for r in rho)
    N2 = all(r <= t2 for r in rho)
    W2 = any(r >= t2 for r in rho)
    if in_U != any(U):
        failed.append("I1")
    if any(U[j] and m != rho[j] for j in idx):
        failed.append("I2")
    for j in idx:
        for k in idx:
            if (U[j] and U[k]) != (U[j] and rho[k] == rho[j]):
                failed.append("I3")
    if not (N or W) or (W and not in_U):
        failed.append("I4")
    if N2 and W:
        failed.append("I5")
    if (N and W) != (m == t) or (N and W) != any(N and rho[k] == t for k in idx):
        failed.append("I6")
    if any(U[j] and rho[j] >= t for j in idx) != W:
        failed.append("I7")
    if W and not W2:
        failed.append("I8")
    if not in_U and not (N and N2):
        failed.append("I9")
    return failed


def part_one(nmax):
    ok = True
    for n in range(1, nmax + 1):
        chain = range(n + 3)          # 0 is the value zero; thresholds are taken positive
        points = 0
        bad = {}
        for rho in itertools.product(chain, repeat=n):
            for t in range(1, n + 3):
                for t2 in range(1, t):
                    points += 1
                    for name in identities(n, rho, t, t2):
                        bad[name] = bad.get(name, 0) + 1
                if t == 1:              # no smaller positive threshold in the chain: check with t2 = t/2
                    points += 1
                    for name in identities(n, [2 * r for r in rho], 2, 1):
                        bad[name] = bad.get(name, 0) + 1
        print("n = %d: %d configurations, failures: %s" % (n, points, bad if bad else "none"))
        ok = ok and not bad
    return ok


def part_two():
    """{|u| <= |t|^a} = {|t| >= |u|^(1/a)}; with |t| = 2^-p, |u| = 2^-q this is q >= a p iff p <= q/a."""
    vals = [Fraction(k, 6) for k in range(1, 25)]
    exps = [Fraction(k, 4) for k in range(1, 13)]
    count = 0
    for p in vals:
        for q in vals:
            for a in exps:
                left = q >= a * p               # |u| <= |t|^a
                right = p <= q / a              # |t| >= |u|^(1/a)
                count += 1
                if left != right:
                    return False, count
                for a2 in exps:
                    if a2 <= a and left and not (q >= a2 * p):   # U_a inside U_a2 for a2 <= a
                        return False, count
    return True, count


def main():
    ok1 = part_one(6)
    ok2, count = part_two()
    print("exponent identity and monotonicity: %d triples, %s" % (count, "all hold" if ok2 else "FAILED"))
    print("RESULT: %s" % ("all identities hold" if ok1 and ok2 else "FAILURE"))
    return 0 if ok1 and ok2 else 1


if __name__ == "__main__":
    sys.exit(main())
