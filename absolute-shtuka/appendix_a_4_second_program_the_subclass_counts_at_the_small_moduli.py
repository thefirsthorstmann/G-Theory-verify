"""Checks Table A.3 (the columns bad forms, lifts and Q at 9, 27, 81, 25, 125 and 49) of C. Horstmann, "The Absolute
Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Let p be an odd prime with p^e dividing the level exactly, e >= 2, and q = p^(e-1). For a lift mu~ modulo
p^e of a bad six-tuple mu modulo q (Definition A.3.3) and w(s) = s.mu~ mod p^e, condition Q of Lemma A.4.2(iii) asks
that for every c != 0 (mod q) the p sub-classes c + qk, k modulo p, are all occupied or none holds exactly one sign
vector. Table A.3 gives, at p^e = 9, 27, 81, 25, 125, 49, 121, 169, 289, 361, 529, 841 and 961, the bad normal forms
modulo p^(e-1), their lifts, the lifts that satisfy Q, and the number of these admitting each case (a'), (b') and (c')
of Lemma A.4.2(ii) by occupancy alone; the rows from 121 to 961 enter the proof of Proposition A.4.3.

The method. Written from the statement of condition Q, not from appendix_a_4_the_lifts_that_satisfy_q_kernel.c, to test
the kernel's counts in both directions. Exact integer arithmetic throughout (numpy int64 on residues below 125).

Objects, in the convention of appendix_a_4_the_lifts_that_satisfy_q_kernel.c: - a normal form is (1, a2, ..., a6) with
a2 <= ... <= a6, every entry a unit modulo q1 = p^(e-1) in [1, q1/2]; - it is bad when no class of s.mu modulo q1, s in
{+1,-1}^6, holds exactly one sign vector; - its lifts modulo q = p^e keep the first entry 1 and lift each other entry a
to a + q1*t, 0 <= t < p; - a lift passes Q when, for every class c modulo q1 with c != 0, either all p sub-classes c +
q1*k are occupied or none of them holds exactly one sign vector.

It prints, per modulus, the normal forms, the bad forms, the lifts tested, the lifts passing Q and the forms with a
passing lift, compared with the kernel's counts as printed by appendix_a_4_the_lifts_that_satisfy_q.py.

Usage: python3 appendix_a_4_second_program_the_subclass_counts_at_the_small_moduli.py. A last line HOLDS or FAILS; exit
status 0 only if every count agrees. Runtime about 2 seconds.
"""
import itertools
import sys

import numpy as np

SIGNS = np.array(list(itertools.product((1, -1), repeat=6)), dtype=np.int64)  # 64 x 6

KERNEL = {  # the counts printed by appendix_a_4_the_lifts_that_satisfy_q.py
    (3, 2): (1, 1, 243, 243, 1),
    (3, 3): (21, 16, 3888, 2881, 16),
    (3, 4): (1287, 43, 10449, 5, 5),
    (5, 2): (6, 6, 18750, 12293, 6),
    (5, 3): (2002, 176, 550000, 24, 24),
    (7, 2): (21, 20, 336140, 3361, 20),
}


def is_bad(form, q1):
    values = (SIGNS @ np.array(form, dtype=np.int64)) % q1
    counts = np.bincount(values, minlength=q1)
    return not (counts == 1).any()


def count(p, e):
    q1, q = p ** (e - 1), p ** e
    half_units = [a for a in range(1, q1 // 2 + 1) if a % p]
    forms = [(1,) + rest for rest in itertools.combinations_with_replacement(half_units, 5)]
    bad = [f for f in forms if is_bad(f, q1)]
    shifts = np.array(list(itertools.product(range(p), repeat=5)), dtype=np.int64)  # p^5 x 5
    tested = passing = forms_passing = 0
    for f in bad:
        lifts = np.empty((len(shifts), 6), dtype=np.int64)
        lifts[:, 0] = 1
        lifts[:, 1:] = (np.array(f[1:], dtype=np.int64) + q1 * shifts) % q
        w = (lifts @ SIGNS.T) % q  # lifts x 64
        rows = np.arange(len(lifts), dtype=np.int64)[:, None]
        counts = np.bincount((w + q * rows).ravel(), minlength=q * len(lifts)).reshape(len(lifts), p, q1)
        sub = counts[:, :, 1:]  # residue r = k*q1 + c, c != 0
        all_occupied = (sub > 0).all(axis=1)
        no_single = ~(sub == 1).any(axis=1)
        ok = (all_occupied | no_single).all(axis=1)
        tested += len(lifts)
        n = int(ok.sum())
        passing += n
        forms_passing += 1 if n else 0
    return len(forms), len(bad), tested, passing, forms_passing


def main():
    agree = True
    for (p, e), expected in KERNEL.items():
        got = count(p, e)
        same = got == expected
        agree &= same
        print(f"modulus {p ** e:4d}: normal forms {got[0]}, bad forms {got[1]}, lifts tested {got[2]}, "
              f"lifts passing Q {got[3]}, forms with a passing lift {got[4]}; kernel {expected}: "
              f"{'AGREE' if same else 'DIFFER'}")
    print("Table A.3 at 9, 27, 81, 25, 125 and 49:", "HOLDS" if agree else "FAILS")
    return 0 if agree else 1


if __name__ == "__main__":
    sys.exit(main())
