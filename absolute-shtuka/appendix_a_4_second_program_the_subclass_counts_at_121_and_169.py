"""Checks Table A.3 (the columns bad forms, lifts and Q at 121 and 169) of C. Horstmann, "The Absolute Shtuka on
Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Let p be an odd prime with p^e dividing the level exactly, e >= 2, and q = p^(e-1). For a lift mu~ modulo
p^e of a bad six-tuple mu modulo q (Definition A.3.3) and w(s) = s.mu~ mod p^e, condition Q of Lemma A.4.2(iii) asks
that for every c != 0 (mod q) the p sub-classes c + qk, k modulo p, are all occupied or none holds exactly one sign
vector. Table A.3 gives, at p^e = 9, 27, 81, 25, 125, 49, 121, 169, 289, 361, 529, 841 and 961, the bad normal forms
modulo p^(e-1), their lifts, the lifts that satisfy Q, and the number of these admitting each case (a'), (b') and (c')
of Lemma A.4.2(ii) by occupancy alone; the rows from 121 to 961 enter the proof of Proposition A.4.3.

The method. The objects and the test are those of
appendix_a_4_second_program_the_subclass_counts_at_the_small_moduli.py, whose SIGNS and is_bad are imported unchanged;
only the lifts are taken in chunks, so that memory stays small at p^5 = 371,293 lifts per form. The counts are compared
with the kernel's counts as printed by appendix_a_4_the_lifts_that_satisfy_q.py. Exact integer arithmetic (numpy int64
on residues below 169).

Usage: python3 appendix_a_4_second_program_the_subclass_counts_at_121_and_169.py. A last line HOLDS or FAILS; exit
status 0 only if every count agrees. Runtime about 4 minutes.
"""
import itertools
import sys
import time

import numpy as np

from appendix_a_4_second_program_the_subclass_counts_at_the_small_moduli import SIGNS, is_bad

KERNEL = {  # the counts printed by appendix_a_4_the_lifts_that_satisfy_q.py
    (11, 2): (126, 100, 16105100, 116, 56),
    (13, 2): (252, 178, 66090154, 79, 53),
}
CHUNK = 50000


def count_chunked(p, e):
    q1, q = p ** (e - 1), p ** e
    half_units = [a for a in range(1, q1 // 2 + 1) if a % p]
    forms = [(1,) + rest for rest in itertools.combinations_with_replacement(half_units, 5)]
    bad = [f for f in forms if is_bad(f, q1)]
    shifts = np.array(list(itertools.product(range(p), repeat=5)), dtype=np.int64)  # p^5 x 5
    signs_t = SIGNS.T.copy()
    tested = passing = forms_passing = 0
    for f in bad:
        base = np.array(f[1:], dtype=np.int64)
        n_form = 0
        for start in range(0, len(shifts), CHUNK):
            sh = shifts[start:start + CHUNK]
            lifts = np.empty((len(sh), 6), dtype=np.int64)
            lifts[:, 0] = 1
            lifts[:, 1:] = (base + q1 * sh) % q
            w = (lifts @ signs_t) % q  # chunk x 64
            rows = np.arange(len(sh), dtype=np.int64)[:, None]
            counts = np.bincount((w + q * rows).ravel(), minlength=q * len(sh)).reshape(len(sh), p, q1)
            sub = counts[:, :, 1:]  # residue r = k*q1 + c, c != 0
            ok = ((sub > 0).all(axis=1) | ~(sub == 1).any(axis=1)).all(axis=1)
            n_form += int(ok.sum())
            tested += len(sh)
        passing += n_form
        forms_passing += 1 if n_form else 0
    return len(forms), len(bad), tested, passing, forms_passing


def main():
    agree = True
    for (p, e), expected in KERNEL.items():
        t0 = time.time()
        got = count_chunked(p, e)
        same = got == expected
        agree &= same
        print(f"modulus {p ** e:4d}: normal forms {got[0]}, bad forms {got[1]}, lifts tested {got[2]}, "
              f"lifts passing Q {got[3]}, forms with a passing lift {got[4]}; kernel {expected}: "
              f"{'AGREE' if same else 'DIFFER'} [{time.time() - t0:.1f} s]", flush=True)
    print("Table A.3 at 121 and 169:", "HOLDS" if agree else "FAILS")
    return 0 if agree else 1


if __name__ == "__main__":
    sys.exit(main())
