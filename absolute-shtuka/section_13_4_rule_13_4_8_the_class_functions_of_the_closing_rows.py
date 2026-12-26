"""The class functions of the eleven closing rows at n = 15 (level 60), for Rule 13.4.8 (24 December 2026).

Builds on section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables.py in this folder (its class sums A60 are imported) and on
Lemmas 60.1 and 60.2 of the paragraph "Necessity at 60 is read from one class function on Z/5" of subsection 13.4: T = c(A + zeta_3 B) with B = A - Ps*conj(A);
for Ps = +1 a closing A is rational or in Q sqrt5 and U = A; for Ps = -1 a rational A gives U = A sqrt(-3).

Pinned, all exact (Fractions; the element A of Q(zeta_5) reduced modulo the fifth cyclotomic polynomial):
  - on each of the eleven rows A is real, A(1) = A(4) and A(2) = A(3), and the element sum_r A(r) zeta_5^r equals
    a + b sqrt5 with a = A(0) - (A(1) + A(2))/2 and b = (A(1) - A(2))/2, sqrt5 = zeta + zeta^4 - zeta^2 - zeta^3;
  - type Y, P = {1,2,3} and P = {1,3,5}, the five rows with the minority signs at an axis and majority +:
    A(0) = -3, A(1) = -6, A(2) = 0, so A = -3 sqrt5 and kappa = 45;
  - type Y, P = {1,2,4}: -+++-+ and +-+++- give A = 1 (kappa 1), -++++- gives A = 9 (kappa 81), --++-- gives
    A = -sqrt5 (kappa 5);
  - type X, z = 1: D = {3,4}, ++-++- gives A = 5 (kappa 25); D = {2,5}, -++--+ (Ps = -1) gives A = -1, U = -sqrt(-3),
    kappa 3.
The kappa of each row equals the kappa that Rule 13.4.8 gives its case.
The checks below hold the docstring to the values above.

READING, open (may or may not be physics in terms of our current understanding): none; this is a certificate.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables as L


def sv(s):
    return ''.join('+' if x > 0 else '-' for x in s)


def vec(word):
    return tuple(1 if ch == '+' else -1 for ch in word)


def is_zero_mod_phi5(c):
    # c = coefficients of 1, z, ..., z^4; zero in Q(zeta_5) iff all coefficients are equal
    return all(x == c[0] for x in c)


def element_check(A, a, b):
    c = [Fr(A[r]) for r in range(5)]
    sq5 = [0, 1, -1, -1, 1]          # zeta + zeta^4 - zeta^2 - zeta^3
    d = [c[r] - (a if r == 0 else 0) - b * sq5[r] for r in range(5)]
    return is_zero_mod_phi5(d)


rows = []
# type Y: beta' = 1 on P, 4 on Q
for name, P, cl in (('Y, P = {1,2,3}', (1, 2, 3), [(1, 4, 1), (3, 6, 1)]),
                    ('Y, P = {1,3,5}', (1, 3, 5), [(1, 4, 1), (3, 6, 1), (5, 2, 1)]),
                    ('Y, P = {1,2,4}', (1, 2, 4), [(1, 5, 1), (1, 6, 1), (2, 6, 1), (4, 3, -1)])):
    bp = tuple(1 if k + 1 in P else 4 for k in range(6))
    for p, q, eps in cl:
        s = tuple(-eps if k + 1 in (p, q) else eps for k in range(6))
        rows.append((name + ' (p,q,eps) = (%d,%d,%s)' % (p, q, '+' if eps > 0 else '-'), bp, s))
# type X: beta' = 7 at z, 13 on D, 1 on R; z = place 1
for D, word in (((3, 4), '++-++-'), ((2, 5), '-++--+')):
    bp = tuple(7 if k == 0 else (13 if k + 1 in D else 1) for k in range(6))
    rows.append(('X, z = 1, D = {%d,%d}' % D, bp, vec(word)))

ok = True
out = []
kappas = []
for name, bp, s in rows:
    A, _ = L.A60(bp, s)
    Ps = L.prod(s)
    real = A[1] == A[4] and A[2] == A[3]
    a = Fr(A[0]) - Fr(A[1] + A[2], 2)
    b = Fr(A[1] - A[2], 2)
    ok &= real and element_check(A, a, b)
    closes = A[1] == A[2] or A[1] + A[2] == 2 * A[0]
    ok &= closes
    if Ps == 1:
        kappa = a * a + 5 * b * b if (a == 0 or b == 0) else None     # U = A; T^2 = U^2 (c^2 = 1 for I and Gc)
    else:
        kappa = 3 * a * a if b == 0 else 15 * b * b                    # U = A sqrt(-3) or b sqrt(-15); c^2 = -1
    ok &= kappa is not None
    form = ('%s' % a) if b == 0 else ('%s sqrt5' % b if a == 0 else '%s + %s sqrt5' % (a, b))
    out.append('%-40s s = %s  Ps = %+d  tail %-2s  A = (%d, %d, %d, %d, %d)  A = %s  kappa = %s' % (
        name, sv(s), Ps, L.tail(s), A[0], A[1], A[2], A[3], A[4], form, kappa))
    kappas.append((name, sv(s), A[0], A[1], A[2], form, kappa))

# the docstring's claims
cons_alt = [k for k in kappas if k[0].startswith('Y, P = {1,2,3}') or k[0].startswith('Y, P = {1,3,5}')]
ok &= all(k[2:5] == (-3, -6, 0) and k[5] == '-3 sqrt5' and k[6] == 45 for k in cons_alt)
pair = {k[1]: (k[5], k[6]) for k in kappas if k[0].startswith('Y, P = {1,2,4}')}
ok &= pair == {'-+++-+': ('1', 1), '+-+++-': ('1', 1), '-++++-': ('9', 81), '--++--': ('-1 sqrt5', 5)}
X = {k[1]: (k[5], k[6]) for k in kappas if k[0].startswith('X')}
ok &= X == {'++-++-': ('5', 25), '-++--+': ('-1', 3)}

if __name__ == '__main__':
    print('\n'.join(out))
    print('all checks passed' if ok else 'CHECK FAILED')
    sys.exit(0 if ok else 1)
