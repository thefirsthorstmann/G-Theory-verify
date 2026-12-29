"""27 December 2026. Theorem 13.5.1(i): at every odd level N >= 3 prime to the exponent r, the evaluation s -> zeta_2N carries psi_r to sigma_b,
b = r mod N, and so the torus twist F diag(s^-a, s^a) psi_r restricts to the twist of the division (N, b) of
Definition 6.1. The proof uses only that N is odd and prime to r.

Pinned, all exact, in Q(zeta_4N):
  A  for 14 odd levels N (prime, prime power and composite) and every r from 2 to 40 prime to N, even and odd:
     the evaluation of psi_r(s) is sigma_t(zeta_2N), t = b (mod N), t = 1 (mod 4), and psi_r(i) goes to sigma_t(i) = i;
  B  hence for the matrix G = F diag(s^-a, s^a): the evaluation of psi_r(G) is sigma_t of the evaluation of G, and
     the second iterate computed on the torus, G psi_r(G), evaluates to F E_z(a) . F E_z(a t), the formula of
     Definition 6.1 with n_1 = a t = a b (mod N);
  C  a control: at the even levels 14 and 18 the evaluation carries psi_r to sigma_b only for r = 1 (mod 4)
     (Theorem 13.5.1(iii)), so the statement is about odd levels;
  D  two Laurent matrices that agree at s = zeta_2N for N = 7 and N = 9 need not agree at N = 5 or N = 11: the
     difference of W_r(F, 1) and W_r(F, 1 + 63) vanishes at the levels 7 and 9 up to sign and nowhere else tested,
     so two levels do not determine the formula and infinitely many do.
"""
import sys
from math import gcd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from section_13_5_library_the_cyclotomic_fields_and_the_laurent_ring_of_the_torus import Cyc, Lau, mmul, mmap, msame, third_turns, D, sigma_exponent

CHECKS = FAILS = 0


def ok(cond, msg):
    global CHECKS, FAILS
    CHECKS += 1
    if not cond:
        FAILS += 1
        print("  FAIL:", msg)


def ev(A, M, N2):
    return mmap(lambda x: x.ev(M, N2), A)


LEVELS = [3, 5, 7, 9, 11, 13, 15, 21, 25, 27, 33, 35, 45, 49]
S = Lau.s(1)
I_ = Lau.const(0, 1)

print("Part A. The evaluation carries psi_r to sigma_b at every odd level")
nA = 0
for N in LEVELS:
    for r in range(2, 41):
        if gcd(r, N) != 1:
            continue
        M, t = sigma_exponent(N, r % N)
        ok(M == 4 * N, "M = 4N for N odd")
        lhs = S.psi(r).ev(M, 2 * N)
        rhs = S.ev(M, 2 * N).gal(t)
        ok(lhs.same(rhs), f"N = {N}, r = {r}: psi_r(s) -> sigma_b(zeta_2N)")
        ok(I_.psi(r).ev(M, 2 * N).same(I_.ev(M, 2 * N).gal(t)), f"N = {N}, r = {r}: i fixed")
        nA += 1
print(f"  {nA} pairs (N, r), N in {LEVELS}, r from 2 to 40 prime to N: all intertwine")

print("Part B. The second iterate on the torus is the formula of Definition 6.1")
nB = 0
lifts = third_turns()
for N in (5, 11, 13, 15, 25, 27):
    for r in (2, 3, 7, 8, 38, 59):
        if gcd(r, N) != 1:
            continue
        M, t = sigma_exponent(N, r % N)
        for name, F in (lifts[0], lifts[6], lifts[11]):
            for a in (1, 2, 4):
                if gcd(a, N) != 1:
                    continue
                G = mmul(F, D(a))
                Gz = ev(G, M, 2 * N)
                ok(msame(ev(mmap(lambda x: x.psi(r), G), M, 2 * N), mmap(lambda x: x.gal(t), Gz)),
                   "evaluation of psi_r(G) is sigma_t of the evaluation of G")
                second = ev(mmul(G, mmap(lambda x: x.psi(r), G)), M, 2 * N)
                formula = mmul(Gz, ev(mmul(F, D(a * t)), M, 2 * N))
                ok(msame(second, formula), "G psi_r(G) evaluates to F E_z(a) F E_z(a t)")
                ok((a * t - a * r) % N == 0, "n_1 = a t = a b modulo N")
                nB += 1
print(f"  {nB} cases at the levels 5, 11, 13, 15, 25, 27: the second iterate is F E_z(a) F E_z(ab)")

print("Part C. Control at the even levels 14 and 18")
good = bad = 0
for N in (14, 18):
    for r in range(3, 60, 2):
        if gcd(r, N) != 1:
            continue
        M, t = sigma_exponent(N, r % N)
        holds = S.psi(r).ev(M, 2 * N).same(S.ev(M, 2 * N).gal(t)) and I_.ev(M, 2 * N).gal(t).same(I_.ev(M, 2 * N))
        ok(holds == (r % 4 == 1), f"N = {N}, r = {r}: intertwines exactly for r = 1 mod 4")
        good += holds
        bad += not holds
print(f"  at the levels 14 and 18: intertwines for the {good} exponents r = 1 (mod 4) tested, not for the {bad} with r = 3 (mod 4)")

print("Part D. Two levels do not determine the formula")
name, F = lifts[0]
G1, G2 = mmul(F, D(1)), mmul(F, D(1 + 63))
for N in (7, 9):
    M = 4 * N
    A, B = ev(G1, M, 2 * N), ev(G2, M, 2 * N)
    minus = mmap(lambda x: -x, A)
    ok(msame(B, minus), f"level {N}: the two twists differ by the sign -1")
agree = []
for N in (5, 11, 13, 15, 25):
    M = 4 * N
    A, B = ev(G1, M, 2 * N), ev(G2, M, 2 * N)
    same_up_to_sign = msame(A, B) or msame(B, mmap(lambda x: -x, A))
    ok(not same_up_to_sign, f"level {N}: the two twists differ by more than a sign")
    agree.append((N, same_up_to_sign))
print("  W_r(F, 1) and W_r(F, 64): equal up to the sign -1 at the levels 7 and 9; at 5, 11, 13, 15, 25:",
      [("N=%d" % N, "equal up to sign" if e else "different") for N, e in agree])

print(f"checks: {CHECKS}, failures: {FAILS}")
sys.exit(1 if FAILS else 0)
