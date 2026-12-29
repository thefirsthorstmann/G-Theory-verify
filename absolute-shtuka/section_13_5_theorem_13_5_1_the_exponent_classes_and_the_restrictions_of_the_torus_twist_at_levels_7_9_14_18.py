"""27 December 2026. An independent check of Theorem 13.5.1.

Checked, all exact:
  A  the exponents r with r = b7 (mod 7) and r = b9 (mod 9) for the admitted letters are the classes 38, 59, 47, 5
     modulo 63; with r = 1 (mod 4) they are 101, 185, 173, 5 modulo 252, with admitted letters at 14 and 18;
     no other class modulo 63 generates the units at both levels;
  B  the evaluation s -> zeta_2N carries psi_r to sigma_b exactly at the levels psi_r keeps
     (N odd and prime to r; N = 14, 18 and r = 1 mod 4), and fails to at N = 14, 18 with r = 3 (mod 4);
  C  the six-fold iterate of F.diag(s^-a, s^a).psi_r, computed on the torus, evaluates to the step of the
     twist of the division (N, b) of Definition 6.1, and 8.tr of the step is -5, 1, -5, 1 at 7, 9, 14, 18;
  D  clauses (i) and (ii) of Definition 6.2 for every lift of a third turn, admitted pair and unit;
  E  every entry of (1+i)F is a unit of Z[i] and det F = 1 (one coroot at a place over 2).
"""
import sys
from fractions import Fraction as Fr
from math import gcd
from section_13_5_library_the_cyclotomic_fields_and_the_laurent_ring_of_the_torus import Cyc, Lau, mmul, mmap, msame, mtr, mdet, third_turns, D, sigma_exponent

CHECKS = FAILS = 0


def ok(cond, msg):
    global CHECKS, FAILS
    CHECKS += 1
    if not cond:
        FAILS += 1
        print("  FAIL:", msg)


def order(b, N):
    k, x = 1, b % N
    while x != 1:
        x, k = x * b % N, k + 1
    return k


def phi(N):
    return sum(1 for k in range(1, N + 1) if gcd(k, N) == 1)


ADMITTED = {7: (3, 5), 9: (2, 5), 14: (3, 5), 18: (5, 11)}
EXPECT = {7: -5, 9: 1, 14: -5, 18: 1}

print("Part A. The exponent classes")
found63, found252 = {}, []
for b7 in (3, 5):
    for b9 in (2, 5):
        rs = [r for r in range(63) if r % 7 == b7 and r % 9 == b9]
        ok(len(rs) == 1, "one class modulo 63")
        r63 = rs[0]
        odd = [r for r in range(126) if r % 63 == r63 and r % 2]
        q = [r for r in range(252) if r % 63 == r63 and r % 4 == 1]
        ok(len(odd) == 1 and len(q) == 1, "one odd class modulo 126, one class 1 mod 4 modulo 252")
        letters = (q[0] % 7, q[0] % 9, q[0] % 14, q[0] % 18)
        ok(all(letters[j] in ADMITTED[N] for j, N in enumerate((7, 9, 14, 18))), "admitted letters")
        found63[(b7, b9)] = r63
        found252.append(q[0])
        print(f"  letters ({b7}, {b9}): r = {r63} mod 63, {odd[0]} mod 126, {q[0]} mod 252, letters at 7, 9, 14, 18 = {letters}")
ok(found63 == {(3, 2): 38, (3, 5): 59, (5, 2): 47, (5, 5): 5}, "the classes modulo 63 are 38, 59, 47, 5")
ok(sorted(found252) == [5, 101, 173, 185], "the classes modulo 252 are 5, 101, 173, 185")
gen = [r for r in range(63) if gcd(r, 63) == 1 and order(r, 7) == 6 and order(r, 9) == 6]
ok(gen == [5, 38, 47, 59], "no other class modulo 63 generates the units at 7 and at 9")
print("  generators at both levels, modulo 63:", gen)

print("Part B. The evaluation carries psi_r to sigma_b exactly at the levels kept")
s, kept, lost = Lau.s(1), 0, 0
for N in (7, 9, 14, 18):
    for r in list(range(2, 60)) + [101, 173, 185, 257, 311]:
        if gcd(r, N) != 1:
            continue
        M, t = sigma_exponent(N, r % N)
        same = s.psi(r).ev(M, 2 * N).same(s.ev(M, 2 * N).gal(t))
        expect = (N % 2 == 1) or (r % 4 == 1)
        ok(same == expect, f"N = {N}, r = {r}: intertwining is {same}, expected {expect}")
        kept, lost = kept + same, lost + (not same)
        i_fixed = Lau.const(0, 1).psi(r).ev(M, 2 * N).same(Lau.const(0, 1).ev(M, 2 * N).gal(t))
        ok(i_fixed, "i is fixed on both sides")
print(f"  intertwined in {kept} cases; not intertwined in {lost} cases, all with N even and r = 3 mod 4")

print("Part C. The torus iterate evaluates to the step of Definition 6.1")
RLIST = [5, 38, 47, 59, 101, 173, 185]
ALIST = [1, 5, 11, 13, 17, 19, -1, 23, 25, 2, 4, 8]
TT = third_turns()
count = {N: 0 for N in ADMITTED}
for N in (7, 9, 14, 18):
    for b in ADMITTED[N]:
        rs = [r for r in RLIST if r % N == b and (N % 2 or r % 4 == 1)][:2]
        ok(len(rs) == 2, f"two exponents for ({N}, {b})")
        M, t = sigma_exponent(N, b)
        ev = lambda x: x.ev(M, 2 * N)
        for eps, F in TT:
            Fc = mmap(ev, F)
            for a in ALIST:
                if gcd(a, N) != 1 or (N % 2 == 0 and a % 2 == 0):
                    continue
                k = M // (2 * N)
                Ez = [[Cyc.root(M, -a * k), Cyc(M)], [Cyc(M), Cyc.root(M, a * k)]]
                M0 = mmul(Fc, Ez)                      # the twist of Definition 6.1: F . E_z(a) . sigma_b
                S, H = M0, M0
                for _ in range(5):
                    H = mmap(lambda x: x.gal(t), H)
                    S = mmul(S, H)
                tr8 = (mtr(S) * 8).rational()
                ok(tr8 == EXPECT[N], f"8 tr of the step at ({N}, {b}), a = {a}, F = {eps}: {tr8}")
                G = mmul(F, D(a))
                ok(msame(mmap(ev, G), M0), "the torus matrix evaluates to F . E_z(a)")
                for r in rs:
                    P, Hs = G, G
                    for _ in range(5):
                        Hs = mmap(lambda x: x.psi(r), Hs)
                        P = mmul(P, Hs)
                    ok(msame(mmap(ev, P), S), f"iterate on the torus at ({N}, {b}), r = {r}, a = {a}, F = {eps}")
                    count[N] += 1
print("  restrictions of the six-fold iterate compared with the step, per level:", count)

print("Part D. Clauses (i) and (ii) of Definition 6.2")
Z = [[Lau.const(1), Lau()], [Lau(), Lau.const(-1)]]
X = [[Lau(), Lau.const(1)], [Lau.const(1), Lau()]]
Y = [[Lau(), Lau.const(0, -1)], [Lau.const(0, 1), Lau()]]
NEG = lambda A: mmap(lambda x: -x, A)
data = 0
for N in (7, 9, 14, 18):
    for b in ADMITTED[N]:
        ok(order(b, N) == phi(N) == 6, f"clause (i): {b} generates the units modulo {N}")
        for eps, F in TT:
            Fs = [[F[0][0].star(), F[1][0].star()], [F[0][1].star(), F[1][1].star()]]   # the inverse of F
            ok(msame(mmul(F, Fs), [[Lau.const(1), Lau()], [Lau(), Lau.const(1)]]), "F is unitary")
            axes, A = [], Z
            for j in range(6):
                A = mmul(mmul(F, A), Fs)               # F^(j+1) sigma_z F^-(j+1)
                name = [n for n, P in (("x", X), ("y", Y), ("z", Z)) if msame(A, P) or msame(A, NEG(P))]
                ok(len(name) == 1, "the axis is a coordinate axis up to sign")
                axes.append(name[0])
            for a in range(1, N):
                if gcd(a, N) != 1:
                    continue
                pair_axis = {}
                for j in range(6):
                    rj = a * pow(b, j, N) % N
                    pair_axis.setdefault(frozenset((rj, N - rj)), set()).add(axes[j])
                ok(len(pair_axis) == 3 and all(len(v) == 1 for v in pair_axis.values())
                   and len(set.union(*pair_axis.values())) == 3, f"clause (ii) at ({N}, {b}), a = {a}")
                data += 1
print("  shtuka data checked (lift, admitted pair, unit):", data)

print("Part E. The third turns at a place over 2")
for eps, F in TT:
    ok(mdet(F).same(Lau.const(1)), "det F = 1")
    for row in F:
        for x in row:
            a, b = x.d.get((0, 0), Fr(0)), x.d.get((0, 1), Fr(0))
            u, v = a - b, a + b                         # (1 + i)(a + b i) = (a - b) + (a + b) i
            ok(u.denominator == 1 and v.denominator == 1 and u * u + v * v == 1, "a unit of Z[i]")

print(f"checks: {CHECKS}, failures: {FAILS}")
sys.exit(1 if FAILS else 0)
