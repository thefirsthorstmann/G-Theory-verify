"""27 December 2026. The arithmetic that the gluing uses and that does not depend on the walk.

Pinned, all exact:
- Phi_28 and Phi_36, computed by exact division, and their factorizations modulo 2;
- Z[zeta_28]/(pi) = F_8 x F_8 and Z[zeta_36]/(pi) = F_64, with pi = 1 + i, pi*pibar = 2 and pi^2 = 2i;
- the letters as exponents modulo 28 and 36, their orders, and the lifts k of the Frobenius class for each letter;
- sigma_2 induces x -> x^2 on Z[zeta_L]/(pi);
- the 2-adic square roots: r = 5 mod 128 of -231 has v_2(r - 5) = 7, and r = -1 mod 128 of -255 has v_2(r + 1) = 7;
- the valuations at the places over 2, computed by the library, on elements whose valuations are known by hand;
- the sixteen third-turn matrices: determinant 1, pi*F with entries in {1, -1, i, -i}, closed under inversion.
"""
import os
import sys
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_1_library_exact_arithmetic_in_q_zeta_28_and_q_zeta_36_with_a_2_adic_square_root import Field, cyclo

FAILS = []


def check(cond, label):
    print(("PASS  " if cond else "FAIL  ") + label)
    if not cond:
        FAILS.append(label)


def pmul2(a, b):                       # polynomials over F_2, constant term first
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] ^= x & y
    return c


def pmod2(a, b):                       # remainder of a by b over F_2
    a = [x & 1 for x in a]
    while len(a) >= len(b):
        if a[-1]:
            for j in range(len(b)):
                a[len(a) - len(b) + j] ^= b[j]
        a.pop()
    while a and not a[-1]:
        a.pop()
    return a


def pgcd2(a, b):
    a, b = [x & 1 for x in a], [x & 1 for x in b]
    while b:
        a, b = b, pmod2(a, b)
    return a


def irreducible2(f):
    n = len(f) - 1
    for d in range(1, n // 2 + 1):
        for low in product((0, 1), repeat=d):
            if not pmod2(f, list(low) + [1]):
                return False
    return True


A, B, C9 = [1, 1, 0, 1], [1, 0, 1, 1], [1, 0, 0, 1, 0, 0, 1]      # x^3+x+1, x^3+x^2+1, x^6+x^3+1
check(cyclo(28) == [1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1], "R1  Phi_28 = x^12 - x^10 + x^8 - x^6 + x^4 - x^2 + 1")
check(cyclo(36) == [1, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 1], "R1  Phi_36 = x^12 - x^6 + 1")
AB = pmul2(A, B)
check([x & 1 for x in cyclo(28)] == pmul2(AB, AB) and irreducible2(A) and irreducible2(B),
      "R2  Phi_28 = ((x^3+x+1)(x^3+x^2+1))^2 modulo 2, both cubics irreducible")
check([x & 1 for x in cyclo(36)] == pmul2(C9, C9) and irreducible2(C9),
      "R2  Phi_36 = (x^6+x^3+1)^2 modulo 2, and x^6+x^3+1 is irreducible modulo 2")
check(pgcd2(cyclo(28), [1] + [0] * 6 + [1]) == AB,
      "R3  gcd(Phi_28, x^7 + 1) = (x^3+x+1)(x^3+x^2+1) modulo 2: Z[zeta_28]/(pi) = F_8 x F_8, two places over 2")
check(pgcd2(cyclo(36), [1] + [0] * 8 + [1]) == C9,
      "R3  gcd(Phi_36, x^9 + 1) = x^6+x^3+1 modulo 2: Z[zeta_36]/(pi) = F_64, one place over 2")


def order(e, L):
    k, x = 1, e % L
    while x != 1:
        x, k = x * e % L, k + 1
    return k


def lifts(e, e2, L):
    return sorted(k for k in range(-6, 7) if k and pow(e, k, L) == e2)


check((9 % 7, 9 % 4, 17 % 7, 17 % 4, 5 % 4) == (2, 1, 3, 1, 1) and order(9, 28) == 3 and order(17, 28) == 6
      and order(5, 28) == 6 and 17 * 17 % 28 == 9 and 5 * 17 % 28 == 1 and 25 * 9 % 28 == 1,
      "R4  modulo 28: sigma_2 = 9 has order 3; sigma_3 = 17 and sigma_5 = 5 have order 6; 17^2 = 9; 5*17 = 1; 5^2 = 9^-1")
check(lifts(17, 9, 28) == [-4, 2] and lifts(5, 9, 28) == [-2, 4],
      "R4  level 7 and 14: sigma_3^k = sigma_2 for k = 2 modulo 6 (lifts 2, -4); sigma_5^k = sigma_2 for k = 4 modulo 6 (lifts -2, 4)")
check((29 % 9, 29 % 4, 29 % 18) == (2, 1, 11) and order(29, 36) == 6 and order(5, 36) == 6 and 5 * 29 % 36 == 1,
      "R4  modulo 36: sigma_2 = 29 (the letter 2 at level 9, the letter 11 at level 18) and sigma_5 = 5 have order 6; 5*29 = 1")
check(lifts(29, 29, 36) == [-5, 1] and lifts(5, 29, 36) == [-1, 5],
      "R4  level 9 and 18: the letter sigma_2 has lifts k = 1, -5; sigma_5^k = sigma_2 for k = 5 modulo 6 (lifts -1, 5)")

for L, D, r0, e2 in ((28, 231, 5, 9), (36, 255, -1, 29)):
    K = Field(L, D)
    K.setroot(r0)
    two = K.q(2)
    check(K.mul(K.pi, K.pibar) == two and K.mul(K.pi, K.pi) == K.mul(two, K.i) and K.mul(K.i, K.i) == K.q(-1),
          "R3  L = %d: i^2 = -1, pi*pibar = 2, pi^2 = 2i" % L)
    d = K.mul(K.sub(K.z(e2), K.z(2)), K.mul(K.pibar, K.q(1, 2)))
    check(d[1] == 1, "R5  L = %d: zeta^%d - zeta^2 lies in (pi), so sigma_2 induces x -> x^2 on Z[zeta_%d]/(pi)" % (L, e2, L))
    r, t8 = K.root, (-5 if L == 28 else 1)
    v = lambda n: (n & -n).bit_length() - 1
    check((r * r + D) % (1 << K.K) == 0 and (r - r0) % 128 == 0 and v(r + t8) == 7 and v(r - t8) == 1,
          "R6  L = %d: r^2 = -%d in Z_2 with r = %d modulo 128; v_2(%d + r) = 7 and v_2(%d - r) = 1" % (L, D, r0, t8, t8))
    nup = K.mul(K.add(K.q(t8), K.w), K.q(1, 16))
    num = K.mul(K.sub(K.q(t8), K.w), K.q(1, 16))
    npl = len(K.places)
    check(K.mvals((nup,)) == [6] * npl and K.mvals((num,)) == [-6] * npl and K.mul(nup, num) == K.one,
          "R6  L = %d: (%d + w)/16 and (%d - w)/16 have product 1 and pi-adic valuations 6 and -6 at each place over 2" % (L, t8, t8))
    check(K.mvals((K.pi,)) == [1] * npl and K.mvals((two,)) == [2] * npl and K.mvals((K.z(1),)) == [0] * npl,
          "R7  L = %d: valuations 1 of pi, 2 of 2 and 0 of zeta at each place over 2 (%d place(s))" % (L, npl))
    if L == 28:
        th = K.add(K.add(K.z(4), K.z(8)), K.z(16))
        s7 = K.add(K.one, K.mul(two, th))
        check(K.mvals((th,)) == [2, 0] and K.mvals((K.sub(K.q(-1), th),)) == [0, 2] and K.mul(s7, s7) == K.q(-7),
              "R7  L = 28: theta has valuations (2, 0) at (P+, P-), its conjugate (0, 2); (1 + 2*theta)^2 = -7")
    # the sixteen third turns F = (a0 + i a1 sx + i a2 sy + i a3 sz)/2
    h, I_ = K.q(1, 2), K.i
    lin = lambda p, q: K.mul(h, K.add(K.q(p), K.mul(K.q(q), I_)))
    frames = [(lin(a0, a3), lin(a2, a1), lin(-a2, a1), lin(a0, -a3)) for a0, a1, a2, a3 in product((1, -1), repeat=4)]
    units = {K.one, K.neg(K.one), I_, K.neg(I_)}
    check(len(set(frames)) == 16 and all(K.det(F) == K.one for F in frames)
          and all(set(K.msc(K.pi, F)) <= units for F in frames) and {K.adj(F) for F in frames} == set(frames)
          and all(K.prod([F, F, F]) in (K.I, K.msc(K.q(-1), K.I)) for F in frames),
          "R8  L = %d: sixteen third-turn matrices, determinant 1, pi*F with entries in {1, -1, i, -i}, closed under "
          "inversion, cube +1 or -1" % L)

print("\nFAILS: %d" % len(FAILS))
sys.exit(1 if FAILS else 0)
