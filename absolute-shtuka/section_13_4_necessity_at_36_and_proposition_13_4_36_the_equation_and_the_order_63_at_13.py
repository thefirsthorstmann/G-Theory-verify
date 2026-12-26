"""The equation at 36 derived as the criterion at 84 is, and the order 63 of gamma_1 at p = 13 by hand, checked exactly
(25 December 2026): at 36, the equation Z + omega*E4 = 0 and its reduction modulo 1 - omega, derived as the
criterion at 84 is derived; at 52, the order 63 of gamma_1.

At 36 (n = 9) the representatives are beta'_k = 1 + 3t_k, t_k in Z/3, with the sign vector s of Lemma 13.4.4.  With
omega = zeta_9^3 and X_h = sum over |J| = h of w(J) omega^(sigma_J . t), w(J) = (-1)^E(J) s_J, the trace is
T = c (P_0 + zeta_9 P_1 + zeta_9^2 P_2) with P_0 = omega X_0 + X_3 + omega^2 X_6, P_1 = omega^2 X_2 + omega X_5 and
P_2 = omega X_1 + X_4, all in Z[omega].

Pinned, all exact (elements of Z[omega] as integer pairs a + b omega):
- the grouping: zeta_9^(sigma_J . beta') = zeta_9^(2|J| - 6) omega^(sigma_J . t), and zeta_9^(2h - 6) is omega, omega zeta_9^2,
  omega^2 zeta_9, 1, zeta_9^2, omega zeta_9, omega^2 for h = 0, ..., 6 (exponents read modulo 9);
- on all 3^6 placements t and 64 sign vectors s: X_(6-h) = Pi s * conj(X_h) (the complement), hence
  omega * conj(P_1) = Pi s * omega^2 * P_2, so P_1 = 0 exactly when P_2 = 0; and conj(P_2) = omega^(sum t + 2) (Z + omega E4)
  with z_k = s_k omega^(t_k), Z = sum z_k, E4 = sum_(k<l) (-1)^[k~l] prod_(m != k, l) z_m; and P_0 is real when Pi s = +1 and
  purely imaginary when Pi s = -1;
- modulo 1 - omega: Z + omega E4 = sum_k s_k + Pi s * sum_(k<l) (-1)^[k~l] s_k s_l (mod 3), and it vanishes exactly on the
  16 sign vectors with no minus sign, one, two adjacent, the three odd or the three even places, or all six;
- at p = 13 in F_2[z]/Phi_13 (a field, since 2 has order 12 modulo 13): gamma_1^9 = gamma_1 gamma_5 and
  gamma_1^21 = gamma_1 gamma_3 gamma_4; z^6 (gamma_1 gamma_5 + 1) = 1 + z^2 + z^6 + z^10 + z^12 and
  z^8 (gamma_1 gamma_3 gamma_4 + 1) = 1 + z + z^2 + z^3 + z^6 + z^8 + z^10 modulo z^13 - 1, neither divisible by Phi_13; so
  gamma_1 has order 63.
"""
import itertools

ok = True


def mul(x, y):            # (a + b w)(c + d w), w^2 = -1 - w
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def conj(x):              # w -> w^2 = -1 - w
    a, b = x
    return (a - b, -b)


W = [(1, 0), (0, 1), (-1, -1)]   # 1, w, w^2


def wpow(k):
    return W[k % 3]


def scal(k, x):
    return (k * x[0], k * x[1])


# the grouping of zeta_9^(2h-6): exponent e = 2h - 6 mod 9 = 3q + r with r in {0, 1, 2}: zeta_9^e = omega^q zeta_9^r
grp = []
for h in range(7):
    e = (2 * h - 6) % 9
    grp.append((e % 3, (e // 3) % 3))
expect = [(0, 1), (2, 1), (1, 2), (0, 0), (2, 0), (1, 1), (0, 2)]
g_ok = grp == expect
ok &= g_ok
print('zeta_9^(2h-6) = omega^q zeta_9^r with (r, q) for h = 0..6:', grp, ':', g_ok)

PL = range(6)


def E(S):
    return sum(1 for k in PL if k in S and (k + 1) % 6 in S)


c_ok = r_ok = z_ok = p0_ok = True
for t in itertools.product(range(3), repeat=6):
    for s in itertools.product([1, -1], repeat=6):
        Pis = 1
        for v in s:
            Pis *= v
        X = [(0, 0)] * 7
        for J in itertools.product([0, 1], repeat=6):
            S = {k for k in PL if J[k]}
            w = (-1) ** E(S)
            for k in S:
                w *= s[k]
            st = sum(t[k] if J[k] else -t[k] for k in PL)
            X[len(S)] = add(X[len(S)], scal(w, wpow(st)))
        c_ok &= all(X[6 - h] == scal(Pis, conj(X[h])) for h in range(7))
        P0 = add(add(mul(wpow(1), X[0]), X[3]), mul(wpow(2), X[6]))
        P1 = add(mul(wpow(2), X[2]), mul(wpow(1), X[5]))
        P2 = add(mul(wpow(1), X[1]), X[4])
        r_ok &= mul(wpow(1), conj(P1)) == scal(Pis, mul(wpow(2), P2))
        z = [scal(s[k], wpow(t[k])) for k in PL]
        Z = (0, 0)
        for v in z:
            Z = add(Z, v)
        E4 = (0, 0)
        for k, l in itertools.combinations(PL, 2):
            pr = (1, 0)
            for m in PL:
                if m not in (k, l):
                    pr = mul(pr, z[m])
            sign = -1 if (l - k) % 6 in (1, 5) else 1
            E4 = add(E4, scal(sign, pr))
        rhs = mul(wpow(sum(t) + 2), add(Z, mul(wpow(1), E4)))
        z_ok &= conj(P2) == rhs
        # P0 real (fixed by conj) for Pi s = +1, purely imaginary (conj = -P0) for Pi s = -1
        p0_ok &= conj(P0) == scal(Pis, P0)
ok &= c_ok and r_ok and z_ok and p0_ok
print('X_(6-h) = Pi s conj(X_h) on all 46,656 pairs:', c_ok)
print('omega conj(P_1) = Pi s omega^2 P_2 (so P_1 = 0 exactly when P_2 = 0):', r_ok)
print('conj(P_2) = omega^(sum t + 2) (Z + omega E4):', z_ok, '; conj(P_0) = Pi s P_0:', p0_ok)

# modulo 1 - omega
zeros = []
m_ok = True
for s in itertools.product([1, -1], repeat=6):
    Pis = 1
    for v in s:
        Pis *= v
    val = sum(s) + Pis * sum((-1 if (l - k) % 6 in (1, 5) else 1) * s[k] * s[l] for k, l in itertools.combinations(PL, 2))
    if val % 3 == 0:
        zeros.append(tuple(k for k in PL if s[k] == -1))
    # the residue of Z + omega E4 at omega = 1 (t arbitrary): a + b w -> a + b (mod 3)
    for t in [(0,) * 6, (1, 2, 0, 1, 2, 0)]:
        z = [s[k] for k in PL]
        Zr = sum(z)
        E4r = sum((-1 if (l - k) % 6 in (1, 5) else 1) * Pis * s[k] * s[l] for k, l in itertools.combinations(PL, 2))
        m_ok &= (Zr + E4r - val) % 3 == 0


def kind(minus):
    m = set(minus)
    if len(m) in (0, 1, 6):
        return True
    if len(m) == 2:
        a, b = sorted(m)
        return (b - a) % 6 in (1, 5)
    if len(m) == 3:
        return m in ({0, 2, 4}, {1, 3, 5})
    return False


z_kinds = len(zeros) == 16 and all(kind(m) for m in zeros)
ok &= m_ok and z_kinds
print('modulo 1 - omega the residue vanishes on', len(zeros), 'sign vectors, exactly the stated patterns:', z_kinds)


# the order 63 at 13
def pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def red13(a):              # modulo z^13 - 1
    r = 0
    for i in range(a.bit_length()):
        if (a >> i) & 1:
            r ^= 1 << (i % 13)
    return r


def pmod(a, f):
    df = f.bit_length() - 1
    while a and a.bit_length() - 1 >= df:
        a ^= f << (a.bit_length() - 1 - df)
    return a


PHI = (1 << 13) - 1        # 1 + z + ... + z^12
zi = lambda e: 1 << (e % 13)
gam = lambda t: zi(t) ^ zi(-t)
o_ok = True
g9 = red13(pmul(gam(1), gam(5)))            # gamma_1 gamma_5
lhs9 = red13(pmul(zi(6), g9 ^ 1))
o_ok &= lhs9 == (1 | 1 << 2 | 1 << 6 | 1 << 10 | 1 << 12) and pmod(lhs9, PHI) != 0
g21 = red13(pmul(red13(pmul(gam(1), gam(3))), gam(4)))
lhs21 = red13(pmul(zi(8), g21 ^ 1))
o_ok &= lhs21 == (1 | 1 << 1 | 1 << 2 | 1 << 3 | 1 << 6 | 1 << 8 | 1 << 10) and pmod(lhs21, PHI) != 0
# and directly: gamma_1^9 != 1, gamma_1^21 != 1, gamma_1^63 = 1 in F_2[z]/Phi_13
def fpow(a, e):
    r, a = 1, pmod(a, PHI)
    while e:
        if e & 1:
            r = pmod(pmul(r, a), PHI)
        a = pmod(pmul(a, a), PHI)
        e >>= 1
    return r
g1 = pmod(gam(1), PHI)
o_ok &= fpow(g1, 9) != 1 and fpow(g1, 21) != 1 and fpow(g1, 63) == 1 and fpow(g1, 9) == pmod(g9, PHI) and fpow(g1, 21) == pmod(g21, PHI)
ok &= o_ok
print('at 13: gamma_1^9 = gamma_1 gamma_5 and gamma_1^21 = gamma_1 gamma_3 gamma_4 differ from 1 by the stated polynomials, and the order is 63:', o_ok)
print('ALL HOLD:', ok)
