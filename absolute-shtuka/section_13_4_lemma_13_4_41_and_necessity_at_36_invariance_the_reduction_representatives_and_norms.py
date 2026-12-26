"""Lemma 13.4.41 and necessity at 36: sufficiency by symmetry, the sweep at 84, the reduction at 36 by hand, and
norms for the shortest relations (25 December 2026).

Pinned, all exact:
- (a) the reduction at 36: for every sign vector s, sum_k s_k + Pi s * sum_(k<l) (-1)^[k~l] s_k s_l is congruent modulo 3 to
  m + (-1)^m (2m^2 + c), with m the number of minus signs and c the number of sign changes around the hexagon; it
  vanishes exactly for (m, c) = (0, 0), (1, 2), (2, 2), (3, 6), (6, 0), the sixteen stated sign vectors;
- (b) the invariance of closing: F0^T = D F0 D^-1 with D = diag(1, -i), so the trace of the reversed word equals the trace
  of the word; with the exact coordinates of the archive's library, on 2,000 seeded six-tuples at each of the eight levels
  4n, the trace is unchanged by the rotation and by the reversal of the six-tuple, and sigma_u T(m) = +-T(u m) for every
  unit u = 1 (mod 4) tested (u m read modulo 2N);
- (c) the closing pairs at 20, 28, 44, 52 and 68, one representative of each orbit of the dihedral group and the scalings,
  with tail, branch and class sums A(0), ..., A(p - 1), each satisfying the equalities of Theorem 13.4.27 (printed);
- (d) at p = 19: gamma_1 lies in no proper subfield of F_2^9, and gamma_1 gamma_7 gamma_8 (the norm to F_8) differs from 1,
  so gamma_1 has order 511; and for each prime with one orbit up to 61, the maximal divisors D of 2^f - 1 that divide a number
  below 2^f - 1 with at most six binary digits 1 (the order must divide none of them), with the number of binary digits of
  each D, which is the number of factors gamma in gamma_1^D.  (Corrected 25 December 2026, 16:38 UTC: the first version
  printed the binary digits of the cofactors (2^f - 1)/D, which is not the quantity that bounds the work.)
"""
import itertools, random, collections, os, sys, math
import numpy as np
import sympy
from sympy import I, Matrix, simplify, jacobi_symbol

ok = True
PL = range(6)


def E(S):
    return sum(1 for k in PL if k in S and (k + 1) % 6 in S)


# (a)
a_ok = True
zeros = []
for s in itertools.product([1, -1], repeat=6):
    Pis = int(np.prod(s))
    val = sum(s) + Pis * sum((-1 if (l - k) % 6 in (1, 5) else 1) * s[k] * s[l] for k, l in itertools.combinations(PL, 2))
    m = s.count(-1)
    c = sum(1 for k in PL if s[k] != s[(k + 1) % 6])
    a_ok &= (val - (m + (-1) ** m * (2 * m * m + c))) % 3 == 0
    if val % 3 == 0:
        zeros.append((m, c))
a_ok &= sorted(set(zeros)) == [(0, 0), (1, 2), (2, 2), (3, 6), (6, 0)] and len(zeros) == 16
ok &= a_ok
print('(a) the residue at 36 is m + (-1)^m (2m^2 + c) mod 3, zero exactly at (m, c) = (0,0), (1,2), (2,2), (3,6), (6,0), 16 vectors:', a_ok)

# (b)
sx = Matrix([[0, 1], [1, 0]]); sy = Matrix([[0, -I], [I, 0]]); sz = Matrix([[1, 0], [0, -1]])
F0 = (sympy.eye(2) + I * sx + I * sy + I * sz) / 2
D = sympy.diag(1, -I)
b1 = simplify(F0.T - D * F0 * D.inv()) == sympy.zeros(2)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates import coords, units
rng = random.Random(20261225)
b2 = True
for n in (5, 7, 9, 11, 13, 15, 17, 21):
    N = 4 * n
    U = units(N)
    M = np.array([[rng.choice(U) for _ in PL] for _ in range(2000)], dtype=np.int64)
    T0 = coords(M, N)
    Trot = coords(np.roll(M, 1, axis=1), N)
    Trev = coords(M[:, ::-1].copy(), N)
    b2 &= bool(np.array_equal(T0, Trot) and np.array_equal(T0, Trev))
    for u in [v for v in U if v % 4 == 1][:4]:
        Tu = coords(M, N, u=u)
        Tum = coords((u * M) % (2 * N), N)
        same = np.all(Tu == Tum, axis=1) | np.all(Tu == -Tum, axis=1)
        b2 &= bool(np.all(same))
ok &= b1 and b2
print('(b) F0^T = D F0 D^-1 with D = diag(1, -i):', b1, '; rotation and reversal keep T, and sigma_u T(m) = +-T(u m), at the eight levels:', b2)

# (c)
SUBS = np.array(list(itertools.product([0, 1], repeat=6)), dtype=np.int64)
EDGE = np.array([sum(int(x[k]) * int(x[(k + 1) % 6]) for k in PL) for x in SUBS])
ALPHAS = np.array(list(itertools.product([1, -1], repeat=6)), dtype=np.int64)
SG = 1 - 2 * (((ALPHAS < 0).astype(np.int64) @ SUBS.T + EDGE[None, :]) % 2)
TAIL = {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}
TA = [TAIL[(int(a[0] * a[2] * a[4]), int(a[1] * a[3] * a[5]))] for a in ALPHAS]


def member(v, p):
    v %= p
    return v if v <= (p - 1) // 2 else p - v


def sgnH(v, p):
    v %= p
    return 1 if 1 <= v <= (p - 1) // 2 else -1


c_ok = True
NORB = {5: 27, 7: 13, 11: 1, 13: 7, 17: 2}
for p in (5, 7, 11, 13, 17):
    h = (p - 1) // 2
    chi = np.array([0] + [int(jacobi_symbol(x, p)) for x in range(1, p)])
    rat_t = np.array([g in ('I', 'Gc') for g in TA])
    leg_t = np.array([(g == 'Gc' and p % 4 == 1) or (g in ('Ga', 'Gb') and p % 4 == 3) for g in TA])
    closing = {}
    for t in itertools.product(range(1, h + 1), repeat=6):
        tt = np.array(t, dtype=np.int64)
        cc = (int(tt.sum()) - 2 * (SUBS @ tt)) % p
        oh = np.zeros((64, p), dtype=np.int64)
        oh[np.arange(64), cc] = 1
        Mv = SG @ oh
        r = np.all(Mv[:, 1:] == Mv[:, [1]], axis=1) & rat_t
        l = np.all((Mv[:, 1:] - Mv[:, [0]]) == chi[None, 1:] * (Mv[:, [1]] - Mv[:, [0]]), axis=1) & leg_t
        for ai in np.nonzero(r | l)[0]:
            closing[(t, tuple(int(v) for v in ALPHAS[ai]))] = ('rational' if r[ai] else 'character', TA[ai], [int(v) for v in Mv[ai]])

    def images(pair):
        t, d = pair
        out = set()
        for u in range(1, h + 1):
            s = [sgnH(u * v, p) for v in t]
            t2 = tuple(member(u * v, p) for v in t)
            d2 = tuple(d[k] * s[(k - 1) % 6] * s[(k + 1) % 6] for k in PL)
            for rr in range(6):
                for refl in (False, True):
                    idx = [(rr - k) % 6 if refl else (rr + k) % 6 for k in PL]
                    out.add((tuple(t2[i] for i in idx), tuple(d2[i] for i in idx)))
        return out
    seen = set()
    reps = []
    for pair in sorted(closing):
        if pair in seen:
            continue
        orb = images(pair)
        c_ok &= orb <= set(closing)
        seen |= orb
        reps.append((pair, len(orb)))
    c_ok &= len(reps) == NORB[p] and sum(n for _, n in reps) == len(closing)
    print(f'(c) level {4 * p}: {len(reps)} orbits, {len(closing)} closing pairs; one representative of each (classes, sign datum, orbit size, tail, branch, A(0..{p - 1})):')
    for (t, d), n in reps:
        br, tl, A = closing[(t, d)]
        sgn = ''.join('+' if v > 0 else '-' for v in d)
        good = (all(A[r] == A[1] for r in range(1, p)) if br == 'rational' else (A[0] == 0 and all(A[r] == A[1] * chi[r] for r in range(1, p))))
        c_ok &= good
        print(f'      {t} {sgn} {n:3d} {tl:2s} {br:9s} {A}')
ok &= c_ok
print('(c) every representative satisfies the equalities of its branch, and the orbits cover the closing pairs:', c_ok)


# (d)
def pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def red(a, p):
    r = 0
    for i in range(a.bit_length()):
        if (a >> i) & 1:
            r ^= 1 << (i % p)
    return r


def pmod(a, f):
    df = f.bit_length() - 1
    while a and a.bit_length() - 1 >= df:
        a ^= f << (a.bit_length() - 1 - df)
    return a


p = 19
PHI = (1 << p) - 1
zi = lambda e: 1 << (e % p)
gam = lambda t: zi(t) ^ zi(-t)
nrm = red(pmul(red(pmul(gam(1), gam(7)), p), gam(8)), p)
d1 = pmod(nrm ^ 1, PHI) != 0
# gamma_1 in no proper subfield: gamma_1^(2^3) = gamma_8 != gamma_1 (the only proper subfields of F_2^9 are F_2 and F_8)
d2 = pmod(gam(8) ^ gam(1), PHI) != 0 and pmod(gam(1) ^ 1, PHI) != 0 and pmod(gam(1), PHI) != 0
d_ok = d1 and d2
print('(d) at 19: the norm gamma_1 gamma_7 gamma_8 to F_8 differs from 1:', d1, '; gamma_1 lies in neither F_2 nor F_8:', d2)
for p in (19, 23, 29, 37, 47, 53, 59, 61):
    f = 1
    v = 2 % p
    while v not in (1, p - 1):
        v = v * 2 % p
        f += 1
    Mf = (1 << f) - 1
    gs = set()
    for w in range(1, 7):
        for S in itertools.combinations(range(f), w):
            vv = sum(1 << i for i in S)
            g_ = math.gcd(vv, Mf)
            if g_ > 1:
                gs.add(int(g_))
    maximal = sorted(x for x in gs if not any(y != x and y % x == 0 for y in gs))
    print(f'    p = {p}: f = {f}; maximal divisors D of 2^f - 1 that divide a number with at most six binary digits 1: '
          f'{maximal if len(maximal) <= 5 else len(maximal)}; binary digits of each D (the number of factors gamma in gamma_1^D): '
          f'{[bin(x).count("1") for x in maximal]}')
ok &= d_ok
print('ALL HOLD:', ok)
