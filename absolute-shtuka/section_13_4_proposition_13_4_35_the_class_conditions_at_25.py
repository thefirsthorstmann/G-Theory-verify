"""The class conditions at the prime-square level 25, checked against the enumeration (25 December 2026;
Proposition 13.4.35).

Builds on Proposition 13.4.29 and Proposition 13.4.20.  At an odd level N, with eta = -zeta_N^v,
v = (N + 1)/2, the cosine and sine parts are C = +-sum_c K_C(c) zeta_N^(v c) and S = +-i sum_c K_S(c) zeta_N^(v c), where
K_C(c) sums the weights (+-1) of the 32 terms with l odd and s.m = c (mod N), and K_S(c) the weights divided by i (+-1) of
the 32 terms with l even.  At N = 25 = 5^2 the rational relations among the 25th roots of unity are spanned by the sums
over the cosets of the subgroup {0, 5, 10, 15, 20}, and multiplication by v permutes those cosets.  So

    C = 0  exactly when K_C(c) = K_C(c + 5) for every c,     S = 0  exactly when K_S(c) = K_S(c + 5) for every c.

These are the class conditions at 25.  The first is impossible because sum_c K_C(c) = +-16 and 5 does not divide 16
(the proof of Proposition 13.4.29).  By Proposition 13.4.20 (its proof holds at every level), a six-tuple closes at 25
exactly when T(77 m) = +-T(m): 77 = 2 (mod 25) and 77 = 1 (mod 4), and 2 generates the units modulo 25, so sigma_77
generates the automorphisms that fix i.

The normalization m_1 = 1 is a choice (alternative: all 20^6 = 64,000,000 six-tuples).  It is exact: for u = 1 (mod 4)
prime to 25, u e_b(m) = N ipow_b + 2 s_b.(u m) (mod 4N), so sigma_u T(m) = T(u m), and the same for C and S; every unit
modulo 25 is u modulo 25 for some u = 1 (mod 4); so C(m) = 0, S(m) = 0 and closing are unchanged by m -> u m.  Here u m is
taken modulo 2N = 50, since eta has order 50; reducing a momentum modulo 25 adds 25 to it, and E(m + 25) = -E(m), so T, C
and S change by one common sign, which leaves C = 0, S = 0 and kappa unchanged.

Pinned, all exact (integer class sums; coordinates in Z[zeta_100] through the function reduction_matrix
of section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py):
- sigma_u T(m) = T(u m), sigma_u C(m) = C(u m), sigma_u S(m) = S(u m), with u m modulo 50, on 2,000 seeded six-tuples
  for u = 13, 17, 29, 77, and the reduction of u m modulo 25 changes T, C and S by one common sign;
- the fast coordinates of this program equal those of the function coords of section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py on the first 20,000
  six-tuples, for C, S, T and sigma_77 T;
- on all 3,200,000 six-tuples with m_1 = 1: sum_c K_C(c) = +-16; K_C is never constant on the cosets and C != 0;
- S = 0 by coordinates exactly when K_S is constant on the cosets (agreement on every six-tuple; the count is printed);
- no six-tuple closes (T(77 m) = +-T(m) nowhere), as the archive's three programs record at 25: 3,200,000 words with
  m_1 = 1, closing 0 (outputs/appendix_a_2_second_program_every_word_to_30_the_first_momentum_and_the_conjugates.out.txt,
  line 42; data/levels_3_to_84/level_025.json).
"""
import itertools, random, time
import numpy as np
from section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates import coords, reduction_matrix, SGN, IPOW, ELL

N, K = 25, 100
R = reduction_matrix(K)
UN = [m for m in range(1, N) if m % 5]
ODD = np.nonzero(ELL % 2 == 1)[0]
EVEN = np.nonzero(ELL % 2 == 0)[0]
W = np.array([[1, 0, -1, 0][int(IPOW[c] % 4)] for c in range(64)], dtype=np.int64)       # real part of i^ipow
WI = np.array([[0, 1, 0, -1][int(IPOW[c] % 4)] for c in range(64)], dtype=np.int64)      # imaginary part
ok = True
t0 = time.time()
# the weights: real +-1 exactly for l odd, imaginary +-1 exactly for l even
good = bool(np.all(np.abs(W[ODD]) == 1) and np.all(WI[ODD] == 0) and np.all(W[EVEN] == 0) and np.all(np.abs(WI[EVEN]) == 1))
ok &= good
print('weights: +-1 for l odd, +-i for l even:', good, '; sum of the l-odd weights:', int(W[ODD].sum()))


def fast(M, u=1, part='T'):
    B = M.shape[0]
    E = (N * IPOW[None, :] + 2 * (M @ SGN.T)) % K
    E = (u * E) % K
    cols = {'T': np.arange(64), 'C': ODD, 'S': EVEN}[part]
    idx = (np.arange(B)[:, None] * K + E[:, cols]).ravel()
    counts = np.bincount(idx, minlength=B * K).reshape(B, K)
    return counts @ R


def classes(M):
    B = M.shape[0]
    c = (M @ SGN.T) % N                                                                     # s.m modulo 25
    kc = np.zeros((B, N), dtype=np.int64)
    ks = np.zeros((B, N), dtype=np.int64)
    rows = np.repeat(np.arange(B), len(ODD))
    np.add.at(kc, (rows, c[:, ODD].ravel()), np.tile(W[ODD], B))
    rows = np.repeat(np.arange(B), len(EVEN))
    np.add.at(ks, (rows, c[:, EVEN].ravel()), np.tile(WI[EVEN], B))
    return kc, ks


def coset_constant(k):
    r = k.reshape(k.shape[0], 5, 5)                                                         # r[:, j, a] = k[5 j + a]
    return np.all(r == r[:, :1, :], axis=(1, 2))


# the Galois normalization, on a seeded sample
rng = random.Random(20261225)
S0 = np.array([[rng.choice(UN) for _ in range(6)] for _ in range(2000)], dtype=np.int64)
gal = True
red = True
for u in (13, 17, 29, 77):
    X50 = {}
    for part in ('T', 'C', 'S'):
        X50[part] = coords((u * S0) % (2 * N), N, part=part)
        gal &= bool(np.array_equal(coords(S0, N, u=u, part=part), X50[part]))
    sign = 1 - 2 * ((((u * S0) % (2 * N)) >= N).sum(axis=1) % 2)                      # one sign per added 25
    for part in ('T', 'C', 'S'):
        red &= bool(np.array_equal(coords((u * S0) % N, N, part=part), sign[:, None] * X50[part]))
ok &= gal and red
print('sigma_u X(m) = X(u m mod 50) for u = 13, 17, 29, 77 and X = T, C, S on 2,000 seeded six-tuples:', gal)
print('reducing u m modulo 25 changes T, C and S by the common sign (-1)^(number of momenta reduced):', red)

tot = 0; czero = 0; kc_const = 0; szero = 0; ks_const = 0; disagree = 0; closing = 0; sum16 = True
first = True
tuples = itertools.product(UN, repeat=5)
while True:
    chunk = list(itertools.islice(tuples, 20000))
    if not chunk:
        break
    M = np.array([(1,) + t for t in chunk], dtype=np.int64)
    Cc, Sc, Tc, T77 = fast(M, part='C'), fast(M, part='S'), fast(M, part='T'), fast(M, u=77, part='T')
    if first:
        same = all(np.array_equal(a, b) for a, b in ((Cc, coords(M, N, part='C')), (Sc, coords(M, N, part='S')),
                                                     (Tc, coords(M, N, part='T')), (T77, coords(M, N, u=77, part='T'))))
        ok &= same
        print('fast coordinates equal those of coords in section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py on the first 20,000 six-tuples (C, S, T, sigma_77 T):', same)
        first = False
    kc, ks = classes(M)
    sum16 &= bool(np.all(np.abs(kc.sum(axis=1)) == 16))
    cz = np.all(Cc == 0, axis=1); sz = np.all(Sc == 0, axis=1)
    kcc = coset_constant(kc); ksc = coset_constant(ks)
    czero += int(cz.sum()); kc_const += int(kcc.sum()); szero += int(sz.sum()); ks_const += int(ksc.sum())
    disagree += int(np.sum(cz != kcc)) + int(np.sum(sz != ksc))
    cl = np.all(T77 == Tc, axis=1) | np.all(T77 == -Tc, axis=1)
    closing += int(cl.sum())
    tot += len(chunk)
print('six-tuples with m_1 = 1:', tot)
print('sum_c K_C(c) = +-16 on every six-tuple:', sum16)
print('C = 0 by coordinates:', czero, '; K_C constant on the cosets:', kc_const)
print('S = 0 by coordinates:', szero, '; K_S constant on the cosets:', ks_const)
print('six-tuples where a class condition and the coordinates disagree:', disagree)
print('closing (T(77 m) = +-T(m)):', closing, '; the archive records 3,200,000 words with m_1 = 1 and 0 closing')
ok &= tot == 3200000 and sum16 and czero == 0 and kc_const == 0 and disagree == 0 and closing == 0 and szero == ks_const
print('seconds: %.0f' % (time.time() - t0))
print('ALL HOLD:', ok)
