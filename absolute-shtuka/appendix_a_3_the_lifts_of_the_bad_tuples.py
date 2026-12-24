#!/usr/bin/env python3
"""Checks Theorem A.3.19 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

The statement. For p in {23, 29, 31} and M one of the seventeen levels of Theorem 7.9, no six-tuple closes at pM in case
(c) at p (Theorem A.3.19). By Lemma A.3.18 and Lemma A.3.4(iii) this is a finite computation over the 51 pairs (p, M): a
six-tuple m at pM corresponds to a pair of six-tuples mu modulo p and m' modulo M (Lemma A.3.18(iii)), and it closes in
case (c) exactly when m' closes at M and every nonzero class sum A_c, the sum of the terms zeta_4M^(f(s)) of m' over the
sign vectors s with s.mu = c (mod p), vanishes; this needs mu bad (Definition A.3.3). The 51 pairs hold 4,926,566,400
pairs of a bad mu and one representative of each orbit of closing six-tuples under Lemma A.3.18(ii), and none passes the
first embedding. The program also recovers the 6,144, 7,680 and 2,304 case-(c) six-tuples at 60 (p = 3), 60 (p = 5) and
84 (p = 7) of Remark A.3.21, and finds no lift at (p, M) = (3, 4), (5, 4), (7, 4), (11, 4), (13, 4), (17, 4) and (3,
28).

The method. Convention: the letter E_z(m) = diag(zeta_2N^(-m), zeta_2N^m) and the frame F0 of the text. Sign vectors s
in {+-1}^6 are indexed by b = 0..63, s_(j+1) = -1 exactly when bit j of b is set. Lemma A.1.1: T_N(m) = sum over s of
zeta_4N^(e_s), e_s = 2 s.m + N k(s) mod 4N, k(s) = P(s) - 1 + 2 C(s) mod 4. Exact arithmetic only: integer vectors in
Z[x]/Phi_n (numpy int64 with explicit overflow bounds, or Python integers), and images modulo primes ell = 1 mod 4M in
the compiled kernel appendix_a_3_the_lifts_of_the_bad_tuples_kernel.c (exact by the argument in its opening comment),
which this program runs from its own folder under the name appendix_a_3_the_lifts_of_the_bad_tuples_kernel (compile it
first; the compile line is in the kernel's opening comment).

The program prepares the inputs of the kernel, runs it, and checks its results. Its parts, named on the command line: -
lists: the closing six-tuples at 3, 4, 6, 7, 8, 9, 12, 14, 16 and 18 by a fresh exact enumeration of every unit
six-tuple, compared with the counts and the values of kappa of Table A.1 (none at 16), with Lemma A.1.1 compared with
the matrix product on 60 seeded six-tuples at each level, and the lists compared with the stored lists of two earlier
enumerations; it writes the fresh lists, which the part lifts reads. - closure: every closing list used is closed under
the units u = 1 (mod 4) and the cyclic shift (Lemma A.3.18(ii)). - bad: the bad mu with mu_1 = 1 modulo 3, 5, 7, 23, 29
and 31 by the kernel's badlist mode, compared with Table A.2 and with the table of bad normal forms. - classes: the
case-(c) six-tuples at 12, 20, 28, 44, 52, 68 and 84 and at 60, decided at the level N itself on the stored lists
(Remark A.3.21: 6,144 at 60 for p = 3, 7,680 at 60 for p = 5, 2,304 at 84 for p = 7, none elsewhere). - lifts: the
kernel at the positive controls (3, 20), (5, 12) and (7, 12), whose accepted pairs are expanded and compared with the
six-tuples found by the part classes; at the negative controls (3, 4), (5, 4), (7, 4), (11, 4), (13, 4), (17, 4) and (3,
28); and at the 51 pairs (p, M), p in {23, 29, 31}. Every accepted pair is re-verified exactly in Z[x]/Phi_4M. The words
controls, negative and pairs run one of these three alone. - valuations: the valuations at the prime above 2 of
Z[zeta_4N] at the powers of 2 from 8 to 128, the computation in the proof of Lemma A.3.12, with v(T^2) = 48 on 200
seeded six-tuples at 32, 64 and 128.

Usage: python3 appendix_a_3_the_lifts_of_the_bad_tuples.py PART [PART ...], for example python3
appendix_a_3_the_lifts_of_the_bad_tuples.py lists closure bad classes lifts valuations. Each part prints its lines and a
verdict PASS or FAIL and writes them to a file beside the program whose name begins with appendix_a_3_lifts_output_; the
lists, the representatives, the case-(c) six-tuples, the accepted pairs and a table of the runs are written beside it
too. It reads the stored lists and the table of bad tuples from data/. The exit status is 0 unless a part stops on an
error; the verdicts are printed. Runtime about 8 minutes for all parts in order, of which the 51 pairs take about 5.
"""
import sys, os, time, random, subprocess, itertools
from math import gcd
import numpy as np
import sympy

HERE = os.path.dirname(os.path.abspath(__file__))
ENGA = os.path.join(HERE, "data", "appendix_a_3_closing_six_tuples_by_a_meet_in_the_middle_enumeration")
LIBA = os.path.join(HERE, "data", "appendix_a_3_closing_six_tuples_by_an_exact_matrix_library")
TABLES = os.path.join(HERE, "data", "appendix_a_3_the_bad_tuples_modulo_p")
LISTS = os.path.join(HERE, "appendix_a_3_lifts_lists")
REPS = os.path.join(HERE, "appendix_a_3_lifts_representatives")
KERNEL = os.path.join(HERE, "appendix_a_3_the_lifts_of_the_bad_tuples_kernel")

SIGNS = np.array([[-1 if (b >> j) & 1 else 1 for j in range(6)] for b in range(64)], dtype=np.int64)


def kvec():
    out = []
    for b in range(64):
        s = SIGNS[b]
        P = int((s == 1).sum())
        C = sum(1 for j in range(6) if s[j - 1] == 1 and s[j] == 1)  # cyclic: s[-1] = s_6
        out.append((P - 1 + 2 * C) % 4)
    return np.array(out, dtype=np.int64)


KV = kvec()


def phi(n):
    return int(sympy.totient(n))


_RED = {}


def red_matrix(n):
    """Row k: the coefficients of x^k modulo Phi_n, k = 0..n-1, in the basis 1, x, ..., x^(d-1)."""
    if n in _RED:
        return _RED[n]
    x = sympy.symbols("x")
    cf = sympy.Poly(sympy.cyclotomic_poly(n, x), x).all_coeffs()[::-1]  # low to high, monic
    d = len(cf) - 1
    cf = [int(c) for c in cf]
    rows = []
    v = [0] * d
    v[0] = 1
    for k in range(n):
        rows.append(list(v))
        top = v[d - 1]
        v = [0] + v[: d - 1]
        if top:
            for i in range(d):
                v[i] -= top * cf[i]
    mx = max(abs(c) for r in rows for c in r)
    assert mx * 4096 * 64 < 2 ** 62, "overflow bound"
    R = np.array(rows, dtype=np.int64)
    _RED[n] = (R, d)
    return R, d


def exps(tuples, N):
    """tuples: (T x 6) int array of momenta; returns (T x 64) exponents e_s mod 4N."""
    dots = tuples.astype(np.int64) @ SIGNS.T
    return (2 * dots + N * KV[None, :]) % (4 * N)


def counts_from_exps(E, n):
    T = E.shape[0]
    cnt = np.zeros((T, n), dtype=np.int64)
    rows = np.repeat(np.arange(T), 64)
    np.add.at(cnt, (rows, E.ravel()), 1)
    return cnt


def cyc_square(cnt):
    T, n = cnt.shape
    out = np.zeros_like(cnt)
    for d in range(n):
        col = cnt[:, d:d + 1]
        if not col.any():
            continue
        out += col * np.roll(cnt, d, axis=1)
    return out


def units(n):
    return [a for a in range(1, n) if gcd(a, n) == 1] if n > 1 else [0]


def all_unit_tuples(M):
    U = units(M)
    return np.array(list(itertools.product(U, repeat=6)), dtype=np.int64)


def closing_by_enumeration(M):
    """Every unit six-tuple at level M; returns (tuples, kappa, Tred) for the closing ones, exactly."""
    n = 4 * M
    R, d = red_matrix(n)
    tup = all_unit_tuples(M)
    keep_t, keep_k, keep_T = [], [], []
    for a in range(0, len(tup), 20000):
        ch = tup[a:a + 20000]
        E = exps(ch, M)
        cnt = counts_from_exps(E, n)
        Tred = cnt @ R
        sq = cyc_square(cnt)
        red2 = sq @ R
        ok = ~(red2[:, 1:] != 0).any(axis=1)
        keep_t.append(ch[ok])
        keep_k.append(red2[ok, 0])
        keep_T.append(Tred[ok])
    return np.concatenate(keep_t), np.concatenate(keep_k), np.concatenate(keep_T), len(tup)


def poly_matrix_T(m, N):
    """8 tr W_N(m) by the matrix product, in Z[Z/4N] as a dict exponent -> coefficient (x = zeta_4N)."""
    n = 4 * N

    def mul(A, B):
        C = [[{}, {}], [{}, {}]]
        for i in range(2):
            for j in range(2):
                acc = {}
                for k in range(2):
                    for e1, c1 in A[i][k].items():
                        for e2, c2 in B[k][j].items():
                            e = (e1 + e2) % n
                            acc[e] = acc.get(e, 0) + c1 * c2
                C[i][j] = {e: c for e, c in acc.items() if c}
        return C

    def letter(mj):
        # (1/2)(1+i) * [[eta^-m, eta^m], [i eta^-m, -i eta^m]], the scalar handled at the end
        return [[{(-2 * mj) % n: 1}, {(2 * mj) % n: 1}],
                [{(N - 2 * mj) % n: 1}, {(3 * N + 2 * mj) % n: 1}]]

    W = letter(m[0])
    for mj in m[1:]:
        W = mul(W, letter(mj))
    tr = {}
    for D in (W[0][0], W[1][1]):
        for e, c in D.items():
            tr[e] = tr.get(e, 0) + c
    # 8 * ((1+i)/2)^6 = 8 * (-i/8) = -i = x^(3N)
    return {(e + 3 * N) % n: c for e, c in tr.items() if c}


def dict_to_red(D, n):
    R, d = red_matrix(n)
    v = np.zeros(d, dtype=np.int64)
    for e, c in D.items():
        v += c * R[e]
    return v


def read_list(path):
    tups, kap = [], []
    with open(path) as f:
        for line in f:
            w = line.split()
            if not w:
                continue
            tups.append(tuple(int(x) for x in w[:6]))
            kap.append(int(w[7]) if len(w) > 7 and w[6] == "kappa" else None)
    return tups, kap


def enga_list(N):
    return read_list(os.path.join(ENGA, "closing_tuples_at_level_%03d.txt" % N))


def liba_list(N):
    return read_list(os.path.join(LIBA, "closing_tuples_at_level_%03d.txt" % N))


def fresh_list(M):
    return read_list(os.path.join(LISTS, "closing_at_level_%03d_fresh.txt" % M))


FRESH_LEVELS = [3, 4, 6, 7, 8, 9, 12, 14, 18]
ENGA_LEVELS = [20, 28, 36, 44, 52, 60, 68, 84]
ALL_M = [3, 4, 6, 7, 8, 9, 12, 14, 18, 20, 28, 36, 44, 52, 60, 68, 84]


def closing_list_M(M):
    """The closing list used at level M: the fresh enumeration at small M, the stored enumeration's above."""
    if M in FRESH_LEVELS:
        return fresh_list(M)
    return enga_list(M)


def emit(fh, s):
    print(s)
    fh.write(s + "\n")
    fh.flush()


# ---------------------------------------------------------------- the closing lists
def part_I1():
    os.makedirs(LISTS, exist_ok=True)
    out = open(os.path.join(HERE, "appendix_a_3_lifts_output_lists.txt"), "w")
    emit(out, "Table A.1 at the small levels: fresh exact enumeration (T and T^2 in Z[x]/Phi_4M, every unit six-tuple), started %s" % time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    expect_count = {3: 32, 4: 64, 6: 32, 7: 48, 8: 1280, 9: 48, 12: 4096, 14: 48, 18: 48, 16: 0}
    expect_kappa = {3: {25, 121}, 4: {0, 256}, 6: {25, 121}, 7: {25}, 8: {8, 72, 200}, 9: {1},
                    12: {1, 3, 9, 25, 27, 75, 81, 121, 147, 169, 225, 243}, 14: {25}, 18: {1}, 16: set()}
    allpass = True
    sets = {}
    rng = random.Random(20261219)
    for M in [3, 4, 6, 7, 8, 9, 12, 14, 16, 18]:
        t0 = time.time()
        tup, kap, Tred, total = closing_by_enumeration(M)
        S = {tuple(int(x) for x in t): int(k) for t, k in zip(tup, kap)}
        sets[M] = S
        ks = set(S.values())
        ok = (len(S) == expect_count[M]) and (ks == expect_kappa[M])
        line = "  level %d: unit tuples %d, closing %d, kappa %s, expected %d %s: %s (%.1f s)" % (
            M, total, len(S), sorted(ks), expect_count[M], sorted(expect_kappa[M]), "PASS" if ok else "FAIL", time.time() - t0)
        emit(out, line)
        allpass &= ok
        if M == 8:
            zero = int((~(Tred != 0).any(axis=1)).sum())
            whole = int((~(Tred[:, 1:] != 0).any(axis=1)).sum())
            ok8 = zero == 0 and whole == 0
            emit(out, "  level 8: closing words with T = 0: %d; with T a whole number: %d: %s" % (zero, whole, "PASS" if ok8 else "FAIL"))
            allpass &= ok8
        if M != 16:
            with open(os.path.join(LISTS, "closing_at_level_%03d_fresh.txt" % M), "w") as f:
                for t in sorted(S):
                    f.write("%s kappa %d\n" % (" ".join(map(str, t)), S[t]))
        # Lemma A.1.1 against the matrix product, 60 seeded unit tuples at this level
        n = 4 * M
        U = units(M)
        bad1 = 0
        for _ in range(60):
            m = [rng.choice(U) for _ in range(6)]
            v1 = dict_to_red(poly_matrix_T(m, M), n)
            E = exps(np.array([m]), M)[0]
            R, d = red_matrix(n)
            v2 = R[E].sum(axis=0)
            if not np.array_equal(v1, v2):
                bad1 += 1
        emit(out, "  level %d: Lemma A.1.1 (64-term form) equals the matrix product on 60 seeded tuples: failures %d: %s" % (M, bad1, "PASS" if bad1 == 0 else "FAIL"))
        allpass &= bad1 == 0
    # comparisons as sets
    def as_dict(lst):
        t, k = lst
        return dict(zip(t, k))
    for M in [7, 9, 12]:
        A = as_dict(enga_list(M))
        ok = A == sets[M]
        emit(out, "  level %d: fresh list equals the list of the meet-in-the-middle enumeration (tuples and kappa): %s" % (M, "PASS" if ok else "FAIL"))
        allpass &= ok
    for M in [7, 9, 12, 14, 18]:
        B = as_dict(liba_list(M))
        ok = B == sets[M]
        emit(out, "  level %d: fresh list equals the list of the exact matrix library (tuples and kappa): %s" % (M, "PASS" if ok else "FAIL"))
        allpass &= ok
    for M in [20, 28]:
        A = as_dict(enga_list(M))
        B = as_dict(liba_list(M))
        ok = A == B
        emit(out, "  level %d: the list of the meet-in-the-middle enumeration equals the list of the exact matrix library (%d words): %s" % (M, len(A), "PASS" if ok else "FAIL"))
        allpass &= ok
    emit(out, "Table A.1 at the small levels, verdict: %s" % ("PASS" if allpass else "FAIL"))
    out.close()


# ---------------------------------------------------------------- symmetries
def U_image(M):
    """The image modulo M of the units u = 1 mod 4 modulo 4M."""
    return sorted({u % M for u in range(1, 4 * M) if gcd(u, 4 * M) == 1 and u % 4 == 1})


def rot(t, k=1):
    k %= 6
    return tuple(t[k:]) + tuple(t[:k])


def act(t, u, k, M):
    r = rot(t, k)
    return tuple((u * x) % M for x in r)


def part_I2():
    out = open(os.path.join(HERE, "appendix_a_3_lifts_output_closure.txt"), "w")
    emit(out, "Lemma A.3.18(ii): closure of the closing lists under the units u = 1 (mod 4) and the cyclic shift")
    allpass = True
    for M in ALL_M:
        tups, _ = closing_list_M(M)
        S = set(tups)
        U = U_image(M)
        ok = all({act(t, u, 0, M) for t in S} == S for u in U) and ({rot(t) for t in S} == S)
        emit(out, "  level %d: %d words, |U image| %d: closed: %s" % (M, len(S), len(U), "PASS" if ok else "FAIL"))
        allpass &= ok
    emit(out, "Lemma A.3.18(ii), verdict: %s" % ("PASS" if allpass else "FAIL"))
    out.close()


def reps_for(M):
    tups, kap = closing_list_M(M)
    S = set(tups)
    U = U_image(M)
    seen = set()
    reps = []
    for t in sorted(S):
        if t in seen:
            continue
        orb = {act(t, u, k, M) for u in U for k in range(6)}
        assert orb <= S
        seen |= orb
        reps.append(min(orb))
    return reps, dict(zip(tups, kap))


def write_reps(M):
    os.makedirs(REPS, exist_ok=True)
    reps, kd = reps_for(M)
    path = os.path.join(REPS, "reps_level_%03d.txt" % M)
    n = 4 * M
    E = exps(np.array(reps, dtype=np.int64), M) if reps else np.zeros((0, 64), dtype=np.int64)
    with open(path, "w") as f:
        f.write("%d\n" % len(reps))
        for row in E:
            assert row.min() >= 0 and row.max() < n
            f.write(" ".join(str(int(x)) for x in row) + "\n")
    return path, reps, kd


def pick_ell(n):
    ell = (10 ** 6 // n + 1) * n + 1
    while not sympy.isprime(ell):
        ell += n
    for a in range(2, 1000):
        g = pow(a, (ell - 1) // n, ell)
        if all(pow(g, n // q, ell) != 1 for q in sympy.primefactors(n)):
            return ell, g
    raise RuntimeError("no g")


# ---------------------------------------------------------------- the bad tuples
def normalize(mu, p):
    return tuple([1] + sorted(min(x % p, p - x % p) for x in mu[1:]))


def part_I3():
    out = open(os.path.join(HERE, "appendix_a_3_lifts_output_bad_tuples.txt"), "w")
    emit(out, "Table A.2: bad mu (mu_1 = 1) by the kernel's badlist mode, against the table of bad tuples")
    expect = {3: (32, 1), 5: (1024, 6), 7: (7744, 20), 23: (1236480, 447), 29: (264960, 79), 31: (57600, 17)}
    allpass = True
    for p in [3, 5, 7, 23, 29, 31]:
        t0 = time.time()
        r = subprocess.run([KERNEL, "badlist", str(p)], capture_output=True, text=True)
        lines = r.stdout.strip().split("\n")
        tail = lines[-1].split()
        nbad = int(tail[-1])
        mus = [tuple(int(x) for x in L.split()) for L in lines[:-1]]
        assert len(mus) == nbad and all(m[0] == 1 for m in mus)
        norm = {normalize(m, p) for m in mus}
        tab = set()
        with open(os.path.join(TABLES, "bad_mod_%d.txt" % p)) as f:
            for L in f:
                w = L.split()
                if w:
                    tab.add(tuple(int(x) for x in w[:6]))
        ok = (nbad == expect[p][0]) and (len(tab) == expect[p][1]) and (norm == tab) and r.returncode == 0
        emit(out, "  p %d: bad with mu_1 = 1: %d (expected %d); normalized set %d, table %d (expected %d), equal: %s; exit %d: %s (%.1f s)" % (
            p, nbad, expect[p][0], len(norm), len(tab), expect[p][1], norm == tab, r.returncode, "PASS" if ok else "FAIL", time.time() - t0))
        allpass &= ok
    emit(out, "Table A.2, verdict: %s" % ("PASS" if allpass else "FAIL"))
    out.close()


# ---------------------------------------------------------------- the case-(c) six-tuples at the level N
def case_c_words(N, p):
    """Words of the stored list at N whose nonzero class sums (classes s.m mod p) all vanish in Z[x]/Phi_4N."""
    tups, kap = enga_list(N)
    n = 4 * N
    R, d = red_matrix(n)
    arr = np.array(tups, dtype=np.int64)
    found = []
    for a in range(0, len(arr), 1000):
        ch = arr[a:a + 1000]
        E = exps(ch, N)
        cls = (ch @ SIGNS.T) % p
        Z = R[E]  # (T x 64 x d)
        allzero = np.ones(len(ch), dtype=bool)
        for c in range(1, p):
            mask = (cls == c)
            sums = (Z * mask[:, :, None]).sum(axis=1)
            allzero &= ~(sums != 0).any(axis=1)
        for i in np.nonzero(allzero)[0]:
            found.append((tuple(int(x) for x in ch[i]), kap[a + i]))
    return found


C0_EXPECT = {(12, 3): 0, (20, 5): 0, (28, 7): 0, (44, 11): 0, (52, 13): 0, (68, 17): 0, (84, 3): 0,
             (60, 3): 6144, (60, 5): 7680, (84, 7): 2304}


def part_C0():
    out = open(os.path.join(HERE, "appendix_a_3_lifts_output_classes.txt"), "w")
    emit(out, "Remark A.3.21: classification at the level N on the stored lists, nonzero class sums in Z[x]/Phi_4N")
    allpass = True
    for (N, p), exp in sorted(C0_EXPECT.items()):
        t0 = time.time()
        found = case_c_words(N, p)
        ok = len(found) == exp
        emit(out, "  level %d, p %d: case (c) words %d (expected %d): %s (%.1f s)" % (N, p, len(found), exp, "PASS" if ok else "FAIL", time.time() - t0))
        allpass &= ok
        if found:
            with open(os.path.join(HERE, "appendix_a_3_lifts_case_c_words_level_%03d_p_%d.txt" % (N, p)), "w") as f:
                for t, k in sorted(found):
                    f.write("%s kappa %d\n" % (" ".join(map(str, t)), k))
    emit(out, "Remark A.3.21, verdict: %s" % ("PASS" if allpass else "FAIL"))
    out.close()


# ---------------------------------------------------------------- the lifts
def verify_pair_exact(p, M, rep, mu):
    """Exact re-verification in Z[x]/Phi_4M of one accepted pair."""
    n = 4 * M
    R, d = red_matrix(n)
    E = exps(np.array([rep]), M)[0]
    cls = (np.array(mu, dtype=np.int64) @ SIGNS.T) % p
    for c in range(1, p):
        idx = np.nonzero(cls == c)[0]
        if len(idx) == 1:
            return False
        if len(idx) and R[E[idx]].sum(axis=0).any():
            return False
    return True


def expand(p, M, acc_pairs):
    """All words at N = pM in the orbits of the accepted pairs under (i), (ii), (iii), via the bijection."""
    N = p * M
    U = U_image(M)
    Minv = pow(M, -1, p)
    words = set()

    def crt(x_p, x_M):
        # the residue modulo N that is x_p modulo p and x_M modulo M
        t = ((x_p - x_M) * Minv) % p
        return (x_M + M * t) % N

    for rep, mu in acc_pairs:
        for k in range(6):
            mur = rot(mu, k)
            for u in U:
                mp = act(rep, u, k, M)
                for a in range(1, p):
                    mua = tuple((a * x) % p for x in mur)
                    w = tuple(crt(mua[j], (p * mp[j]) % M) for j in range(6))
                    assert all(w[j] % p == mua[j] and w[j] % M == (p * mp[j]) % M for j in range(6))
                    words.add(w)
    return words


ENGINE_A_DONE = [69, 87, 92, 93, 116, 124, 138, 161, 174, 184, 186, 203, 207, 217, 232, 248, 261, 276, 279, 348, 372]


def engine_a_status(N):
    """Read the stored enumeration's result for level N: from level_NNN.json or the scan log."""
    js = os.path.join(ENGA, "level_%03d.json" % N)
    if os.path.exists(js):
        import json
        with open(js) as f:
            d = json.load(f)
        return "closing %s (level_%03d.json)" % (d.get("closing"), N)
    log = os.path.join(ENGA, "scan_121_420.log")
    with open(log) as f:
        for i, L in enumerate(f, 1):
            w = L.split()
            if len(w) > 1 and w[0] == "N" and w[1] == str(N):
                return "%s (scan_121_420.log line %d)" % (L.split("|")[1].strip().split(",")[0], i)
    return "not finished"


def run_kernel(p, M, out, tab):
    path, reps, kd = write_reps(M)
    n = 4 * M
    ell, g = pick_ell(n)
    t0 = time.time()
    r = subprocess.run([KERNEL, str(p), str(M), str(ell), str(g), path], capture_output=True, text=True)
    dt = time.time() - t0
    acc = []
    summ = None
    for L in r.stdout.split("\n"):
        w = L.split()
        if not w:
            continue
        if w[0] == "A":
            acc.append((reps[int(w[1])], tuple(int(x) for x in w[2:8])))
        elif w[0] == "SUMMARY":
            summ = dict(zip(w[1::2], w[2::2]))
    if r.returncode != 0 or summ is None:
        emit(out, "  KERNEL FAILURE p %d M %d exit %d stderr %s" % (p, M, r.returncode, r.stderr.strip()))
        return None
    exact_ok = all(verify_pair_exact(p, M, rep, mu) for rep, mu in acc)
    line = "  p %d M %d pM %d: ell %d g %d reps %s bad %s pairs %s survivors(emb 1) %s accepted %s, exact re-verification %s, exit %d, %.1f s" % (
        p, M, p * M, ell, g, summ["R"], summ["bad"], summ["pairs"], summ["survivors_embedding1"], summ["accepted"],
        "all hold" if exact_ok else "FAILED", r.returncode, dt)
    emit(out, line)
    tab.append((p, M, p * M, int(summ["R"]), int(summ["bad"]), int(summ["pairs"]), int(summ["accepted"]), dt))
    if acc:
        with open(os.path.join(HERE, "appendix_a_3_lifts_accepted_pairs_p_%d_M_%d.txt" % (p, M)), "w") as f:
            for rep, mu in acc:
                f.write("rep %s mu %s\n" % (" ".join(map(str, rep)), " ".join(map(str, mu))))
    return acc, exact_ok, kd


def part_RUN(only=None):
    out = open(os.path.join(HERE, "appendix_a_3_lifts_output_lifts.txt"), "a")
    emit(out, "Theorem A.3.19, run started %s" % time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    tab = []
    verdict = {}
    # positive controls
    if only in (None, "controls"):
        cpass = True
        for (p, M, N) in [(3, 20, 60), (5, 12, 60), (7, 12, 84)]:
            res = run_kernel(p, M, out, tab)
            if res is None:
                cpass = False
                continue
            acc, exact_ok, kd = res
            words = expand(p, M, acc)
            c0 = {}
            with open(os.path.join(HERE, "appendix_a_3_lifts_case_c_words_level_%03d_p_%d.txt" % (N, p))) as f:
                for L in f:
                    w = L.split()
                    c0[tuple(int(x) for x in w[:6])] = int(w[7])
            v0 = pow(p, -1, 4 * M)
            kap_ok = all(c0[w] == kd[tuple((v0 * x) % M for x in w)] for w in words if w in c0)
            ok = exact_ok and words == set(c0) and kap_ok
            emit(out, "  Theorem A.3.19, control (p %d, M %d): expanded lifts %d, case-(c) words at %d by the classification %d, equal as sets %s, kappa_N = kappa_M(m') on all %s: %s" % (
                p, M, len(words), N, len(c0), words == set(c0), kap_ok, "PASS" if ok else "FAIL"))
            cpass &= ok
        verdict["controls"] = cpass
        emit(out, "Theorem A.3.19, positive controls, verdict: %s" % ("PASS" if cpass else "FAIL"))
    if only in (None, "negative"):
        npass = True
        for (p, M) in [(3, 4), (5, 4), (7, 4), (11, 4), (13, 4), (17, 4), (3, 28)]:
            res = run_kernel(p, M, out, tab)
            ok = res is not None and len(res[0]) == 0
            npass &= ok
            emit(out, "  Theorem A.3.19, negative control (p %d, M %d): accepted %s: %s" % (p, M, "none" if ok else "SOME", "PASS" if ok else "FAIL"))
        verdict["negative controls"] = npass
        emit(out, "Theorem A.3.19, negative controls, verdict: %s" % ("PASS" if npass else "FAIL"))
    if only in (None, "pairs"):
        pairs = sorted([(p * M, p, M) for p in (23, 29, 31) for M in ALL_M])
        lpass = True
        hpass = True
        negpass = True
        found_any = []
        for (N, p, M) in pairs:
            res = run_kernel(p, M, out, tab)
            if res is None:
                lpass = False
                continue
            acc, exact_ok, kd = res
            st = engine_a_status(N)
            emit(out, "    the stored enumeration at %d: %s" % (N, st))
            if acc:
                words = expand(p, M, acc)
                emit(out, "    FOUND: %d accepted pairs, %d words at %d (exact re-verification %s)" % (len(acc), len(words), N, exact_ok))
                found_any.append((p, M, N, len(acc), len(words)))
                lpass = False
                if st.startswith("closing 0"):
                    negpass = False
                if M in (4, 8):
                    hpass = False
        verdict["M = 4 and 8"] = hpass
        verdict["the stored enumeration's finished levels"] = negpass
        verdict["the 51 pairs"] = lpass
        emit(out, "Theorem A.3.19 at M = 4 and 8 (no lift), verdict: %s" % ("PASS" if hpass else "FAIL"))
        emit(out, "Theorem A.3.19 at the stored enumeration's finished levels, verdict: %s" % ("PASS" if negpass else "FAIL"))
        emit(out, "Theorem A.3.19 (no lift closes at any of the 51 pairs), verdict: %s; found %s" % ("PASS" if lpass else "FAIL", found_any))
    with open(os.path.join(HERE, "appendix_a_3_lifts_table_%s.txt" % (only or "all").replace("+", "plus").replace("-", "minus")), "w") as f:
        f.write("p M pM reps bad_mu pairs accepted seconds\n")
        for row in tab:
            f.write("%d %d %d %d %d %d %d %.1f\n" % row)
    emit(out, "Theorem A.3.19, run finished %s; verdicts %s" % (time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), verdict))
    out.close()


# ---------------------------------------------------------------- the valuations at the prime above 2
def v_pi(coeffs, d):
    """Valuation at pi = 1 - x of an element sum a_i x^i (i < d) of Z[x]/(x^d + 1), d a power of 2 (e = d)."""
    b = [0] * d
    for i, a in enumerate(coeffs):
        if a == 0:
            continue
        for j in range(i + 1):
            b[j] += a * BINOM[i][j] * (1 if j % 2 == 0 else -1)   # x^i = (1 - pi)^i
    best = None
    for j, bj in enumerate(b):
        if bj == 0:
            continue
        v2 = (bj & -bj).bit_length() - 1
        val = d * v2 + j
        best = val if best is None else min(best, val)
    return best


BINOM = None


def negacyclic_reduce(cnt, d):
    """counts over exponents mod 2d -> coefficients in Z[x]/(x^d + 1)."""
    return [int(cnt[i]) - int(cnt[i + d]) for i in range(d)]


def negacyclic_mul(a, b, d):
    c = np.convolve(np.array(a, dtype=np.int64), np.array(b, dtype=np.int64))
    out = [0] * d
    for i, x in enumerate(c):
        if i < d:
            out[i] += int(x)
        else:
            out[i - d] -= int(x)
    return out


def part_W():
    global BINOM
    out = open(os.path.join(HERE, "appendix_a_3_lifts_output_valuations.txt"), "w")
    emit(out, "The valuations of the proof of Lemma A.3.12 at the prime above 2 of Z[zeta_4N], N = 2^j (v(2) = 2N)")
    allpass = True
    BINOM = [[0] * 300 for _ in range(300)]
    for i in range(300):
        BINOM[i][0] = 1
        for j in range(1, i + 1):
            BINOM[i][j] = BINOM[i - 1][j - 1] + BINOM[i - 1][j]
    for N in [8, 16, 32, 64, 128]:
        n = 4 * N
        d = 2 * N
        vals = set()
        for m in range(1, N, 2):
            cnt = np.zeros(n, dtype=np.int64)
            cnt[(4 * m) % n] += 1
            cnt[(-4 * m) % n] += 1
            vals.add(v_pi(negacyclic_reduce(cnt, d), d))
        two = [0] * d
        two[0] = 2
        v2 = v_pi(two, d)
        ok = vals == {8} and v2 == 2 * N
        emit(out, "  N %d: valuations of zeta_N^m + zeta_N^-m over odd m: %s; v(2) = %d: %s" % (N, sorted(vals), v2, "PASS" if ok else "FAIL"))
        allpass &= ok
    rng = random.Random(1219)
    for N in [32, 64, 128]:
        n = 4 * N
        d = 2 * N
        vs = []
        t0 = time.time()
        for _ in range(200):
            m = [rng.randrange(1, 2 * N, 2) for _ in range(6)]
            E = exps(np.array([m]), N)[0]
            cnt = np.bincount(E, minlength=n)
            T = negacyclic_reduce(cnt, d)
            T2 = negacyclic_mul(T, T, d)
            vs.append(v_pi(T2, d))
        ok = set(vs) == {48}
        emit(out, "  N %d: v(T^2) on 200 seeded unit six-tuples: %s (expected {48}, below v(2) = %d): %s (%.1f s)" % (N, sorted(set(vs)), 2 * N, "PASS" if ok else "FAIL", time.time() - t0))
        allpass &= ok
    emit(out, "Lemma A.3.12, the valuations, verdict: %s" % ("PASS" if allpass else "FAIL"))
    out.close()


if __name__ == "__main__":
    for part in sys.argv[1:]:
        if part == "lists":
            part_I1()
        elif part == "closure":
            part_I2()
        elif part == "bad":
            part_I3()
        elif part == "classes":
            part_C0()
        elif part == "lifts":
            part_RUN()
        elif part in ("controls", "negative", "pairs"):
            part_RUN(part)
        elif part == "valuations":
            part_W()
        else:
            raise SystemExit("unknown part " + part)
