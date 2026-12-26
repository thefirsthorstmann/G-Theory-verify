"""section_13_4_propositions_13_4_19_to_13_4_25_the_inversion_and_the_characters.py -- the inversion of the odd part and the quadratic characters
at the seventeen levels (24 December 2026).

Part of the question whether the seventeen descriptions of subsection 13.4 are cases of one family, or where a
uniform proof must divide.
Builds on section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py, on section_13_4_lemma_13_4_18_the_half_turns.py (Lemma 13.4.18) and on the archive's closing lists.

Notation.  N = 2^a n with n odd; K = 4N; sigma_u : zeta_K -> zeta_K^u.  T = C + S, the cosine part C
(index sequences with l odd) and the sine part S (l even) of Step 1 of the proof of Theorem 7.3.
tau is the unit modulo K with tau = 1 (mod 8) and tau = -1 (mod n) (modulo 4 in place of 8 at odd N, where
8 does not divide K): the inversion of the odd part.  The first run stopped at level 3, where no unit
modulo 12 is 1 modulo 8; the condition is read modulo 4 there (corrected 24 December, 23:17 UTC).
chi_4 is the non-trivial character modulo 4.  At N = 4n the tail of a tuple is read from
chi_k = +1 exactly when n m_k = 1 (mod 4) (Proposition 13.4.3); the tails I and Gc have
chi_1 ... chi_6 = +1, the tails Ga and Gb have chi_1 ... chi_6 = -1.

Pinned, all exact:
  (A) Inversion.  For a <= 1, sigma_tau(T(m)) = T(-m) = C(m) - S(m), on every tuple at 3, 6, 7, 9, 14, 18.
      For a = 2, sigma_tau(T(m)) = chi_4(m_1 ... m_6) T(m), on every tuple at 4, 12 and 20, and on every
      closing tuple and 20,000 random tuples at 28, 36, 44, 52, 60, 68 and 84.  At a = 2 also
      sigma_u(T) = +-T for every u = 1 (mod n): the units modulo 8 act by signs (checked on the same sets).
  (B) Closing, decided exactly by the generators of (Z/K)^x (sigma_g(T) = +-T for each generator g):
      the counts from all tuples at 3, 4, 6, 7, 8, 9, 12, 14, 18 and 20 equal Table 7.1, and every listed
      closing tuple at the seven larger levels closes, with the counts of Table 7.1.
  (C) For a <= 1 every closing tuple has S = 0 and C != 0.  For a = 2 the closing tuples with S != 0 and
      C != 0 are counted (the condition S C = 0 is absent there).
  (D) The field Q(T) of every closing tuple, identified exactly by its quadratic character: the set of
      radicands D met at each level, by tail class at a = 2, against the quadratic subfields of Q(zeta_n).
  (E) The relation module: for n = 3, 5, 7, 9, 11, 13, 15, 17, 21 the indicators of the cosets of the
      subgroups of prime order of Z/n span the kernel of Q^n -> Q(zeta_n), of dimension n - phi(n).
  (F) The groups of the 2-parts: F0 with E_N(1) generates a group of order 24 at N = 2 and 48 at N = 4;
      at N = 8 the closure exceeds 2,000 elements, and the product of the eighth turns about z and
      about F0(z) has trace 1 + 1/sqrt(2), not an algebraic integer, so it has infinite order.
  (G) The half turn on every letter: at every even level T(m + N/2) = T(eps m) = C - S, with
      eps = (+, -, +, +, -, +) (identity (2) of section_13_4_lemma_13_4_18_the_half_turns.py, since E(m + N/2) = E(m) D).  At 8 it is
      the Galois conjugation sigma_5, which fixes i, so a closing tuple at 8 has S = 0 or C = 0.

The second run (23:19 UTC) counted 16 closing tuples at level 4 against 64: it required T != 0, but at
level 4 the tails Ga, Gb and Gc give T = 8 tr G = 0, and kappa = 0 is a whole number.  The requirement is
removed (corrected 24 December, 23:21 UTC).  The third run (23:21 UTC) then failed only at (D) for level 4,
where the tails Ga and Gb have T = 0, which is rational: the statement that a closing tuple of tail Ga or Gb has
an irrational trace needs n >= 3, where T is a unit modulo 2 (Lemma 13.4.4).  Level 4 is now checked
directly, T = +-16 for the tail I and 0 otherwise, and excluded from (D) (corrected 24 December, 23:24 UTC).
At every level other than 4, the outputs of the second and third runs, produced by the earlier versions just
described, gave the counts of the final output.
"""
import itertools
import os
import random
import sys
from fractions import Fraction
from math import gcd
import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates as X

ARCH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    'data', 'closing_words')
TABLE = {3: 32, 4: 64, 6: 32, 7: 48, 8: 1280, 9: 48, 12: 4096, 14: 48, 18: 48, 20: 19072, 28: 18432,
         36: 17280, 44: 3840, 52: 14592, 60: 14592, 68: 6144, 84: 10752}
IRR = {3: 0, 4: 0, 6: 0, 7: 0, 8: 1280, 9: 0, 12: 2048, 14: 0, 18: 0, 20: 8192, 28: 11520, 36: 10368,
       44: 3840, 52: 9216, 60: 6912, 68: 0, 84: 4608}
LEVELS = sorted(TABLE)
SMALL = [3, 4, 6, 7, 8, 9, 12, 14, 18, 20]
ok_all = True
random.seed(20261224)


def report(name, ok):
    global ok_all
    ok_all &= bool(ok)
    print(f"{name}: {bool(ok)}")


def split(N):
    a, n = 0, N
    while n % 2 == 0:
        a, n = a + 1, n // 2
    return a, n


def eq_pm(P, Q):
    """Rowwise: +1 if P = Q, -1 if P = -Q, 0 otherwise (P, Q nonzero rows assumed where it matters)."""
    plus = np.all(P == Q, axis=1)
    minus = np.all(P == -Q, axis=1)
    return np.where(plus, 1, np.where(minus, -1, 0))


def candidates(K):
    out = []
    for D in range(-K, K + 1):
        if D in (0,):
            continue
        if D != 1 and (abs(D) == 1 or not X.squarefree(abs(D))):
            if D != -1:
                continue
        d = 1 if D == 1 else (D if D % 4 == 1 else 4 * D)
        if K % abs(d) == 0:
            out.append((D, d))
    return out


def chi4(M):
    return np.where(M % 4 == 1, 1, -1).prod(axis=1)


def tail_sign(M, n):
    chis = np.where((n * M) % 4 == 1, 1, -1)
    return chis.prod(axis=1)


def tail_name(M, n):
    chis = np.where((n * M) % 4 == 1, 1, -1)
    p1 = chis[:, 0] * chis[:, 2] * chis[:, 4]
    p2 = chis[:, 1] * chis[:, 3] * chis[:, 5]
    names = {(-1, -1): 'I', (1, -1): 'Ga', (-1, 1): 'Gb', (1, 1): 'Gc'}
    return [names[(int(x), int(y))] for x, y in zip(p1, p2)]


def analyse(N, M, gens, cands, want_fields):
    """Exact closing test and field identification for the rows of M."""
    K = 4 * N
    T = X.coords(M, N)
    chis = []
    closing = np.ones(len(M), dtype=bool)          # T = 0 gives kappa = 0, a whole number
    for g in gens:
        s = eq_pm(X.coords(M, N, u=g), T)
        closing &= s != 0
        chis.append(s)
    chis = np.array(chis).T if gens else np.zeros((len(M), 0), dtype=int)
    fields = [None] * len(M)
    if want_fields:
        table = {}
        for D, d in cands:
            key = tuple(X.kron(d, g) for g in gens)
            table.setdefault(key, []).append(D)
        for i in np.nonzero(closing)[0]:
            key = tuple(int(v) for v in chis[i])
            ds = table.get(key, [])
            assert len(ds) == 1, (N, key, ds)
            fields[i] = ds[0]
    return T, closing, fields


summary = {}
HALF = {}
HALF8 = [True]
L4OK = [True]
for N in LEVELS:
    a, n = split(N)
    K = 4 * N
    gens = X.generators(K)
    cands = candidates(K)
    U = X.units(N)
    if N in SMALL:
        allM = np.array(list(itertools.product(U, repeat=6)), dtype=np.int64)
        listM = X.read_list(os.path.join(ARCH, f"closing_words_at_{N:03d}.txt"))
        sets = [('all', allM)]
    else:
        listM = X.read_list(os.path.join(ARCH, f"closing_words_at_{N:03d}.txt"))
        rnd = np.array([[random.choice(U) for _ in range(6)] for _ in range(20000)], dtype=np.int64)
        sets = [('listed', listM), ('random', rnd)]
    two = 8 if K % 8 == 0 else 4
    tau = X.crt_unit(K, n, two, 1, -1) if n > 1 else 1
    ok_inv = True
    ok_two = True
    n_close = 0
    closing_rows = []
    fieldcount = {}
    sc_both = 0
    s_zero = c_zero = 0
    for label, M in sets:
        for k in range(0, len(M), 8192):
            B = M[k:k + 8192]
            T, closing, fields = analyse(N, B, gens, cands, want_fields=True)
            # (A) inversion
            if n > 1:
                Tt = X.coords(B, N, u=tau)
                if a <= 1:
                    Tm = X.coords((-B) % N, N) if a == 0 else X.coords((-B) % (2 * N), N)
                    C = X.coords(B, N, part='C')
                    S = X.coords(B, N, part='S')
                    ok_inv &= bool(np.all(Tt == Tm)) and bool(np.all(Tt == C - S)) and bool(np.all(T == C + S))
                else:
                    sg = chi4(B)
                    ok_inv &= bool(np.all(Tt == sg[:, None] * T))
                    ok_inv &= bool(np.all(sg == tail_sign(B, n)))
            if N == 4:
                nm4 = tail_name(B, n)
                for row, nm in zip(T, nm4):
                    good = (not any(row[1:])) and (abs(int(row[0])) == 16 if nm == 'I' else int(row[0]) == 0)
                    L4OK[0] = L4OK[0] and good
            if N % 2 == 0:
                # the half turn on every letter: T(m + N/2) = T(eps m) = C - S (identity (2) of Lemma 13.4.18)
                Th = X.coords((B + N // 2) % (2 * N), N)
                Te = X.coords((B * np.array([1, -1, 1, 1, -1, 1])) % (2 * N), N)
                Ch = X.coords(B, N, part='C')
                Sh = X.coords(B, N, part='S')
                ok_half_all = bool(np.all(Th == Te)) and bool(np.all(Te == Ch - Sh))
                HALF[N] = HALF.get(N, True) and ok_half_all
                if N == 8:
                    # sigma_5 fixes i and adds 4 to every momentum up to sign: it is a Galois conjugation
                    T5 = X.coords(B, N, u=5)
                    HALF8[0] = HALF8[0] and bool(np.all(eq_pm(T5, Ch - Sh) != 0))
            if a == 2:
                for v8 in (3, 5, 7):
                    u = X.crt_unit(K, n, 8, v8, 1)
                    ok_two &= bool(np.all(eq_pm(X.coords(B, N, u=u), T) != 0))
            if label in ('all', 'listed'):
                n_close += int(closing.sum())
                idx = np.nonzero(closing)[0]
                Cc = X.coords(B[idx], N, part='C')
                Sc = X.coords(B[idx], N, part='S')
                sz = np.all(Sc == 0, axis=1)
                cz = np.all(Cc == 0, axis=1)
                s_zero += int(sz.sum())
                c_zero += int(cz.sum())
                sc_both += int((~sz & ~cz).sum())
                names = tail_name(B[idx], n) if a == 2 else ['-'] * len(idx)
                for i, nm in zip(idx, names):
                    cls = 'I/Gc' if nm in ('I', 'Gc') else ('Ga/Gb' if nm in ('Ga', 'Gb') else '-')
                    key = (cls, fields[i])
                    fieldcount[key] = fieldcount.get(key, 0) + 1
            if label == 'listed':
                report(f"  level {N}: every listed tuple of this chunk closes", bool(closing.all()))
    irr = sum(c for (cls, D), c in fieldcount.items() if D != 1)
    print(f"level {N} (a = {a}, n = {n}, generators {gens}, tau = {tau}):")
    report(f"  closing count {n_close} = Table 7.1 {TABLE[N]}, irrational {irr} = {IRR[N]}",
           n_close == TABLE[N] and irr == IRR[N])
    if n > 1:
        report("  (A) inversion identity" + (" sigma_tau T(m) = T(-m) = C - S" if a <= 1 else
               " sigma_tau T(m) = chi_4(m_1...m_6) T(m) = tail sign times T"), ok_inv)
    if a == 2:
        report("  (A) units modulo 8 (u = 1 mod n) act by signs", ok_two)
    print(f"  closing with S = 0: {s_zero}; with C = 0: {c_zero}; with S != 0 and C != 0: {sc_both}")
    if a <= 1:
        report("  (C) every closing tuple has S = 0 and C != 0", s_zero == n_close and c_zero == 0)
    print("  fields by tail class:", dict(sorted(fieldcount.items(), key=lambda kv: (kv[0][0], kv[0][1]))))
    if N in HALF:
        report(f"  (G) T(m + N/2) = T(eps m) = C - S on the tuples checked at {N}", HALF[N])
    if N == 8:
        report("  (G) at 8, sigma_5 (which fixes i) sends T to +-(C - S): closing forces S = 0 or C = 0",
               HALF8[0] and sc_both == 0)
    if N == 4:
        report("  at 4: T = +-16 for the tail I and T = 0 (kappa = 0, whole) for the tails Ga, Gb, Gc", L4OK[0])
    summary[N] = (fieldcount, sc_both)

# (D) the fields against the quadratic subfields of Q(zeta_n)
def quad_subfields(n):
    """Radicands r (squarefree, r != 1) with Q(sqrt r) inside Q(zeta_n): products of p* = (-1)^((p-1)/2) p."""
    ps = sp.primefactors(n)
    stars = [p if p % 4 == 1 else -p for p in ps]
    out = set()
    for k in range(1, len(stars) + 1):
        for c in itertools.combinations(stars, k):
            r = 1
            for x in c:
                r *= x
            out.add(r)
    return out

print("(D) allowed radicands: I/Gc -> D > 0 with Q(sqrt D) in Q(zeta_n); Ga/Gb -> D with Q(sqrt -D) in Q(zeta_n)")
okD = True
for N in LEVELS:
    a, n = split(N)
    fc, _ = summary[N]
    Q = quad_subfields(n)
    if a == 2 and n == 1:
        print(f"  {N}: n = 1; T = +-16 (tail I) or 0 (tails Ga, Gb, Gc), checked above; the statement on the fields needs n >= 3")
    elif a == 2:
        allowed_even = {1} | {r for r in Q if r > 0}
        allowed_odd = {-r for r in Q if r < 0}
        seen_even = {D for (cls, D) in fc if cls == 'I/Gc'}
        seen_odd = {D for (cls, D) in fc if cls == 'Ga/Gb'}
        good = seen_even <= allowed_even and seen_odd <= allowed_odd
        print(f"  {N}: quadratic subfields of Q(zeta_{n}): {sorted(Q)}; I/Gc allowed {sorted(allowed_even)} seen "
              f"{sorted(seen_even)}; Ga/Gb allowed {sorted(allowed_odd)} seen {sorted(seen_odd)}")
        okD &= good
    elif a <= 1:
        seen = {D for (cls, D) in fc}
        print(f"  {N}: fields seen {sorted(seen)} (S = 0: T = C is fixed by tau, so Q(T) is real and in Q(zeta_n)^+)")
        okD &= seen == {1}
    else:
        seen = {D for (cls, D) in fc}
        print(f"  {N}: fields seen {sorted(seen)}")
        okD &= seen == {2}
report("(D) every closing field lies in the allowed set of its tail class; at a <= 1 all rational; at 8 all Q(sqrt 2)", okD)

# (E) the relation module
okE = True
for n in (3, 5, 7, 9, 11, 13, 15, 17, 21):
    R = X.reduction_matrix(n) if n > 2 else None
    vecs = []
    for p in sp.primefactors(n):
        step = n // p
        for r in range(step):
            v = [0] * n
            for k in range(p):
                v[(r + k * step) % n] = 1
            vecs.append(v)
    Mv = sp.Matrix(vecs)
    rank = Mv.rank()
    zero = all(not any(np.array(v, dtype=np.int64) @ R) for v in vecs)
    phi = sp.totient(n)
    print(f"  n = {n}: phi = {phi}, kernel dimension n - phi = {n - phi}, coset indicators {len(vecs)}, rank {rank}, "
          f"each in the kernel: {zero}")
    okE &= rank == n - phi and zero
report("(E) the coset indicators of the subgroups of prime order span the relations among the n-th roots of unity", okE)

# (F) the groups generated by F0 and the 2-part letters, exactly in Q(zeta_16)
def mul_poly(p, q):
    r = [Fraction(0)] * 8
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                if y:
                    k = i + j
                    if k >= 8:
                        r[k - 8] -= x * y
                    else:
                        r[k] += x * y
    return r


def add_poly(p, q):
    return [x + y for x, y in zip(p, q)]


def zpow(k):
    k %= 16
    r = [Fraction(0)] * 8
    if k < 8:
        r[k] = Fraction(1)
    else:
        r[k - 8] = Fraction(-1)
    return r


def mat_mul(A, B):
    return tuple(tuple(tuple(add_poly(mul_poly(A[i][0], B[0][j]), mul_poly(A[i][1], B[1][j])))
                       for j in range(2)) for i in range(2))


half = Fraction(1, 2)
one_plus_i = add_poly(zpow(0), zpow(4))
cF = [x * half for x in one_plus_i]
F0m = tuple(tuple(tuple(v) for v in row) for row in [[cF, cF], [mul_poly(cF, zpow(4)), mul_poly(cF, zpow(12))]])
okF = True
for Nn, expect in ((2, 24), (4, 48), (8, None)):
    step = 16 // (2 * Nn)
    Em = tuple(tuple(tuple(v) for v in row) for row in [[zpow(-step), [Fraction(0)] * 8], [[Fraction(0)] * 8, zpow(step)]])
    gens2 = [F0m, Em]
    ident = tuple(tuple(tuple(v) for v in row) for row in [[zpow(0), [Fraction(0)] * 8], [[Fraction(0)] * 8, zpow(0)]])
    seen = {ident}
    frontier = [ident]
    cap = 2000
    while frontier and len(seen) <= cap:
        nxt = []
        for g in frontier:
            for h in gens2:
                x = mat_mul(g, h)
                if x not in seen:
                    seen.add(x)
                    nxt.append(x)
        frontier = nxt
    size = len(seen)
    if expect:
        print(f"  N = {Nn}: the group generated by F0 and E_N(1) has order {size} (expected {expect})")
        okF &= size == expect
    else:
        print(f"  N = {Nn}: the closure exceeds {cap} elements ({size} reached)")
        okF &= size > cap
# exact trace of the product of the eighth turns about z and about F0(z)
z = sp.exp(sp.I * sp.pi / 8)
E8 = sp.diag(1 / z, z)
F0s = (1 + sp.I) / 2 * sp.Matrix([[1, 1], [sp.I, -sp.I]])
axis = (F0s * sp.diag(1, -1) * F0s.inv()).applyfunc(sp.simplify)
g = E8 * F0s * E8 * F0s.inv()
tr = sp.nsimplify(sp.simplify(sp.expand_complex(g.trace())))
x = sp.Symbol('x')
mp = sp.minimal_polynomial(tr, x)
print(f"  F0 sigma_z F0^-1 = {axis.tolist()} (a coordinate axis orthogonal to z)")
print(f"  trace of E_8(1) F0 E_8(1) F0^-1 = {tr}; minimal polynomial {mp}")
okF &= sp.Poly(mp, x).LC() != 1 and sp.simplify(tr - (1 + 1 / sp.sqrt(2))) == 0
report("(F) orders 24 and 48 at N = 2 and 4; at N = 8 an element of infinite order (trace not an algebraic integer)", okF)

print("ALL HOLD:", ok_all)
