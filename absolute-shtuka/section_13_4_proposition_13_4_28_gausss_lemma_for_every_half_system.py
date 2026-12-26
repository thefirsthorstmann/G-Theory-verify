"""The twist of a half system is Gauss's transfer: one rule for both residues of p modulo 4
(25 December 2026; Proposition 13.4.28 and the paragraph on the twists at 20, 52 and 68).

A half system H modulo an odd prime p holds one residue of each pair {x, -x}; sgn_H(x) = +1 for x in H and -1
for x in -H.  In the pairs (placement, sign datum) of
the paragraph "Necessity at 28, 44, 52 and 68 is read from class sums at a prime" of subsection 13.4, the placement takes
its classes in H, and by Lemma N.5 a scaling by a unit u sends t_k to the member t'_k of H with u t_k = s_k t'_k,
s_k = sgn_H(u t_k), and alpha_k to alpha_k s_(k-1) s_(k+1): the scaling acts plainly exactly when s is constant.

Pinned, all exact (integers modulo p):
- for p = 5, 7, 11, 13, 17, every half system H (4, 8, 32, 64 and 256 of them) and every unit u,
  prod_{t in H} sgn_H(u t) = (u/p), the Legendre symbol (Gauss's lemma, for every half system);
- for the same p and every H, prod_{x in H} sgn_H(x^-1) = (-1/p): the inversion x -> 1/x changes the sign at an odd
  number of members of H exactly when p = 1 (mod 4);
- the units acting plainly on H (s constant on H) form a group; its largest size over all H is p - 1 when
  p = 3 (mod 4), reached by the quadratic residues, and twice the odd part of p - 1 when p = 1 (mod 4); no
  non-residue acts plainly for any H when p = 1 (mod 4);
- at p = 5 with H = {1, 2} and u = 2 or 3 (u^2 = -1), s_k = -1 exactly at the places with t_k = 2, that is with
  m_k = +-2 (mod 5): the factor q_(k-1) q_(k+1) of the twisted shift at 20 (Proposition 13.4.17(i)) is
  s_(k-1) s_(k+1);
- the scaling formula of Lemma N.5 with H = {1, ..., (p - 1)/2}: for a generator u, M at (t', alpha') equals M at
  (t, alpha) moved from c to u c, on 3,000 seeded random pairs at each p; and the closing pairs at 20, 52 and 68
  (and at 28 and 44) are carried onto closing pairs.
(Corrected 25 December 2026, in the archive: three statements above are slips, each check of them prints False,
and the program ends with ALL HOLD: False; the output is kept as printed.  The product of sgn_H(x^-1) over H is
-(-1/p); at p = 5 with u = 3, s_k = -q_k; and the scaling formula of Lemma N.5 holds up to one sign for the whole
pair.  section_13_4_proposition_13_4_28_second_program_the_inversion_and_the_twisted_shift.py states and checks the three corrected.)
"""
import itertools, random
import numpy as np
from sympy import jacobi_symbol, primitive_root

ok = True


def legendre(u, p):
    return int(jacobi_symbol(u % p, p))


def half_systems(p):
    h = (p - 1) // 2
    for choice in itertools.product([0, 1], repeat=h):
        yield frozenset((x if c == 0 else p - x) for x, c in zip(range(1, h + 1), choice))


def sgn(H, x, p):
    return 1 if x % p in H else -1


for p in (5, 7, 11, 13, 17):
    nH = 0
    gauss_ok = inv_ok = True
    best = 0
    nonres_plain = False
    qr = frozenset((x * x) % p for x in range(1, p))
    qr_all_plain = None
    for H in half_systems(p):
        nH += 1
        for u in range(1, p):
            prod = 1
            for t in H:
                prod *= sgn(H, u * t, p)
            gauss_ok &= (prod == legendre(u, p))
        prod_inv = 1
        for x in H:
            prod_inv *= sgn(H, pow(x, -1, p), p)
        inv_ok &= (prod_inv == legendre(-1, p))
        plain = [u for u in range(1, p) if len({sgn(H, u * t, p) for t in H}) == 1]
        # a group: closed under products
        assert all((a * b) % p in plain for a in plain for b in plain)
        best = max(best, len(plain))
        if any(legendre(u, p) == -1 for u in plain):
            nonres_plain = True
        if H == qr:
            qr_all_plain = (len(plain) == p - 1)
    odd = p - 1
    while odd % 2 == 0:
        odd //= 2
    expect_best = p - 1 if p % 4 == 3 else 2 * odd
    good = gauss_ok and inv_ok and best == expect_best and (nonres_plain == (p % 4 == 3))
    if p % 4 == 3:
        good &= bool(qr_all_plain)
    ok &= good
    print(f"p = {p:2d}: half systems {nH}; Gauss's lemma for every H and u: {gauss_ok}; inversion product = (-1/p) for every H: {inv_ok}; "
          f"largest group of plain scalings {best} (expected {expect_best}); a non-residue acts plainly for some H: {nonres_plain}"
          + (f"; the quadratic residues make every scaling plain: {qr_all_plain}" if p % 4 == 3 else ""))

# the twisted shift at 20 (Proposition 13.4.17(i))
H5 = frozenset({1, 2})
for u in (2, 3):
    s = {t: sgn(H5, u * t, 5) for t in (1, 2)}
    good = s == {1: 1, 2: -1} and (u * u) % 5 == 4
    ok &= good
    print(f"p = 5, H = {{1, 2}}, u = {u}: s = +1 at t = 1 and -1 at t = 2: {s == {1: 1, 2: -1}}; u^2 = -1 (mod 5): {(u*u) % 5 == 4}")

# the scaling formula of Lemma N.5 on class sums
SUBS = np.array(list(itertools.product([0, 1], repeat=6)), dtype=np.int64)
EDGE = np.array([sum(int(x[k]) * int(x[(k + 1) % 6]) for k in range(6)) for x in SUBS])


def class_sums(t, alpha, p):
    t = np.asarray(t, dtype=np.int64)
    c = (int(t.sum()) - 2 * (SUBS @ t)) % p
    bits = (np.asarray(alpha) < 0).astype(np.int64)
    sg = 1 - 2 * ((SUBS @ bits + EDGE) % 2)
    return np.bincount(c, weights=sg, minlength=p).astype(np.int64)


def closes(M, alpha, p):
    a = list(alpha)
    prof = (a[0] * a[2] * a[4], a[1] * a[3] * a[5])
    tail = {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}[prof]
    chi = [0] + [legendre(c, p) for c in range(1, p)]
    rat = tail in ('I', 'Gc') and all(M[c] == M[1] for c in range(1, p))
    leg_tail = (tail == 'Gc' and p % 4 == 1) or (tail in ('Ga', 'Gb') and p % 4 == 3)
    leg = leg_tail and all(M[c] - M[0] == chi[c] * (M[1] - M[0]) for c in range(1, p))
    return rat or leg


random.seed(20261225)
for p in (5, 7, 11, 13, 17):
    h = (p - 1) // 2
    H = frozenset(range(1, h + 1))
    u = int(primitive_root(p))
    formula_ok = True
    nclose = 0
    carried = True
    for trial in range(3000):
        t = [random.randint(1, h) for _ in range(6)]
        alpha = [random.choice([1, -1]) for _ in range(6)]
        s = [sgn(H, u * tk, p) for tk in t]
        t2 = [(u * tk) % p if (u * tk) % p in H else (-u * tk) % p for tk in t]
        a2 = [alpha[k] * s[(k - 1) % 6] * s[(k + 1) % 6] for k in range(6)]
        M = class_sums(t, alpha, p)
        M2 = class_sums(t2, a2, p)
        formula_ok &= all(M2[(u * c) % p] == M[c] for c in range(p))
    # closing pairs carried onto closing pairs (all placements; class sums for the 64 sign data at once)
    ALPH = np.array(list(itertools.product([1, -1], repeat=6)), dtype=np.int64)
    SGv = 1 - 2 * (((ALPH < 0).astype(np.int64) @ SUBS.T + EDGE[None, :]) % 2)
    PRO = [(int(a[0] * a[2] * a[4]), int(a[1] * a[3] * a[5])) for a in ALPH]
    TL = [{(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}[q] for q in PRO]
    chi = np.array([0] + [legendre(c, p) for c in range(1, p)])
    rat_t = np.array([g in ('I', 'Gc') for g in TL])
    leg_t = np.array([(g == 'Gc' and p % 4 == 1) or (g in ('Ga', 'Gb') and p % 4 == 3) for g in TL])
    index = {tuple(int(x) for x in a): i for i, a in enumerate(ALPH)}

    def closing_mask(t):
        c = (int(sum(t)) - 2 * (SUBS @ np.array(t, dtype=np.int64))) % p
        oh = np.zeros((64, p), dtype=np.int64)
        oh[np.arange(64), c] = 1
        Mv = SGv @ oh
        r = np.all(Mv[:, 1:] == Mv[:, [1]], axis=1)
        l = np.all((Mv[:, 1:] - Mv[:, [0]]) == chi[None, 1:] * (Mv[:, [1]] - Mv[:, [0]]), axis=1)
        return (r & rat_t) | (l & leg_t)

    for t in itertools.product(range(1, h + 1), repeat=6):
        mask = closing_mask(t)
        if not mask.any():
            continue
        s = [sgn(H, u * tk, p) for tk in t]
        t2 = tuple((u * tk) % p if (u * tk) % p in H else (-u * tk) % p for tk in t)
        mask2 = closing_mask(t2)
        for ai in np.nonzero(mask)[0]:
            alpha = ALPH[ai]
            nclose += 1
            a2 = tuple(int(alpha[k] * s[(k - 1) % 6] * s[(k + 1) % 6]) for k in range(6))
            carried &= bool(mask2[index[a2]])
    ok &= formula_ok and carried
    print(f"p = {p:2d}, generator u = {u}: Lemma N.5's scaling formula on 3,000 random pairs: {formula_ok}; "
          f"closing pairs {nclose}, every one carried onto a closing pair: {carried}")
print("ALL HOLD:", ok)
